# =============================================================================
# 08 | Positional gene mapping with GENCODE v19 (GRCh37/hg19)
# =============================================================================
# Maps the colocalized pleiotropic SNPs produced in script 07 to protein-coding
# genes by physical proximity, using GENCODE v19 gene models (GRCh37/hg19).
#
# A SNP is assigned to a gene when it falls within +/- window_bp of the gene
# body on the same chromosome. Intragenic SNPs have a distance of 0 bp; SNPs
# outside a gene body are assigned the distance to the nearest gene boundary.
# If a SNP maps to several genes, every eligible SNP-gene pair is retained.
#
# Input : results/coloc/coloc_summary.txt (colocalized rows; lead_SNP renamed SNP)
# Output: results/FUMA/snp_to_gene.tsv
#         results/FUMA/candidate_genes_by_trait_pair.tsv
#
# Only base R is required for the GTF parsing; data.table is used for IO. The
# GENCODE v19 GTF is downloaded automatically on first use (GRCh37/hg19).
# =============================================================================

source("config.R")
library(data.table)

WINDOW_BP <- 10000
GENE_TYPE <- "protein_coding"   # "all" to include every gene biotype

out_dir <- file.path(RESULTS_DIR, "FUMA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- Read the colocalized loci ----------------------------------------------
coloc_file <- file.path(RESULTS_DIR, "coloc", "coloc_summary.txt")
if (!file.exists(coloc_file)) stop("Colocalization summary not found: ", coloc_file)

snps <- data.table::fread(coloc_file)

if ("lead_SNP" %in% names(snps) && !"SNP" %in% names(snps)) {
  data.table::setnames(snps, "lead_SNP", "SNP")
}
if ("colocalized" %in% names(snps)) {
  snps <- snps[as.logical(colocalized) & !is.na(colocalized)]
}

required <- c("trait1", "trait2", "SNP", "CHR", "BP")
missing_req <- setdiff(required, names(snps))
if (length(missing_req)) {
  stop("Missing columns in coloc summary: ", paste(missing_req, collapse = ", "))
}

snps[, SNP := trimws(as.character(SNP))]
snps[, CHR := toupper(sub("^chr", "", trimws(as.character(CHR)), ignore.case = TRUE))]
snps[, BP  := suppressWarnings(as.numeric(BP))]

valid_chr <- c(as.character(1:22), "X", "Y", "MT")
snps <- snps[CHR %in% valid_chr & is.finite(BP) & BP >= 1 & BP == floor(BP) &
               !is.na(SNP) & SNP != ""]

if (nrow(snps) == 0L) stop("No valid SNP records remain after filtering.")

## ---- Download / locate GENCODE v19 (GRCh37) ---------------------------------
gtf_path <- file.path(out_dir, "gencode.v19.annotation.gtf.gz")

download_gencode <- function(path) {
  urls <- c(
    paste0("https://storage.googleapis.com/gcp-public-data--gnomad/",
           "resources/grch37/gencode/gencode.v19.annotation.gtf.gz"),
    paste0("https://ftp.ebi.ac.uk/pub/databases/gencode/",
           "Gencode_human/release_19/gencode.v19.annotation.gtf.gz")
  )
  partial <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(partial))
  old <- options(timeout = max(300, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  for (url in urls) {
    message("Downloading GENCODE v19 (GRCh37): ", url)
    status <- tryCatch(download.file(url, partial, mode = "wb"),
                       error = function(e) {
                         message(conditionMessage(e))
                         1L
                       })
    if (status == 0L && file.rename(partial, path)) return(invisible(path))
    unlink(partial)
  }
  stop("Could not save GENCODE v19. Provide a local GRCh37 GTF manually.")
}

if (!file.exists(gtf_path)) download_gencode(gtf_path)

## ---- Parse the GTF (gene features only) -------------------------------------
read_genes <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  batch <- list()
  repeat {
    lines <- readLines(con, n = 50000L, warn = FALSE)
    if (!length(lines)) break
    headers <- lines[startsWith(lines, "#")]
    if (any(grepl("GRCh38|hg38", headers, ignore.case = TRUE))) {
      stop("The GTF header indicates GRCh38/hg38; use GRCh37.")
    }
    rows <- lines[grepl("^[^#\\t][^\\t]*\\t[^\\t]*\\tgene\\t", lines, perl = TRUE)]
    if (length(rows)) batch[[length(batch) + 1L]] <- rows
  }
  rows <- unlist(batch, use.names = FALSE)
  if (!length(rows)) stop("No gene feature rows found in the GTF.")
  gtf <- read.delim(text = rows, header = FALSE, quote = "", comment.char = "",
                    colClasses = "character", fill = FALSE)
  if (ncol(gtf) != 9L) stop("GTF gene rows must have nine columns.")

  attribute <- function(key) {
    pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^"]+)"')
    matches <- regmatches(gtf[[9L]], regexec(pattern, gtf[[9L]], perl = TRUE))
    vapply(matches, function(x) if (length(x)) x[2L] else NA_character_, character(1))
  }

  biotype <- attribute("gene_type")
  missing <- is.na(biotype)
  if (any(missing)) biotype[missing] <- attribute("gene_biotype")[missing]

  genes <- data.frame(
    gene_chr = toupper(sub("^chr", "", trimws(gtf[[1L]]), ignore.case = TRUE)),
    gene_start = suppressWarnings(as.numeric(gtf[[4L]])),
    gene_end = suppressWarnings(as.numeric(gtf[[5L]])),
    gene_strand = gtf[[7L]],
    ensembl_gene_id = sub("\\.[0-9]+$", "", attribute("gene_id")),
    gene_symbol = attribute("gene_name"),
    gene_biotype = biotype,
    stringsAsFactors = FALSE
  )
  genes <- genes[genes$gene_chr %in% valid_chr, , drop = FALSE]
  if (any(is.na(genes$ensembl_gene_id) | !is.finite(genes$gene_start) |
          !is.finite(genes$gene_end) | genes$gene_start < 1 |
          genes$gene_end < genes$gene_start)) {
    stop("Invalid gene IDs or coordinates in the GTF.")
  }
  if (GENE_TYPE == "protein_coding") {
    genes <- genes[genes$gene_biotype == GENE_TYPE, , drop = FALSE]
  }
  if (!nrow(genes)) stop("No eligible genes found in the GTF.")
  unique(genes)
}

genes <- read_genes(gtf_path)
genes_by_chr <- split(seq_len(nrow(genes)), genes$gene_chr)

## ---- Map SNPs to genes ------------------------------------------------------
chr <- snps$CHR
bp  <- snps$BP

hits <- lapply(seq_len(nrow(snps)), function(i) {
  candidates <- genes_by_chr[[chr[i]]]
  distance <- pmax(genes$gene_start[candidates] - bp[i],
                   bp[i] - genes$gene_end[candidates], 0)
  matched <- which(distance <= WINDOW_BP)
  if (!length(matched)) {
    return(data.frame(input_row = i, gene_row = NA_integer_, distance_bp = NA_real_))
  }
  chosen <- candidates[matched]
  order_by <- order(distance[matched], genes$gene_start[chosen],
                    genes$ensembl_gene_id[chosen])
  data.frame(input_row = i, gene_row = chosen[order_by],
             distance_bp = distance[matched][order_by])
})

hits <- do.call(rbind, hits)
mapped <- !is.na(hits$gene_row)

snp_df <- as.data.frame(snps)
mapping <- cbind(snp_df[hits$input_row, , drop = FALSE],
                 genes[hits$gene_row, , drop = FALSE],
                 distance_bp = hits$distance_bp,
                 posmap_status = ifelse(mapped, "mapped", "unmapped"))

## ---- Collapse to one row per trait pair and gene -----------------------------
keys <- c("trait1", "trait2", "ensembl_gene_id", "gene_symbol", "gene_biotype")
gene_list <- unique(mapping[mapped, c(keys, "SNP", "gene_chr"), drop = FALSE])
group_cols <- c(keys, "gene_chr")
gene_summary <- gene_list[FALSE, group_cols, drop = FALSE]
gene_summary$n_snps <- integer(0)

if (nrow(gene_list)) {
  gene_list$gene_symbol[is.na(gene_list$gene_symbol)] <- ""
  gene_list$gene_biotype[is.na(gene_list$gene_biotype)] <- ""
  gene_summary <- aggregate(list(n_snps = gene_list$SNP),
                            gene_list[group_cols], length)
  gene_summary <- gene_summary[order(gene_summary$trait1, gene_summary$trait2,
                                     -gene_summary$n_snps,
                                     gene_summary$ensembl_gene_id), ]
}

data.table::fwrite(mapping, file.path(out_dir, "snp_to_gene.tsv"),
                   sep = "\t", na = "")
data.table::fwrite(gene_summary,
                   file.path(out_dir, "candidate_genes_by_trait_pair.tsv"),
                   sep = "\t", na = "")

message("Annotation: ", gtf_path, " | Window (bp): ", WINDOW_BP,
        " | Gene type: ", GENE_TYPE)
message("Input rows: ", nrow(snps), " | Mapped input rows: ",
        length(unique(hits$input_row[mapped])),
        " | SNP-gene hits: ", sum(mapped),
        " | Trait pair-gene rows: ", nrow(gene_summary))
message("Output directory: ", normalizePath(out_dir, winslash = "/"))
