# =============================================================================
# 10 | Merge FUMA positional candidates with SMR shared genes
# =============================================================================
# Combines the protein-coding candidate genes from script 08 with the SMR
# results from script 09. A candidate gene is retained only when BOTH traits
# of a pair have an SMR record for the SAME tissue, i.e. the gene shows
# shared, tissue-concordant regulatory support in both phenotypes.
#
# Input : results/FUMA/candidate_genes_by_trait_pair.tsv
#         results/smr/SMR_MI_shared_genes.csv
# Output: results/FUMA_SMR_Merge/candidate_genes_smr_matched.tsv
# =============================================================================

source("config.R")
library(data.table)

candidate_file <- file.path(RESULTS_DIR, "FUMA", "candidate_genes_by_trait_pair.tsv")
smr_file       <- file.path(RESULTS_DIR, "smr", "SMR_MI_shared_genes.csv")

if (!file.exists(candidate_file)) stop("FUMA candidate file not found: ", candidate_file)
if (!file.exists(smr_file))       stop("SMR shared-gene file not found: ", smr_file)

candidates <- data.table::fread(candidate_file, encoding = "UTF-8")
smr        <- data.table::fread(smr_file, encoding = "UTF-8")

if (!all(c("trait1", "trait2", "gene_symbol") %in% names(candidates))) {
  stop("Candidate table needs trait1, trait2 and gene_symbol columns.")
}
if (!all(c("Gene", "trait", "tissue") %in% names(smr))) {
  stop("SMR table needs Gene, trait and tissue columns.")
}

# Trim only the matching keys; keep the original numeric text elsewhere.
candidates[, `:=`(
  gene_symbol = trimws(as.character(gene_symbol)),
  trait1 = trimws(as.character(trait1)),
  trait2 = trimws(as.character(trait2))
)]
smr[, `:=`(
  Gene   = trimws(as.character(Gene)),
  trait  = trimws(as.character(trait)),
  tissue = trimws(as.character(tissue))
)]

smr <- smr[!is.na(tissue) & tissue != ""]

matches <- lapply(seq_len(nrow(candidates)), function(i) {
  g  <- candidates$gene_symbol[i]
  t1 <- candidates$trait1[i]
  t2 <- candidates$trait2[i]

  if (anyNA(c(g, t1, t2)) || any(c(g, t1, t2) == "")) return(integer(0))

  same_gene <- smr$Gene == g
  first  <- which(same_gene & smr$trait == t1)
  second <- which(same_gene & smr$trait == t2)

  if (!length(first) || !length(second)) return(integer(0))

  common_tissue <- intersect(smr$tissue[first], smr$tissue[second])
  if (!length(common_tissue)) return(integer(0))

  first  <- first[smr$tissue[first] %in% common_tissue]
  second <- second[smr$tissue[second] %in% common_tissue]

  unique(c(first, second))
})

candidate_rows <- rep(seq_len(nrow(candidates)), lengths(matches))
smr_rows <- as.integer(unlist(matches, use.names = FALSE))

result <- cbind(candidates[candidate_rows], smr[smr_rows])

out_dir <- file.path(RESULTS_DIR, "FUMA_SMR_Merge")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

output_path <- file.path(out_dir, "candidate_genes_smr_matched.tsv")
data.table::fwrite(result, output_path, sep = "\t", quote = TRUE, na = "")

message("Candidate rows with same-gene, same-tissue SMR support in both traits: ",
        sum(lengths(matches) > 0L))
message("Merged SMR records: ", nrow(result))
message("Output: ", output_path)
