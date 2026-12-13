# =============================================================================
# Figure | Genome-wide Local Genetic Correlation Plot (LAVA)
# =============================================================================
# Reads the per-pair LAVA bivariate results produced by script 03 and plots
# local genetic correlation (rho) across the genome for every MetS-related
# trait against Migraine. Points are coloured by within-pair BH-FDR status:
# red = FDR < 0.05, dark grey = nominal P < 0.05, light grey = P >= 0.05.
# =============================================================================

source("config.R")
library(data.table)
library(ggplot2)
library(grid)

LAVA_DIR <- file.path(RESULTS_DIR, "LAVA")
OUT_DIR   <- file.path(RESULTS_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PAIR_LEVELS <- paste0(MT_TRAITS, "&Migraine")
FDR_THRESHOLD <- 0.05

## ---- GRCh37/hg19 chromosome lengths ----------------------------------------
chr_length <- c(249250621,243199373,198022430,191154276,180915260,
                171115067,159138663,146364022,141213431,135534747,
                135006516,133851895,115169878,107349540,102531392,
                90354753,81195210,78077248,59128983,63025520,48129895,51304566)

CHR_GAP <- 5000000

chr_map <- data.table(CHR = 1:22, LENGTH = chr_length)
chr_map[, OFFSET := c(0, cumsum(head(LENGTH + CHR_GAP, -1)))]
chr_map[, CENTER := OFFSET + LENGTH / 2]

## ---- Read the five LAVA bivariate result files ------------------------------
files <- list.files(LAVA_DIR, pattern = "_LAVA_bivariate_results\\.tsv$",
                    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

if (length(files) == 0) stop("No LAVA bivariate result files were found in ", LAVA_DIR)

canonical_pair <- function(x) {
  x <- gsub("\\s+", "", as.character(x))
  x <- gsub("[_-]", "&", x)
  parts <- strsplit(x, "&", fixed = TRUE)
  vapply(parts, function(z) {
    z <- z[nzchar(z)]
    mi <- toupper(z) %in% c("MI", "MIGRAINE")
    mt <- if (any(mi)) z[!mi] else z[1]
    paste0(mt[1], "&Migraine")
  }, character(1))
}

all_results <- list()

for (f in files) {
  d <- fread(f)
  setnames(d, tolower(names(d)))

  if (all(c("mt_trait", "mi_trait") %in% names(d))) {
    d[, trait_pair := paste0(trimws(as.character(mt_trait))[1], "&Migraine")]
  } else if ("trait_pair" %in% names(d)) {
    d[, trait_pair := canonical_pair(trait_pair)]
  } else if (all(c("phen1", "phen2") %in% names(d))) {
    d[, trait_pair := canonical_pair(paste(phen1, phen2, sep = "&"))]
  } else if (all(c("trait1", "trait2") %in% names(d))) {
    d[, trait_pair := canonical_pair(paste(trait1, trait2, sep = "&"))]
  } else {
    hit <- MT_TRAITS[vapply(MT_TRAITS, function(x) grepl(x, f, fixed = TRUE), logical(1))]
    if (length(hit) != 1) stop("Could not identify the trait for file: ", f)
    d[, trait_pair := paste0(hit[1], "&Migraine")]
  }

  if (!"rho" %in% names(d)) {
    z <- intersect(c("rho.est", "rho_est"), names(d))
    if (length(z)) setnames(d, z[1], "rho")
  }
  if (!"p" %in% names(d)) {
    z <- intersect(c("p.bivar", "p_bivar", "pval"), names(d))
    if (length(z)) setnames(d, z[1], "p")
  }

  required <- c("chr", "start", "stop", "rho", "p")
  if (!all(required %in% names(d))) stop("File is missing required columns: ", f)

  d[, CHR := as.integer(gsub("^chr", "", as.character(chr), ignore.case = TRUE))]
  d[, START := as.numeric(start)]
  d[, STOP := as.numeric(stop)]
  d[, RHO := as.numeric(rho)]
  d[, P := as.numeric(p)]

  d <- d[CHR %in% 1:22 & is.finite(RHO) & is.finite(P) & is.finite(START) & is.finite(STOP) & P >= 0 & P <= 1]
  all_results[[length(all_results) + 1]] <- d
}

lava <- rbindlist(all_results, fill = TRUE)
lava <- lava[trait_pair %chin% PAIR_LEVELS]

if (nrow(lava) == 0) stop("No data matched the five MetS-related trait pairs.")

## ---- Deduplicate loci -------------------------------------------------------
if ("loc" %in% names(lava)) {
  lava[, locus_id := as.character(loc)]
} else if ("LOC" %in% names(lava)) {
  lava[, locus_id := as.character(LOC)]
} else {
  lava[, locus_id := paste(CHR, START, STOP, sep = "_")]
}

lava <- unique(lava, by = c("trait_pair", "locus_id"))

## ---- BH-FDR correction within each trait pair -------------------------------
lava[, FDR := p.adjust(P, method = "BH"), by = trait_pair]
lava[, sig_group := fifelse(FDR < 0.05, "FDR < 0.05",
                            fifelse(P < 0.05, "Nominal P < 0.05", "P >= 0.05"))]
lava[, sig_group := factor(sig_group, levels = c("P >= 0.05", "Nominal P < 0.05", "FDR < 0.05"))]

## ---- Genome-wide cumulative positions ---------------------------------------
lava <- merge(lava, chr_map[, .(CHR, OFFSET)], by = "CHR", all.x = TRUE)
lava[, MIDPOINT := (START + STOP) / 2]
lava[, GENOME_POS := OFFSET + MIDPOINT]
lava[, trait_pair := factor(trait_pair, levels = PAIR_LEVELS)]
setorder(lava, trait_pair, CHR, MIDPOINT)

SIDE_PAD <- 100000000
GENOME_END <- max(chr_map$OFFSET + chr_map$LENGTH)

## ---- Plot -------------------------------------------------------------------
trait_labels <- c("FBG&Migraine" = "FBG", "HDL-C&Migraine" = "HDL-C",
                  "Hypertension&Migraine" = "Hypertension", "TG&Migraine" = "TG",
                  "WC&Migraine" = "WC")

p <- ggplot(lava, aes(x = GENOME_POS, y = RHO, color = sig_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey50") +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", linewidth = 0.1, color = "grey55") +
  geom_point(size = 0.25, alpha = 0.85) +
  facet_grid(trait_pair ~ ., scales = "fixed", drop = FALSE, labeller = as_labeller(trait_labels)) +
  scale_color_manual(
    values = c(
      "P >= 0.05" = "#D9DEE5",
      "Nominal P < 0.05" = "#8493A7",
      "FDR < 0.05" = "#E34A4A"
    ),
    breaks = c("P >= 0.05", "Nominal P < 0.05", "FDR < 0.05"),
    drop = FALSE
  ) +
  scale_x_continuous(breaks = chr_map$CENTER, labels = chr_map$CHR, expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(-1, 1, 0.5), expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(-SIDE_PAD, GENOME_END + SIDE_PAD), ylim = c(-1.15, 1.15), expand = FALSE, clip = "off") +
  labs(
    tag = "Fig. 2",
    title = "Local Genetic Correlation (rho) between MetS-related traits and Migraine",
    subtitle = "Red: FDR < 0.05; dark grey: nominal P < 0.05; light grey: P >= 0.05",
    x = "Chromosome",
    y = "Local Genetic Correlation (rho)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.tag = element_text(size = 10, face = "bold", color = "black"),
    plot.tag.position = c(0.02, 1),
    plot.title = element_text(size = 8, face = "bold", hjust = 0.5, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 4, hjust = 0.5, color = "#555555", margin = margin(b = 10)),
    axis.title.x = element_text(size = 5, face = "bold", margin = margin(t = 7)),
    axis.title.y = element_text(size = 5, face = "bold", margin = margin(r = 9)),
    axis.text.x = element_text(size = 4, color = "black"),
    axis.text.y = element_text(size = 3.5, color = "black", margin = margin(r = 5)),
    strip.background = element_rect(fill = "#EAEAEA", color = "#C8C8C8", linewidth = 0.45),
    strip.text.y.right = element_text(angle = 270, face = "bold", size = 4),
    panel.border = element_rect(color = "#C7C7C7", fill = NA, linewidth = 0.45),
    panel.grid.major.y = element_line(color = "#E5E5E5", linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing.y = grid::unit(0.2, "cm"),
    legend.position = "none",
    plot.margin = margin(12, 15, 12, 15)
  )

print(p)

ggsave(file.path(OUT_DIR, "LAVA_Local_Genetic_Correlation.pdf"), p, width = 7.30, height = 4.00, units = "in")
ggsave(file.path(OUT_DIR, "LAVA_Local_Genetic_Correlation.png"), p, width = 7.30, height = 4.00, units = "in", dpi = 600, bg = "white")

## ---- Save per-pair summary --------------------------------------------------
summary_table <- lava[, .(Total_loci = .N,
                          Nominal_loci = sum(P < 0.05),
                          Significant_loci = sum(FDR < 0.05),
                          Positive_rho = sum(FDR < 0.05 & RHO > 0),
                          Negative_rho = sum(FDR < 0.05 & RHO < 0)),
                      by = trait_pair]

fwrite(summary_table, file.path(OUT_DIR, "LAVA_significant_loci_summary.tsv"), sep = "\t")

cat("\nPlot complete.\n")
cat("Output directory:", OUT_DIR, "\n")
print(summary_table)
