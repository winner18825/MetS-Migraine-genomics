# =============================================================================
# Figure | Shared Candidate Pleiotropic Genes Between MetS and Migraine
# X-axis: n_snps | Point size: fixed
# Left: HDL-C, Hypertension, TG | Right: WC | All genes
# =============================================================================
source("config.R")
library(data.table)
library(ggplot2)
library(patchwork)

# =============================================================================
# 1. Paths and parameters
# =============================================================================

INPUT_FILE <- file.path(RESULTS_DIR, "FUMA", "candidate_genes_by_trait_pair.tsv")

TARGET_TRAIT <- MI_TRAIT
FIG_LABEL <- "Fig. 3"

OUT_DIR <- file.path(RESULTS_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LEFT_TRAITS <- c("HDL-C", "Hypertension", "TG")
RIGHT_TRAIT <- "WC"
LEGEND_TRAITS <- c(LEFT_TRAITS, RIGHT_TRAIT)

# =============================================================================
# 2. Read candidate gene results
# =============================================================================

dat <- fread(INPUT_FILE)

required <- c("trait1", "trait2", "ensembl_gene_id", "gene_symbol", "gene_chr", "n_snps")
missing_cols <- setdiff(required, names(dat))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

dat[, `:=`(
  trait1 = trimws(as.character(trait1)),
  trait2 = trimws(as.character(trait2)),
  ensembl_gene_id = trimws(as.character(ensembl_gene_id)),
  gene_symbol = trimws(as.character(gene_symbol)),
  gene_chr = gsub("^chr", "", trimws(as.character(gene_chr)), ignore.case = TRUE),
  n_snps = as.numeric(n_snps)
)]

# =============================================================================
# 3. Retain the MetS-related trait pairs with Migraine
# =============================================================================

plot_data <- dat[
  trait2 == TARGET_TRAIT &
    trait1 %in% LEGEND_TRAITS &
    !is.na(ensembl_gene_id) & ensembl_gene_id != "" &
    is.finite(n_snps) & n_snps >= 0 & n_snps == floor(n_snps)
]

# =============================================================================
# 4. Deduplicate and rank genes by SNP count
# =============================================================================

setorder(plot_data, trait1, -n_snps)
plot_data <- unique(plot_data, by = c("trait1", "ensembl_gene_id"))

# =============================================================================
# 5. Prepare plotting variables
# =============================================================================

plot_data[, GENE_LABEL := fifelse(!is.na(gene_symbol) & gene_symbol != "", gene_symbol, ensembl_gene_id)]
plot_data[, gene_label_chr := paste0(GENE_LABEL, "  (Chr ", gene_chr, ")")]

# =============================================================================
# 6. Trait-specific colors
# =============================================================================

trait_colors <- c("HDL-C" = "#159C9A", "Hypertension" = "#D29B35", "TG" = "#2878B5", "WC" = "#8964B3")
plot_data[, trait1 := factor(trait1, levels = LEGEND_TRAITS)]

# =============================================================================
# 7. Fixed point size
# =============================================================================

POINT_SIZE <- 4.5

# =============================================================================
# 8. Common theme
# =============================================================================

my_theme <- theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11, color = "black"),
    strip.background = element_rect(fill = "#F0F0F0", color = "grey65"),
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.45),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(0.8, "lines"),
    axis.text.y = element_text(size = 9.5, color = "black", face = "italic"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 8)),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.box = "horizontal",
    legend.direction = "horizontal",
    legend.spacing.x = grid::unit(0.5, "cm"),
    plot.margin = margin(8, 10, 8, 10)
  )

# =============================================================================
# 9. LEFT PANEL: HDL-C + Hypertension + TG
# =============================================================================

left_data <- copy(plot_data[trait1 %in% LEFT_TRAITS])

left_groups <- list()
header_groups <- list()

y_breaks <- numeric()
y_labels <- character()

cursor <- nrow(left_data) + 2 * length(LEFT_TRAITS) + 1

for (tr in LEFT_TRAITS) {
  d <- copy(left_data[trait1 == tr])
  setorder(d, -n_snps)
  header_y <- cursor
  d[, y_pos := seq(from = cursor - 1, by = -1, length.out = .N)]
  d[, panel := "HDL-C, Hypertension and TG"]
  left_groups[[length(left_groups) + 1L]] <- d
  header_groups[[length(header_groups) + 1L]] <- data.table(panel = "HDL-C, Hypertension and TG", trait1 = tr, y_pos = header_y)
  y_breaks <- c(y_breaks, d$y_pos)
  y_labels <- c(y_labels, d$gene_label_chr)
  cursor <- min(d$y_pos) - 2
}

left_data <- rbindlist(left_groups, fill = TRUE)
header_data <- rbindlist(header_groups, fill = TRUE)

left_data[, trait1 := factor(trait1, levels = LEGEND_TRAITS)]
header_data[, trait1 := factor(trait1, levels = LEGEND_TRAITS)]

y_label_map <- setNames(y_labels, as.character(y_breaks))

left_xmax <- max(1, max(left_data$n_snps, na.rm = TRUE)) * 1.15

legend_dummy <- data.table(
  trait1 = factor(LEGEND_TRAITS, levels = LEGEND_TRAITS),
  x = rep(left_xmax * 0.5, length(LEGEND_TRAITS)),
  y = rep(median(y_breaks), length(LEGEND_TRAITS))
)

p_left <- ggplot(left_data, aes(x = n_snps, y = y_pos, color = trait1)) +
  geom_rect(
    data = header_data,
    aes(xmin = 0, xmax = left_xmax, ymin = y_pos - 0.42, ymax = y_pos + 0.42),
    inherit.aes = FALSE,
    fill = "#F0F0F0", color = "grey80", linewidth = 0.3
  ) +
  geom_text(
    data = header_data,
    aes(x = 0.02 * left_xmax, y = y_pos, label = trait1, color = trait1),
    inherit.aes = FALSE,
    hjust = 0, fontface = "bold", size = 3.8, show.legend = FALSE
  ) +
  geom_point(size = POINT_SIZE, alpha = 0.95) +
  geom_point(
    data = legend_dummy,
    aes(x = x, y = y, color = trait1),
    inherit.aes = FALSE,
    alpha = 0, size = 2, show.legend = TRUE
  ) +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(limits = c(0, left_xmax), breaks = scales::pretty_breaks(n = 5), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(
    breaks = y_breaks,
    labels = function(x) unname(y_label_map[as.character(x)]),
    limits = c(min(y_breaks) - 0.6, max(header_data$y_pos) + 0.6),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_color_manual(values = trait_colors, limits = LEGEND_TRAITS, breaks = LEGEND_TRAITS, drop = FALSE, name = "Trait") +
  labs(x = "Number of SNPs", y = NULL) +
  my_theme +
  guides(color = guide_legend(order = 1, override.aes = list(size = POINT_SIZE, alpha = 1)))

# =============================================================================
# 10. RIGHT PANEL: WC
# =============================================================================

right_data <- copy(plot_data[trait1 == RIGHT_TRAIT])
setorder(right_data, -n_snps)
right_data[, y_pos := .N:1]
right_data[, panel := RIGHT_TRAIT]

right_y_breaks <- right_data$y_pos
right_y_labels <- right_data$gene_label_chr
right_y_map <- setNames(right_y_labels, as.character(right_y_breaks))

right_xmax <- max(1, max(right_data$n_snps, na.rm = TRUE)) * 1.15

p_right <- ggplot(right_data, aes(x = n_snps, y = y_pos, color = trait1)) +
  geom_point(size = POINT_SIZE, alpha = 0.95) +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(limits = c(0, right_xmax), breaks = scales::pretty_breaks(n = 5), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(
    breaks = right_y_breaks,
    labels = function(x) unname(right_y_map[as.character(x)]),
    limits = c(0.4, nrow(right_data) + 0.6),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_color_manual(values = trait_colors, limits = LEGEND_TRAITS, breaks = LEGEND_TRAITS, drop = FALSE, name = "Trait") +
  labs(x = "Number of SNPs", y = NULL) +
  my_theme +
  guides(color = "none") +
  theme(legend.position = "none")

# =============================================================================
# 11. Combine panels
# =============================================================================

combined_plot <- (p_left | p_right) +
  plot_layout(widths = c(1.25, 1), guides = "collect") +
  plot_annotation(
    title = paste("Shared Candidate Pleiotropic Genes Between MetS-related Traits and", TARGET_TRAIT),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 8)),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey35", margin = margin(b = 12))
    )
  )

combined_plot <- combined_plot & theme(legend.position = "bottom", legend.box = "horizontal", legend.justification = "center")

# =============================================================================
# 12. Add Fig. label at the upper-left corner
# =============================================================================

fig_label <- patchwork::wrap_elements(
  full = grid::textGrob(
    FIG_LABEL,
    x = grid::unit(0, "npc"), y = grid::unit(0.5, "npc"),
    just = c("left", "center"),
    gp = grid::gpar(fontface = "bold", fontsize = 18, col = "black")
  )
)

combined_plot <- (fig_label / patchwork::wrap_elements(full = combined_plot)) +
  plot_layout(heights = c(0.06, 1))

print(combined_plot)

# =============================================================================
# 13. Save figure
# =============================================================================

ggsave(file.path(OUT_DIR, "Figure_FUMA.pdf"), combined_plot, width = 12, height = 8, dpi = 300)
ggsave(file.path(OUT_DIR, "Figure_FUMA.png"), combined_plot, width = 12, height = 8, dpi = 600, bg = "white")

# =============================================================================
# 14. Print summary
# =============================================================================

cat("\nFigure saved successfully.\n")
cat("X-axis: n_snps\n")
cat("Point size: fixed (", POINT_SIZE, ")\n", sep = "")
cat("Output directory:", OUT_DIR, "\n")
cat("\nGenes displayed per trait:\n")
print(plot_data[, .N, by = trait1])
