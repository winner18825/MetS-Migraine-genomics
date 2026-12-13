# =============================================================================
# Figure | SMR pleiotropic trait-gene-tissue network
# =============================================================================
# Network diagram:
# Left   : Traits (Hypertension, Migraine, TG, WC)
# Centre : Pleiotropic genes
# Right  : Tissues
#
# Edge encoding:
# Trait -> Gene:
#   Red    = Positive SMR effect (b_SMR > 0)
#   Blue   = Negative SMR effect (b_SMR < 0)
#   Width  = Number of significant tissues
#   Number = Number of significant tissues
#
# Gene -> Tissue:
#   Grey lines = Significant gene-tissue associations
#
# Significance threshold: p_SMR_BH < 0.05
#
# Packages: ggplot2, dplyr
# =============================================================================

source("config.R")

# install.packages(c("ggplot2", "dplyr"))

library(ggplot2)
library(dplyr)

# ---- 1. Input and output -----------------------------------------------------
FDR_CUTOFF <- 0.05
INPUT_FILE <- file.path(RESULTS_DIR, "FUMA_SMR_Merge", "candidate_genes_smr_matched.tsv")
OUT_DIR <- file.path(RESULTS_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Read data -----------------------------------------------------------
dat <- read.delim(INPUT_FILE, header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE, check.names = FALSE)

# Remove the ".lite" suffix appended to tissue names.
dat$tissue <- sub("\\.lite$", "", dat$tissue)

required_cols <- c("trait", "tissue", "Gene", "b_SMR", "p_SMR_BH")
missing_cols <- setdiff(required_cols, colnames(dat))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

# ---- 3. Filter significant SMR associations ---------------------------------
dat_sig <- dat %>%
  mutate(
    trait = as.character(trait),
    tissue = as.character(tissue),
    Gene = as.character(Gene),
    b_SMR = as.numeric(b_SMR),
    p_SMR_BH = as.numeric(p_SMR_BH)
  ) %>%
  filter(
    !is.na(trait), !is.na(tissue), !is.na(Gene),
    !is.na(b_SMR), !is.na(p_SMR_BH),
    p_SMR_BH < FDR_CUTOFF
  ) %>%
  mutate(
    direction = case_when(
      b_SMR > 0 ~ "Positive",
      b_SMR < 0 ~ "Negative",
      TRUE ~ "Zero"
    )
  )

# ---- 4. Generate node coordinates -------------------------------------------

trait_order <- unique(dat_sig$trait)

trait_nodes <- data.frame(
  name = trait_order,
  x = 0,
  y = seq(3.2, -3.2, length.out = length(trait_order)),
  stringsAsFactors = FALSE
)

gene_order <- dat_sig %>%
  distinct(Gene, tissue) %>%
  count(Gene, name = "n_tissues") %>%
  arrange(desc(n_tissues), Gene) %>%
  pull(Gene)

gene_nodes <- data.frame(
  name = gene_order,
  x = 5,
  y = seq(4.2, -4.2, length.out = length(gene_order)),
  stringsAsFactors = FALSE
)

edge_gt0 <- dat_sig %>%
  distinct(Gene, tissue) %>%
  left_join(
    gene_nodes %>% transmute(Gene = name, x_gene = x, y_gene = y),
    by = "Gene"
  )

tissue_order <- edge_gt0 %>%
  group_by(tissue) %>%
  summarise(order_y = mean(y_gene), .groups = "drop") %>%
  arrange(desc(order_y), tissue) %>%
  pull(tissue)

tissue_nodes <- data.frame(
  name = tissue_order,
  x = 10,
  y = seq(5, -5, length.out = length(tissue_order)),
  stringsAsFactors = FALSE
)

# ---- 5. Construct Trait-Gene edges ------------------------------------------

edge_tg <- dat_sig %>%
  group_by(trait, Gene, direction) %>%
  summarise(n_tissues = n_distinct(tissue), .groups = "drop") %>%
  left_join(trait_nodes %>% transmute(trait = name, x_trait = x, y_trait = y), by = "trait") %>%
  left_join(gene_nodes %>% transmute(Gene = name, x_gene = x, y_gene = y), by = "Gene")

edge_tg <- edge_tg %>%
  arrange(trait, y_gene, direction) %>%
  group_by(trait) %>%
  mutate(label_t = if (n() == 1) 0.5 else seq(0.25, 0.75, length.out = n())) %>%
  ungroup()

# ---- 5.1 Calculate curved edge coordinates ----------------------------------

make_edge_curve <- function(edge_data, n_points = 101, curve_amount = 0.12) {
  bind_rows(lapply(seq_len(nrow(edge_data)), function(i) {
    e <- edge_data[i, , drop = FALSE]
    x0 <- e$x_trait; y0 <- e$y_trait
    x1 <- e$x_gene;  y1 <- e$y_gene
    dx <- x1 - x0; dy <- y1 - y0
    len <- sqrt(dx^2 + dy^2)
    bend <- switch(as.character(e$direction),
                   "Positive" = curve_amount,
                   "Negative" = -curve_amount,
                   "Zero" = 0)
    offset <- bend * len
    ctrl_x <- (x0 + x1) / 2 - (dy / len) * offset
    ctrl_y <- (y0 + y1) / 2 + (dx / len) * offset
    t <- seq(0, 1, length.out = n_points)
    data.frame(
      edge_id = i, t = t, label_t = e$label_t,
      x = (1-t)^2 * x0 + 2 * (1-t) * t * ctrl_x + t^2 * x1,
      y = (1-t)^2 * y0 + 2 * (1-t) * t * ctrl_y + t^2 * y1,
      direction = e$direction, n_tissues = e$n_tissues
    )
  }))
}

edge_curve_points <- make_edge_curve(edge_tg)

edge_labels <- edge_curve_points %>%
  group_by(edge_id) %>%
  slice(which.min(abs(t - label_t))) %>%
  ungroup()

# ---- 6. Construct Gene-Tissue edges -----------------------------------------

edge_gt <- edge_gt0 %>%
  left_join(tissue_nodes %>% transmute(tissue = name, x_tissue = x, y_tissue = y), by = "tissue")

# ---- 7. Colours --------------------------------------------------------------

dir_colors <- c("Positive" = "#D73027", "Negative" = "#4575B4", "Zero" = "#777777")

# ---- 8. Plot -----------------------------------------------------------------

p <- ggplot() +
  geom_segment(
    data = edge_gt,
    aes(x = x_gene, y = y_gene, xend = x_tissue, yend = y_tissue),
    colour = "grey75", linewidth = 0.4, alpha = 0.55, lineend = "round"
  ) +
  geom_path(
    data = edge_curve_points,
    aes(x = x, y = y, group = edge_id, colour = direction, linewidth = n_tissues),
    alpha = 0.55, lineend = "round"
  ) +
  geom_point(
    data = edge_labels,
    aes(x = x, y = y),
    shape = 21, size = 5.6, fill = "white", colour = "grey50", stroke = 0.4
  ) +
  geom_text(
    data = edge_labels,
    aes(x = x, y = y, label = n_tissues, colour = direction),
    size = 2.8, fontface = "bold", show.legend = FALSE
  ) +
  geom_label(
    data = trait_nodes,
    aes(x = x, y = y, label = name),
    fill = "#E64B35", colour = "white", size = 6.0, fontface = "bold",
    label.padding = grid::unit(0.18, "lines"),
    label.r = grid::unit(0.12, "lines"),
    label.size = 1.8
  ) +
  geom_label(
    data = gene_nodes,
    aes(x = x, y = y, label = name),
    fill = "#3C5488", colour = "white", size = 6.0, fontface = "bold.italic",
    label.padding = grid::unit(0.18, "lines"),
    label.r = grid::unit(0.12, "lines"),
    label.size = 1.8
  ) +
  geom_point(
    data = tissue_nodes,
    aes(x = x, y = y),
    shape = 21, size = 3.0, fill = "#00A087", colour = "white", stroke = 0.5
  ) +
  geom_text(
    data = tissue_nodes,
    aes(x = x + 0.22, y = y, label = gsub("_", " ", name)),
    hjust = 0, size = 3.5, colour = "#333333"
  ) +
  annotate("text", x = 0, y = 5.75, label = "Traits",
           size = 7.5, fontface = "bold", colour = "#E64B35") +
  annotate("text", x = 5, y = 5.75, label = "Pleiotropic\nGenes",
           size = 7.5, fontface = "bold", colour = "#3C5488", lineheight = 0.9) +
  annotate("text", x = 10, y = 5.75, label = "Tissues",
           size = 7.5, fontface = "bold", colour = "#00A087") +
  scale_colour_manual(
    values = dir_colors,
    name = "SMR effect direction",
    labels = c("Positive" = "Positive (b_SMR > 0)",
               "Negative" = "Negative (b_SMR < 0)",
               "Zero" = "Zero (b_SMR = 0)")
  ) +
  scale_linewidth_continuous(
    range = c(0.5, 4.5),
    breaks = sort(unique(c(1, 3, 6, 10, max(edge_tg$n_tissues)))),
    name = "No. significant tissues"
  ) +
  annotate("text", x = -2.2, y = 7.5, label = "Fig. 4",
           hjust = 0, vjust = 1, size = 9.5, fontface = "bold", colour = "black") +
  coord_cartesian(xlim = c(-1.7, 16.2), ylim = c(-5.7, 6.3), clip = "off") +
  theme_void() +
  theme(
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey35"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9.5),
    legend.key.size = grid::unit(0.5, "cm"),
    legend.key.width = grid::unit(1.1, "cm"),
    legend.spacing.x = grid::unit(0.3, "cm"),
    plot.margin = margin(20, 30, 20, 20)
  ) +
  labs(title = "Integrated FUMA-SMR Network of Cross-Trait Pleiotropic Associations") +
  guides(
    colour = guide_legend(order = 1, override.aes = list(linewidth = 2.5, alpha = 1)),
    linewidth = guide_legend(order = 2)
  )

# ---- 9. Save figures ---------------------------------------------------------

ggsave(file.path(OUT_DIR, "Figure_SMR_network.pdf"), p, width = 19, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Figure_SMR_network.png"), p, width = 19, height = 9, dpi = 300, bg = "white")

print(p)
