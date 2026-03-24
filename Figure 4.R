# Figure4.R
# Reproduce Figure 4A, 4C, 4D, 4E
#
# Required input files:
#
#   ./data/ecotype_cellstate_matrix1.rds :
#       dat_plot_matrix  - numeric matrix
#                          rows = cell states
#                          cols = Comparison types between tissues in different tumor ecotypes
#                          values = cell-state enrichment scores
#
#   ./data/ecotype_cellstate_matrix2.rds :
#       dat_plot_matrix2 - numeric matrix
#                          rows = cell states
#                          cols = tissue groups
#                          values = cell-state activity scores
#
#   ./data/bulk_OL_heatmap_scaled.rds :
#       heat_dat2        - numeric matrix
#                          rows = cell-type signatures (IE + FE, see below)
#                          cols = bulk RNA-seq samples
#                          values = z-scaled deconvolution scores
#                                   (after ComBat batch correction)
#
#   ./data/bulk_OL_sample_anno.rds :
#       anno_col         - data.frame, rownames = sample IDs
#                          columns:
#                            series - character, dataset/cohort identifier
#
#   ./data/monocle_ol_ca_trajectory.rds :
#       sc_cds           - CellDataSet object (monocle2)
#                          pData columns:
#                            cluster - factor, ecotype cluster
#                            type    - factor, tissue type
#


library(dplyr)
library(ggplot2)
library(pheatmap)
library(monocle) ########monocle2
library(patchwork)

figdir <- "./figure4"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Figure 4A: Ecotype cell-state heatmaps
# =============================
dat_plot_matrix  <- readRDS("./data/ecotype_cellstate_matrix1.rds")
dat_plot_matrix2 <- readRDS("./data/ecotype_cellstate_matrix2.rds")

# --- Panel 1: enrichment scores (green–purple) ---
colors_4A_panel1 <- c(
  colorRampPalette(c("#1C7836", "#6FA24E", "#F1F6F2", "white"))(50),
  colorRampPalette(c("white", "#FCF5FD", "#C95996", "#762983"))(50)
)

pdf(file.path(figdir, "Figure_4A_cellstate_heatmap1.pdf"), width = 3.5, height = 7)
tryCatch(
  pheatmap(
    dat_plot_matrix,
    color         = colors_4A_panel1,
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    show_colnames = TRUE,
    show_rownames = TRUE
  ),
  finally = dev.off()
)

# --- Panel 2: activity scores (blue–red) ---
colors_4A_panel2 <- c(
  colorRampPalette(c("#01105A", "#485596", "#F6F7FD", "white"))(50),
  colorRampPalette(c("white", "#FEFBFC", "#A64F5F", "#81081E"))(50)
)

pdf(file.path(figdir, "Figure_4A_cellstate_heatmap2.pdf"), width = 2.7, height = 7)
tryCatch(
  pheatmap(
    dat_plot_matrix2,
    color         = colors_4A_panel2,
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    show_colnames = TRUE,
    show_rownames = TRUE
  ),
  finally = dev.off()
)

# =============================
# Figure 4C: Bulk RNA-seq OL signature heatmap
# =============================
heat_dat2 <- readRDS("./data/bulk_OL_heatmap_scaled.rds")
anno_col  <- readRDS("./data/bulk_OL_sample_anno.rds")

# Series (cohort) colors — dynamically matched to data
series_palette <- c("#f9766e", "#fbbab6", "#e1c548", "#f0e2a3", "#5fa664")
series_levels  <- unique(anno_col$series)
stopifnot(length(series_levels) <= length(series_palette))
series_colors  <- setNames(series_palette[seq_along(series_levels)], series_levels)

colors_4C <- c(
  colorRampPalette(c("#4575b4", "white"))(57),
  colorRampPalette(c("white", "#d73027"))(45)
)

pdf(file.path(figdir, "Figure_4C_bulk_OL_heatmap.pdf"), width = 6.63, height = 5.97)
tryCatch(
  pheatmap(
    heat_dat2,
    color                    = colors_4C,
    show_colnames            = FALSE,
    show_rownames            = TRUE,
    cluster_rows             = TRUE,
    cluster_cols             = TRUE,
    clustering_distance_cols = "euclidean",
    clustering_method        = "ward.D2",
    annotation_col           = anno_col,
    annotation_colors        = list(series = series_colors),
    border_color             = NA
  ),
  finally = dev.off()
)

# =============================
# Figure 4D: Monocle2 pseudotime trajectory
# =============================
sc_cds <- readRDS("./data/monocle_cds_OL_trajectory.rds")

# --- Panel 1: colored by ecotype cluster ---
cluster_cols_4D <- c("#762983", "#519765")

p_4D_cluster <- plot_cell_trajectory(sc_cds, color_by = "cluster") +
  scale_color_manual(values = cluster_cols_4D) +
  labs(title = "Ecotype cluster") +
  theme(legend.position = "right")

ggsave(file.path(figdir, "Figure_4D_trajectory_cluster.pdf"),p_4D_cluster, width = 5, height = 4)

# --- Panel 2: colored by tissue type ---
type_cols_4D <- c("#8D2F40", "#E3B0AE")

p_4D_type <- plot_cell_trajectory(sc_cds, color_by = "type") +
  scale_color_manual(values = type_cols_4D) +
  labs(title = "Tissue type") +
  theme(legend.position = "right")

ggsave(file.path(figdir, "Figure_4D_trajectory_type.pdf"),p_4D_type, width = 8, height = 3.5)

# =============================
# Figure 4E: Paired OL–CA ecotype assignment (tile plot)
# =============================
plot_df_4E<- readRDS("./data/sample_ecotypes.rds")

plot_df_4E$sample  <- factor(plot_df_4E$sample,
                             levels = c("P22", "P32", "P29", "P23", "P27",
                                        "P28", "P21", "P26", "P20", "P18", "P24"))
plot_df_4E$tissue  <- factor(plot_df_4E$tissue, levels = c("OL", "CA"))

ecotype_cols_4E <- c("IE-like" = "#B07BB5", "FE-like" = "#77B487")

p_4E <- ggplot(plot_df_4E, aes(x = sample, y = tissue, fill = ecotype)) +
  geom_tile(color = "#8F8F8F", linewidth = 0.4) +
  scale_fill_manual(values = ecotype_cols_4E) +
  labs(
    title = "Bulk RNA-seq (number of paired samples = 11)",
    x = "", y = ""
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.line    = element_blank(),
    axis.ticks   = element_blank(),
    panel.border = element_blank(),
    axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.text.y  = element_text(face = "bold"),
    legend.position = "bottom",
    plot.title   = element_text(size = 11, hjust = 0)
  ) +
  guides(fill = guide_legend(title = "Ecotype", nrow = 1))

ggsave(file.path(figdir, "Figure_4E_paired_ecotype_tile.pdf"),p_4E, width = 5, height = 2.5)