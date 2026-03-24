# Figure1.R
# Reproduce Figure 1B-D
#
# Required input objects:
#   ./data/scRNA-seq_integration_datasets_processed.rds :
#       scRNA        - Seurat object
#                      metadata columns: cell_type2 (factor with levels defining minor cell subtypes)
#                      reductions: "umap.full" (UMAP embedding with ≥ 2 dimensions)
#
#   ./data/dat_plot.rds :
#       dat_plot     - data.frame
#                      columns:
#                        Var1    - character/factor, major cell type label
#                        tissue  - character/factor, tissue state label
#                        subsite - character/factor, oral anatomical site
#                        value   - numeric, cell type proportion (0–1 scale;
#                                  multiplied by 100 in plots to show percentage)

library(Seurat)
library(BPCells)
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ggplot2)
library(ggthemes)      
library(ggrastr)
library(ggpubr)
library(ggrepel)
library(patchwork)
library(RColorBrewer)
library(scales)

#=============================
# Global settings
#=============================
figdir <- "./figure1"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

#==================================================
# B: UMAP + large labels + subtype legend
#==================================================

scRNA <- readRDS("./data/scRNA-seq_integration_datasets_processed.rds")  

# Define colors
allcelltypes_col <- c(
  colorRampPalette(c("#7db3af", "#42514C"))(6),
  colorRampPalette(c("#BBD3E2", '#0D4C7A'))(7),
  colorRampPalette(c("#EEB581", "#E38650", "#DD5D41"))(13),
  colorRampPalette(c("#d2e0ac", "#F1D8A2", "#D59E27"))(9),
  colorRampPalette(c("#65C3A6", "#fbbab6", '#D02213'))(11),
  colorRampPalette(c("#abd0a7", "#5fa664"))(2),
  colorRampPalette(c("#a199be", "#E1C7DF", "#D85F8C", "#45337f"))(9),
  c("#C8C1C1", "#939191")
)

celltype2_levels <- levels(scRNA$cell_type2)
stopifnot(length(celltype2_levels) <= length(allcelltypes_col)) 
allcelltypes_col <- allcelltypes_col[1:length(celltype2_levels)]
names(allcelltypes_col) <- celltype2_levels

# Build plotting data
umap_df <- Embeddings(scRNA, reduction = "umap.full") %>%
  as.data.frame() %>%
  rownames_to_column("cell_id")

colnames(umap_df)[1:3] <- c("cell_id", "UMAP_1", "UMAP_2")

meta_df <- scRNA@meta.data %>%
  rownames_to_column("cell_id") %>%
  dplyr::select(cell_id, cell_type2)

plot_df <- left_join(umap_df, meta_df, by = "cell_id")

# Plot UMAP
p_umap <- ggplot(plot_df, aes(x = UMAP_1, y = UMAP_2, color = cell_type2)) +
  geom_point_rast(size = 0.12, stroke = 0, shape = 16, raster.dpi = 600) +
  scale_color_manual(values = allcelltypes_col) +
  labs(x = "UMAP_1", y = "UMAP_2") +
  theme_few() +
  theme(
    axis.title = element_text(size = 11),
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(color = "#C9B2CB", fill = NA, linewidth = 0.8),
    legend.title = element_blank(),
    legend.text  = element_text(size = 8),
    legend.position = "right",
    plot.margin = margin(5, 5, 5, 5)
  )

ggsave(file.path(figdir, "Figure_1B_UMAP.pdf"), p_umap, width = 12, height = 4.5)

#==================================================
# C: boxplots by tissue state
#==================================================
dat_plot <- readRDS("./data/dat_plot.rds")

tissue_cols_full <- c(
  "NT/AJ" = "#F8766D",
  "OL"    = "#A3A500",
  "CA"    = "#00BF7D",
  "LN_N"  = "#00B0F6",
  "LN_P"  = "#E76BF3"
)

dat_plot$tissue <- factor(
  dat_plot$tissue,
  levels = c("NT/AJ", "OL", "CA", "LN_N", "LN_P")
)

celltype_order_C <- c("T/NK", "B", "Plasma", "Myeloid", "Fibroblasts", "SMCs", "Endothelial")


dat_plot_C <- dat_plot[dat_plot$Var1 %in% celltype_order_C, ]
dat_plot_C$Var1 <- factor(dat_plot_C$Var1, levels = celltype_order_C)



p_C <- ggplot(dat_plot_C, aes(x = tissue, y = value * 100)) +
  facet_wrap(~Var1, scales = "free_y", ncol = 4) +
  stat_boxplot(geom = "errorbar", width = 0.15) +
  geom_boxplot(aes(fill = tissue), outlier.shape = NA, width = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = tissue_cols_full) +
  stat_compare_means(
    aes(label = after_stat(p.signif)),  
    method = "wilcox.test",
    paired = FALSE,
    comparisons = list(
      c("NT/AJ", "OL"),
      c("OL", "CA"),
      c("NT/AJ", "CA"),
      c("LN_N", "LN_P")
    )
  ) +
  labs(x = "", y = "(%) of TME") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 60, hjust = 1),
    strip.text   = element_text(face = "bold"),
    panel.spacing = unit(0.8, "lines")
  )

ggsave(file.path(figdir, "Figure_1C_Boxplot_TissueState.pdf"), p_C, width = 8.5, height = 4.5)

#==================================================
# D: boxplots by oral site in each tissue types
#==================================================
dat_plot_D2 <- dat_plot %>%        
  filter(
    Var1 %in% celltype_order_C,    
    tissue %in% c("NT/AJ", "OL", "CA"),
    subsite %in% c("Buccal", "Gingiva", "Tongue")
  )

dat_plot_D2$Var1   <- factor(dat_plot_D2$Var1, levels = celltype_order_C)
dat_plot_D2$tissue <- factor(dat_plot_D2$tissue, levels = c("NT/AJ", "OL", "CA"))
dat_plot_D2$subsite <- factor(dat_plot_D2$subsite, levels = c("Buccal", "Gingiva", "Tongue"))

subsite_cols <- c(
  "Buccal"  = "#F0BF74",
  "Gingiva" = "#95D0DC",
  "Tongue"  = "#C7ADD2"
)

p_D_all <- ggplot(dat_plot_D2, aes(x = subsite, y = value * 100)) +
  facet_grid(tissue ~ Var1, scales = "free_y") +
  stat_boxplot(geom = "errorbar", width = 0.15) +
  geom_boxplot(aes(fill = subsite), outlier.shape = NA, width = 0.7, show.legend = TRUE) +
  scale_fill_manual(values = subsite_cols) +
  stat_compare_means(
    aes(label = after_stat(p.signif)),  
    method = "wilcox.test",
    paired = FALSE,
    comparisons = list(
      c("Buccal", "Gingiva"),
      c("Buccal", "Tongue"),
      c("Gingiva", "Tongue")
    ),
    hide.ns = FALSE,
    na.rm = TRUE
  ) +
  labs(x = "", y = "(%) of TME") +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 60, hjust = 1),
    strip.text   = element_text(face = "bold"),
    legend.title = element_blank(),
    panel.spacing = unit(0.8, "lines")
  )

ggsave(file.path(figdir, "Figure_1D_boxplot_subsite_combined.pdf"), p_D_all, width = 8.5, height = 6)