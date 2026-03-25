# Figure8.R
# Reproduce Figure 8D–M
#
# Required input files:
#
#   ./data/mouse_tumor_volume_ko.rds :
#       tumor_vol_ko    - data.frame (long format, pre-processed)
#                         columns:
#                           cohort  - character, treatment group
#                           Days    - numeric, time point
#                           mean_size - numeric, mean tumor volume (mm³)
#                           sd_size   - numeric, SD of tumor volume
#
#   ./data/mouse_scRNA_processed.rds :
#       scRNA           - Seurat object (mouse MOC2 experiment)
#                         metadata columns:
#                           cell_type   - factor, cell type annotation
#                                         levels: Epithelial, Endothelial, Fibroblasts,
#                                                 T_cells, Macrophages, Neutrophils
#                           orig.ident  - factor, sample identity
#                         reductions: umap
#
#   ./data/mouse_epi_scrna_scored.rds :
#       epi_scrna_scored - Seurat object (epithelial subset, pre-scored)
#                          metadata columns:
#                            orig.ident - factor, sample identity
#                            Module score columns (pre-computed via AddModuleScore):
#                              gobp_mhc.i_presentation, gobp_mhc.ii_presentation,
#                              hallmark_apoptosis, hallmark_angiogenesis,
#                              hallmark_complement,
#                              hallmark_epithelial_mesenchymal_transition,
#                              hallmark_glycolysis, hallmark_hypoxia,
#                              hallmark_interferon_gamma_response,
#                              hallmark_interferon_alpha_response,
#                              hallmark_inflammatory_response,
#                              hallmark_tgf_beta_signaling,
#                              hallmark_tnfa_signaling_via_nfkb,
#                              hallmark_unfolded_protein_response,
#                              hallmark_dna_repair, hallmark_g2m_checkpoint,
#                              hallmark_oxidative_phosphorylation
#
#   ./data/mouse_macrophage_scrna.rds :
#       mycell_scrna    - Seurat object (macrophage subset)
#                         metadata column: orig.ident
#                         reductions: umap
#
#   ./data/mouse_tcell_scrna.rds :
#       tcell_scrna     - Seurat object (T cell subset)
#                         metadata column: orig.ident
#
#   ./data/mouse_tumor_volume_anti.rds :
#       tumor_vol_anti  - data.frame (long format, pre-processed)
#                         columns:
#                           cohort    - factor, treatment group
#                                       levels: CTL, Anti-Fn14, Anti-PD1, Anti-Fn14+PD1
#                           Days      - factor, time point
#                           mean_size - numeric, mean tumor volume
#                           sd_size   - numeric, SD of tumor volume

library(Seurat)
library(dplyr)
library(tidyr)
library(reshape2)
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(ggpointdensity)
library(viridis)
library(patchwork)

figdir <- "./figure8"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Helper: dot + mean ± SD + t-test plot
# =============================
#' @param data        data.frame with columns `group_col` and `y_col`
#' @param group_col   character, column for x-axis grouping
#' @param y_col       character, column for y-axis values
#' @param colors      named character vector
#' @param comparisons list of pairwise comparison vectors
#' @param ylab        character, y-axis label
#' @param title       character, plot title
plot_dot_errorbar <- function(data, group_col, y_col, colors,
                               comparisons, ylab, title = "") {

  df_summary <- data %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      mean = mean(.data[[y_col]], na.rm = TRUE),
      sd   = sd(.data[[y_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(group = 1)

  ggplot(data, aes(x = .data[[group_col]], y = .data[[y_col]])) +
    geom_jitter(aes(color = .data[[group_col]],
                    shape = .data[[group_col]]),
                width = 0.15, alpha = 0.8, size = 2) +
    geom_point(
      data = df_summary,
      aes(x = group, y = mean),
      inherit.aes = FALSE, color = "red", size = 1
    ) +
    geom_errorbar(
      data = df_summary,
      aes(x = group, ymin = mean - sd, ymax = mean + sd),
      inherit.aes = FALSE, width = 0.2, color = "black"
    ) +
    stat_compare_means(
      method      = "t.test",
      label       = "p.signif",
      comparisons = comparisons,
      tip.length  = 0.03
    ) +
    scale_color_manual(values = colors) +
    labs(x = "", y = ylab, title = title) +
    theme_classic() +
    theme(legend.position = "none")
}

# =============================
# Helper: tumor volume growth curve
# =============================
#' @param summary_data data.frame with cohort, Days, mean_size, sd_size
#' @param colors       named character vector by cohort
plot_tumor_volume <- function(summary_data, colors) {
  ggplot(summary_data,
         aes(x = Days, y = mean_size, color = cohort, group = cohort)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    geom_errorbar(
      aes(ymin = mean_size - sd_size / 2,
          ymax = mean_size + sd_size / 2),
      width = 0.2, linewidth = 0.8
    ) +
    scale_color_manual(values = colors) +
    labs(x = "Time (days)", y = "Tumor Volume (mm³)",
         color = "Treatment Group") +
    theme_classic() +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold"),
      panel.grid.minor = element_blank()
    )
}

# =============================
# Figure 8D: Fn14-KO tumor weight + volume
# =============================

# --- Tumor weight (inline experimental data) ---
weight_8D <- readRDS("./data/mouse_tumor_weight_ko.rds")

p_8D_weight <- plot_dot_errorbar(
  data        = weight_8D,
  group_col   = "type",
  y_col       = "weight",
  colors      = c("WT" = "#318BC7", "Fn14_KO" = "#C7ADD2"),
  comparisons = list(c("Fn14_KO", "WT")),
  ylab        = "Tumor weight (g)",
  title       = "MOC2 (C57BL/6J mice)"
)

ggsave(file.path(figdir, "Figure_8D_weight.pdf"),p_8D_weight, width = 2.44, height = 3.02)

# --- Tumor volume curves ---
tumor_vol_ko <- readRDS("./data/mouse_tumor_volume_ko.rds")

vol_cols_8D <- c("#318BC7", "#C7ADD2", "#F26B34")
names(vol_cols_8D) <- unique(tumor_vol_ko$cohort)

p_8D_volume <- plot_tumor_volume(tumor_vol_ko, vol_cols_8D) +
  facet_wrap(~cohort2)

ggsave(file.path(figdir, "Figure_8D_volume.pdf"),p_8D_volume, width = 6.08, height = 2.93)

# =============================
# Figure 8E: Mouse scRNA UMAP
# =============================
scRNA <- readRDS("./data/mouse_scRNA_processed.rds")

scRNA$cell_type <- factor(
  scRNA$cell_type,
  levels = c("Epithelial", "Endothelial", "Fibroblasts","T_cells", "Macrophages", "Neutrophils")
)

celltype_cols_8E <- c("#95D0DC", "#EBD7E3", "#C7ADD2","#F0BF74", "#51C0A8", "#BDBE3F")

p_8E <- DimPlot(
  scRNA,
  reduction = "umap",
  group.by  = "cell_type",
  label     = FALSE,
  repel     = TRUE,
  raster    = FALSE,
  cols      = celltype_cols_8E
) + theme_few()

ggsave(file.path(figdir, "Figure_8E_UMAP.pdf"),p_8E, width = 5.08, height = 3.99)

# =============================
# Figure 8F: Cell type proportions (barplot)
# =============================
prop_df <- melt(as.matrix(table(scRNA$orig.ident, scRNA$cell_type)))
colnames(prop_df) <- c("sample", "celltype", "count")

sample_totals <- table(scRNA$orig.ident)
prop_df$total  <- as.vector(sample_totals[match(prop_df$sample,
                                                 names(sample_totals))])
prop_df$ratio  <- (prop_df$count / prop_df$total) * 100

bar_cols_8F <- rev(c("#5BAEBF", "#95D0DC", "#EBD7E3", "#D3B1C5"))

p_8F <- ggplot(prop_df, aes(x = sample, y = ratio, fill = sample)) +
  facet_wrap(~celltype, scales = "free") +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = bar_cols_8F) +
  labs(x = "", y = "Relative proportion (%)") +
  theme_classic() +
  theme(legend.position = "none")

ggsave(file.path(figdir, "Figure_8F_proportion_barplot.pdf"),p_8F, width = 8.35, height = 3.33)

# =============================
# Figure 8G: IHC CD8 quantification (WT vs KO)
# =============================
ihc_8G <- readRDS("./data/mouse_CD8_IHC_KO.rds")

p_8G <- plot_dot_errorbar(
  data        = ihc_8G,
  group_col   = "type",
  y_col       = "value",
  colors      = c("WT" = "#318BC7", "KO" = "#C7ADD2"),
  comparisons = list(c("KO", "WT")),
  ylab        = "CD8+ cell / Field (mm²)",
  title       = "MOC2 (C57BL/6J mice)"
)

ggsave(file.path(figdir, "Figure_8G_IHC_CD8.pdf"),p_8G, width = 2.15, height = 2.31)

# =============================
# Figure 8H: Epithelial hallmark DotPlot
# =============================
epi_scrna_scored <- readRDS("./data/mouse_epi_scrna_scored.rds")

epi_features_8H <- c(
  "gobp_mhc.i_presentation",
  "gobp_mhc.ii_presentation",
  "hallmark_apoptosis",
  "hallmark_angiogenesis",
  "hallmark_complement",
  "hallmark_epithelial_mesenchymal_transition",
  "hallmark_glycolysis",
  "hallmark_hypoxia",
  "hallmark_interferon_gamma_response",
  "hallmark_interferon_alpha_response",
  "hallmark_inflammatory_response",
  "hallmark_tgf_beta_signaling",
  "hallmark_tnfa_signaling_via_nfkb",
  "hallmark_unfolded_protein_response",
  "hallmark_dna_repair",
  "hallmark_g2m_checkpoint",
  "hallmark_oxidative_phosphorylation"
)

dotplot_cols_8H <- c("#318BC7", "#95D0DC", "#EBD7E3", "#C7ADD2")

p_8H <- DotPlot(
  epi_scrna_scored,
  features  = epi_features_8H,
  group.by  = "orig.ident",
  dot.scale = 4,
  scale     = TRUE
) +
  scale_color_gradientn(colours = dotplot_cols_8H) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_8H_epi_hallmark_dotplot.pdf"),p_8H, width = 5.23, height = 3.55)

# =============================
# Figure 8I: Macrophage marker DotPlot + density UMAP
# =============================
mycell_scrna <- readRDS("./data/mouse_macrophage_scrna.rds")

mac_genes_8I   <- c("Cxcl9", "Spp1", "Cd74", "H2-Aa")
dotplot_cols_8I <- c("#318BC7", "#95D0DC", "#EBD7E3", "#EBD7E3", "#C7ADD2")

p_8I_dot <- DotPlot(
  mycell_scrna,
  features  = mac_genes_8I,
  assay     = "RNA",
  group.by  = "orig.ident"
) +
  scale_x_discrete(position = "bottom") +
  scale_color_gradientn(colours = dotplot_cols_8I) +
  coord_flip() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_8I_mac_dotplot.pdf"),p_8I_dot, width = 3.14, height = 2.67)

# --- Macrophage point density UMAP ---
umap_mac_df <- cbind(
  Embeddings(mycell_scrna[["umap"]]),
  FetchData(mycell_scrna, "orig.ident")
)

p_8I_density <- ggplot(umap_mac_df,
                        aes(x = umap_1, y = umap_2)) +
  facet_wrap(~orig.ident, ncol = 4) +
  geom_pointdensity(size = 0.1, adjust = 7) +
  scale_color_viridis(option = "A") +
  theme_few()

ggsave(file.path(figdir, "Figure_8I_mac_density.pdf"),p_8I_density, width = 6.83, height = 2.05)

# =============================
# Figure 8J: Cxcl9 / Spp1 ratio barplot
# =============================
# Compute Cxcl9+/Spp1- and Cxcl9-/Spp1+ ratios per sample
feature_exp_8J <- as.data.frame(
  t(as.matrix(mycell_scrna@assays$RNA@data[c("Cxcl9", "Spp1"), ]))
)
feature_exp_8J$sample <- mycell_scrna$orig.ident

ratio_df_8J <- feature_exp_8J %>%
  mutate(
    type = case_when(
      Cxcl9 > 0 & Spp1 == 0 ~ "Cxcl9",
      Cxcl9 == 0 & Spp1 > 0 ~ "Spp1",
      TRUE                   ~ "other"
    )
  ) %>%
  filter(type != "other") %>%
  count(sample, type) %>%
  pivot_wider(names_from = type, values_from = n, values_fill = 0) %>%
  mutate(ratio = Cxcl9 / Spp1)

p_8J <- ggplot(ratio_df_8J, aes(x = sample, y = ratio)) +
  geom_bar(stat = "identity", fill = "#51C0A8", width = 0.6) +
  labs(x = "", y = "Cxcl9+ / Spp1+ ratio") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(figdir, "Figure_8J_Cxcl9_Spp1_ratio.pdf"),p_8J, width = 3, height = 2.5)

# =============================
# Figure 8K: T cell marker DotPlot
# =============================
tcell_scrna <- readRDS("./data/mouse_tcell_scrna.rds")

tcell_genes_8K  <- c("Cd8a", "Klf2", "Il7r", "Gzmb", "Gzmk",
                      "Prf1", "Havcr2", "Lag3", "Pdcd1", "Ifng")
dotplot_cols_8K <- c("#318BC7", "#95D0DC", "#EBD7E3", "#C7ADD2")

p_8K <- DotPlot(
  tcell_scrna,
  features  = tcell_genes_8K,
  scale     = TRUE,
  assay     = "RNA",
  group.by  = "orig.ident",
  dot.scale = 4
) +
  scale_x_discrete(position = "bottom") +
  scale_color_gradientn(colours = dotplot_cols_8K) +
  coord_flip() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_8K_tcell_dotplot.pdf"),p_8K, width = 2.99, height = 2.57)

# =============================
# Figure 8M: Anti-treatment IHC + tumor weight + volume
# =============================

# --- Tumor weight (4 treatment groups) ---
weight_8M <- readRDS("./data/mouse_tumor_weight_anti.rds")

p_8M_weight <- plot_dot_errorbar(
  data        = weight_8M,
  group_col   = "type",
  y_col       = "weight",
  colors      = c("CTL"          = "#318BC7",
                   "Anti-Fn14"    = "#C7ADD2",
                   "Anti-PD1"     = "#F0BF74",
                   "Anti-Fn14+PD1" = "#1D776B"),
  comparisons = list(
    c("CTL", "Anti-Fn14"),
    c("CTL", "Anti-PD1"),
    c("CTL", "Anti-Fn14+PD1"),
    c("Anti-Fn14", "Anti-Fn14+PD1"),
    c("Anti-PD1", "Anti-Fn14+PD1")
  ),
  ylab  = "Tumor weight (g)",
  title = "MOC2 (C57BL/6J mice)"
) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_8M_weight_anti.pdf"),
       p_8M_weight, width = 3, height = 3.71)

# --- Tumor volume curves (4 treatment groups) ---
tumor_vol_anti <- readRDS("./data/mouse_tumor_volume_anti.rds")

anti_vol_cols <- c("CTL"          = "#318BC7",
                   "Anti-Fn14"    = "#C7ADD2",
                   "Anti-PD1"     = "#F0BF74",
                   "Anti-Fn14+PD1" = "#1D776B")

p_8M_volume <- plot_tumor_volume(tumor_vol_anti, anti_vol_cols)

ggsave(file.path(figdir, "Figure_8M_volume_anti.pdf"),
       p_8M_volume, width = 4.51, height = 3.95)