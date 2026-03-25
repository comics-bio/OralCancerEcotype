# Figure6.R
# Reproduce Figure 6B–L
#
# Required input files:
#
#   ./data/volcano_immune_genes.rds :
#       innuno_diff     - data.frame
#                         columns:
#                           log2FoldChange - numeric, DE fold change
#                           padj           - numeric, adjusted p-value
#                           label          - character, gene symbol
#                           lable          - factor, immune category
#
#   ./data/dotplot_seurat_sig.rds :
#       scRNA_CA        - Seurat object
#                         metadata column: major cell type
#       sig_genes       - character vector, signature gene names for DotPlot
#
#   ./data/survival_sig_heatmap.rds :
#       sur_plot2       - numeric matrix, rows = genes, cols = datasets
#                         values = discretized signed survival scores
#
#   ./data/sig_expression_heatmap.rds :
#       sig_exp2        - numeric matrix, rows = tissue groups (AJ, OL, CA)
#                         cols = genes, values = gene expression
#
#   ./data/vlnplot_seurat_stromal_epi.rds :
#       stromal_epi_scRNA - Seurat object
#                           metadata columns: celltype, tissue
#
#   ./data/bulk_boxplot_GSE30784.rds :
#       exp_anno_gse784   - data.frame
#                         columns:
#                           status   - factor, levels: "control", "dysplasia", "cancer"
#                           CD276    - numeric, gene expression
#                           TNFRSF12A- numeric, gene expression
#
#   ./data/bulk_boxplot_GSE85195.rds :
#       exp_anno_gse195   - data.frame
#                         columns:
#                           tissue   - factor, levels: "OPL", "CA"
#                           CD276    - numeric, gene expression
#                           TNFRSF12A- numeric, gene expression
#
#   ./data/corr_cellpercent_gene.rds :
#       dat_corr_cd276    - data.frame (long format)
#                           columns: Var1 (cell type), value (proportion),
#                                    CD276 (numeric, expression)
#       dat_corr_tnfrsf   - data.frame (long format)
#                           columns: Var1 (cell type), value (proportion),
#                                    TNFRSF12A (numeric, expression)
#
#   ./data/ihc_cd266_data.rds :
#       dat_ihc_cd266   - data.frame
#                         columns: group (factor: "IE_CD266", "FE_CD266")
#                                  num (numeric, area percentage)
#
#   ./data/corr_genes_multi_dataset.rds :
#       all_dat_cd276   - data.frame (long format)
#                         columns: Var1 (gene), value (numeric, gene expression),
#                                  sig (numeric, target gene expression),
#                                  series (character: "TCGA", "GSE41613", "GSE42743")
#       all_dat_tnfrsf  - data.frame, same format as above
#
#   ./data/kl_divergence_plot.rds :
#       list with components:
#         $plotData  - data.frame
#                     columns: x (KL value), y (density), lable (text label),
#                              colors (hex color per pair)
#         $klboot   - numeric vector, permutation KL values (background)

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(ggrepel)
library(ggsignif)
library(ggrastr)
library(pheatmap)
library(patchwork)

figdir <- "./figure6"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Helper: Gene boxplot across conditions
# =============================
#' @param data      data.frame with group_col and gene_col
#' @param group_col character, column name for x-axis grouping
#' @param gene_col  character, column name for y-axis values
#' @param fill_cols named character vector, fill colors
#' @param comparisons list of pairwise comparisons
#' @param title     character, plot title
plot_gene_boxplot <- function(data, group_col, gene_col, fill_cols,
                               comparisons, title = "") {
  ggplot(data, aes(x = .data[[group_col]], y = .data[[gene_col]],
                   fill = .data[[group_col]])) +
    stat_boxplot(geom = "errorbar", width = 0.15) +
    geom_boxplot(outlier.shape = NA) +
    geom_signif(
      comparisons      = comparisons,
      step_increase    = 0.1,
      map_signif_level = TRUE,
      test             = wilcox.test,
      color            = "black"
    ) +
    scale_fill_manual(values = fill_cols) +
    labs(x = "", y = "Expression", title = title) +
    theme_few() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 90, hjust = 1))
}

# =============================
# Helper: Correlation scatter with facets
# =============================
#' @param data    data.frame with columns: value, y_col, Var1
#' @param y_col   character, column for y-axis
#' @param facet_formula formula for facet_wrap (e.g. ~ Var1 or series ~ Var1)
#' @param nrow    integer, number of facet rows
plot_corr_scatter <- function(data, y_col, facet_formula, nrow = 1) {
  ggplot(data, aes(x = value, y = .data[[y_col]])) +
    geom_point(size = 0.5) +
    facet_wrap(facet_formula, nrow = nrow, scales = "free_x") +
    geom_smooth(method = "glm", color = "red", se = FALSE) +
    stat_cor(method = "pearson") +
    theme_few()
}

# =============================
# Figure 6B: Immune gene volcano plot
# =============================
innuno_diff <- readRDS("./data/volcano_immune_genes.rds")

category_cols_6B <- c(
  "TAA"        = "#0F989C",
  "checkpoint" = "#D1B372",
  "cytokine"   = "#E43478",
  "L-R"        = "#BBD3E2",
  "none"       = "lightgrey"
)

p_6B <- ggplot(innuno_diff,
               aes(x = log2FoldChange, y = -log10(padj),
                   colour = lable, label = label)) +
  geom_point(alpha = 1) +
  scale_color_manual(values = category_cols_6B) +
  geom_vline(xintercept = 1, color = "grey40",
             linetype = "longdash", linewidth = 0.5) +
  geom_vline(xintercept = -1, color = "grey40",
             linetype = "longdash", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.01), color = "grey40",
             linetype = "longdash", linewidth = 0.5) +
  geom_text_repel(
    data          = innuno_diff[innuno_diff$lable != "none", ],
    colour        = "black",
    size          = 3,
    box.padding   = unit(0.35, "lines"),
    point.padding = unit(0.3, "lines")
  ) +
  scale_x_continuous(limits = c(-5, 5)) +
  labs(x = "log2(Fold Change)", y = "-log10(adjusted p-value)") +
  theme_few()

ggsave(file.path(figdir, "Figure_6B_volcano_immune.pdf"),p_6B, width = 4.73, height = 4.19)

# =============================
# Figure 6C: Signature DotPlot + Survival heatmap + Expression heatmap
# =============================
# --- Top: Seurat DotPlot ---
dotplot_data <- readRDS("./data/dotplot_seurat_sig.rds")
#list: $scRNA_CA (Seurat), $sig_genes (character)

dotplot_cols <- c("#1f2d6f", "#7587b1", "#c7deef",
                  "#F3DD92", "#F59ABD", "#e47faf", "#C9147E")

p_6C_top <- DotPlot(
  object    = dotplot_data$scRNA_CA,
  features  = dotplot_data$sig_genes,
  group.by  = "major_type",
  dot.scale = 5
) +
  scale_x_discrete(position = "bottom") +
  scale_color_gradientn(colours = dotplot_cols) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_6C_dotplot.pdf"),p_6C_top, width = 7.8, height = 2.53)

# --- Middle: Survival heatmap ---
sur_plot2 <- readRDS("./data/survival_sig_heatmap.rds")

colors_6C_surv <- c(
  colorRampPalette(c("#276419", "#B7DF84", "#EEF4E5"))(5),
  colorRampPalette(c("#FDF5F2", "#EEBDD2", "#DC77AC", "#8C0152"))(5)
)

pdf(file.path(figdir, "Figure_6C_survival_heatmap.pdf"), height = 7, width = 3)
tryCatch(
  pheatmap(
    sur_plot2,
    color         = colors_6C_surv,
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    show_rownames = TRUE,
    border_color  = NA
  ),
  finally = dev.off()
)

# --- Bottom: Expression heatmap ---
sig_exp2 <- readRDS("./data/sig_expression_heatmap.rds")

colors_6C_exp <- c(
  colorRampPalette(c("#83B1D4", "#C3DDEB", "#FAF6CB"))(20),
  colorRampPalette(c("#FAF6CB", "#FF9E60", "#F37861"))(20)
)

pdf(file.path(figdir, "Figure_6C_expression_heatmap.pdf"), height = 7, width = 3)
tryCatch(
  pheatmap(
    sig_exp2[c("AJ", "OL", "CA"), ],
    color         = colors_6C_exp,
    cluster_cols  = FALSE,
    cluster_rows  = FALSE,
    border_color  = NA
  ),
  finally = dev.off()
)

# =============================
# Figure 6D: Violin plots (TNFRSF12A, CD276)
# =============================
stromal_epi_scRNA <- readRDS("./data/vlnplot_seurat_stromal_epi.rds")

# Celltype colors — adjust to match your actual celltype levels
celltype_cols_6D <- c(
  "Epithelial"  = "#E7298A",
  "Fibroblasts" = "#6A3D9A",
  "Endothelial" = "#1F78B4",
  "Myeloid"     = "#FF7F00"
)

# Tissue colors
tissue_cols_6D <- c(
  "NT" = "#fdbf6f", "AJ" = "#F26B34",
  "OL" = "#1f78b4", "CA" = "#C9147E"
)

target_genes_6D <- c("TNFRSF12A", "CD276")

# --- By cell type ---
vln_celltype <- lapply(target_genes_6D, function(g) {
  VlnPlot(stromal_epi_scRNA, features = g,
          group.by = "celltype", pt.size = 0,
          cols = celltype_cols_6D) +
    theme_classic() + NoLegend()
})

p_6D_celltype <- wrap_plots(vln_celltype, ncol = 1)

ggsave(file.path(figdir, "Figure_6D_vlnplot_celltype.pdf"),p_6D_celltype, width = 5, height = 5)

# --- By tissue ---
vln_tissue <- lapply(target_genes_6D, function(g) {
  VlnPlot(stromal_epi_scRNA, features = g,
          group.by = "tissue", pt.size = 0,
          cols = tissue_cols_6D) +
    theme_classic() + NoLegend()
})

p_6D_tissue <- wrap_plots(vln_tissue, ncol = 1)

ggsave(file.path(figdir, "Figure_6D_vlnplot_tissue.pdf"),p_6D_tissue, width = 4, height = 5)

# =============================
# Figure 6E: Boxplots GSE30784 (CD276, TNFRSF12A)
# =============================
exp_anno_gse784 <- readRDS("./data/bulk_boxplot_GSE30784.rds")

fill_cols_6E <- c("control" = "#E3B0AE", "dysplasia" = "#B55D5A", "cancer" = "#8D2F40")

comps_6E <- list(c("control", "dysplasia"), c("control", "cancer"),C("dysplasia", "cancer"))

p_6E_cd276 <- plot_gene_boxplot(
  exp_anno_gse784, "status", "CD276", fill_cols_6E, comps_6E,
  title = "GSE30784 — CD276"
)

p_6E_tnfrsf <- plot_gene_boxplot(
  exp_anno_gse784, "status", "TNFRSF12A", fill_cols_6E, comps_6E,
  title = "GSE30784 — TNFRSF12A"
)

ggsave(file.path(figdir, "Figure_6E_boxplot_GSE30784.pdf"),
       p_6E_cd276 + p_6E_tnfrsf, width = 4.36, height = 4.58)

# =============================
# Figure 6F: Boxplots GSE85195 (CD276, TNFRSF12A)
# =============================
exp_anno_gse195 <- readRDS("./data/bulk_boxplot_GSE85195.rds")

fill_cols_6F <- c("OPL" = "#B55D5A", "CA" = "#8D2F40")

comps_6F <- list(c("OPL", "CA"))

p_6F_cd276 <- plot_gene_boxplot(
  exp_anno_gse195, "tissue", "CD276", fill_cols_6F, comps_6F,
  title = "GSE85195 — CD276"
)

p_6F_tnfrsf <- plot_gene_boxplot(
  exp_anno_gse195, "tissue", "TNFRSF12A", fill_cols_6F, comps_6F,
  title = "GSE85195 — TNFRSF12A"
)

ggsave(file.path(figdir, "Figure_6F_boxplot_GSE85195.pdf"),p_6F_cd276 + p_6F_tnfrsf, width = 4.36, height = 4.58)

# =============================
# Figure 6G: Correlation — cell proportion vs gene expression
# =============================
corr_data <- readRDS("./data/corr_cellpercent_gene.rds")
#list: $dat_corr_cd276, $dat_corr_tnfrsf

p_6G_cd276 <- plot_corr_scatter(corr_data$dat_corr_cd276,
                                 "CD276", ~ Var1, nrow = 1)

p_6G_tnfrsf <- plot_corr_scatter(corr_data$dat_corr_tnfrsf,
                                  "TNFRSF12A", ~ Var1, nrow = 1)

ggsave(file.path(figdir, "Figure_6G_corr_cellpercent.pdf"),p_6G_cd276 / p_6G_tnfrsf, width = 9.91, height = 4.67)

# =============================
# Figure 6I: IHC CD266 quantification (IE vs FE)
# =============================
dat_ihc_cd266 <- readRDS("./data/ihc_cd266_data.rds")

dat_ihc_cd266$group <- factor(dat_ihc_cd266$group,levels = c("IE_CD266", "FE_CD266"))

df_summary_6I <- dat_ihc_cd266 %>%
  group_by(group) %>%
  summarise(mean = mean(num, na.rm = TRUE),
            sd   = sd(num, na.rm = TRUE),
            .groups = "drop")

ihc_cols_6I <- c("IE_CD266" = "#E7298A", "FE_CD266" = "#2C3690")

p_6I <- ggplot(dat_ihc_cd266, aes(x = group, y = num)) +
  geom_jitter(aes(color = group, shape = group),
              width = 0.15, alpha = 0.8, size = 2) +
  geom_point(data = df_summary_6I,
             aes(x = group, y = mean),
             inherit.aes = FALSE, color = "red", size = 1) +
  geom_errorbar(data = df_summary_6I,
                aes(x = group, ymin = mean - sd, ymax = mean + sd),
                inherit.aes = FALSE, width = 0.2, color = "black") +
  stat_compare_means(
    method      = "t.test",
    label       = "p.signif",
    comparisons = list(c("IE_CD266", "FE_CD266")),
    tip.length  = 0.03
  ) +
  scale_color_manual(values = ihc_cols_6I) +
  labs(x = "", y = "Percentage of area (% mm²)",
       title = "Human OSCC tumor") +
  theme_classic() +
  theme(legend.position = "none")

ggsave(file.path(figdir, "Figure_6I_IHC_CD266.pdf"),p_6I, width = 2.63, height = 2.52)

# =============================
# Figure 6K: Correlation across datasets (CD276 & TNFRSF12A)
# =============================
corr_multi <- readRDS("./data/corr_genes_multi_dataset.rds")
#list: $all_dat_cd276, $all_dat_tnfrsf

p_6K_cd276 <- plot_corr_scatter(corr_multi$all_dat_cd276,
                                 "sig", series ~ Var1, nrow = 3) +
  labs(title = "CD276")

ggsave(file.path(figdir, "Figure_6K_corr_CD276.pdf"),p_6K_cd276, width = 7.95, height = 5.55)

p_6K_tnfrsf <- plot_corr_scatter(corr_multi$all_dat_tnfrsf,
                                  "sig", series ~ Var1, nrow = 3) +
  labs(title = "TNFRSF12A")

ggsave(file.path(figdir, "Figure_6K_corr_TNFRSF12A.pdf"),p_6K_tnfrsf, width = 7.95, height = 5.55)

# =============================
# Figure 6L: KL-divergence density plot
# =============================
kl_data <- readRDS("./data/kl_divergence_plot.rds")
#$plotData (data.frame), $klboot (numeric vector)

plotData <- kl_data$plotData
klboot   <- kl_data$klboot

xlim_6L <- c(
  min(c(plotData$x, klboot), na.rm = TRUE) - 0.02,
  max(c(plotData$x, klboot), na.rm = TRUE) + 0.02
)

p_6L <- ggplot(plotData) +
  geom_density(
    data    = data.frame(permutT = klboot),
    aes(x = permutT),
    alpha = 0.6, color = "lightgray", fill = "lightgray"
  ) +
  geom_point_rast(
    aes(x = x, y = y),
    size   = 0.1,
    colour = plotData$colors
  ) +
  geom_text_repel(
    aes(x = x, y = y, label = lable),
    color         = plotData$colors,
    segment.color = plotData$colors,
    size          = 3,
    force_pull    = 0,
    nudge_y       = 0.3,
    direction     = "x",
    angle         = 90,
    hjust         = 0,
    segment.size  = 0.5,
    max.iter      = 1e4,
    max.time      = 1
  ) +
  xlim(xlim_6L[1], xlim_6L[2]) +
  labs(x = "KL-divergence", y = "Density") +
  theme_classic() +
  theme(
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 12),
    axis.text.x  = element_text(size = 10),
    legend.position = "none"
  )

ggsave(file.path(figdir, "Figure_6L_KL_density.pdf"),p_6L, width = 4.6, height = 5.4)