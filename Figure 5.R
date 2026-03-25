# Figure5.R
# Reproduce Figure 5A, 5B, 5C-D, 5E, 5F, 5G, 5H, 5I, 5K
#
# Required input files:
#
#   ./data/cnv_sorted_all.rds :
#       cnv_sorted_all    - data.frame
#                           column (Descriptor): cytogenetic band (e.g. "1p36.33") samples_id
#
#   ./data/cnv_sorted_selected.rds :
#       cnv_sorted_sel    - data.frame, single-cell of patients
#
#   ./data/cnv_burden_paired.rds :
#       cna_amplitude_df  - data.frame
#                           columns: group  (factor: IE_OL, IE_CA, FE_OL, FE_CA)
#                                    CNA_amplitude_score (numeric)
#                                    pair_id (character, patient pair ID)
#
#   ./data/cnv_score_tcga.rds :
#       cnv_score_dat     - data.frame
#                           columns: et_type (character: "IE-like" / "FE-like")
#                                    cnv_score (numeric)
#
#   ./data/tmb_paired.rds :
#       oc_tmb            - data.frame
#                           columns: group (factor: IE_OL, IE_CA, FE_OL, FE_CA)
#                                    TMB (mutations per Mb)
#                                    pair_id
#
#   ./data/tmb_tcga.rds :
#       tcga_tmb          - data.frame
#                           columns: et_type, TMB
#
#   ./data/cin_scatter_data.rds :
#       df_cin_scatter    - data.frame
#                           columns: OL (CIN index for OL)
#                                    CA (CIN index for CA)
#                                    type (character: "CI", "HM", or "other")
#                                    size2 (mean absolute CIN for point sizing)
#
#   ./data/cin_index_tcga.rds :
#       cin_index_tcga    - data.frame
#                           columns: et_type, cin_index
#
#   ./data/cnv_gene_heatmap_tcga.rds :
#       list with components:
#         $mat      - numeric matrix, rows = genes/CNV regions, cols = TCGA samples
#         $anno_col - data.frame, rownames = sample IDs
#                     columns: Eco_types (character: "IE_like" or "FE_like")
#         $anno_row - data.frame, rownames = gene/region names
#                     columns: region (chromosomal arm)
#
#   ./data/gene_exp_classifiers_tcga.rds :
#       dat_exp           - data.frame (long format)
#                           columns: type (character: "IE-like" / "FE-like")
#                                    variable (gene name)
#                                    value (numeric, expression in CPM)
#
#   ./data/maf_oncoplot_data.rds :
#       list with components:
#         $maf          - MAF object (maftools::read.maf output)
#         $genes        - character vector of gene names to plot
#         $sample_order - character vector of sample barcodes (IE first, then FE)


library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(ggthemes)
library(ggsignif)
library(pheatmap)
library(RColorBrewer)
library(ape)
library(ggtree)
library(maftools)
library(patchwork)

figdir <- "./figure5"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Helper: NJ phylogenetic tree from CNV matrix
# =============================
build_phylo_tree <- function(cnv_sorted) {

  cnv_matrix <- as.matrix(cnv_sorted[, -1])
  rownames(cnv_matrix) <- cnv_sorted[, 1]

  dist_matrix <- dist(t(cnv_matrix), method = "euclidean")
  tree_nj <- nj(dist_matrix)

  sample_info <- data.frame(
    sample = tree_nj$tip.label,
    type   = ifelse(grepl("^OL", tree_nj$tip.label), "OL", "CA"),
    stringsAsFactors = FALSE
  )

  type_cols <- c("OL" = "#6352A2", "CA" = "#F04950")

  p <- ggtree(tree_nj, layout = "rectangular") %<+% sample_info +
    geom_tiplab(aes(color = type), size = 2, show.legend = TRUE) +
    geom_tippoint(aes(color = type), size = 2) +
    scale_color_manual(values = type_cols, name = "Sample type") +
    theme_tree2() +
    labs(title = "Phylogenetic tree (NJ, Euclidean distance)") +
    expand_limits(x = max(tree_nj$edge.length) * 1.3) +
    theme(legend.position = "right")

  list(plot = p, sample_order = get_taxa_name(p))
}

# =============================
# Helper: CNV heatmap with chromosome annotation
# =============================
#' @param cnv_sorted data.frame
#' @param col_order  optional character vector to reorder columns
#' @param filename   output PDF path
#' @param width, height  PDF dimensions
plot_cnv_heatmap <- function(cnv_sorted, col_order = NULL,
                              filename, width, height) {

  mat <- as.matrix(cnv_sorted[, -1])
  rownames(mat) <- cnv_sorted$Descriptor

  if (!is.null(col_order)) {
    col_order <- col_order[col_order %in% colnames(mat)]
    mat <- mat[, col_order, drop = FALSE]
  }

  chr_info <- data.frame(
    Chromosome = gsub("[pq].*", "", cnv_sorted$Descriptor),
    row.names  = cnv_sorted$Descriptor
  )

  chr_levels  <- unique(chr_info$Chromosome)
  chr_colors  <- list(
    Chromosome = setNames(
      colorRampPalette(brewer.pal(9, "Set1"))(length(chr_levels)),
      chr_levels
    )
  )

  colors_cnv <- c(
    colorRampPalette(c("#303C95", "#303C95", "white"))(50),
    colorRampPalette(c("white", "#C02932", "#C02932"))(50)
  )

  gap_pos <- which(diff(as.numeric(factor(chr_info$Chromosome,
                                           levels = chr_levels))) != 0)

  pdf(filename, width = width, height = height)
  tryCatch(
    pheatmap(mat,
             color             = colors_cnv,
             scale             = "none",
             cluster_rows      = FALSE,
             cluster_cols      = FALSE,
             show_rownames     = FALSE,
             show_colnames     = TRUE,
             annotation_row    = chr_info,
             annotation_colors = chr_colors,
             border_color      = NA,
             legend            = TRUE,
             gaps_row          = gap_pos),
    finally = dev.off()
  )
}

# =============================
# Helper: Paired ecotype boxplot (IE/FE × OL/CA)
# =============================
#' @param data  data.frame with columns: group (factor), pair_id, and y_col
#' @param y_col character, column name for y-axis
#' @param ylab  character, y-axis label
plot_paired_et_boxplot <- function(data, y_col, ylab) {

  fill_cols <- c("IE_OL" = "#E3B1AF", "IE_CA" = "#8E2F40",
                 "FE_OL" = "#F1CE98", "FE_CA" = "#EDAB47")

  comparisons <- list(
    c("IE_CA", "IE_OL"), c("FE_CA", "FE_OL"),
    c("FE_CA", "IE_CA"), c("FE_OL", "IE_OL")
  )

  ggplot(data, aes(x = group, y = .data[[y_col]], fill = group)) +
    stat_boxplot(geom = "errorbar", width = 0.1) +
    geom_boxplot(outlier.shape = NA, alpha = 1) +
    geom_jitter(width = 0.1, size = 1, alpha = 0.7) +
    geom_line(aes(group = pair_id), color = "black", alpha = 0.6) +
    stat_compare_means(comparisons = comparisons,
                       method = "wilcox.test", label = "p.format") +
    scale_fill_manual(values = fill_cols) +
    labs(x = "", y = ylab) +
    theme_bw() +
    theme(axis.text.x  = element_text(size = 10, angle = 30, hjust = 1),
          axis.title   = element_text(size = 12),
          legend.position = "none")
}

# =============================
# Helper: TCGA ecotype boxplot (IE-like vs FE-like)
# =============================
#' @param data  data.frame with columns: et_type and y_col
#' @param y_col character, column name for y-axis
#' @param ylab  character, y-axis label
plot_et_boxplot_tcga <- function(data, y_col, ylab) {

  fill_cols <- c("IE-like" = "#8E2F40", "FE-like" = "#EDAB47")

  ggplot(data, aes(x = et_type, y = .data[[y_col]])) +
    stat_boxplot(geom = "errorbar", width = 0.1) +
    geom_boxplot(aes(fill = et_type), show.legend = FALSE, width = 0.6) +
    scale_fill_manual(values = fill_cols) +
    labs(x = "", y = ylab) +
    stat_compare_means(method = "t.test", paired = FALSE,
                       comparisons = list(c("IE-like", "FE-like"))) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))
}

# =============================
# Figure 5A: Phylogenetic tree + CNV heatmap
# =============================
cnv_sorted_all <- readRDS("./data/cnv_sorted_all.rds")

tree_result <- build_phylo_tree(cnv_sorted_all)

ggsave(file.path(figdir, "Figure_5A_phylo_tree.pdf"),
       tree_result$plot, width = 5, height = 6)

plot_cnv_heatmap(
  cnv_sorted_all,
  col_order = tree_result$sample_order,
  filename  = file.path(figdir, "Figure_5A_CNV_heatmap.pdf"),
  width = 4.05, height = 6.0
)

# =============================
# Figure 5B: CNV burden — paired (left) + TCGA (right)
# =============================
cna_amplitude_df <- readRDS("./data/cnv_burden_paired.rds")
cna_amplitude_df$group <- factor(cna_amplitude_df$group,
                                  levels = c("IE_OL", "IE_CA", "FE_OL", "FE_CA"))

p_5B_paired <- plot_paired_et_boxplot(cna_amplitude_df,
                                       "CNA_amplitude_score", "SCNV score")

ggsave(file.path(figdir, "Figure_5B_CNV_burden_paired.pdf"),
       p_5B_paired, width = 2, height = 3.58)

cnv_score_dat <- readRDS("./data/cnv_score_tcga.rds")

p_5B_tcga <- plot_et_boxplot_tcga(cnv_score_dat, "cnv_score", "SCNV score")

ggsave(file.path(figdir, "Figure_5B_CNV_score_TCGA.pdf"),
       p_5B_tcga, width = 1.55, height = 4.10)

# =============================
# Figure 5C-D: CNV heatmap (selected patients)
# =============================
cnv_sorted_sel <- readRDS("./data/cnv_sorted_selected.rds")

plot_cnv_heatmap(
  cnv_sorted_sel,
  col_order = NULL,
  filename  = file.path(figdir, "Figure_5CD_CNV_heatmap_selected.pdf"),
  width = 4.05, height = 5
)

# =============================
# Figure 5E: TMB — paired (left) + TCGA (right)
# =============================
oc_tmb <- readRDS("./data/tmb_paired.rds")
oc_tmb$group <- factor(oc_tmb$group,levels = c("IE_OL", "IE_CA", "FE_OL", "FE_CA"))

p_5E_paired <- plot_paired_et_boxplot(oc_tmb, "TMB", "TMB (Mutations/Mb)")

ggsave(file.path(figdir, "Figure_5E_TMB_paired.pdf"),p_5E_paired, width = 2, height = 3.58)

tcga_tmb <- readRDS("./data/tmb_tcga.rds")

p_5E_tcga <- plot_et_boxplot_tcga(tcga_tmb, "TMB", "TMB (Mutations/Mb)")

ggsave(file.path(figdir, "Figure_5E_TMB_TCGA.pdf"),p_5E_tcga, width = 1.55, height = 4.10)

# =============================
# Figure 5F: CIN index scatter plot (paired OL vs CA)
# =============================
df_cin_scatter <- readRDS("./data/cin_scatter_data.rds")

cin_type_cols <- c("HGI" = "#E76AA2", "MA" = "#75BA82", "other" = "grey")

p_5F <- ggplot(df_cin_scatter,
               aes(x = OL, y = CA, color = type, size = size2)) +
  geom_point(alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = cin_type_cols) +
  scale_x_continuous(limits = c(-0.7, 0.7)) +
  scale_y_continuous(limits = c(-0.7, 0.7)) +
  coord_fixed(ratio = 1) +
  labs(x = "OL (CIN index)", y = "CA (CIN index)") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    axis.title       = element_text(face = "bold")
  )

ggsave(file.path(figdir, "Figure_5F_CIN_scatter.pdf"),p_5F, width = 4, height = 4.9)

# =============================
# Figure 5G: CIN index boxplot (TCGA)
# =============================
cin_index_tcga <- readRDS("./data/cin_index_tcga.rds")

p_5G <- plot_et_boxplot_tcga(cin_index_tcga, "cin_index", "CIN index")

ggsave(file.path(figdir, "Figure_5G_CIN_index_TCGA.pdf"),p_5G, width = 1.55, height = 4.10)

# =============================
# Figure 5H: CNV gene-level heatmap (TCGA)
# =============================
heatmap_5H <- readRDS("./data/cnv_gene_heatmap_tcga.rds")
#list: $mat (matrix), $anno_col (data.frame), $anno_row (data.frame)

region_palette <- c("#f9766e", "#fbbab6", "#e1c548", "#f0e2a3",
                    "#5fa664", "#abd0a7", "#ca6a6b", "#dc8e97")
region_levels  <- unique(heatmap_5H$anno_row$region)
stopifnot(length(region_levels) <= length(region_palette))

ann_colors_5H <- list(
  Eco_types = c("IE_like" = "#8E2F40", "FE_like" = "#EDAB47"),
  region    = setNames(region_palette[seq_along(region_levels)], region_levels)
)

colors_5H <- colorRampPalette(
  rev(c("#68011F", "#F9C0C8", "#F2F2F2", "#ADD1F3", "#063061"))
)(100)

pdf(file.path(figdir, "Figure_5H_CNV_gene_heatmap_TCGA.pdf"),
    width = 10, height = 6)
tryCatch(
  pheatmap(
    heatmap_5H$mat,
    color             = colors_5H,
    cluster_cols      = FALSE,
    cluster_rows      = FALSE,
    show_rownames     = TRUE,
    show_colnames     = FALSE,
    annotation_col    = heatmap_5H$anno_col,
    annotation_row    = heatmap_5H$anno_row,
    annotation_colors = ann_colors_5H,
    border_color      = NA,
    main              = "CNV of TCGA"
  ),
  finally = dev.off()
)

# =============================
# Figure 5I: Classifier gene expression (TCGA)
# =============================
dat_exp_classifiers <- readRDS("./data/gene_exp_classifiers_tcga.rds")
# long-format data.frame with columns: type, variable, value

et_fill_5I <- c("IE-like" = "#8E2F40", "FE-like" = "#EDAB47")

p_5I <- ggplot(dat_exp_classifiers,
               aes(x = type, y = value, fill = type)) +
  facet_wrap(~variable, ncol = 4, scales = "free") +
  stat_boxplot(geom = "errorbar", width = 0.15) +
  geom_boxplot(outlier.shape = NA) +
  geom_signif(
    comparisons      = list(c("IE-like", "FE-like")),
    step_increase    = 0.1,
    map_signif_level = TRUE,
    test             = t.test,
    color            = "black"
  ) +
  scale_fill_manual(values = et_fill_5I) +
  labs(x = "", y = "Expression (CPM)",
       title = "Classifiers used in TCGA") +
  theme_few() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 90, hjust = 1))

ggsave(file.path(figdir, "Figure_5I_classifier_expression_TCGA.pdf"),p_5I, width = 4.99, height = 7.48)

# =============================
# Figure 5K: Oncoplot (maftools)
# =============================
onco_data <- readRDS("./data/maf_oncoplot_data.rds")
#list: $maf (MAF object), $genes (character), $sample_order (character)

vc_cols_5K <- c(
  "Frame_Shift_Del"  = "#D53E4F",
  "Missense_Mutation" = "#FC8D59",
  "Nonsense_Mutation" = "#FEE08B",
  "Multi_Hit"        = "#E6F598",
  "Frame_Shift_Ins"  = "#99D594",
  "Splice_Site"      = "#3288BD",
  "In_Frame_Ins"     = "#5E4FA2",
  "In_Frame_Del"     = "#9E0142",
  "Nonstop_Mutation"  = "#F46D43"
)

pdf(file.path(figdir, "Figure_5K_oncoplot.pdf"), width = 12, height = 4)
tryCatch(
  oncoplot(
    maf                     = onco_data$maf,
    genes                   = onco_data$genes,
    colors                  = vc_cols_5K,
    sampleOrder             = onco_data$sample_order,
    SampleNamefontSize      = 1,
    showTumorSampleBarcodes = TRUE,
    bgCol                   = "#ECECEC",
    removeNonMutated        = FALSE
  ),
  finally = dev.off()
)