# Figure2.R
# Reproduce Figure 2A-D
#
# Required input objects:
#   ./data/ecotype_matrix_anno.rdata :
#       heat_dat     - matrix, rows = cell states, cols = samples
#       sample_anno  - data.frame, rownames = sample IDs
#                      columns: cluster, tissue, ol_stage, ca_stage,
#                               betel, drink, smoke, subsite, sex, cohort
#       row_anno     - data.frame, rownames = cell states
#                      columns: major
#       sample_order - character vector of sample IDs
#       row_order    - character vector of row names
#   ./data/ecotype_tissue_sankey.rds :
#       df_sankey    - data.frame with columns Tissue, Ecotype, Count
#   ./data/edge_Jaccard_index.rds :
#       edge_df      - data.frame with columns from, to, jaccard(index), ecotype
#   ./data/node_anno.rds :
#       node_df      - data.frame with columns node, major(cell type), ecotype
#   ./data/cell_percent_anno_IE.rds :
#       data_percent_ie - data.frame with columns Var2(cell type), value, type(IE subtypes)



library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(pheatmap)
library(ggalluvial)
library(igraph)
library(ggraph)
library(patchwork)

figdir <- "./figure2"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

safe_subset_cols <- function(df, cols) {
  cols <- cols[cols %in% colnames(df)]
  df[, cols, drop = FALSE]
}

# =============================
# Figure 2A: Ecotype heatmap
# =============================
load("./data/ecotype_matrix_anno.rdata")
if (exists("heat_dat") && exists("sample_anno") && exists("row_anno") &&
    exists("sample_order") && exists("row_order")) {

  heat_mat <- as.matrix(heat_dat[row_order, sample_order, drop = FALSE])
  anno_col <- sample_anno[sample_order, , drop = FALSE]
  anno_row <- row_anno[row_order, , drop = FALSE]

  anno_col <- safe_subset_cols(
    anno_col,
    c("cluster", "tissue", "ol_stage", "ca_stage", "betel", "drink", "smoke", "subsite", "sex", "cohort")
  )
  anno_row <- safe_subset_cols(anno_row, c("major"))

  color.cluster <- c(
    "1" = "#80B1D3", "2" = "#B3DE69", "3" = "#BEBADA", "4" = "#FB8072",
    "5" = "#1F78B4", "6" = "#33A02C", "7" = "#E31A1C", "8" = "#FF7F00"
  )
  color.tissue <- c(
    "NT" = "#fdbf6f",
    "AJ" = "#F26B34",
    "OL" = "#1f78b4",
    "CA" = "#C9147E",
    "LN_N" = "#3BAC2C",
    "LN_P" = "#8ED666",
    "LN" = "#3BAC2C"
  )
  color.origin <- c(
  "This study" = "#dc8e97",
  "GSE181919" = "#74a893",
  "HRA001006" = "#e5c06e",
  "GSE164690" = "#7587b1",
  "HRA004648" = "#c7deef",
  "EGAS500000000370" = "#e97371",
  "GSE215403" = "#e1a4c6",
  "GSE152042" = "#916ba6",
  "GSE164241" = "#cb8f82",
  "GSE201333" = "#7db3af"
  )
  color.gender <- c("Male" = "#E7B800", "Female" = "#F9DEA3", "unknown" = "#E2E2E2")
  color.subsite <- c(
    "Tongue" = "#e5c06e",
    "Gingiva" = "#7587b1",
    "Buccal" = "#e97371",
    "Oral cavity" = "#916ba6",
    "Buccal/Gingiva" = "#cb8f82",
    "unknown" = "#E2E2E2"
  )
  color.smoke <- c("yes" = "#7587b1", "no" = "#A9B6D4", "unknown" = "#E2E2E2")
  color.drink <- c("yes" = "#C9147E", "no" = "#e1a4c6", "unknown" = "#E2E2E2")
  color.betel <- c("Yes" = "#1f78b4", "No" = "#BBD3E2", "unknown" = "#E2E2E2")
  color.stage <- c("I" = "#FAC5C5", "II" = "#FAB1B1", "III" = "#FA8887", "IV" = "#F76664", "unknown" = "#E2E2E2")
  color.ol_path <- c(
    "Hyperplasia" = "#BBD3E2",
    "Mild dysplasia" = "#8DC1E4",
    "Moderate dysplasia" = "#57AEE9",
    "Severe dysplasia" = "#0B77BE",
    "unknown" = "#E2E2E2"
  )
  color.major <- c(
    "CD4" = "#40ADAD",
    "CD8" = "#1B8D1E",
    "NK" = "#FFC576",
    "B" = "#D1BCDC",
    "myeloid" = "#FA7E4F",
    "stromal" = "#6A3D9A"
  )
  annotation_colors <- list(
    cluster = color.cluster,
    tissue = color.tissue,
    sex = color.gender,
    subsite = color.subsite,
    smoke = color.smoke,
    drink = color.drink,
    betel = color.betel,
    ca_stage = color.stage,
    ol_stage = color.ol_path,
    cohort = color.origin,
    major = color.major
  )

  pdf(file.path(figdir, "Figure_2A_ecotype_heatmap.pdf"), width = 16, height = 10)
  pheatmap(
    heat_mat,
    color = c(
      colorRampPalette(c("#2C3690", "#AFAFD3", "white"))(35),
      colorRampPalette(c("white", "#FFC382", "#FF7F00"))(70)
    ),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    border_color = NA,
    annotation_col = anno_col,
    annotation_row = anno_row,
    annotation_colors = annotation_colors,
    fontsize_row = 9,
    fontsize_col = 8
  )
  dev.off()
}

# =============================
# Figure 2B: Tissue to ecotype sankey
# =============================
df_sankey<-readRDS("./data/ecotype_tissue_sankey.rds") 
df_sankey <- df_sankey %>%
  mutate(
    Tissue = factor(Tissue, levels = c("NT", "AJ", "OL", "CA", "LN")),
    Ecotype = factor(Ecotype, levels = c("IQ", "IE", "FE", "LE"))
  )

tissue_cols <- c(
  "NT" = "#fdbf6f",
  "AJ" = "#F26B34",
  "OL" = "#1f78b4",
  "CA" = "#C9147E",
  "LN" = "#3BAC2C"
)

p_B <- ggplot(df_sankey, aes(axis1 = Tissue, axis2 = Ecotype, y = Count)) +
  geom_alluvium(aes(fill = Tissue), width = 1/10, alpha = 0.75) +
  geom_stratum(width = 1/10, fill = "white", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 4) +
  scale_x_discrete(limits = c("Tissue type", "Ecotype"), expand = c(.08, .08)) +
  scale_fill_manual(values = tissue_cols) +
  labs(x = "", y = "Number of samples") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "none"
  )

ggsave(file.path(figdir, "Figure_2B_ecotype_tissue_sankey.pdf"), p_B, width = 4.5, height = 5)

# =============================
# Figure 2C: Ecotype network
# =============================
plot_ecotype_network <- function(edge_df, node_df, ecotype_name, major_cols, layout_seed = 123) {
  edge_sub <- edge_df %>%
    filter(ecotype == ecotype_name, !is.na(jaccard), jaccard > 0)

  node_sub <- node_df %>%
    filter(ecotype == ecotype_name)

  if (nrow(edge_sub) == 0 || nrow(node_sub) == 0) return(NULL)

  g <- graph_from_data_frame(edge_sub, vertices = node_sub, directed = FALSE)

  set.seed(layout_seed)
  ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = jaccard), color = "grey80", alpha = 0.8) +
    scale_edge_width(range = c(0.4, 2.2), guide = "none") +
    geom_node_point(aes(color = major), size = 7) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = major_cols) +
    coord_fixed() + 
    labs(title = paste0(ecotype_name, " ecotype")) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.02, face = "bold", size = 12),
      legend.position = "none"
    )
}
edge_df<-readRDS("./data/edge_Jaccard_index.rds")
node_df<-readRDS("./data/node_anno.rds")

major_cols <- c(
  "CD4" = "#40ADAD",
  "CD8" = "#1B8D1E",
  "NK" = "#FFC576",
  "B" = "#D1BCDC",
  "myeloid" = "#FA7E4F",
  "stromal" = "#6A3D9A"
)

p_C_IQ <- plot_ecotype_network(edge_df, node_df, "IQ", major_cols)
p_C_LE <- plot_ecotype_network(edge_df, node_df, "LE", major_cols)
p_C_IE <- plot_ecotype_network(edge_df, node_df, "IE", major_cols)
p_C_FE <- plot_ecotype_network(edge_df, node_df, "FE", major_cols)

plot_list <- list(p_C_IQ, p_C_LE, p_C_IE, p_C_FE)
plot_list <- plot_list[!sapply(plot_list, is.null)]

if (length(plot_list) == 4) {
  p_C <- (p_C_IQ | p_C_LE) / (p_C_IE | p_C_FE)
} else {
  p_C <- wrap_plots(plot_list)
}

ggsave(file.path(figdir, "Figure_2C_ecotype_network.pdf"), p_C, width = 12, height = 8)

# =============================
# Figure 2D: IE.1 vs IE.2 boxplot
# =============================
data_percent_ie<-readRDS("./data/cell_percent_anno_IE.rds")
celltype_order_D <- c(
  "CD4_Tn", "Endo_ly", "CD4_Tstr", "CD4_Treg",
  "CD8_Teff", "CD8_Tex", "cDC3_LAMP3", "B_PC_IGHG", "Fibro_COL1A1"
)

data_percent_ie <- data_percent_ie %>%
  filter(Var2 %in% celltype_order_D) %>%               
  mutate(
    Var2 = factor(Var2, levels = celltype_order_D),
    type = factor(type, levels = c("IE.1", "IE.2"))
  )

et_cols <- c("IE.1" = "#EBD7E3", "IE.2" = "#C7ADD2")

p_D <- ggplot(data_percent_ie, aes(x = type, y = value * 100)) +
  facet_wrap(~Var2, scales = "free_y", ncol = 5) +
  stat_boxplot(geom = "errorbar", width = 0.3) +
  geom_boxplot(aes(fill = type), outlier.shape = NA, width = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = et_cols) +
  stat_compare_means(
    aes(label = after_stat(p.signif)), 
    method = "wilcox.test",
    comparisons = list(c("IE.1", "IE.2")),
    hide.ns = TRUE,
    na.rm = TRUE
  ) +
  labs(x = "", y = "(%) of TME") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    strip.text = element_text(face = "bold")
  )

ggsave(file.path(figdir, "Figure_2D_ie1_ie2_boxplot.pdf"), p_D, width = 8, height = 4)