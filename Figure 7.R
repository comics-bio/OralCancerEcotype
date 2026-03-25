# Figure7.R
# Reproduce Figure 7A–H
#
# Required input files:
#
#   ./data/tumor_scrna_ecotype.rds :
#       tumor_scrna3    - Seurat object
#                         metadata columns:
#                           tumor_cluster - factor, tumor subcluster identity
#                           ecotype       - factor, oral ecotype
#                         reductions: umap
#
#   ./data/tumor_scrna_scored.rds :
#       tumor_scrna_scored - Seurat object with module scores and hallmark scores
#                            metadata columns:
#                              tumor_cluster - factor, tumor subcluster identity
#                              Function score columns (added via AddModuleScore, pre-computed)
#
#   ./data/cellsubset_diffgenes_jaccard.rds :
#       list with components:
#         $mat       - numeric matrix, rows = cell subsets, cols = cell subsets
#                      values = Jaccard index of DE gene overlap
#         $row_order - character vector, desired row/column order
#
#   ./data/tmb_tumor_clusters.rds :
#       tmb_plot    - data.frame
#                     columns:
#                       patient - factor, patient ID
#                       tmb     - numeric, mutations per Mb
#                       color   - character, color category for cell type
#                       type    - character, text label for cell type
#
#   ./data/cellchat_ranknet.rds :
#       rankNet_plot - data.frame
#                      columns:
#                        name         - factor, signaling pathway name
#                        contribution - numeric, relative interaction count
#                        group        - factor, ecotype × tissue group
#
#   ./data/cellchat_object_list.rds :
#       object.list  - named list of CellChat objects
#       up_signaling - character vector, up-regulated signaling pathway names
#
#   ./data/scRNA_CA_LR_dotplot.rds :
#       scRNA_CA_LR - Seurat object
#                     metadata column: mino_celltypes
#       receptor_genes - character vector, receptor gene names
#       ligand_genes   - character vector, ligand gene names

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggthemes)
library(ggrepel)
library(ggpointdensity)
library(viridis)
library(pheatmap)
library(CellChat)
library(patchwork)

figdir <- "./figure7"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Figure 7A: Tumor UMAP by ecotype (split + density)
# =============================
tumor_scrna3 <- readRDS("./data/tumor_scrna_ecotype.rds")

# --- Split UMAP by ecotype ---
tu_cols_7A <- c("#47A859", "#9F87A7", "#DD8B48", "#F14A95", "#1D4D7C")

p_7A_split <- DimPlot(
  tumor_scrna3,
  reduction = "umap",
  group.by  = "tumor_cluster",
  split.by  = "ecotype",
  label     = FALSE,
  raster    = FALSE,
  cols      = tu_cols_7A
) + theme_few()

ggsave(file.path(figdir, "Figure_7A_UMAP_ecotype_split.pdf"),p_7A_split, width = 7.07, height = 3.09)

# --- Point density by ecotype ---
umap_density_df <- cbind(
  Embeddings(tumor_scrna3[["umap"]]),
  FetchData(tumor_scrna3, "ecotype")
)

p_7A_density <- ggplot(umap_density_df,
                        aes(x = umap_1, y = umap_2)) +
  facet_wrap(~ecotype, ncol = 8) +
  geom_pointdensity(size = 0.01, adjust = 0.1) +
  scale_color_viridis(option = "A") +
  theme_few() +
  theme(
    axis.line   = element_blank(),
    axis.text   = element_blank(),
    axis.title  = element_blank(),
    panel.border = element_blank()
  )

ggsave(file.path(figdir, "Figure_7A_UMAP_ecotype_density.pdf"),p_7A_density, width = 7.07, height = 2.61)

# =============================
# Figure 7B: Tumor cell signature DotPlot
# =============================
tumor_scrna_scored <- readRDS("./data/tumor_scrna_scored.rds")

# Features: module scores + hallmark scores (all pre-computed in metadata)
module_features <- c(
  "Cell.cycle.G2.m", "Cell.cycle.G1.S", "EMT.like", "Hypoxia",
  "Epi.dif", "stress", "MHC.II", "detoxification"
)

hallmark_features <- c(
  "hallmark_apoptosis", "hallmark_angiogenesis",
  "hallmark_g2m_checkpoint",
  "hallmark_epithelial_mesenchymal_transition",
  "hallmark_glycolysis", "hallmark_hypoxia",
  "hallmark_oxidative_phosphorylation",
  "hallmark_inflammatory_response",
  "hallmark_tgf_beta_signaling",
  "hallmark_tnfa_signaling_via_nfkb"
)

dotplot_cols_7B <- c("#1f2d6f", "#7587b1", "#c7deef",
                     "#F3DD92", "#F59ABD", "#e47faf", "#C9147E")

p_7B <- DotPlot(
  tumor_scrna_scored,
  features  = c(module_features, hallmark_features),
  group.by  = "tumor_cluster",
  dot.scale = 4
) +
  scale_color_gradientn(colours = dotplot_cols_7B) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_7B_tumor_signature_dotplot.pdf"),p_7B, width = 5.14, height = 3.62)

# =============================
# Figure 7C: DE gene Jaccard index heatmap
# =============================
jaccard_data <- readRDS("./data/cellsubset_diffgenes_jaccard.rds")
# list: $mat (matrix), $row_order (character)

colors_7C <- colorRampPalette(
  c("white", "#F3D98B", "#F39A8A", "#D94841", "#5B1E72")
)(100)

pdf(file.path(figdir, "Figure_7C_jaccard_heatmap.pdf"),
    width = 2.3, height = 3.4)
tryCatch(
  pheatmap(
    as.matrix(jaccard_data$mat[jaccard_data$row_order, ]),
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    color         = colors_7C,
    border_color  = "#D0D0D0",
    legend        = FALSE
  ),
  finally = dev.off()
)

# =============================
# Figure 7E: TMB by tumor cluster (jitter + labels)
# =============================
tmb_plot <- readRDS("./data/tmb_tumor_clusters.rds")

tmb_cols_7E <- c(
  "grey",
  "#916ba6",
  "#cb8f82",
  "#7db3af"
)

p_7E <- ggplot(tmb_plot, aes(x = patient, y = tmb, colour = color)) +
  facet_wrap(~patient, scales = "free") +
  geom_jitter(width = 0.25) +
  geom_hline(yintercept = 1, linetype = 2, linewidth = 1, color = "black") +
  geom_text_repel(
    aes(label = type, color = color),
    size            = 4,
    segment.color   = "black",
    show.legend     = FALSE
  ) +
  scale_color_manual(values = tmb_cols_7E) +
  labs(x = "", y = "No. of mutations per Mb") +
  theme_few() +
  theme(legend.position = "none")

ggsave(file.path(figdir, "Figure_7E_TMB_tumor_clusters.pdf"),p_7E, width = 4.20, height = 2.75)

# =============================
# Figure 7F: CellChat signaling contribution (stacked bar)
# =============================
rankNet_plot <- readRDS("./data/cellchat_ranknet.rds")

group_cols_7F <- c("#ECAA47", "#8E2F40", "#E4B1AF", "#BDAB4B")

p_7F <- ggplot(rankNet_plot,
               aes(x = name, y = contribution, fill = group)) +
  geom_bar(stat = "identity", width = 0.5, position = "fill") +
  coord_flip() +
  scale_fill_manual(values = group_cols_7F) +
  labs(x = "", y = "Relative number of interactions") +
  theme_few()

ggsave(file.path(figdir, "Figure_7F_cellchat_barplot.pdf"),p_7F, width = 3.28, height = 7)

# =============================
# Figure 7G: CellChat chord diagrams (FE ecotype)
# =============================
cellchat_data <- readRDS("./data/cellchat_object_list.rds")
# list: $object.list, $up_signaling

cellchat_FE   <- cellchat_data$object.list[[4]]
up_sig        <- cellchat_data$up_signaling

mac_cells  <- c("Mac_CXCL9", "Mac_SPP1", "Mac_IL1B", "Mac_LYVE1")
stro_cells <- c("Tu_C3", "Tu_C4", "Fibro_COL1A1")
fe_title   <- paste0("Up-regulated signaling in ",
                      names(cellchat_data$object.list)[4])

# --- Chord 1: Mac → Tu/Fibro ---
pdf(file.path(figdir, "Figure_7G_chord_mac_to_stro.pdf"),
    width = 8, height = 8)
tryCatch(
  netVisual_chord_gene(
    cellchat_FE,
    sources.use = mac_cells,
    targets.use = stro_cells,
    slot.name   = "net",
    signaling   = up_sig,
    lab.cex     = 0.8,
    small.gap   = 3.5,
    title.name  = fe_title
  ),
  finally = dev.off()
)

# --- Chord 2: Tu/Fibro → Mac ---
pdf(file.path(figdir, "Figure_7G_chord_stro_to_mac.pdf"),
    width = 8, height = 8)
tryCatch(
  netVisual_chord_gene(
    cellchat_FE,
    sources.use = stro_cells,
    targets.use = mac_cells,
    slot.name   = "net",
    signaling   = up_sig,
    lab.cex     = 0.8,
    small.gap   = 3.5,
    title.name  = fe_title
  ),
  finally = dev.off()
)

# =============================
# Figure 7H: Ligand-Receptor DotPlot (Mac + Fibro)
# =============================
lr_data <- readRDS("./data/scRNA_CA_LR_dotplot.rds")
# list: $scRNA_CA_LR (Seurat), $receptor_genes, $ligand_genes

dotplot_lr_cols <- c("#4875AD", "#BCDEE9", "#F7DA90", "#CE3A2A")

# --- Receptor DotPlot ---
p_7H_receptor <- DotPlot(
  lr_data$scRNA_CA_LR,
  features  = lr_data$receptor_genes,
  assay     = "RNA",
  group.by  = "mino_celltypes",
  dot.scale = 4
) +
  scale_x_discrete(position = "bottom") +
  scale_color_gradientn(colours = dotplot_lr_cols) +
  coord_flip() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

# --- Ligand DotPlot ---
p_7H_ligand <- DotPlot(
  lr_data$scRNA_CA_LR,
  features  = lr_data$ligand_genes,
  assay     = "RNA",
  group.by  = "mino_celltypes",
  dot.scale = 4
) +
  scale_x_discrete(position = "bottom") +
  scale_color_gradientn(colours = dotplot_lr_cols) +
  coord_flip() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1))

ggsave(file.path(figdir, "Figure_7H_LR_dotplot.pdf"),p_7H_receptor + p_7H_ligand, width = 7.43, height = 4.47)