# Figure3.R
# Reproduce Figure 3C and Figure 3F-H
#
# Required input files:
#
#   ./data/IHC_cd3_68_fileds.rds :
#       ihc_cd_df      - data.frame
#                        columns:
#                          group - factor, IHC marker × ecotype
#                          value - numeric, positive cell count per field (mm²)
#
#   ./data/IHC_collagen_fileds.rds :
#       ihc_collagen_df - data.frame
#                         columns:
#                           group - factor, ecotype label
#                           value - numeric, collagen area percentage (% mm²)
#
#   ./data/Survival_data_TCGA.rds :
#       surv_df        - data.frame
#                        columns:
#                          OS      - numeric, survival status (0/1)
#                          OS.time - numeric, overall survival time
#                          cluster - factor, ecotype cluster assignment (3 levels)
#
#   ./data/Survival_HR_pvalue_four_datasets.rds :
#       sur_plot_mat   - matrix, rows = cell types, cols = datasets
#                        values = signed/discretized survival association scores
#
#   ./data/et_dat_tcga_clinical.rds :
#       et_dat2        - data.frame, one row per TCGA sample
#                        columns:
#                          type       - character, ecotype label
#                          rna_type   - character, RNA expression subtype
#                          cnv        - character, copy-number variation subtype
#                          mirna      - character, miRNA subtype
#                          stage      - character, clinical stage
#                          hpv        - character, HPV status
#                          Tumor_Site - character, anatomical tumor site

library(dplyr)
library(ggplot2)
library(ggpubr)
library(survival)
library(survminer)
library(pheatmap)
library(ggalluvial)
library(patchwork)
library(ggthemes)

figdir <- "./figure3"
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# =============================
# Helper: IHC dot + errorbar plot
# =============================
plot_ihc_dotbar <- function(data, colors, comparisons, ylab, title = "Human OSCC tumor") {

  df_summary <- data %>%
    group_by(group) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd   = sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  ggplot(data, aes(x = group, y = value)) +
    geom_jitter(aes(color = group, shape = group),
                width = 0.15, alpha = 0.8, size = 2) +
    geom_point(
      data = df_summary,
      aes(x = group, y = mean),
      inherit.aes = FALSE,
      color = "red", size = 1
    ) +
    geom_errorbar(
      data = df_summary,
      aes(x = group, ymin = mean - sd, ymax = mean + sd),
      inherit.aes = FALSE,
      width = 0.2, color = "black"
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
##################plot
ihc_cd_df <- readRDS("./data/IHC_cd3_68_fileds.rds")

ihc_cd_df$group <- factor(
  ihc_cd_df$group,
  levels = c("IE_CD3", "FE_CD3", "IE_CD68", "FE_CD68")
)

p_3C_cd <- plot_ihc_dotbar(
  data   = ihc_cd_df,
  colors = c("IE_CD3" = "#E7298A", "FE_CD3" = "#2C3690",
             "IE_CD68" = "#F1A8CB", "FE_CD68" = "#93A3C6"),
  comparisons = list(
    c("IE_CD3", "FE_CD3"),
    c("IE_CD68", "FE_CD68"),
    c("IE_CD3", "IE_CD68"),
    c("FE_CD3", "FE_CD68")
  ),
  ylab = "Target cell / Field (mm²)"
)

ggsave(file.path(figdir, "Figure_3C_IHC_cd3_cd68.pdf"),p_3C_cd, width = 2.75, height = 2.43)

ihc_collagen_df <- readRDS("./data/IHC_collagen_fileds.rds")

ihc_collagen_df$group <- factor(
  ihc_collagen_df$group,
  levels = c("IE_Collagen", "FE_Collagen")
)

p_3C_collagen <- plot_ihc_dotbar(
  data   = ihc_collagen_df,
  colors = c("IE_Collagen" = "#E7298A", "FE_Collagen" = "#2C3690"),
  comparisons = list(c("IE_Collagen", "FE_Collagen")),
  ylab = "Percentage of area (% mm²)"
)

ggsave(file.path(figdir, "Figure_3C_IHC_collagen.pdf"),p_3C_collagen, width = 2.63, height = 2.52)

# =============================
# Figure 3F: Kaplan-Meier survival
# =============================
surv_df <- readRDS("./data/Survival_data_TCGA.rds")

fit_km <- survfit(Surv(OS.time, OS) ~ cluster, data = surv_df)

# Note: palette has 3 colors matching 3 cluster levels in surv_df$cluster
p_3F <- ggsurvplot(
  fit_km,
  pval              = TRUE,
  surv.median.line  = "hv",
  palette           = c("#E7298A", "#8DA0CB", "#FC8D62"),
  legend            = c(0.8, 0.9),
  legend.title      = "",
  title             = "OSCC_TCGA",
  font.title        = c(12),
  font.x            = c(13),
  font.y            = c(13),
  risk.table        = TRUE,
  tables.height     = 0.2,
  tables.theme      = theme_cleantable(),
  ggtheme           = theme_few()
)

pdf(file.path(figdir, "Figure_3F_survival.pdf"), width = 3.91, height = 4.32)
tryCatch(print(p_3F), finally = dev.off())

# =============================
# Figure 3G: Survival heatmap
# =============================
sur_plot_mat <- readRDS("./data/Survival_HR_pvalue_four_datasets.rds")

heatmap_colors <- c(
  colorRampPalette(c("#276419", "#B7DF84", "#E5F3CE", "#F5FAF3", "white"))(40),
  colorRampPalette(c("white", "#FDF5F2", "#DC77AC", "#8C0152"))(30)
)

pdf(file.path(figdir, "Figure_3G_survival_heatmap.pdf"), height = 10, width = 3)
tryCatch(
  pheatmap(
    sur_plot_mat,
    color         = heatmap_colors,
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    show_rownames = TRUE,
    border_color  = NA
  ),
  finally = dev.off()
)

# =============================
# Figure 3H: ET vs TCGA clinical features (alluvial)
# =============================

et_colors <- c("ET3-like" = "#e47faf", "ET4-like" = "#7587b1")

plot_type_to_var_sankey <- function(data, var, colors = et_colors) {

  stopifnot(
    "type" %in% colnames(data),
    var    %in% colnames(data)
  )

  sankey_data <- data %>%
    select(type, all_of(var)) %>%
    filter(!is.na(type), !is.na(.data[[var]])) %>%
    group_by(type, .data[[var]]) %>%
    summarise(Freq = n(), .groups = "drop") %>%
    rename(variable = 2)

  missing_levels <- setdiff(unique(sankey_data$type), names(colors))
  if (length(missing_levels) > 0) {
    warning("Colors not defined for type levels: ",
            paste(missing_levels, collapse = ", "))
  }

  ggplot(sankey_data,
         aes(axis1 = type, axis2 = variable, y = Freq)) +
    geom_alluvium(aes(fill = type), width = 1/12, alpha = 0.85) +
    geom_stratum(width = 1/12, fill = "white", color = "black") +
    geom_text(stat = "stratum",
              aes(label = after_stat(stratum)), size = 3.5) +
    scale_x_discrete(limits = c("Type", var), expand = c(0.05, 0.05)) +
    scale_fill_manual(values = colors, drop = FALSE) +
    labs(x = NULL, y = "Sample count") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid      = element_blank(),
      legend.position = "none",
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11)
    )
}

et_dat2 <- readRDS("./data/et_dat_tcga_clinical.rds")

main_vars <- c("rna_type", "cnv", "mirna", "stage", "hpv", "Tumor_Site")

main_plots <- lapply(main_vars, function(v) {
  plot_type_to_var_sankey(et_dat2, v)
})

p_main <- wrap_plots(main_plots, ncol = 3, nrow = 2)

ggsave(file.path(figdir, "Figure_3H_ET_TCGA_clin_sankey.pdf"),p_main, width = 9.7, height = 5.6)