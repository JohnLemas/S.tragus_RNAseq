#######################################
#__Script:__ timecourse_vst_curves.R
######################################

library(DESeq2)
library(tidyverse)

# Set working directory to match DESeq.R
setwd("/Users/jmlemas/Library/CloudStorage/OneDrive-MichiganStateUniversity/S.tragus_RNAseq/")

# Directories
deseq_dir <- "03_outputs/04_DESeq2/"
plot_out  <- paste0(deseq_dir, "TimeCourse")
dir.create(plot_out, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# Helper function: build tidy VST table with shared 0 HAT baseline
# ------------------------------------------------------------------
get_vst_long <- function(dds) {
  vsd <- vst(dds, blind = TRUE)
  
  expr_df <- as.data.frame(assay(vsd)) %>%
    rownames_to_column(var = "gene") %>%
    pivot_longer(-gene, names_to = "sample", values_to = "vst_expr")
  
  meta_df <- as.data.frame(colData(dds)) %>%
    rownames_to_column(var = "sample") %>%
    mutate(time_num = as.numeric(as.character(time)))
  
  df <- expr_df %>%
    left_join(meta_df, by = "sample")
  
  # Duplicate Contl_0 rows into both NaCl and Cold so both curves start at 0 HAT
  contl_0 <- df %>% filter(trt == "Contl", time_num == 0)
  
  df_plot <- bind_rows(
    df %>% filter(trt %in% c("NaCl", "Cold")),
    contl_0 %>% mutate(trt = "NaCl"),
    contl_0 %>% mutate(trt = "Cold")
  ) %>%
    mutate(trt = factor(trt, levels = c("NaCl", "Cold")))
  
  return(df_plot)
}

# ------------------------------------------------------------------
# Helper function: plot faceted expression curves for selected genes
# ------------------------------------------------------------------
plot_vst_curves <- function(vst_long, genes, title_text, file_prefix) {
  sub_df <- vst_long %>% filter(gene %in% genes)
  
  # Preserve input gene order in facets
  sub_df$gene <- factor(sub_df$gene, levels = unique(genes))
  
  # Summary stats (mean +/- SD) per treatment and timepoint
  sum_df <- sub_df %>%
    group_by(gene, trt, time_num) %>%
    summarise(
      mean_expr = mean(vst_expr, na.rm = TRUE),
      sd_expr   = sd(vst_expr, na.rm = TRUE),
      .groups   = "drop"
    )
  
  p <- ggplot() +
    geom_ribbon(
      data = sum_df,
      aes(x = time_num, ymin = mean_expr - sd_expr, ymax = mean_expr + sd_expr, fill = trt),
      alpha = 0.18
    ) +
    geom_line(
      data = sum_df,
      aes(x = time_num, y = mean_expr, color = trt),
      linewidth = 1
    ) +
    geom_point(
      data = sub_df,
      aes(x = time_num, y = vst_expr, color = trt),
      size = 1.6, alpha = 0.7
    ) +
    facet_wrap(~ gene, scales = "free_y", ncol = 4) +
    scale_x_continuous(breaks = c(0, 3, 6, 8, 24)) +
    scale_color_manual(values = c("NaCl" = "#D55E00", "Cold" = "#0072B2")) +
    scale_fill_manual(values  = c("NaCl" = "#D55E00", "Cold" = "#0072B2")) +
    labs(
      title = title_text,
      subtitle = "Solid line = mean VST expression; ribbon = ±1 SD; points = replicates (0 HAT shared Contl_0)",
      x = "Hours After Treatment (HAT)",
      y = "VST-normalized expression",
      color = "Treatment",
      fill  = "Treatment"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = 9)
    )
  
  # Save both PNG and PDF
  ggsave(file.path(plot_out, paste0(file_prefix, ".png")), p, width = 12, height = 8, dpi = 300)
  ggsave(file.path(plot_out, paste0(file_prefix, ".pdf")), p, width = 12, height = 8)
  
  return(p)
}

# ------------------------------------------------------------------
# Helper function: pick top N significant genes from an RDS results file
# ------------------------------------------------------------------
get_top_genes <- function(rds_path, n = 12) {
  res <- readRDS(rds_path)
  as.data.frame(res) %>%
    rownames_to_column(var = "gene") %>%
    filter(!is.na(padj)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = n) %>%
    pull(gene)
}

# ==================================================================
# Run for SHOOT
# ==================================================================
message("Generating Shoot VST expression curves...")
dds_shoot <- readRDS(file.path(deseq_dir, "Shoot", "dds_shoot.rds"))
vst_shoot <- get_vst_long(dds_shoot)

# Top 12 divergent genes at 24 HAT (strict time-matched comparison)
top_shoot_div <- get_top_genes(file.path(deseq_dir, "Shoot", "res_cold24_vs_salt24.rds"), n = 12)
plot_vst_curves(
  vst_long    = vst_shoot,
  genes       = top_shoot_div,
  title_text  = "Shoot: Top 12 Divergent Genes (NaCl vs Cold at 24 HAT)",
  file_prefix = "Shoot_top12_NaCl_vs_Cold_24HAT"
)

# ==================================================================
# Run for ROOT
# ==================================================================
message("Generating Root VST expression curves...")
dds_root <- readRDS(file.path(deseq_dir, "Root", "dds_root.rds"))
vst_root <- get_vst_long(dds_root)

# Top 12 divergent genes at 24 HAT (strict time-matched comparison)
top_root_div <- get_top_genes(file.path(deseq_dir, "Root", "res_cold24_vs_salt24.rds"), n = 12)
plot_vst_curves(
  vst_long    = vst_root,
  genes       = top_root_div,
  title_text  = "Root: Top 12 Divergent Genes (NaCl vs Cold at 24 HAT)",
  file_prefix = "Root_top12_NaCl_vs_Cold_24HAT"
)