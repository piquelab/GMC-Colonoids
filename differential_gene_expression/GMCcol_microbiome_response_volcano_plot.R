library(dplyr)
library(ggplot2)

fdr_cutoff <- 0.10
lfc_cutoff <- 0
platePrefix <- "GMCcol_deep_microbiome_response_no83C_meta-analysis"


fname <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/deseq/out_data_GMCcol_deep_microbiome_response_no83C_meta-analysis/stats/GMCcol_deep_microbiome_response_no83C_meta-analysis_filter-0_Treatment_only_meta_analysis_results.txt"
res <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
plotsDir <-  "/rs/rs_grp_gmccol/deseq/microbiome_v_control"


volcano_df <- res %>%
  mutate(
    diffexpressed = case_when(
      !is.na(qval) & qval < fdr_cutoff & abs(beta) > lfc_cutoff ~ "Significant",
      TRUE ~ "Not significant"
    ),
    neg_log10_p = -log10(pval)
  ) %>%
  filter(is.finite(beta), is.finite(neg_log10_p))

volcano_df$diffexpressed <- factor(volcano_df$diffexpressed,
  levels = c("Not significant", "Significant"))

cols <- c("Not significant" = "grey75", "Significant" = "#277DA1")

volcanoT <- ggplot(volcano_df,
  aes(beta, neg_log10_p, color = diffexpressed)) +
  geom_point(size = 1.8, alpha = 0.75) +
  scale_color_manual(values = cols, breaks = c("Significant", "Not significant")) +
  labs(title = "Transcriptional Response to Microbiome Treatment",
       x = expression(log[2]~fold~change),
       y = expression(-log[10]~italic(P)~value),
       color = NULL) +
  theme_classic(base_size = 16) +
  theme (
  plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
  axis.title = element_text(size = 18, face = "bold"),
  axis.text = element_text(size = 18, color = "black"),
  axis.line = element_line(linewidth = 0.7),
  axis.ticks = element_line(linewidth = 0.6),
  legend.position = "none"
  )

volcanoT <- volcanoT +
  labs(title = "Microbiome Treatment vs Control") +
  theme(
    plot.title = element_text(size = 17, face = "bold", hjust = 0.5),
    plot.title.position = "plot",
    legend.position = "none",
    plot.margin = margin(10, 15, 10, 15)
  )

ggsave(file.path(plotsDir, paste0(platePrefix, "_Only_Volcano_Plot.pdf")),
  volcanoT, width = 8.5, height = 6, device = cairo_pdf)

ggsave(file.path(plotsDir, paste0(platePrefix, "_Only_Volcano_Plot.png")),
  volcanoT, width = 8.5, height = 6, dpi = 600, bg = "white")
