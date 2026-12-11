library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(stringr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(annotables)

# ── Paths ───────────────────────────────────────────────────────────────
work_dr <- "/rs/rs_grp_gmccol/deseq"
outdir <- file.path(work_dr, "microbiome_v_control")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

fname <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/deseq/out_data_GMCcol_deep_microbiome_response_no83C_meta-analysis/stats/GMCcol_deep_microbiome_response_no83C_meta-analysis_filter-0_Treatment_only_meta_analysis_results.txt"

# ── Load DE results + annotation ────────────────────────────────────────
res <- read.table(
  fname,
  sep = "\t",
  stringsAsFactors = FALSE,
  header = TRUE,
  comment = ""
)

anno <- grch38 %>%
  dplyr::select(ensgene, entrez, symbol) %>%
  distinct()

res <- res %>%
  mutate(ensgene = gene) %>%
  inner_join(anno, by = "ensgene")

# ── Define background, up, down genes ───────────────────────────────────
bg_res <- res %>%
  filter(!is.na(qval), !is.na(entrez))

bg_genes <- unique(as.character(bg_res$entrez))

up_res <- res %>%
  filter(
    !is.na(qval),
    qval < 0.10,
    beta > 0,
    !is.na(entrez)
  )

up_genes <- unique(as.character(up_res$entrez))

down_res <- res %>%
  filter(
    !is.na(qval),
    qval < 0.10,
    beta < 0,
    !is.na(entrez)
  )

down_genes <- unique(as.character(down_res$entrez))

message("Background genes: ", length(bg_genes))
#Background genes: 15907
message("Up genes: ", length(up_genes))
#Up genes: 412
message("Down genes: ", length(down_genes))
#Down genes: 411

# ── Helper: ratio string to numeric ─────────────────────────────────────
ratio_to_numeric <- function(x) {
  sapply(strsplit(as.character(x), "/"), function(z) {
    as.numeric(z[1]) / as.numeric(z[2])
  })
}

# ── Helper: add FoldEnrichment column ───────────────────────────────────
add_fold_enrichment <- function(df) {
  df %>%
    mutate(
      GeneRatio_num = ratio_to_numeric(GeneRatio),
      BgRatio_num = ratio_to_numeric(BgRatio),
      FoldEnrichment = GeneRatio_num / BgRatio_num
    )
}

# ── Helper: expand geneID into gene symbols per GO term ─────────────────
make_go_gene_table <- function(ego_df, direction_label, anno) {
  
  if (nrow(ego_df) == 0) {
    return(tibble())
  }
  
  gene_map <- anno %>%
    filter(!is.na(entrez), !is.na(symbol)) %>%
    mutate(entrez = as.character(entrez)) %>%
    distinct(entrez, symbol, ensgene)
  
  ego_df %>%
    filter(!is.na(p.adjust), p.adjust < 0.10) %>%
    dplyr::select(
      ID,
      Description,
      GeneRatio,
      BgRatio,
      FoldEnrichment,
      pvalue,
      p.adjust,
      qvalue,
      Count,
      geneID
    ) %>%
    separate_rows(geneID, sep = "/") %>%
    dplyr::rename(symbol = geneID) %>%
    left_join(gene_map, by = "symbol") %>%
    mutate(direction = direction_label) %>%
    dplyr::select(
      direction,
      ID,
      Description,
      FoldEnrichment,
      p.adjust,
      Count,
      entrez,
      symbol,
      ensgene
    )
}
# ── Helper: make FoldEnrichment dotplot ─────────────────────────────────
make_fold_enrichment_dotplot <- function(ego_df,
                                         direction_label,
                                         outfile_stub,
                                         top_n = 15,
                                         fdr_cutoff = 0.10) {
  
  plot_df <- ego_df %>%
    filter(!is.na(p.adjust), p.adjust < fdr_cutoff) %>%
    slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE) %>%
    mutate(
      Description = stringr::str_wrap(Description, width = 40)
    ) %>%
    arrange(FoldEnrichment) %>%
    mutate(
      Description = factor(Description, levels = unique(Description))
    )
  
  if (nrow(plot_df) == 0) {
    warning("No significant GO terms to plot for ", direction_label)
    return(NULL)
  }
  
  p <- ggplot(
    plot_df,
    aes(
      x = FoldEnrichment,
      y = Description,
      size = Count,
      color = p.adjust
    )
  ) +
    geom_point() +
    scale_size(range = c(5, 11)) +
    scale_color_continuous(trans = "reverse") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(
      title = paste0("GO BP ORA: ", direction_label),
      x = "Fold Enrichment",
      y = NULL,
      size = "Gene Count",
      color = "FDR"
    ) +
    theme_bw(base_size = 14) +
    theme(
      axis.text.y = element_text(size = 12),
      axis.text.x = element_text(size = 12),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 12),
      plot.title = element_text(size = 16, face = "bold"),
      plot.margin = margin(5, 5, 5, 5)
    )
  
  ggsave(
    file.path(outdir, paste0(outfile_stub, "_FoldEnrichment_dotplot_top", top_n, ".pdf")),
    p,
    width = 10,
    height = 8
  )
  
  ggsave(
    file.path(outdir, paste0(outfile_stub, "_FoldEnrichment_dotplot_top", top_n, ".png")),
    p,
    width = 10,
    height = 8,
    dpi = 300
  )
  
  return(p)
}

# ── GO BP ORA: up genes ─────────────────────────────────────────────────
ego_up <- enrichGO(
  gene          = up_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,
  qvalueCutoff  = 1,
  readable      = TRUE
)

ego_up_df <- as.data.frame(ego_up) %>%
  add_fold_enrichment()

write.table(
  ego_up_df,
  file.path(outdir, "GO_BP_ORA_up_full_results_with_FoldEnrichment.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

up_gene_table <- make_go_gene_table(
  ego_df = ego_up_df,
  direction_label = "Upregulated",
  anno = anno
)

write.table(
  up_gene_table,
  file.path(outdir, "GO_BP_ORA_up_significant_terms_gene_symbols.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p_up <- make_fold_enrichment_dotplot(
  ego_df = ego_up_df,
  direction_label = "Upregulated genes",
  outfile_stub = "GO_BP_ORA_up",
  top_n = 15,
  fdr_cutoff = 0.10
)

# ── GO BP ORA: down genes ───────────────────────────────────────────────
ego_down <- enrichGO(
  gene          = down_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,
  qvalueCutoff  = 1,
  readable      = TRUE
)

ego_down_df <- as.data.frame(ego_down) %>%
  add_fold_enrichment()

write.table(
  ego_down_df,
  file.path(outdir, "GO_BP_ORA_down_full_results_with_FoldEnrichment.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

down_gene_table <- make_go_gene_table(
  ego_df = ego_down_df,
  direction_label = "Downregulated",
  anno = anno
)

write.table(
  down_gene_table,
  file.path(outdir, "GO_BP_ORA_down_significant_terms_gene_symbols.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p_down <- make_fold_enrichment_dotplot(
  ego_df = ego_down_df,
  direction_label = "Downregulated genes",
  outfile_stub = "GO_BP_ORA_down",
  top_n = 15,
  fdr_cutoff = 0.10
)

# ── Combined significant GO term gene table ─────────────────────────────
combined_gene_table <- bind_rows(up_gene_table, down_gene_table)

write.table(
  combined_gene_table,
  file.path(outdir, "GO_BP_ORA_up_down_significant_terms_gene_symbols.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Done.")
