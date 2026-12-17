library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(stringr)
library(clusterProfiler)
organism = "org.Hs.eg.db"
library(organism, character.only = TRUE)
library(annotables)

work_dr <- "/rs/rs_grp_gmccol/deseq"
outdir <- file.path(work_dr, "urbanism_v_control")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# =====================================================================
# RURAL v CONTROL
# =====================================================================
fname <- "/rs/rs_grp_gmccol/deseq/out_data_GMCcol_deep_urbanism_v_control_no83C_meta-analysis/stats/GMCcol_deep_urbanism_v_control_no83C_meta-analysis_filter-0_Urbanism_only_rural_meta_analysis_results.txt"
res <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
anno <- grch38 %>% dplyr::select(ensgene,entrez) %>% unique()

res$ensgene <- res$gene
anno <- anno  %>% filter(anno$ensgene %in% res$ensgene)
res <- inner_join(res, anno, by ="ensgene")

bg_res <- res %>%
  filter(!is.na(qval), !is.na(entrez))

bg_genes <- unique(as.character(bg_res$entrez))
up_res <- res %>%
  filter(!is.na(qval), qval < 0.10,
         beta > 0,
         !is.na(entrez))

up_genes <- unique(as.character(up_res$entrez))

down_res <- res %>%
  filter(!is.na(qval), qval < 0.10,
         beta < 0,
         !is.na(entrez))

down_genes <- unique(as.character(down_res$entrez))

# ---- Full GO ORA results (all tested terms) for supplements: RURAL ----
ego_up_full <- enrichGO(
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
rural_up_full <- as.data.frame(ego_up_full)
if (!"FoldEnrichment" %in% names(rural_up_full)) {
  gr <- sapply(strsplit(rural_up_full$GeneRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  br <- sapply(strsplit(rural_up_full$BgRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  rural_up_full$FoldEnrichment <- gr / br
}
write.table(
  rural_up_full,
  file.path(outdir, "rural_v_control_upregulated_GO_enrich_results_full.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

ego_down_full <- enrichGO(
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
rural_down_full <- as.data.frame(ego_down_full)
if (!"FoldEnrichment" %in% names(rural_down_full)) {
  gr <- sapply(strsplit(rural_down_full$GeneRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  br <- sapply(strsplit(rural_down_full$BgRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  rural_down_full$FoldEnrichment <- gr / br
}
write.table(
  rural_down_full,
  file.path(outdir, "rural_v_control_downregulated_GO_enrich_results_full.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- Significant-only results and dotplots: RURAL ----
ego_up <- enrichGO(
  gene          = up_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.10,
  readable      = TRUE
)

rural_ego_up <- as.data.frame(ego_up)
write.table(
  rural_ego_up,
  file.path(outdir, "rural_v_control_upregulated_GO_enrich_results.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pdf(file.path(outdir,"rural_v_control_GO_up_dotplot.pdf"), width = 12, height = 8)
print(dotplot(ego_up, showCategory = 15, font.size = 16))
dev.off()

ego_down <- enrichGO(
  gene          = down_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.10,
  readable      = TRUE
)

rural_ego_down <- as.data.frame(ego_down)
write.table(
  rural_ego_down,
  file.path(outdir, "rural_v_control_downregulated_GO_enrich_results.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- dotplot(ego_down, showCategory = 15, font.size = 16)

# convert GeneRatio from "a/b" → numeric
p$data <- p$data %>%
  mutate(
    GeneRatio_num = sapply(GeneRatio, function(x) eval(parse(text = x))),
  ) %>%
  arrange(GeneRatio_num) %>% 
  mutate(Description = factor(Description, levels = Description))

xmax <- max(p$data$GeneRatio_num)

pdf(file.path(outdir,"rural_v_control_GO_down_dotplot.pdf"), width = 8, height = 8)
print(
  p +
    scale_size(range = c(8, 13)) +
    theme_bw(base_size = 14) +
    scale_x_continuous(
      limits = c(0, xmax),
      expand = c(0, 0)
    ) +
    theme(
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      plot.margin = margin(5, 5, 5, 5)
    )
)
dev.off()

# =====================================================================
# URBAN v CONTROL
# =====================================================================
fname <- "/rs/rs_grp_gmccol/deseq/out_data_GMCcol_deep_urbanism_v_control_no83C_meta-analysis/stats/GMCcol_deep_urbanism_v_control_no83C_meta-analysis_filter-0_Urbanism_only_urban_meta_analysis_results.txt"
res <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
anno <- grch38 %>% dplyr::select(ensgene,entrez) %>% unique()

res$ensgene <- res$gene
anno <- anno  %>% filter(anno$ensgene %in% res$ensgene)
res <- inner_join(res, anno, by ="ensgene")

bg_res <- res %>%
  filter(!is.na(qval), !is.na(entrez))

bg_genes <- unique(as.character(bg_res$entrez))
up_res <- res %>%
  filter(!is.na(qval), qval < 0.10,
         beta > 0,
         !is.na(entrez))

up_genes <- unique(as.character(up_res$entrez))

down_res <- res %>%
  filter(!is.na(qval), qval < 0.10,
         beta < 0,
         !is.na(entrez))

down_genes <- unique(as.character(down_res$entrez))

# ---- Full GO ORA results (all tested terms) for supplements: URBAN ----
ego_up_full <- enrichGO(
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
urban_up_full <- as.data.frame(ego_up_full)
if (!"FoldEnrichment" %in% names(urban_up_full)) {
  gr <- sapply(strsplit(urban_up_full$GeneRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  br <- sapply(strsplit(urban_up_full$BgRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  urban_up_full$FoldEnrichment <- gr / br
}
write.table(
  urban_up_full,
  file.path(outdir, "urban_v_control_upregulated_GO_enrich_results_full.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

ego_down_full <- enrichGO(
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
urban_down_full <- as.data.frame(ego_down_full)
if (!"FoldEnrichment" %in% names(urban_down_full)) {
  gr <- sapply(strsplit(urban_down_full$GeneRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  br <- sapply(strsplit(urban_down_full$BgRatio, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]))
  urban_down_full$FoldEnrichment <- gr / br
}
write.table(
  urban_down_full,
  file.path(outdir, "urban_v_control_downregulated_GO_enrich_results_full.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- Significant-only results and dotplots: URBAN ----
ego_up <- enrichGO(
  gene          = up_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.10,
  readable      = TRUE
)

urban_ego_up <- as.data.frame(ego_up)
write.table(
  urban_ego_up,
  file.path(outdir, "urban_v_control_upregulated_GO_enrich_results.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

pdf(file.path(outdir,"urban_v_control_GO_up_dotplot.pdf"), width = 12, height = 8)
print(dotplot(ego_up, showCategory = 15, font.size = 16))
dev.off()

ego_down <- enrichGO(
  gene          = down_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.10,
  readable      = TRUE
)

urban_ego_down <- as.data.frame(ego_down)
write.table(
  urban_ego_down,
  file.path(outdir, "urban_v_control_downregulated_GO_enrich_results.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

p <- dotplot(ego_down, showCategory = 15, font.size = 16)

# convert GeneRatio from "a/b" → numeric
p$data <- p$data %>%
  mutate(
    GeneRatio_num = sapply(GeneRatio, function(x) eval(parse(text = x))),
  ) %>%
  arrange(GeneRatio_num) %>% 
  mutate(Description = factor(Description, levels = Description))

xmax <- max(p$data$GeneRatio_num)

pdf(file.path(outdir,"urban_v_control_GO_down_dotplot.pdf"), width = 8, height = 8)
print(
  p +
    scale_size(range = c(8, 13)) +
    theme_bw(base_size = 14) +
    scale_x_continuous(
      limits = c(0, xmax),
      expand = c(0, 0)
    ) +
    theme(
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      plot.margin = margin(5, 5, 5, 5)
    )
)
dev.off()

# =====================================================================
# Overlap of significant genes: rural vs urban
# =====================================================================
fname <- "/rs/rs_grp_gmccol/deseq/out_data_GMCcol_deep_urbanism_v_control_no83C_meta-analysis/stats/GMCcol_deep_urbanism_v_control_no83C_meta-analysis_filter-0_Urbanism_only_rural_meta_analysis_results.txt"
res_rural <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
res_rural_sig <- res_rural %>% filter(qval < 0.1)

fname <- "/rs/rs_grp_gmccol/deseq/out_data_GMCcol_deep_urbanism_v_control_no83C_meta-analysis/stats/GMCcol_deep_urbanism_v_control_no83C_meta-analysis_filter-0_Urbanism_only_urban_meta_analysis_results.txt"
res_urban <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
res_urban_sig <- res_urban %>% filter(qval < 0.1)

table(res_urban_sig$gene %in% res_rural_sig$gene)
# FALSE  TRUE 
#   571   249

table(res_rural_sig$gene %in% res_urban_sig$gene)
# FALSE  TRUE 
#   138   249