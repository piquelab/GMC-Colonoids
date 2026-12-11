library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(DESeq2)
library(reshape)


fname <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/deseq/out_data_GMCcol_deep_microbiome_response_meta-analysis/stats/GMCcol_deep_microbiome_response_meta-analysis_summary_of_results_updated.txt"
df <- read.table(fname, sep="\t", header=T, quote='"', comment="")

df <- df[df$Filter=="filter-0"& df$Model=="Treatment_only",]


pdf("GMCcol_deep_DEG_barplot.pdf") 
p <- ggplot(df, aes(x=Line_Tested, y=as.numeric(DEGs), fill = Line_Tested)) +
geom_bar(stat ="identity", position = position_dodge())+
      geom_text(aes(label=DEGs), color="black",position = position_dodge(0.9), vjust = 0, size=7)+
      ggtitle("Genes Differentially Expressed In Response to Microbiome") +
      theme_classic() +
      scale_fill_brewer(palette = "Dark2") +
      labs(x="Colonoid Line", y="# of Differentially Expressed Genes") +
  theme(legend.position = "none", legend.title= element_blank(), axis.title.x = element_text(size = 15), axis.text.x = element_text(angle = 45, hjust = 1, size = 15, color = "black"), axis.text.y = element_text(color = "black", size = 15),axis.title.y = element_text(size = 15), plot.title = element_text(vjust = 1, hjust=0.5, size = 15))
print(p)
dev.off()


