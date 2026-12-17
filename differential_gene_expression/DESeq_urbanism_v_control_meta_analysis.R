require(ggplot2) ## Other packages need to overwrite certain 1.0.1.993 functions
library(DESeq2)
library(qvalue)
library(annotables)
library(dplyr)
library(tidyr)
library(tidyverse)
library(pheatmap)
library(stringr)
library(RColorBrewer)
library(qqplotr)
library(Rcpp)
library(reshape)
library(qqman)


require(BiocParallel)

timestamp()

cores <- 8 

platePrefix <- "GMCcol_deep_urbanism_v_control_meta-analysis"

ParallelSapply <- function(...,mc.cores=cores){
  simplify2array(mclapply(...,mc.cores=mc.cores))
}

## To run DESeq2 in parallel, using the
## BiocParallel library
register(MulticoreParam(cores))

##Meta-analysis functions
myMeta <- function(dx){
   sub0 <-  !(is.na(dx[,"log2FoldChange"])|is.na(dx[,"lfcSE"])) 
   if (any(sub0)){
            baseMean <- dx[sub0,"baseMean"]
            b <- dx[sub0,"log2FoldChange"]
            std <- dx[sub0,"lfcSE"]
      ###
            vb_i <- 1/std^2
            w <- vb_i/sum(vb_i)
            baseMeanHat <- sum(w*baseMean)
            bhat <- sum(w*b)
            sdhat <- sqrt(1/sum(vb_i))
            z <- bhat/sdhat
            p <- 2*pnorm(abs(z),lower.tail=F)
            tmp <- c(baseMeanHat, bhat, sdhat, p)
   }else{
            tmp <- c(NA, NA, NA, NA)
   }
   tibble(baseMeanHat=tmp[1], beta=tmp[2],stderr=tmp[3],pval=tmp[4])
}

### my function (2)
myqval <- function(pval){
   qval <- pval
   ii0 <- !is.na(pval)
   qval[ii0] <- qvalue(pval[ii0],pi0=1)$qvalues
   qval
}

## Gene counts: this is our data for anlaysis
countFile<- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/counts/GMCcol_deep_HTseq_gene_counts.txt"
data <- read.table(countFile, sep=" ",as.is=T,header=1,row.names=1)

#Covariates file
cov.file <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/covariates/GMCcol_deep_covariates.txt"
cv <- read.table(cov.file, sep="\t", stringsAsFactors=F, header=T, comment="")
cv$SampleID <- gsub("-",".", cv$SampleID)


##################################################################
## annotation Table:
#keep only autosomal protein-coding genes
grch38
anno <- grch38 %>% select(ensgene,symbol,chr) %>% filter(grch38$biotype == "protein_coding") %>% unique() %>% as.data.frame()
x <- c(1:22)
anno <- anno[grep(paste(x, collapse="|" ), anno$chr),]
head(anno)
data  <- data  %>% filter(rownames(data) %in% anno$ensgene)

##################################################################

## assign variables, load data, and load experiment information
topDirectory <- 'out_data_'
outDir <- paste(topDirectory, platePrefix, sep='')
system(paste("mkdir -p",outDir))
##
plotsDir <- paste(outDir, '/plots', sep='')
plotsDir <- paste(topDirectory, platePrefix, '/plots', sep='')
system(paste("mkdir -p", plotsDir))
##
statsDir <- paste(outDir, '/stats', sep='')
system(paste("mkdir -p", statsDir))
##
dataDir <- paste(outDir, '/data_objects', sep='')
system(paste("mkdir -p", dataDir))

##################################################################
## Manual conversion to R factor objects:
cv$Batch <- factor(cv$Batch)
BatchLevels <- levels(cv$Batch)
cat("#", BatchLevels, "\n")

cv$Colonoid_line <- factor(cv$Colonoid_line)
Colonoid_lineLevels <- levels(cv$Colonoid_line)
cat("#", Colonoid_lineLevels, "\n")

cv$Colonoid_Sex <- factor(cv$Colonoid_Sex)
Colonoid_SexLevels <- levels(cv$Colonoid_Sex)
cat("#", Colonoid_SexLevels, "\n")

cv$Colonoid_Race <- factor(cv$Colonoid_Race)
Colonoid_RaceLevels <- levels(cv$Colonoid_Race)
cat("#", Colonoid_RaceLevels, "\n")

cv$Treatment <- factor(cv$Treatment)
TreatmentLevels <- levels(cv$Treatment)
cat("#", TreatmentLevels, "\n")

cv$Microbiome <- factor(cv$Microbiome)
MicrobiomeLevels <- levels(cv$Microbiome)
cat("#", MicrobiomeLevels, "\n")

cv$Country <- factor(cv$Country)
countryLevels <- levels(cv$Country)
cat("#", countryLevels, "\n")

cv$Urbanism <- factor(cv$Urbanism)
urbanismLevels <- levels(cv$Urbanism)
cat("#", urbanismLevels, "\n")
##################################################################
## Preparing data for DEseq:
## Combine processed data into a DESeqDataSet
## & remove genes with very low coverage/expression

res_summary <- data.frame(matrix(ncol = 7, nrow = 0))
colnames(res_summary) <- c("Filter", "Model", "Line_Tested","Urbanism", "numSamples","Genes_Tested", "DEGs")

meta_summary <- data.frame(matrix(ncol = 5, nrow = 0))
colnames(meta_summary) <- c("Filter", "Model", "Urbanism", "Genes_tested", "DEGs")

filter_thresh <- c(0)
filter_thresh_name <- c("filter-0")

models <- c("Urbanism")
model_files <- c("Urbanism_only")
lines <- c("Colon-80-C", "Colon-87-C", "Colon-88-C","HT-099-C")
urbanism <- c("Urban", "Rural")

for(f in 1:length(filter_thresh)) {
    fThresh <- filter_thresh[f]
    fThresh_name <- filter_thresh_name[f]
    cat("Filter: ", fThresh_name, "\n")
    for(m in 1:length(models)){
        model <- models[m]
        model_file <- model_files[m]
        res_rural_list <- list()
        res_urban_list <- list()
        cat("Model: ", model, "\n")
        for(i in 1:length(lines)) {
            line <- lines[i]
            cat("Line: ", line, "\n")
            cov <- cv %>% filter(cv$Colonoid_line == line)

            cat(dim(cov), "\n")

                data_x <- data[, colnames(data) %in% cov$SampleID, drop=FALSE]

                # Set rownames on cov and match EXACTLY to count matrix columns
                rownames(cov) <- cov$SampleID
                cov <- cov[colnames(data_x), , drop=FALSE]

                # Hard stop if mismatch (better than failing deep in DESeq2)
                stopifnot(identical(colnames(data_x), rownames(cov)))
                                 cat(dim(data_x), "\n")  

                filtered_data_x <- data_x > fThresh #check genes with counts > than threshold
                head(filtered_data_x)
                table(rowSums(filtered_data_x))
                keep <- rowSums(filtered_data_x) >= (ncol(data_x) / 2) ##keep genes that meet threshold in at least 50% of samples

                data_x <- data_x[keep,] ##filter data to include genes that pass filter


                dds <- DESeqDataSetFromMatrix(
                    countData = round(data_x),
                    colData = cov,
                    design = as.formula(paste0("~ ",model)))
                colnames(dds) <- cov$SampleID
                cat(dim(dds), "\n")

                ## Fit the model on the whole plate
                system.time(dds <- DESeq(dds,test = "Wald", parallel=TRUE))

                ##save
                save(dds, file=paste(dataDir, '/DESeq2_', platePrefix, '_', fThresh_name,'_', model_file, '_', line, '.RData', sep=''))

            for(j in 1:length(urbanism)) {
            urban_status <- urbanism[j]
             
            res <- results(dds, contrast = c("Urbanism", paste0(urban_status), "control"), parallel=TRUE)
                summary(res)
                res <- as.data.frame(res)
                numGenesTested <- nrow(res)
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_", line,"_", urban_status, "_DESeq_results", ".txt", sep="")
                write.table(res, file=fname, quote=F, sep="\t")
                res_sig <- res %>% filter(padj <0.1)
                res_sig <- res_sig[order(res_sig$padj),]
                numDEGs <- nrow(res_sig)
                cat(dim(res_sig), "\n")
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_", line, "_", urban_status,"_significant_DESeq_Genes", ".txt", sep="")
                write.table(res_sig, file=fname, quote=F, sep="\t")

                res$group <- line
                res$gene <- rownames(res)
                if(urban_status == "Urban") {
                    res_urban_list[[i]] <- res
                }
                else {
                    res_rural_list[[i]] <- res
                }
                
                vec <- c(fThresh_name, model_file, line, urban_status, nrow(cov), numGenesTested, numDEGs)
                cat(vec, "\n")
                res_summary[nrow(res_summary) + 1, ] <- vec
            }
        }

        res_urban <- data.frame(matrix(ncol = ncol(res_urban_list[[1]]), nrow = 0))
        colnames(res_urban) <- colnames(res_urban_list[[1]])

        for(n in 1:length(res_urban_list)) {
            res_urban <- rbind(res_urban, res_urban_list[[n]])
        }

        ### (2) meta results
        resA <- res_urban%>%group_by(gene)%>%
                nest()%>%
                mutate(outlist=lapply(data, myMeta))%>%  #mutate(outlist=future_map(data,myMeta))%>%
                dplyr::select(-data)%>%unnest(c(outlist))%>%as.data.frame()           
                   
        ### (3) add qvalue
        resB <- resA%>%
                mutate(qval=myqval(pval))

        fname=paste(statsDir, '/', platePrefix, "_", fThresh_name, "_", model_file,"_urban_meta_analysis_results", ".txt", sep="")
        write.table(resB, file=fname, quote=F, sep="\t")

       cat("Urban Meta_analysis DEGs: ", dim(resB %>% filter(qval < 0.1)), "\n") 

    
        meta_res <- c(fThresh_name, model_file, "Urban",nrow(resB), nrow(resB %>% filter(qval < 0.1)))
        cat(meta_res, "\n")
        meta_summary[nrow(meta_summary) + 1, ] <- meta_res


        res_rural <- data.frame(matrix(ncol = ncol(res_rural_list[[1]]), nrow = 0))
        colnames(res_rural) <- colnames(res_rural_list[[1]])

        for(n in 1:length(res_rural_list)) {
            res_rural <- rbind(res_rural, res_rural_list[[n]])
        }

        
        ### (2) meta results
        resA <- res_rural%>%group_by(gene)%>%
                nest()%>%
                mutate(outlist=lapply(data, myMeta))%>%  #mutate(outlist=future_map(data,myMeta))%>%
                dplyr::select(-data)%>%unnest(c(outlist))%>%as.data.frame()           
                   
        ### (3) add qvalue
        resB <- resA%>%
                mutate(qval=myqval(pval))

        fname=paste(statsDir, '/', platePrefix, "_", fThresh_name, "_", model_file,"_rural_meta_analysis_results", ".txt", sep="")
        write.table(resB, file=fname, quote=F, sep="\t")

       cat("Rural Meta_analysis DEGs: ", dim(resB %>% filter(qval < 0.1)), "\n") 

        meta_res <- c(fThresh_name, model_file, "Rural",nrow(resB), nrow(resB %>% filter(qval < 0.1)))
        cat(meta_res, "\n")
        meta_summary[nrow(meta_summary) + 1, ] <- meta_res
    }
}


fname=paste(statsDir, '/', platePrefix, "_summary_of_results", ".txt", sep="")
write.table(res_summary, file=fname, quote=F, sep="\t")

fname=paste(statsDir, '/', platePrefix, "_meta_analysis_summary_of_results", ".txt", sep="")
write.table(meta_summary, file=fname, quote=F, sep="\t")


filter_thresh_name <- "filter-0"
model_file <- "Urbanism_only"

fname=paste(statsDir, '/', platePrefix, "_meta_analysis_summary_of_results", ".txt", sep="")
df2 <- read.table(fname, sep="\t", header=T, quote='"', comment="")

df2
#   Filter         Model Urbanism Genes_tested DEGs
# 1 filter-0 Urbanism_only    Urban        16000  820
# 2 filter-0 Urbanism_only    Rural        16000  387

mycolors <- c("#0072B2", "#009E73")
names(mycolors) <- c("Urban", "Rural")

fname=paste0("GMCcol_deep_Industrialized_Microbiome_DEG_Barplot.png")
png(fname) 
p <- ggplot(df2, aes(x=Urbanism, y=DEGs, fill = Urbanism)) +
geom_bar(stat ="identity", position = position_dodge())+
    geom_text(aes(label=DEGs), color="black",position = position_dodge(0.9), vjust = 0, size=7)+
      ggtitle("Genes Differentially Expressed In Response to Microbiome") +
      theme_classic() +
      scale_fill_manual(values= mycolors) +
      labs(x="Analysis", y="# of Differentially Expressed Genes") +
  theme(legend.position = "none", legend.title= element_blank(), axis.title.x = element_blank(), axis.text.x = element_text(color = "black", size = 15), axis.text.y = element_text(color = "black", size = 15),axis.title.y = element_text(size = 20), plot.title = element_text(vjust = 1, hjust=0.5, size = 15))
print(p)
dev.off()


