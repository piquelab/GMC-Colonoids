require(ggplot2) ## Other packages need to overwrite certain 1.0.1.993 functions
library(DESeq2)
library(qvalue)
library(annotables)
library(tidyverse)
library(stringr)
library(reshape)
library(limma)

require(BiocParallel)

timestamp()

cores <- 8 

platePrefix <- "GMCcol_deep_microbiome_response"


ParallelSapply <- function(...,mc.cores=cores) {
  simplify2array(mclapply(...,mc.cores=mc.cores))
}

## To run DESeq2 in parallel, using the
## BiocParallel library
register(MulticoreParam(cores))

## Gene counts: this is our data for anlaysis
countFile<- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/counts/GMCcol_deep_HTseq_gene_counts.txt"
data <- read.table(countFile, sep=" ",as.is=T,header=1,row.names=1)

#Covariates file
cov.file <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/covariates/GMCcol_deep_covariates.txt"
cv <- read.table(cov.file, sep="\t", stringsAsFactors=F, header=T, comment="")
cv$SampleID <- gsub("-",".", cv$SampleID)


data <- data[,colnames(data) %in% cv$SampleID]
n.barcodes <- dim(data)[2]


##################################################################
## annotation Table:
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

res_summary <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(res_summary) <- c("Filter", "Model","Genes_Tested", "DEGs")


filter_thresh <- c(0)
filter_thresh_name <- c("filter-0")

models <- c("Colonoid_line + Treatment")
model_files <- c("Colonoid_line_only")




for(f in 1:length(filter_thresh)) {
    fThresh <- filter_thresh[f]
    fThresh_name <- filter_thresh_name[f]
    cat("Filter: ", fThresh_name, "\n")
    for(m in 1:length(models)){
        model <- models[m]
        model_file <- model_files[m]
        cat("Model: ", model, "\n")
        

             cov <- cv
             cat(dim(cov), "\n")

                 data_x <- data[,colnames(data) %in% cov$SampleID]
                 n.barcodes <- dim(data_x)[2]
                 cov<- (cov[which(cov$SampleID %in% colnames(data_x)),]) #So cv and data match
                 cov <- cov[order(cov$SampleID),]
                 data_x <- data_x[,order(colnames(data_x))]
                 colnames(data_x)==cov$SampleID #Check that files are in order
                 cat(dim(data_x), "\n")  

                ##keep genes expressed in 50% of samples - at the indicated count threshold
                filtered_data_x <- data_x > fThresh #check genes with counts > than threshold
                head(filtered_data_x)
                table(rowSums(filtered_data_x))
                keep <- rowSums(filtered_data_x) >= (ncol(data_x) / 2) ##keep genes that meet threshold in at least 50% of controls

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
                save(dds, file=paste(dataDir, '/DESeq2_', platePrefix, '_', fThresh_name,'_', model_file, '.RData', sep=''))


                res <- results(dds, contrast = c("Treatment", "microbiome", "control"), parallel=TRUE)
                summary(res)
                res <- as.data.frame(res)
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_DESeq_results", ".txt", sep="")
                write.table(res, file=fname, quote=F, sep="\t")
                res_sig <- res %>% filter(padj <0.1)
                res_sig <- res_sig[order(res_sig$padj),]
                cat(dim(res_sig), "\n")
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_significant_DESeq_Genes", ".txt", sep="")
                write.table(res_sig, file=fname, quote=F, sep="\t")


                vec <- c(fThresh_name, model_file, nrow(res), nrow(res_sig))
                cat(vec, "\n")
                res_summary[nrow(res_summary) + 1, ] <- vec
        
    }
}

fname=paste(statsDir, '/', platePrefix, "_summary_of_results", ".txt", sep="")
write.table(res_summary, file=fname, quote=F, sep="\t")


# make limma - donor line corrected counts
load("/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/deseq/out_data_GMCcol_deep_microbiome_response/data_objects/DESeq2_GMCcol_deep_microbiome_response_filter-0_Colonoid_line_only.RData")
vsd <- vst(dds)
mat <- assay(vsd)
mat <- limma::removeBatchEffect(mat, vsd$Colonoid_line)
assay(vsd) <- mat
counts_batch_corrected <- assay(vsd)


write.table(counts_batch_corrected, file="/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/counts/GMCcol_deep_limma_batch_corrected_counts.txt", quote=FALSE, sep="\t")

