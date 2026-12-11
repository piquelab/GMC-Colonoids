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
library(Hmisc)

require(BiocParallel)

timestamp()

cores <- 8 

platePrefix <- "GMCcol_deep_microbiome_response_meta-analysis"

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

cv <- cv %>% filter(Colonoid_line != "Colon-83-C")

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

res_summary <- data.frame(matrix(ncol = 5, nrow = 0))
colnames(res_summary) <- c("Filter", "Model", "Line_Tested","Genes_Tested", "DEGs")

meta_summary <- data.frame(matrix(ncol = 4, nrow = 0))
colnames(meta_summary) <- c("Filter", "Model", "Genes_tested", "DEGs")

filter_thresh <- c(0)
filter_thresh_name <- c("filter-0")

models <- c("Treatment")
model_files <- c("Treatment_only")

lines <- c("Colon-80-C", "Colon-87-C", "Colon-88-C","HT-099-C")


for(f in 1:length(filter_thresh)) {
    fThresh <- filter_thresh[f]
    fThresh_name <- filter_thresh_name[f]
    cat("Filter: ", fThresh_name, "\n")
    for(m in 1:length(models)){
        model <- models[m]
        model_file <- model_files[m]
        res_object <- list()
        cat("Model: ", model, "\n")
        for(i in 1:length(lines)) {
            line <- lines[i]
            cat("Line: ", line, "\n")

             cov <- cv %>% filter(cv$Colonoid_line == line)
             cat(dim(cov), "\n")

                 data_x <- data[,colnames(data) %in% cov$SampleID]
                 n.barcodes <- dim(data_x)[2]
                 cov<- (cov[which(cov$SampleID %in% colnames(data_x)),]) #So cv and data match
                 cov <- cov[order(cov$SampleID),]
                 data_x <- data_x[,order(colnames(data_x))]
                 colnames(data_x)==cov$SampleID #Check that files are in order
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


                res <- results(dds, contrast = c("Treatment", "microbiome", "control"), parallel=TRUE)
                summary(res)
                res <- as.data.frame(res)
                numGenesTested <- nrow(res)
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_", line, "_DESeq_results", ".txt", sep="")
                write.table(res, file=fname, quote=F, sep="\t")
                res_sig <- res %>% filter(padj <0.1)
                res_sig <- res_sig[order(res_sig$padj),]
                numDEGs <- nrow(res_sig)
                cat(dim(res_sig), "\n")
                fname=paste(statsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_", line, "_significant_DESeq_Genes", ".txt", sep="")
                write.table(res_sig, file=fname, quote=F, sep="\t")

                res$group <- line
                res$gene <- rownames(res)
                res_object[[i]] <- res

                ##individual plots
                ##QQplot

                ci=0.95

                res<- res %>% filter(!is.na(pvalue)) %>%
                    arrange(pvalue) %>%
                    mutate(r=rank(pvalue, ties.method = "random"),
                           pexp=r/length(pvalue),
                           clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = r, shape2 = length(pvalue)-r)),
                           cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = r, shape2 = length(pvalue)-r)))

                fname=paste0(plotsDir, '/', platePrefix,"_", fThresh_name, "_", model_file, "_",line, "_QQPlot.pdf")
                pdf(fname)          
                p1 <- ggplot(res, aes(x=-log10(pexp),y=-log10(pvalue))) +
                    geom_ribbon(mapping = aes(x = -log10(pexp), ymin = clower, ymax = cupper),
                      alpha = 0.1,color="darkgray") +
                    geom_point() +
                    geom_abline(slope=1,intercept=0) +
                ##    facet_grid(Origin ~ Location) +
                    xlab(expression(Expected -log[10](p))) +
                    ylab(expression(Observed -log[10](p))) + 
                    ggtitle(paste0("GMCcol1-5 ", fThresh_name, " ", model, "-", line, " Microbiome Response QQ Plot")) +
                    theme_classic() +
                    theme(legend.title= element_blank(), axis.title.x = element_text(size = rel(1.2)), axis.title.y = element_text(size = rel(1.2)), legend.text = element_text(size = rel(1.5)), plot.title = element_text(hjust=0.5,size = rel(1.3)))
                print(p1)
                dev.off()

                #Volcano Plot
                fname=paste0(plotsDir, '/', platePrefix, "_", fThresh_name,"_", model_file, "_", line, "_Volcano_Plot.pdf")
                pdf(fname)
                res$diffexpressed <- "nonsig"
                # if padj < 0.1 set as sig for significant
                res$diffexpressed[res$padj < 0.1] <- "sig"
                mycolors <- c("blue", "gray")
                names(mycolors) <- c("sig", "nonsig")

                volcanoT <- ggplot(data = res, aes(x=log2FoldChange, y=-log10(pvalue), color=diffexpressed)) +
                        geom_point() + 
                        ggtitle(paste0("GMCcol1-5 ", fThresh_name, " ", model, "-",line, " Microbiome Volcano Plot")) +
                        theme_minimal() +
                        scale_color_manual(values= mycolors) +
                        theme(plot.title = element_text(hjust=0.5, size = rel(1.3)))
                print(volcanoT)
                dev.off()

                #signficant genes
                
                if(nrow(res_sig) > 15) {
                    midpoint <- round(nrow(res_sig) / 2)
                       res_sig <- res_sig[c(1:5, (midpoint - 2):(midpoint + 2), ((nrow(res_sig)-4):(nrow(res_sig)))), ]
                    }
                     cat(nrow(res_sig), "\n")
                    goi <- rownames(res_sig)
                    stopifnot(all(goi %in% names(dds)))
                    if(length(goi) > 0) {
                        if(length(goi) > 10) {
                        goi <- goi[1:10]
                        }
                        tcounts <- t(log2((counts(dds[goi, ], normalized=TRUE, replaced=FALSE)+.5))) %>%
                                    merge(colData(dds), ., by="row.names") %>%
                                    gather(gene, expression, (ncol(.)-length(goi)+1):ncol(.))
                        fname=paste0(plotsDir, '/', platePrefix, "_", fThresh_name, "_", model_file, "_", line, "_Significant_Genes_Plot.pdf")
                        pdf(fname)
                        for(k in goi) {
                                    geneSymbol <- grch38$symbol[grch38$ensgene == k]

                                    p <- ggplot(filter(tcounts, gene==k), aes(x = Treatment, y = expression)) +
                                        geom_point(aes(color = Colonoid_line), fill = "white", size = 2, stroke = 1, position=position_jitter(w=0.1, h=0)) + 
                                        theme_minimal() +
                                        ggtitle(geneSymbol) +
                                        labs(x="Treatment",
                                            y="Expression(log normalized counts)") +
                                        theme(plot.title = element_text(hjust=0.5, size = rel(1.3)))
                                    print(p)
                                }
                                dev.off()    
                    } 

                vec <- c(fThresh_name, model_file, line, numGenesTested, numDEGs)
                cat(vec, "\n")
                res_summary[nrow(res_summary) + 1, ] <- vec
        }

        res_all <- data.frame(matrix(ncol = ncol(res_object[[1]]), nrow = 0))
        colnames(res_all) <- colnames(res_object[[1]])

        for(n in 1:length(res_object)) {
            res_all <- rbind(res_all, res_object[[n]])
        }

        
        ### (2) meta results
        resA <- res_all%>%group_by(gene)%>%
                nest()%>%
                mutate(outlist=mclapply(data, myMeta, mc.cores=1))%>%  #mutate(outlist=future_map(data,myMeta))%>%
                dplyr::select(-data)%>%unnest(c(outlist))%>%as.data.frame()           
                   
        ### (3) add qvalue
        resB <- resA%>%
                mutate(qval=myqval(pval))

        fname=paste(statsDir, '/', platePrefix, "_", fThresh_name, "_", model_file,"_meta_analysis_results", ".txt", sep="")
        write.table(resB, file=fname, quote=F, sep="\t")

       cat("Meta_analysis DEGs: ", dim(resB %>% filter(qval < 0.1)), "\n") 

        ci=0.95

        resC <- resB %>% filter(!is.na(pval)) %>%
            arrange(pval) %>%
            mutate(r=rank(pval, ties.method = "random"),
                   pexp=r/length(pval),
                   clower   = -log10(qbeta(p = (1 - ci) / 2, shape1 = r, shape2 = length(pval)-r)),
                   cupper   = -log10(qbeta(p = (1 + ci) / 2, shape1 = r, shape2 = length(pval)-r)))
          


        ##QQ Plots
        fname=paste0(plotsDir, '/', platePrefix,"_", fThresh_name, "_", model_file, "_Metanalysis_QQPlot.pdf")
        pdf(fname)
        p1 <- ggplot(resC, aes(x=-log10(pexp),y=-log10(pval))) +
            geom_ribbon(mapping = aes(x = -log10(pexp), ymin = clower, ymax = cupper),
              alpha = 0.1,color="darkgray") +
            geom_point() +
            geom_abline(slope=1,intercept=0) +
        ##    facet_grid(Origin ~ Location) +
            xlab(expression(Expected -log[10](p))) +
            ylab(expression(Observed -log[10](p))) + 
            ggtitle(paste0("GMCcol1-5 ", fThresh_name, " ", model, "-", " Meta-anlysis Microbiome QQ Plot"))+
            theme_classic()
        print(p1)
        dev.off()

        meta_res <- c(fThresh_name, model_file, nrow(resB), nrow(resB %>% filter(qval < 0.1)))
        cat(meta_res, "\n")
        meta_summary[nrow(meta_summary) + 1, ] <- meta_res
    }
}



###########
## Plots ##
###########

fname=paste(statsDir, '/', platePrefix, "_summary_of_results_updated", ".txt", sep="")
write.table(res_summary, file=fname, quote=F, sep="\t")

fname=paste(statsDir, '/', platePrefix, "_meta_analysis_summary_of_results_updated", ".txt", sep="")
write.table(meta_summary, file=fname, quote=F, sep="\t")
##re-import result files

##make gene counts using limma batch corrected counts
fname <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/counts/GMCcol_deep_limma_batch_corrected_counts.txt"
counts_batch_corrected <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
counts_batch_corrected <- as.data.frame(counts_batch_corrected)

metadata <- cv 
rownames(metadata) <- metadata$SampleID
metadata <- metadata %>% select(-c(SampleID))

for(f in 1:length(filter_thresh)) {
    fThresh_name <- filter_thresh_name[f]
    for(m in 1:length(models)) {
        model <- models[m]
        model_file <- model_files[m]

        fname=paste(statsDir, '/', platePrefix, "_", fThresh_name, "_", model_file,"_meta_analysis_results", ".txt", sep="")
        res <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
        res_sig <- res %>% filter(qval < 0.1) 
        res_sig <- res_sig[order(res_sig$qval),]

        ##subset genes to top5, middle 5 and last fivecd d

        midpoint <- round(nrow(res_sig) / 2)
   

        res_sig <- res_sig[c(1:5, (midpoint - 2):(midpoint + 2), ((nrow(res_sig)-4):(nrow(res_sig)))), ]
        cat(nrow(res_sig), "\n")
        goi <- res_sig$gene
                if(length(goi) > 0) {
                    counts_batch_corrected <- as.data.frame(counts_batch_corrected)
                    goi <- goi[goi %in% rownames(counts_batch_corrected)]
                    counts_filtered<- counts_batch_corrected %>% filter(rownames(counts_batch_corrected) %in% goi)

                    tcounts <- t(counts_filtered) %>% merge(metadata, ., by="row.names")
                        
                    fname=paste0(plotsDir, '/', platePrefix, "_", fThresh_name, "_", model_file, "_meta-analysis_batch_corrected_counts_Significant_Genes_Plot.pdf")
                    pdf(fname)
                    for(k in goi) {
                                geneSymbol <- grch38$symbol[grch38$ensgene == k]

                                p <- ggplot(tcounts, aes(x = Treatment, y = tcounts[,k])) +
                                    geom_point(aes(color = Colonoid_line), fill = "white", size = 2, stroke = 1, position=position_jitter(w=0.1, h=0)) + 
                                    theme_classic() +
                                    scale_color_brewer(palette="Dark2") +
                                    ggtitle(geneSymbol) +
                                    labs(x="Treatment",
                                        y="Expression(batch corrected counts)") +
                                    theme(plot.title = element_text(hjust=0.5, size = rel(1.3)))
                                print(p)
                            }
                            dev.off()    
        }
    }
}


#make gene plots with boxplot
fname <- "/wsu/home/groups/piquelab/colonoids/GMCcol/GMCcol_deep/counts/GMCcol_deep_limma_batch_corrected_counts.txt"
counts_batch_corrected <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
counts_batch_corrected <- as.data.frame(counts_batch_corrected)

metadata <- cv 
rownames(metadata) <- metadata$SampleID
metadata <- metadata %>% select(-c(SampleID))

for(f in 1:length(filter_thresh)) {
    fThresh_name <- filter_thresh_name[f]
    for(m in 1:length(models)) {
        model <- models[m]
        model_file <- model_files[m]

        fname=paste(statsDir, '/', platePrefix, "_", fThresh_name, "_", model_file,"_meta_analysis_results", ".txt", sep="")
        res <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
        res_sig <- res %>% filter(qval < 0.1) 
        res_sig <- res_sig[order(res_sig$qval),]

        ##subset genes to top5, middle 5 and last fivecd d

        midpoint <- round(nrow(res_sig) / 2)
   

        res_sig <- res_sig[c(1:5, (midpoint - 2):(midpoint + 2), ((nrow(res_sig)-4):(nrow(res_sig)))), ]
        cat(nrow(res_sig), "\n")
        goi <- res_sig$gene
                if(length(goi) > 0) {
                    counts_batch_corrected <- as.data.frame(counts_batch_corrected)
                    goi <- goi[goi %in% rownames(counts_batch_corrected)]
                    counts_filtered<- counts_batch_corrected %>% filter(rownames(counts_batch_corrected) %in% goi)

                    tcounts <- t(counts_filtered) %>% merge(metadata, ., by="row.names")
                        
                    fname=paste0(plotsDir, '/', platePrefix, "_", fThresh_name, "_", model_file, "_meta-analysis_batch_corrected_counts_Significant_Genes_Plot.pdf")
                    pdf(fname)
                    for(k in goi) {
                                geneSymbol <- grch38$symbol[grch38$ensgene == k]

                                p <- ggplot(tcounts, aes(x = Treatment, y = tcounts[,k])) +
                                    geom_boxplot(notch = TRUE, alpha = 0) +
                                    geom_point(aes(color = Colonoid_line), fill = "white", size = 2, stroke = 1, position=position_jitter(w=0.1, h=0)) + 
                                    theme_classic() +
                                    scale_color_brewer(palette="Dark2") +
                                    ggtitle(geneSymbol) +
                                    labs(x="Treatment",
                                        y="Expression(batch corrected counts)") +
                                    theme(plot.title = element_text(hjust=0.5, size = rel(1.3)))
                                print(p)
                            }
                            dev.off()    
        }
    }
}