#Analysis differential gene expression for data set GSE52778

# script to get data from airway package

#load packages

library(airway)
library(dplyr)
library(tidyverse)
library(GEOquery)
library(tidyverse)


data(airway)
airway

sample_info <- as.data.frame(colData(airway))
sample_info <- sample_info[,c(2,3)]
sample_info$dex <- gsub('trt', 'treated', sample_info$dex)
sample_info$dex <- gsub('untrt', 'untreated', sample_info$dex)
names(sample_info) <- c('cellLine', 'dexamethasone')
write.table(sample_info, file = "sample_info.csv", sep = ',', col.names = T, row.names = T, quote = F)

countsData <- assay(airway)
write.table(countsData, file = "counts_data.csv", sep = ',', col.names = T, row.names = T, quote = F)

# Step 1: preparing count data ----------------

# read in counts data
countTable <- read.csv('counts_data.csv')
head(countTable)


# read in sample info
sampleData <- read.csv('sample_info.csv')
head(sampleData)

# making sure the row names in sampleData matches to column names in counts_data
all(colnames(countTable) %in% rownames(sampleData))

# are they in the same order?
all(colnames(countTable) == rownames(sampleData))


#Define sample groups
treatment<-factor (sampleData$dexamethasone)
treatment
pairs<-factor(sampleData$cellLine)
pairs


#Filter low counts
library(edgeR)
meanLog2CPM <- rowMeans(log2(cpm(countTable) + 1))
sum(meanLog2CPM <= 1)

#Histogram
hist(meanLog2CPM)

#save histogram before filtering
ggsave(file="Histogram-GSE52778-Before filtering.pdf",width = 10, height = 8)

#keep log2cpm values greater than 1 for downstream analysis
countsTable <- countTable[meanLog2CPM > 1, ]
dim(countsTable)

#Check distribution
library(DESeq2)
dds <- DESeqDataSetFromMatrix(
  countData = countsTable,
  design = ~ treatment + pairs,
  colData = data.frame(
    treatment = treatment,
    pairs = pairs
  ))
normCounts <- rlog(dds)

#Histogram (To see negative binomial distribution)
hist(assay(normCounts), main = "GSE52778")
ggsave(file="Histogram-GSE52778-Negative Binomial.pdf",width = 10, height = 8)


#Heatmap (to visualize the correlations between samples)
library(pheatmap)
sampleDist <- cor(assay(normCounts), method = "spearman")
p<-pheatmap(sampleDist, clustering_distance_rows = as.dist(1 - sampleDist),
         clustering_distance_cols = as.dist(1 - sampleDist))

#PCA
library(DESeq2)
pcaPlot <- plotPCA(normCounts, intgroup = c("treatment"))
pcaPlot

#Prepare count data for analysis
dge <- DGEList(countsTable)

#Calculate normalization factors
dge <- calcNormFactors(dge)

#Define design matrix
designDF <- data.frame(Treatment = treatment, Pair = pairs)
design <- model.matrix(~ 0 + Treatment + Pair, data = designDF) 
design


#Fit GLM
dge <- estimateDisp(dge, design, robust = TRUE)
fit <- glmQLFit(dge, design, robust = TRUE)
fit

#Define contrast matrix
contrastMat <- makeContrasts(TreatmentVscontrol = Treatmenttreated - Treatmentuntreated,
                             levels = design)


#Statistical testing
qlfRes <- glmQLFTest(fit, contrast = contrastMat)
topRes <- topTags(qlfRes, n = nrow(fit$counts))
topRes <- subset(topRes$table, abs(logFC) > 1.5 & FDR < 0.05)
print(head(topRes))
print(nrow(topRes))

# Generate the MA plot using the full test results object

plotMD(qlfRes, status = decideTests(qlfRes, p.value = 0.05, lfc = 1.5), main = "Treated vs Untreated")

#save MA plot

png("MA_plot.png", width = 800, height = 600, res = 150)
plotMD(qlfRes, status = decideTests(qlfRes, p.value = 0.05, lfc = 1.5), main = "Treated vs Untreated")
dev.off()



#load package to draw volcano plot
library(EnhancedVolcano)

# Extract ALL genes without filtering them first
allResults <- topTags(qlfRes, n = nrow(fit$counts))$table

vol_plot<-EnhancedVolcano(allResults,
                lab = rownames(allResults),
                x = 'logFC',
                y = 'PValue', 
                pCutoff = 0.05,
                FCcutoff = 1.5,
                pointSize = 0.5,
                labSize = 1.0,
                title = 'Treated vs Untreated',
                subtitle = 'Volcano Plot',
                legendPosition = 'right')

print(vol_plot)

#save volcano plot
ggsave("Volcano_plot.png", plot = vol_plot, width = 8, height = 7, dpi = 300)


#save results
library(openxlsx)

# Save DEG results as Excel file
write.xlsx(topRes, 
           file = "Glucocorticoid_DEG_results.xlsx ",
           rowNames = TRUE)


#To find out gene IDs

library(biomaRt)

mart <- useEnsembl("genes", dataset = "hsapiens_gene_ensembl")

geneInfo <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = rownames(topRes),
  mart = mart
)

#save in excel

library(openxlsx)
write.xlsx(geneInfo,
           "Gene_Annotation.xlsx",
           rowNames = FALSE)

#Merge the annotation with topRes table:

library(dplyr)

topRes_df <- data.frame(
  ensembl_gene_id = rownames(topRes),
  topRes
)

topRes_annotated <- left_join(topRes_df,
                              geneInfo,
                              by = "ensembl_gene_id")

#save as csv file
write.csv(topRes_annotated,
          "Annotated_DEGs.csv",
          row.names = FALSE)

#save as excel file
write.xlsx(topRes_annotated,
           "Annotated_DEGs.xlsx",
           rowNames = FALSE)









