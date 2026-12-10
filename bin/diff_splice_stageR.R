#!/usr/bin/env Rscript
library(dplyr)
library(stageR)
library(edgeR)
library(DEXSeq)

source("../../../bin/utils.R")
args <- commandArgs(trailingOnly = T)

#arg1: counts file
#arg2: anno
#arg3: sample_sheet
#arg4: acronym_list

#file_path <- file_path_as_absolute(args[1])
file_path <- args[1]
sample_sheet_path <- args[3]
sample_sheet <- read.csv(sample_sheet_path)
cts <- read.delim(file_path)
rownames(cts) <- cts$TXNAME
cts <- cts[,3:ncol(cts)]
cols <- colnames(cts)

group <- c()
n <- c()
samp <- c()
for (i in 1:length(cols)) {
    colsp <- strsplit(cols[i], "[.]")[[1]][1]
    for (j in 1:nrow(sample_sheet)) {
        if (colsp == sample_sheet$sample[j]) {
            group[i] <- trimws(sample_sheet$treatment[j])
            n[i] <- trimws(sample_sheet$group[j])
	        samp[i] <- trimws(sample_sheet$sample[j])
        }
    }
}

allData <- c(samp, n, group)
sampleData <- data.frame(matrix(allData, ncol = ncol(sample_sheet), nrow(sample_sheet))) 
# keep this for later use since sampleData gets changed in the stage wise analysis of the alternative transcripts
colnames(sampleData) <- colnames(sample_sheet)

# dge <- DGEList(counts = cts, group = group)
# expDesign <- model.matrix(~0+group, data = dge$samples)
# colnames(expDesign) <- levels(dge$samples$group)
# cmpOffset <- 2
# keep <- rowSums(cpm(round(cts, digit = 0))>cmpOffset) >= 2
# dge <- DGEList(cts[keep,])
# colnames(dge) <- rownames(expDesign)
# dge <- calcNormFactors(dge)
# voomObj <- voom(dge, expDesign, plot=T)
# fit <- lmFit(voomObj, expDesign)
# contrast.matrix <- makeContrasts(nod-irt, nod-mrt, irt-mrt, levels = expDesign)
# fit2 <- contrasts.fit(fit, contrast.matrix)
# fit2 <- eBayes(fit2)
# dtu <- decideTests(fit2)
# ven <- vennCounts(dtu)
# png("dtu_results_venn_diagram.png")
# vennDiagram(ven)
# title("Summary of Differential Transcript Usage")
# dev.off()
# png("dtu_volcano.png")
# volcanoplot(fit2, coef = 2)
# title("Log2 Fold Change vs. -log10 Pvalues")
# dev.off()
#
# write.csv(dge$counts, file = "dtu_filtered_counts.csv")
# write.csv(dge$samples, file = "dtu_sample_info.csv")
# write.csv(fit2$coefficients, file = "dtu_coefficients.csv")
# write.csv(dtu, file = "dtu_results.csv")
# write.csv(summary.TestResults(dtu), file = "dtu_summary.csv")
#
#
# # stage wise analysis
#
# nGenes <- nrow(dge)
# tableF <- topTableF(fit2, number = nGenes, sort.by = "none")
# pScreen <- tableF$P.Value
# names(pScreen) = rownames(tableF)
# pConf <- sapply(1:3, function(i) topTable(fit2, coef = i, number = nGenes, sort.by = "none")$P.Value)
# dimnames(pConf) <- list(rownames(fit2), c("n-i", "n-m", "i-m"))
# stageRObj <- stageR(pScreen = pScreen, pConfirmation = pConf, pScreenAdjusted = F)
# stageRObj <- stageWiseAdjustment(object = stageRObj, method = "none", alpha = 0.05)
# padjdtu <- getAdjustedPValues(stageRObj, order = T, onlySignificantGenes = T)
# res <- getResults(stageRObj)
#
# write.csv(padjdtu, "dtu_adjusted_pvalues.csv")
# write.csv(res, "dtu_adjusted_results.csv")


# differential exon expression ----

cts <- read.delim(args[1])

rownames(cts) <- cts$TXNAME

tx2gene <- cts[,1:2]
colnames(tx2gene) <- c("transcript", "gene")
tcts <- cts[,3:ncol(cts)]
tx2dist <- table(table(tx2gene$gene))
write.csv(tx2dist, "taxa_to_gene_distribution.csv")
rownames(sampleData) <- sampleData[,1]
sampleData <- sampleData[,2:3]
# this is the same as cts$GENEID
cmpOffset <- 2
keep <- rowSums(cpm(round(tcts[,3:ncol(tcts)], digit = 0))>cmpOffset) >=2
tcts <- tcts[keep,]
geneForEachTx <- tx2gene[match(rownames(tcts), tx2gene[,1]),2]
dxd <- DEXSeqDataSet(countData = round(tcts, digit = 0),
                     sampleData = sampleData,
                     design = ~ sample + exon + group + treatment:exon,
                     featureID = rownames(tcts),
                     groupID = as.character(geneForEachTx)
)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd)
dxd <- testForDEU(dxd, reducedModel = ~ sample + exon + group)
dxd <- estimateExonFoldChanges(dxd, fitExpToVar = "treatment")
saveRDS(dxd, "dex_dataset.RDS")
dxr <- DEXSeqResults(dxd)
saveRDS(dxr, "dex_results.RDS")
qvalDxr <- perGeneQValue(dxr)

dxrdf <- data.frame(matrix(NA, nrow = nrow(dxr), ncol = 1))
columns <- c("empty")
count <- 1
for(i in 1:ncol(dxr)) {
    if(colnames(dxr)[i] != "genomicData" && all(colnames(dxr)[i] != columns)) {
        dxrdf[,count] <- dxr[,i]
        columns[count] <- colnames(dxr)[i]
        count <- count + 1
    } else {
        next
    }
}

colnames(dxrdf) <- columns


write.csv(dxrdf, "dex_results.csv")
write.csv(qvalDxr, "dex_qvals.csv")

# stage wise analysis

pConf <- matrix(dxr$pvalue, ncol = 1)
dimnames(pConf) <- list(c(dxr$featureID), c("transcript"))
pScreen <- qvalDxr
genesub <- rep(NA, length(tx2gene$gene))
n <- 0
for(gene in tx2gene$gene) {
    n <- n + 1
    genesub[n] <- gsub(" ", "", gene)
}
tx2gene$gene <- genesub
stageRTxObj <- stageRTx(pScreen = pScreen,
                        pConfirmation = pConf,
                        pScreenAdjusted = T,
                        tx2gene = tx2gene
                        )
stageRTxObj <- stageWiseAdjustment(object = stageRTxObj, method = "dtu", alpha = 0.05, allowNA = T)
padj <- getAdjustedPValues(stageRTxObj, order = T, onlySignificantGenes = T)
write.csv(padj, "dex_adjusted_pval.csv")

#re-import counts to reset first two columns
cts <- read.delim(file_path)

nod <- sampleData[sampleData$treatment == "nod",]
irt <- sampleData[sampleData$treatment == "irt",]
mrt <- sampleData[sampleData$treatment == "mrt",]

nodidx <- getColIdx(cts, nod)
irtidx <- getColIdx(cts, irt)
mrtidx <- getColIdx(cts, mrt)

nodsub <- createSubsetCts(cts, nodidx)
irtsub <- createSubsetCts(cts, irtidx)
mrtsub <- createSubsetCts(cts, mrtidx)

isoprop <- isoformProp3(cts, padj)
head(isoprop)
write.csv(isoprop, "dex_isoform_proportions.csv")
isopropnod <- isoformProp3(nodsub, padj)
head(isopropnod)
write.csv(isopropnod, "dex_isoform_proportions_nod.csv")
isopropirt <- isoformProp3(irtsub, padj)
head(isopropirt)
write.csv(isopropirt, "dex_isoform_proportions_irt.csv")
isopropmrt <- isoformProp3(mrtsub, padj)
head(isopropmrt)
write.csv(isopropmrt, "dex_isoform_proportions_mrt.csv")

altcolnames <- c("start", "end", "parent_transcript", "alternative_transcripts", "acronym", "strand")
altsplice <- data.frame(matrix(NA, nrow = 1, ncol = 6))
colnames(altsplice) <- altcolnames
count <- 0

for(gene in unique(padj$geneID)) {
    count <- count + 1
    altsplice[count,] <- plotIsoform(strsplit(gene, ";")[[1]][2], annotation = args[2] , exon_marker = F, acronym_list = args[4], suppress_plot = T)
}

write.csv(altsplice, "dex_altsplice.csv")

