#!/usr/bin/env Rscript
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
rownames(cts) <- cts$GENEID
cts <- cts[,2:ncol(cts)]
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
#keep this for later use since sampleData gets changed in the stage wise analysis of the alternative transcripts
colnames(sampleData) <- colnames(sample_sheet)
dge <- DGEList(counts = cts, group = group)
expDesign <- model.matrix(~0+group, data = dge$samples)
colnames(expDesign) <- levels(dge$samples$group)
cmpOffset <- 2
keep <- rowSums(cpm(round(cts, digit = 0))>cmpOffset) >= 2
dge <- DGEList(cts[keep,])
colnames(dge) <- rownames(expDesign)
dge <- calcNormFactors(dge)
voomObj <- voom(dge, expDesign, plot=T)
fit <- lmFit(voomObj, expDesign)
contrast.matrix <- makeContrasts(nod-irt, nod-mrt, irt-mrt, levels = expDesign)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
saveRDS(fit2, "de_model_fit.RDS")
de <- decideTests(fit2)
ven <- vennCounts(de)
png("de_mds_plot.png")
plotMDS(dge)
title("Clustering of Expression Profiles")
dev.off()
png("de_results_venn_diagram.png")
vennDiagram(ven)
title("Summary of Differentially Expressed Genes")
dev.off()
png("de_volcano.png")
volcanoplot(fit2, coef = 2)
title("Log2 Fold Change vs. -log10 Pvalues")
dev.off()

write.csv(dge$counts, file = "de_filtered_counts.csv")
write.csv(dge$samples, file = "de_sample_info.csv")
write.csv(fit2$coefficients, file = "de_coefficients.csv")
write.csv(de, file = "de_results.csv")
write.csv(summary.TestResults(de), file = "de_summary.csv")


#stage wise analysis

nGenes <- nrow(dge)
tableF <- topTableF(fit2, number = nGenes, sort.by = "none")
pScreen <- tableF$P.Value
names(pScreen) = rownames(tableF)
pConf <- sapply(1:3, function(i) topTable(fit2, coef = i, number = nGenes, sort.by = "none")$P.Value)
dimnames(pConf) <- list(rownames(fit2), c("n-i", "n-m", "i-m"))
stageRObj <- stageR(pScreen = pScreen, pConfirmation = pConf, pScreenAdjusted = F)
stageRObj <- stageWiseAdjustment(object = stageRObj, method = "none", alpha = 0.1)
padjde <- getAdjustedPValues(stageRObj, order = T, onlySignificantGenes = T)
res <- getResults(stageRObj)

write.csv(padjde, "de_adjusted_pvalues.csv")
write.csv(res, "de_adjusted_results.csv")

