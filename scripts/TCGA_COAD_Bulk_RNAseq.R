#PROJECT 1: TCGA-COAD BULK RNA-SEQ ANALYSIS

# Research question:
# Which genes are differentially expressed between colorectal adenocarcinoma and normal colon tissue?

# Dataset: TCGA-COAD
# Samples: 38 matched tumour-normal pairs
# Check the current working directory
getwd()
# check contents of the current working directory
list.files()
setwd("C:/Users/DELL/OneDrive/Documents/Cancer_Drug_AI_Discovery/Project_1_TCGA_COAD_Bulk_RNAseq")
getwd()
# check project files
list.files()
# import the data
# import the raw gene count matrix
counts <- read.csv("tcga_coad_counts.csv", row.names = 1, check.names = FALSE)

# import the sample metadata
coldata <- read.csv("tcga_coad_metadata.csv", row.names = 1, check.names = FALSE)

# check dimensions of both datasets
dim(counts)
dim(coldata)
head(counts[, 1:5])
head(coldata)

# check sample name matching
all(rownames(coldata)==colMeans(counts))

# Arrange metadata rows in the same order as count matrix columns
coldata<- coldata[colnames(counts),]
all(rownames(coldata)==colMeans(counts))

#  INVESTIGATE SAMPLE NAME MISMATCH

# Check the number of sample names
length(colnames(counts))
length(rownames(coldata))

# Check whether any count-matrix sample names are missing in metadata
setdiff(colnames(counts), rownames(coldata))

# Check whether any metadata sample names are missing in counts
setdiff(rownames(coldata), colnames(counts))

# Display the first five names from each dataset
head(colnames(counts), 5)
head(rownames(coldata), 5)

# Identify positions where sample names differ
which(rownames(coldata) != colnames(counts))

identical(rownames(coldata), colnames(counts))

# Prepare sample information
# convert patient IDs into factors
coldata$patient_id <- factor(coldata$patient_id)

# Define tissue condition and set normal tissue as reference
coldata$condition <- factor(
  coldata$sample_type,
  levels = c("Solid Tissue Normal", "Primary Tumor")
)
#  VERIFY SAMPLE GROUPS

# Count the samples in each tissue group
table(coldata$condition)

# Count the number of unique patients
length(unique(coldata$patient_id))

# Check the patient and tissue combinations
table(coldata$patient_id, coldata$condition)

library(DESeq2)

# Create the DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts)),
  colData = coldata,
  design = ~ patient_id + condition
)
dim(dds)

#  VARIANCE STABILIZING TRANSFORMATION
vsd <- vst(dds, blind = TRUE)

# Check the transformed dataset
assay(vsd)[1:5, 1:5]

#  PRINCIPAL COMPONENT ANALYSIS (PCA)
plotPCA(vsd, intgroup = "condition")

#  DIFFERENTIAL GENE EXPRESSION ANALYSIS
dds <- DESeq(dds)
dds

# Extract differential expression results
res <- results(
  dds,
  contrast = c("condition", "Primary Tumor", "Solid Tissue Normal")
)

# Summarise the results
summary(res)

# 13. APPLY THE SIGNIFICANCE THRESHOLD

res <- results(
  dds,
  contrast = c("condition", "Primary Tumor", "Solid Tissue Normal"),
  alpha = 0.05
)
# Summarise results using the 0.05 threshold
summary(res)

# Convert results into a data frame
res_df <- as.data.frame(res)

# Keep genes with adjusted p-value below 0.05
sig_genes <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]

# Count significant genes
nrow(sig_genes)

# 15. SEPARATE UPREGULATED AND DOWNREGULATED GENES

# Genes with increased expression in tumour
upregulated <- sig_genes[sig_genes$log2FoldChange > 0, ]

# Genes with decreased expression in tumour
downregulated <- sig_genes[sig_genes$log2FoldChange < 0, ]

# Count genes in each group
nrow(upregulated)
nrow(downregulated)

# 16. RANK DIFFERENTIALLY EXPRESSED GENES

# Rank significant genes by adjusted p-value
sig_genes <- sig_genes[order(sig_genes$padj), ]

# Display the top 10 genes
head(sig_genes, 10)

# ============================================================
# 17. SAVE DIFFERENTIAL EXPRESSION RESULTS
# ============================================================

write.csv(
  res_df,
  "DEG_all_genes.csv",
  row.names = TRUE
)

write.csv(
  sig_genes,
  "DEG_significant_genes.csv",
  row.names = TRUE
)

write.csv(
  upregulated,
  "DEG_upregulated.csv",
  row.names = TRUE
)

write.csv(
  downregulated,
  "DEG_downregulated.csv",
  row.names = TRUE
)
# LOAD HUMAN GENE ANNOTATION DATABASE

if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  BiocManager::install("org.Hs.eg.db")
}

library(org.Hs.eg.db)
library(AnnotationDbi)

# Remove Ensembl version numbers
ensembl_ids <- sub("\\..*", "", rownames(res_df))

# Inspect the first five IDs
head(ensembl_ids)

# Retrieve human gene symbols
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
n

library(org.Hs.eg.db)
library(AnnotationDbi)

head(ensembl_ids)

# Remove version numbers from Ensembl gene IDs
ensembl_ids <- sub("\\..*", "", rownames(res_df))
head(ensembl_ids)

# Retrieve gene symbols from the human annotation database
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
head(gene_symbols)

# 19. ADD GENE SYMBOLS TO DIFFERENTIAL EXPRESSION RESULTS
res_df$gene_symbol <- gene_symbols

# Move gene symbols to the first column
res_df <- res_df[, c("gene_symbol", setdiff(names(res_df), "gene_symbol"))]

# Inspect the annotated results
head(res_df)

# 20. UPDATE ANNOTATED DIFFERENTIALLY EXPRESSED GENES
# Recreate significant genes using the adjusted p-value threshold
sig_genes <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]

# Separate upregulated and downregulated genes
upregulated <- sig_genes[sig_genes$log2FoldChange > 0, ]
downregulated <- sig_genes[sig_genes$log2FoldChange < 0, ]

# Confirm the numbers
nrow(sig_genes)
nrow(upregulated)
nrow(downregulated)

# 21. EXPORT ANNOTATED RESULTS

write.csv(res_df, "DEG_all_genes_annotated.csv", row.names = TRUE)
write.csv(sig_genes, "DEG_significant_annotated.csv", row.names = TRUE)
write.csv(upregulated, "DEG_upregulated_annotated.csv", row.names = TRUE)
write.csv(downregulated, "DEG_downregulated_annotated.csv", row.names = TRUE)

# 22. VOLCANO PLOT
# Create a significance category for each gene
res_df$significance <- "Not significant"

res_df$significance[
  !is.na(res_df$padj) & res_df$padj < 0.05 &
    res_df$log2FoldChange > 0
] <- "Upregulated"

res_df$significance[
  !is.na(res_df$padj) & res_df$padj < 0.05 &
    res_df$log2FoldChange < 0
] <- "Downregulated"

library(ggplot2)

# Draw the volcano plot
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj),
                   color = significance)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Not significant" = "grey"
  )) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Differential Gene Expression in Colorectal Cancer",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Gene category"
  ) +
  theme_minimal()

# ============================================================
# 23. SAVE VOLCANO PLOT
# ============================================================

volcano_plot <- ggplot(
  res_df,
  aes(x = log2FoldChange, y = -log10(padj),
      color = significance)
) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Not significant" = "grey"
  )) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Differential Gene Expression in Colorectal Cancer",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Gene category"
  ) +
  theme_minimal()

ggsave(
  "volcano_plot.png",
  plot = volcano_plot,
  width = 9,
  height = 7,
  dpi = 300
)
