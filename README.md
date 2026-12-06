# Bulk RNA-seq Analysis of Colorectal Cancer Using TCGA-COAD Data

## Project Overview

This project investigates gene expression differences between colorectal adenocarcinoma (COAD) tumour tissues and normal colon tissues using publicly available RNA-sequencing data from The Cancer Genome Atlas (TCGA).

The analysis uses matched tumour and normal samples from 38 patients to identify differentially expressed genes and explore the biological processes associated with these expression changes.

The project applies bioinformatics tools and statistical methods, including Python, R, DESeq2 and Gene Ontology enrichment analysis.

## Research Question

Which genes are differentially expressed between colorectal adenocarcinoma tumour tissues and matched normal colon tissues?

## Project Objectives

1. To retrieve and prepare publicly available TCGA-COAD RNA-sequencing data.
2. To identify differentially expressed genes between tumour and normal tissues using DESeq2.
3. To identify biological processes associated with upregulated and downregulated genes using Gene Ontology enrichment analysis.
4. To visualize and interpret the gene expression patterns and enriched biological processes.

## Dataset and Sample Selection

### Data Source

The RNA-sequencing data used in this project were obtained from The Cancer Genome Atlas (TCGA) through the Genomic Data Commons (GDC) Data Portal.

- **Cancer type:** Colon adenocarcinoma (TCGA-COAD)
- **Data type:** Bulk RNA-sequencing gene expression data
- **Quantification:** STAR gene counts
- **Sample types:** Primary tumour and solid tissue normal

### Sample Selection

A total of 38 patients with one primary tumour sample and one matched normal tissue sample were selected for the analysis.

The final dataset consisted of:

| Sample type | Number of samples |
|---|---:|
| Primary tumour | 38 |
| Solid tissue normal | 38 |
| **Total** | **76** |

Matched samples were used to account for patient-level differences during differential gene expression analysis.

## Tools and Analysis Workflow

The analysis was conducted using Python and R.

### Data Retrieval and Preparation - Python

Python was used to:
- Retrieve TCGA-COAD RNA-sequencing data through the GDC API.
- Select 38 matched tumour-normal patient pairs.
- Download and process STAR gene count files.
- Construct the gene expression count matrix and sample metadata.
- Perform preliminary quality assessment and visualization.

Main Python libraries included:
- pandas
- NumPy
- Matplotlib
- requests

### Differential Expression Analysis - R

R was used to:
- Import the prepared gene count matrix and sample metadata.
- Perform differential gene expression analysis using DESeq2.
- Account for patient matching using the design formula `~ patient_id + condition`.
- Annotate genes using `org.Hs.eg.db`.
- Generate a volcano plot and principal component analysis (PCA).

Main R packages included:
- DESeq2 - differential gene expression analysis.
- org.Hs.eg.db - human gene annotation.
- ggplot2 - data visualization.
- clusterProfiler - Gene Ontology enrichment analysis.
- enrichplot - visualization of enrichment results.
- GO.db - Gene Ontology database information.

### Functional Enrichment Analysis

Gene Ontology Biological Process (GO BP) enrichment analysis was performed using clusterProfiler to investigate biological processes associated with upregulated and downregulated genes.

### Visualization

The analysis generated:
- Library size distribution plot
- PCA plot
- Volcano plot
- GO Biological Process enrichment dot plots

## Results and Key Findings

### Differential Gene Expression

Differential expression analysis using DESeq2 identified 18,849 significantly differentially expressed genes at an adjusted p-value threshold of 0.05.

The results were classified as:

| Category | Number of genes |
|---|---:|
| Upregulated | 9,080 |
| Downregulated | 9,769 |
| Total significant genes | 18,849 |

### Functional Enrichment Analysis

Gene Ontology Biological Process enrichment analysis revealed different biological patterns among upregulated and downregulated genes.

**Upregulated genes**

Enriched biological processes included:
- Ribonucleoprotein complex biogenesis
- Ribosome biogenesis
- rRNA processing
- DNA replication
- Chromosome segregation

These findings point to increased activity in processes associated with ribosome production, protein synthesis and cell proliferation.

**Downregulated genes**

Enriched biological processes included:
- Regulation of membrane potential
- Synaptic signalling
- Muscle system processes
- Muscle contraction
- Immune-associated processes

These findings indicate changes in several biological processes, although bulk RNA-seq results may also reflect differences in the cellular composition of tumour and normal tissues.

## Data Visualization

### Sample Quality Assessment

![Library Size Distribution](results/library_sizes.png)

### Principal Component Analysis

PCA was used to examine variation in gene expression across tumour and normal samples.

![PCA Plot](results/PCA_plot.png)

### Differential Gene Expression

![Volcano Plot](results/volcano_plot.png)

### Gene Ontology Enrichment

**Upregulated genes**

![GO enrichment of upregulated genes](results/GO_BP_upregulated_dotplot.png)

**Downregulated genes**

![GO enrichment of downregulated genes](results/GO_BP_downregulated_dotplot.png)

## Study Limitations

- The analysis used publicly available TCGA-COAD data and was limited to the available matched tumour-normal samples.
- Bulk RNA-sequencing measures gene expression across mixed cell populations and cannot independently distinguish changes within tumour cells from changes in tissue cellular composition.
- Differential expression and enrichment results indicate statistical associations and require further biological validation.
- Gene Ontology enrichment depends on available gene annotations and database coverage.

## Reproducibility

The analysis was conducted using Python and R.

- Python was used for data retrieval, processing and preliminary quality assessment.
- R was used for differential expression analysis and functional enrichment.
- R package and software versions are documented in `sessionInfo.txt`.

The analysis scripts and notebooks are available in the `scripts/` directory.

## Data Availability

The TCGA-COAD RNA-sequencing data are publicly available through the [Genomic Data Commons (GDC) Data Portal](https://portal.gdc.cancer.gov/).

## Author

Lilian Nakakaawa
Msc. Molecular biology and biotechnology
Bugema University


