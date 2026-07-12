# RNA-seq-Differential-Gene-Expression-DESeq2-data-airway-
This project demonstrates an RNA-seq differential gene expression analysis using the Bioconductor DESeq2 package.  The airway dataset was used to identify genes that are differentially expressed between dexamethasone-treated and untreated airway smooth muscle cells.
# Packages used (DESeq2, airway, edgeR,tidyverse, dplyr, ggplot2,GEOquery, pheatmap)
# WorkflowLoad
RNA-seq count data

↓

Create DESeqDataSet

↓

Filter low-count genes

↓

Normalize counts

↓

Run DESeq2

↓

Identify Differentially Expressed Genes

↓

Visualize results

• MA Plot
• Volcano Plot
• PCA
• Heatmap


RNA-seq-Differential-Gene-Expression/
│
├── README.md
├── data/
│   ├── sample_info.csv
│   └── counts_data.csv
│
├── scripts/
│   ├── R script
│
├── results/
│   ├── DEGs.csv
│   ├── MA_plot.png
│   ├── Volcano_plot.png
│   ├── PCA_plot.png
│   ├── Heatmap.png
│   └── Differential_Gene_Expression_Report.pdf
│
└── figures/
    └── workflow.png







## MA Plot

<img width="800" height="600" alt="MA_plot" src="https://github.com/user-attachments/assets/9f2ac40a-7946-4b28-8879-12ccfdfbdc57" />

# Volcano Plot
<img width="2400" height="2100" alt="volcano_plot" src="https://github.com/user-attachments/assets/3223327b-d9c3-48a0-86ca-50b725facfa5" />

# Heat map
