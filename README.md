# RNA-seq-Differential-Gene-Expression-DESeq2-data-airway
This project demonstrates an RNA-seq differential gene expression analysis using the Bioconductor DESeq2 package.  The airway dataset was used to identify genes that are differentially expressed between dexamethasone-treated and untreated airway smooth muscle cells.
# Packages used (DESeq2, airway, edgeR,tidyverse, dplyr, ggplot2,GEOquery, pheatmap)
# Work flow Load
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






## MA Plot

<img width="800" height="600" alt="MA_plot" src="https://github.com/user-attachments/assets/9f2ac40a-7946-4b28-8879-12ccfdfbdc57" />

# Volcano Plot
<img width="2400" height="2100" alt="volcano_plot" src="https://github.com/user-attachments/assets/3223327b-d9c3-48a0-86ca-50b725facfa5" />

# PCA
<img width="630" height="502" alt="PCA plot" src="https://github.com/user-attachments/assets/9e38738c-5fa4-4ef2-a8e1-0dae67fa9f85" />

# Heat map
<img width="655" height="515" alt="Heat map" src="https://github.com/user-attachments/assets/9a016f7f-7277-41f1-8170-4d26109213d4" />

In this project, I analyzed the study “RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells” (Himes et al., 2014), which investigated transcriptional changes following dexamethasone treatment in human airway smooth muscle cells.

The original study identified 316 differentially expressed genes (DEGs) using the Cufflinks/Cuffdiff pipeline. I reanalyzed the dataset using a modern count-based edgeR workflow, applying a Negative Binomial GLM with the Quasi-Likelihood F-test (glmQLFTest).

Using stringent filtering criteria (FDR < 0.05 and |log2FC| > 1.5), my analysis identified 310 significant DEGs, showing strong agreement with the published findings despite using a different statistical approach.

PCA plot-The samples cluster nicely by their experimental condition. Because the groups separate so distinctly along PC1, then it can confidently proceed with differential gene expression analysis knowing that the statistical signals are true biological differences driven by the treatment.

Heat map-This plot confirms that the experimental replicates are highly reproducible. It perfectly mirrors the clean separation as in PCA plot: the 8 samples break down beautifully into two balanced groups of 4 (matching Treated vs. Untreated design matrix), proving that the experimental condition is the dominant driver of variance in the data.


I generated a volcano plot to visualize genome-wide expression changes, highlighting genes based on both:
 Grey Dots (NS - Non-Significant): These genes lie below the horizontal threshold line. Their changes are not statistically reliable, regardless of how far left or right they are.
 Blue Dots : These genes pass the statistical significance threshold (above the horizontal line), but their actual expression changes are quite small (they fall between the two vertical lines).
 Red Dots : These are biologically interesting genes. They pass both thresholds: they are highly statistically significant (high up) and have a large change in expression (far to the left or right).

MA Plot-While the Volcano plot focuses heavily on significance vs. fold-change, the MA plot helps to see the relationship between a gene's expression change and its overall abundance (how highly expressed it is).Black Dots (NotSig): These genes show no statistically significant difference between the treated and untreated states. They form the dense horizontal cloud centered around 0.
Red Dots (Up): These genes are significantly up-regulated due to the treatment.Blue Dots (Down): These genes are significantly down-regulated due to the treatment.The red and blue dots that are further to the right (higher CPM) are often the most robust biological targets because they are highly expressed and significantly changed, making them easier to validate experimentally.

