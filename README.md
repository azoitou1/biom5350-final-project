# Final Project Description

The goal of this project is to test whether co-essentiality, the correlation of genes’ CRISPR dependency profiles across DepMap cancer cell lines, recovers a single well-annotated metabolic pathway, de novo pyrimidine synthesis, and to use it to prioritize genes with a previously unrecognized functional association with that pathway. Co-essentiality is treated as a hypothesis-generating tool: the output is a ranked, evidence-annotated list of candidate genes and a proposed experiment to test the top candidate, not an assignment of function.

# Data to download:
Data are provided in the CoCalc P00_Final_Project_Data folder but can also be downloaded from the Depmap website (https://depmap.org/portal/data_page/?tab=currentRelease) as follows:

CRISPRGeneEffect.csv (CRISPR Screen tab)

Model.csv (Model, Conditions, and Mapping tab)

**Note:** The files need to be in the folder that the code is in but if they are at a different folder, the location can be specified after --effect and after --model.

# Pipeline Usage
**R version:** R version 4.4.2 (2024-10-31)

**Required packages to install in R:** install.packages(c("data.table", "irlba", "pheatmap"))   

There are 3 R scripts in the pipeline to complete 3 steps of analysis resulting in a Pearson correlation plot of genes in the pyrimidine pathway, downstream nucleotide genes and candidate genes that are not part of the pathway but correlate with the genes in it (the main output figure). To run the pipeline follow the commands below in the terminal:

Rscript step1_coherence_test.R --effect CRISPRGeneEffect.csv --model Model.csv

Rscript step2_module_expansion.R --effect CRISPRGeneEffect.csv --model Model.csv

Rscript step3_heatmaps.R --effect CRISPRGeneEffect.csv --model Model.csv --step2 step2_results --k 0 5

# Pipeline Description
**Step 1 (step1_coherence_test.R):**
Tests whether the core pyrimidine genes (CAD, DHODH, UMPS) have more similar dependency profiles than random gene sets, after removing lineage effects and other confounding factors (like cell-line dependent effects of dependence on OXPHOS or growth rate by removing principal components). It's repeated with 0, 3, 5 and 10 components removed so we can see how much the result depends on the correction.
Main output: coherence_summary.csv, with the observed mean correlation, the random-set distribution and an empirical p-value for each k (number of principal components removed).

**Step 2 (step2_module_expansion.R):**
Correlates every gene with the core genes' average profile and keeps genes that are strongly and significantly correlated and among the top 20 neighbours of at least two core genes. Kept genes are labelled as known pathway (downstream nucleotide pathways, salvage, core), positive control (CoQ genes) or candidate, and checked for consistency across correction settings.
Main output: shortlist_across_k.csv, a ranked list of co-dependent genes; candidates that pass at every corrected k are the strongest (k of 0,3,5,10 are displayed).

**Step 3 (step3_heatmaps.R):**
Draws clustered correlation heatmaps (average linkage on 1 − r) of the core and extended pathway genes, then of the same genes plus the top step 2 candidates. Where each candidate sits in the tree shows whether it groups with the core enzymes or with DHODH's mitochondrial (CoQ) side.
Main output: heatmap1_pathway_k*.png/.pdf and heatmap2_with_candidates_k*.png/.pdf, with the matching correlation tables.

**Step 4: PRISM drug check**
This is not a coding part. For the top candidate genes, I used the DepMap portal and plotted the genes CRISPR effects and the PRISM drug screen AUC for drugs that target the de novo pyrimidine pathway (brequinar, teriflunomide, fluorouracil). This acted as a validation step along with literature search to potentially explain if a functional link is possible.

**common.R:** holds the functions that all three steps share, so every step loads and processes the DepMap data in exactly the same way. It reads the command-line options and the two DepMap files, and cleans the data: removing genes and cell lines with many missing values, filling the remaining gaps, and dropping low-variance genes. It also removes the confounders by subtracting lineage means and the top principal components. It is not run on each own.
