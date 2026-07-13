# Cancer Hallmark and Metabolic Pathways in Cancer

***Topic02_Team05***

The following README contains explanations and instructions for the bioinformatics project *Cancer Hallmark and Metabolic Pathways in Cancer* of the summer term 2026.

Further information about the module and the original project guidelines is available here:

- [Data Analysis 2026 module](https://github.com/datascience-mobi-2026)
- [Project overview and guidelines](https://github.com/datascience-mobi-2026/Topic02-CancerMetabolics)

## Contents

- [Introduction](#introduction)
- [Project overview](#project-overview)
- [Results](#results)
- [Repository structure](#repository-structure)
- [Instructions](#instructions)
- [Usage of AI](#usage-of-ai)
- [Literature](#literature)

## Introduction

Cancer is a complex disease driven by the accumulation of genetic alterations that reprogram normal cells into malignant ones. These alterations affect a defined set of cellular processes, known as the **Cancer Hallmarks**, first described by **Hanahan and Weinberg** in **2000** and extended in **2011**.

![***Figure_1:*** **Cancer Hallmarks:** Hanahan and Weinberg 2000 and 2011](data/hallmark_all.png)

Beyond these hallmarks, metabolic reprogramming plays a central role in tumor progression, with the [***Warburg effect***](https://pmc.ncbi.nlm.nih.gov/articles/PMC4783224/) being the most prominent example, in which cancer cells shift energy production toward aerobic glycolysis. Gene expression and proteome data provide a powerful means to measure the activity of these hallmarks and metabolic pathways across tumor types.

**Lung adenocarcinoma (LUAD)** is one of the most prevalent and lethal malignancies worldwide. Due to its often late-stage diagnosis and limited treatment options in advanced disease, a deeper molecular understanding of this cancer type is essential. Like all cancers, LUAD is driven by the dysregulation of core cellular processes captured by the cancer hallmarks, but metabolic reprogramming has emerged as a particularly important feature of lung cancer progression.

## Project overview

This project uses RNA-seq and clinical data from **The Cancer Genome Atlas** (TCGA) to analyze Cancer Hallmark and metabolic pathway activity across 33 cancer types, followed by a cancer type specific comparison of tumor versus matched normal tissue in lung adenocarcinoma (LUAD) that also includes analysis with proteome data.

The project addresses the following questions:

### Pan-cancer analysis

**1. Can tumors be grouped according to shared Hallmark and metabolic pathway activity patterns, and how closely are these groups related to cancer type?**

**2. Are specific Hallmark and metabolic pathway activities prognostic for disease-specific survival within the pan-cancer clusters?**

### LUAD-specific analysis

**3. Which metabolic pathways differ between LUAD tumor and matched normal tissue, and does LUAD contain distinct metabolic subgroups?**

**4. How well do transcriptomic and proteomic measurements agree at the gene and pathway levels?**

**5. Can metabolic pathway-based models distinguish LUAD tumor from normal tissue as effectively as a Hallmark-based model?**

Detailed preprocessing steps, statistical methods, and visualizations are provided in the [complete R Markdown analysis](scripts/Cancer_Hallmarks_and_Metabolism_Analysis.Rmd).

## Results

### Pan-cancer analysis

After coverage and redundancy filtering, 180 metabolic pathways were retained and analyzed together with 50 Hallmark gene sets. GSVA-based profiling of 9,741 TCGA samples **identified 12 biologically interpretable pathway-activity clusters** that were significantly associated with tumor type, while several clusters contained multiple cancer types with similar pathway activity patterns. LUAD samples were mainly enriched in Cluster 3, characterized by phospholipid metabolism and macrophage activation.

**Cluster-specific survival analyses** identified Hallmark and metabolic pathway activities associated with disease-specific survival. Their effects differed between clusters, suggesting that prognostic relevance is context-dependent. Results from clusters with few disease-specific deaths should be interpreted cautiously.

### LUAD-specific analysis

The comparison of 58 matched LUAD tumor–normal pairs identified 127 robustly altered metabolic pathways. Most showed lower activity in tumor tissue, particularly pathways related to cyclic nucleotide biosynthesis, oxidized phospholipids, and lipid transport.

LUAD-specific clustering suggested **four candidate metabolic subtypes**. These differed mainly in neural and cholinergic signalling, oxidative stress, lipid and steroid metabolism, and glutathione metabolism, highlighting metabolic heterogeneity within LUAD.

**mRNA–protein correlations** were **higher** at the **pathway level** than at the **gene level**, with median Spearman correlations of 0.487 and 0.265, respectively. Hypoxia-related pathways showed the highest concordance.

Both **Hallmark- and metabolic pathway-based models accurately distinguished LUAD tumor from normal tissue**. The Hallmark-based model performed best, while a model using only three selected metabolic pathways achieved nearly comparable performance. Adding more metabolic pathways increased model complexity without improving classification performance.

## Repository structure

The repository is structured as follows:

- [data/](data/) – Contains input data and processed data generated during preprocessing and further analysis.
- [scripts/](scripts/) – Contains the package-installation file and the main R Markdown analysis.
- [results/](results/) – Contains figures and result files organized by analysis objective.
- `topic02_team03.Rproj` – Opens the project with the correct working directory in RStudio.
- `README.md` – The current file. Provides an overview of the project, its main results, and instructions for reproducing the analysis.

## Instructions

To reproduce the analysis, first clone or download the repository and open the RStudio project by double-clicking `topic02_team03.Rproj`. This ensures that all relative file paths are resolved correctly.

  #### 1. Install the required packages

  Open `Installation_of_packages.Rmd` and run all code chunks once. This file installs all CRAN and Bioconductor packages required for the project. The installation only needs to be repeated when using a new computer or R environment.

  #### 2. Download the external data

  The file `tcga_tumor_log2TPM.RDS` is not included in the repository because of its large file size. Download it from the [provided Figshare repository](https://figshare.com/s/3c2bf4d766181a17a2e0) and place it in the `data/` folder of the project.

  #### 3. Run the analysis

  After the package installation is complete and the required data file has been added, open [Final_Markdown.Rmd](scripts/Final_Markdown.Rmd). Run the code chunks in order or click **Knit** to generate the complete HTML report containing the analysis, figures, and results.

## Usage of AI

AI tools were used to support debugging, as well as the improvement of language, phrasing, and code quality, not to research or select the methodological approaches. All analytical methods were chosen and justified by the group based on the cited literature and project design. AI tools were not treated as scientific sources. AI-generated suggestions were reviewed, adapted, and tested by the group members before being included in the project.

Tools used include:
- `Claude`
- `ChatGPT`
