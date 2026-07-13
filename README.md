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





## Project overview   DONE

This project uses RNA-seq and clinical data from **The Cancer Genome Atlas** (TCGA) to analyze Cancer Hallmark and metabolic pathway activity across 33 cancer types, followed by a cancer type specific comparison of tumor versus matched normal tissue in lung adenocarcinoma (LUAD) that also includes analysis with proteome data.

The project addresses the following questions:


Using transcriptomic profiles from 33 TCGA cancer types, we examined variation in Cancer Hallmark and metabolic pathway activity across tumors. The cancer-specific part of the project focuses on **thyroid carcinoma (THCA)** and includes comparisons between tumor and matched normal tissue, RNA-protein agreement analyses, and pathway-based classification models.

The project addresses the following questions:

### Pan-cancer analysis

**1.
**2. 

### THCA-specific analysis  DONE

1. Which pathways differ significantly between THCA tumor and matched normal tissue?

2. Can pathway activity scores distinguish THCA tumor samples from matched normal tissue?

3. How well do RNA expression and protein abundance agree at gene and pathway level in THCA tumors?






??
Detailed preprocessing steps, statistical methods, and visualizations are provided in the [complete R Markdown analysis](scripts/Cancer_Hallmarks_and_Metabolism_Analysis.Rmd).

## Results

### Pan-cancer analysis



### THCA-specific analysis
## Summary of the THCA Results

The THCA-specific analysis revealed clear differences in pathway activity between tumor and matched normal tissue. Four pathways were particularly relevant: **HALLMARK_KRAS_SIGNALING_DN**, **HALLMARK_P53_PATHWAY**, **REACTOME_METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES**, and **WP_FATTY_ACID_OMEGAOXIDATION**. These results are biologically plausible because altered RAS signaling, P53-related processes, and metabolic reprogramming are known features of thyroid carcinoma.

We further tested whether pathway activity could distinguish tumor from normal samples using logistic regression. The final model included fatty acid omega oxidation, amino acid metabolism, and the P53 pathway. Model performance was evaluated with repeated Monte Carlo train-test splits performed at the patient level to prevent data leakage between matched tumor and normal samples.

The model classified most samples correctly, indicating that the selected pathway activities contain relevant information for separating tumor from normal tissue. However, several tumor and normal samples were repeatedly misclassified across different iterations. Clinical metadata did not reveal a consistent explanation for these cases, suggesting that their pathway profiles were not sufficiently captured by the restricted three-pathway model.

Overall, the THCA analysis identified biologically meaningful pathway alterations and showed that pathway activity can support tumor-normal classification. At the same time, the repeated misclassifications demonstrate that a small set of pathways cannot fully represent the molecular heterogeneity of thyroid carcinoma.


## Repository structure    UEBERPRUEFEN

The repository is structured as follows:

- [data/](data/) – Contains input data and processed data generated during preprocessing and further analysis.
- [scripts/](scripts/) – Contains the package-installation file and the main R Markdown analysis.
- [results/](results/) – Contains figures and result files organized by analysis objective.
- `topic02_team03.Rproj` – Opens the project with the correct working directory in RStudio.
- `README.md` – The current file. Provides an overview of the project, its main results, and instructions for reproducing the analysis.

## Instructions  UEBERPRUEFEN

To reproduce the analysis, first clone or download the repository and open the RStudio project by double-clicking `topic02_team03.Rproj`. This ensures that all relative file paths are resolved correctly.

  #### 1. Install the required packages

  Open `Installation_of_packages.Rmd` and run all code chunks once. This file installs all CRAN and Bioconductor packages required for the project. The installation only needs to be repeated when using a new computer or R environment.

  #### 2. Download the external data

  The file `tcga_tumor_log2TPM.RDS` is not included in the repository because of its large file size. Download it from the [provided Figshare repository](https://figshare.com/s/3c2bf4d766181a17a2e0) and place it in the `data/` folder of the project.

  #### 3. Run the analysis

  After the package installation is complete and the required data file has been added, open [Final_Markdown.Rmd](scripts/Final_Markdown.Rmd). Run the code chunks in order or click **Knit** to generate the complete HTML report containing the analysis, figures, and results.

## Usage of AI    DONE

AI tools were used during the project to assist with debugging, code refinement, and the revision of written explanations. The selection of analytical methods and their scientific interpretation were carried out by the group and supported by the cited literature. AI outputs were critically reviewed, modified where necessary, and tested before being incorporated into the final analysis. AI tools were not used as scientific references.

Tools used:
ChatGPT
Claude
