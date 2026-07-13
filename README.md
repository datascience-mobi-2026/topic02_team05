# Integrative pathway-based activity analysis of RNA-seq and proteomics data from TCGA

***Topic02_Team05***

This repository contains the bioinformatics project of Team05 for Topic02, completed during the Data Analysis course (Summer Semester 2026). The project investigates pathway activity across human cancers using TCGA transcriptomic and proteomic data, with a particular focus on thyroid carcinoma (THCA).

**Team**: Sophia Helmes, Elizaveta Klimova, Joy Stöber, Robin Maier

Further information about the module and the original project guidelines is available here:

- [Data Analysis 2026 module](https://github.com/datascience-mobi-2026)
- [Project overview and guidelines](https://github.com/datascience-mobi-2026/Topic02-CancerMetabolics)

## Contents

- [Introduction](#introduction)
- [Project overview](#project-overview)
- [Results](#results)
- [Repository structure](#repository-structure)
- [Reproducing the analysis](#reproducing-the-analysis)
- [Literature](#literature)

## Introduction

Cancer development is characterized by extensive alterations in cellular signaling and metabolism. Instead of focusing on single genes, pathway-based analyses summarize coordinated biological processes and therefore provide a more robust view of molecular changes.

In this project, pathway activity was estimated from TCGA transcriptomic data across multiple cancer types and further investigated in thyroid carcinoma (THCA). Additional analyses combined transcriptomic and proteomic data to evaluate RNA–protein agreement and to identify pathway signatures capable of distinguishing tumor from matched normal tissue.

## Project overview  

This project combines pan-cancer pathway analysis with an in-depth investigation of thyroid carcinoma (THCA) using transcriptomic and proteomic data from The Cancer Genome Atlas (TCGA).

The analysis consists of four complementary parts:

- Pan-cancer comparison of Cancer Hallmark and metabolic pathway activity across 33 TCGA cancer types.
- Investigation of molecular heterogeneity within THCA using pathway-based clustering approaches.
- Comparison of pathway activity between THCA tumor and matched normal tissue, including pathway-based classification.
- Integration of RNA-seq and proteomic data to evaluate gene- and pathway-level concordance.

### Pan-cancer analysis

1. How do hallmark und metabolic pathway activity profiles differ across cancer types?

2. Can pathway activity patterns predict cancer types?


### THCA-specific analysis
1. Can THCA samples be grouped into distinct metabolic or pathway activity clusters?

2. Which pathways differ significantly between THCA tumor and matched normal tissue?

3. Can pathway activity scores distinguish THCA tumor samples from matched normal tissue?

4. How well do RNA expression and protein abundance agree at gene and pathway level in THCA tumors?


Detailed descriptions of the preprocessing workflow, statistical methods, and visualizations are available in the complete R Markdown document: [THCA Project Analysis](scripts/%20THCA%20Project%20Analysis/)

## Results

### Pan-cancer analysis

To identify shared and cancer-specific biological characteristics across tumors, pathway activity profiles of 33 TCGA cancer types were analyzed using curated hallmark and metabolic gene sets. Pathway activity scores were calculated from normalized gene expression data and subsequently used for dimensionality reduction, unsupervised clustering, differential pathway analysis, and predictive modeling.

**Distinct biological subgroups** were identified by UMAP and Leiden clustering, with **hematologic (LAML), central nervous system (LGG/GBM), and hepatic (LIHC) tumors** exhibiting the most characteristic pathway activity profiles. Differential pathway analysis was performed to characterize the biological processes underlying these clusters, revealing, for example, an enrichment of fatty acid and lipid metabolism pathways in the LIHC-dominated cluster, consistent with the metabolic functions of hepatocytes. Heatmaps further illustrated the **diversity of pathway activity patterns across tumor entities and clusters**.

Finally, the identified pathway signatures were used to construct **cancer type-specific logistic regression models**. Principal components derived from the most discriminative pathways enabled accurate classification of several cancer types, with the highest classification performance observed for **LAML, LIHC, and LGG** (AUC > 0.99). Overall, these results demonstrate that pathway activity profiles capture biologically meaningful differences between cancer types and provide a robust basis for both tumor stratification and predictive modeling.

### THCA-specific analysis 

THCA pathway activity analysis (512 samples, 611 pathways) revealed a **dominant binary structure of broadly elevated versus broadly reduced activity**, consistently identified across hierarchical clustering, K-means (k=2–4), and Leiden graph-based clustering, independent of histological subtype or tumor stage. 

PC1 captures this as a **continuous global activity magnitude axis** (r=0.9997 with mean activity across all 611 pathways), with K-means (k=4) resolving four subgroups along this gradient, revealing intermediate molecular states beyond the primary binary split. 
Thyroid tumors clinically range from well-differentiated to poorly differentiated states, with anaplastic thyroid carcinoma (ATC) representing the most aggressive, dedifferentiated endpoint. **Literature-derived ATC progression pathway programs** were independently tested for differential enrichment between the extreme clusters along this gradient: the high-activity cluster consistently upregulated TGF-β/EMT, MAPK, proliferation, and metabolic reprogramming programs, while the low-activity cluster showed their coordinated suppression, with nearly all tested pathway categories ranking among the top hits in both directions, supporting a coherent **molecular dedifferentiation signature**. 

**Histological subtypes** were found to represent a **secondary, independent axis of pathway variation** not captured by the primary clustering structure, with **subtype-specific logistic regression models** confirming distinct pathway signatures for Follicular (AUC 0.871 ± 0.042) and Tall Cell (AUC 0.843 ± 0.045) variants across 100 repeated train-test splits, while the Classical subtype showed lower discriminability (AUC 0.708 ± 0.052), consistent with its less distinct subtype-specific pathway signature relative to the broader cohort.

Beyond inter-tumor heterogeneity, tumor and matched normal tissue were also clearly distinguished by pathway activity. Four pathways were identified as particularly relevant: **HALLMARK_KRAS_SIGNALING_DN, HALLMARK_P53_PATHWAY, REACTOME_METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES, and WP_FATTY_ACID_OMEGAOXIDATION**. These findings are biologically plausible, as altered RAS signaling, P53-related processes, and metabolic reprogramming are well-established features of thyroid carcinoma.

Furthermore, the **ability of pathway activity to distinguish tumor from normal samples was evaluated using logistic regression**. The final model included fatty acid omega oxidation, amino acid metabolism, and the P53 pathway. Model performance was assessed using repeated Monte Carlo train-test splits performed at the patient level to prevent data leakage between matched tumor and normal samples.

**Most samples were classified correctly**, indicating that the selected pathway activities contain relevant information for distinguishing tumor from normal tissue. However, several tumor and normal samples were repeatedly misclassified across different iterations. No consistent explanation for these cases was identified based on the available clinical metadata, suggesting that their pathway profiles were not sufficiently captured by the restricted three-pathway model.

Overall, biologically meaningful pathway alterations were identified in the THCA analysis, and pathway activity was shown to support tumor-normal classification. At the same time, the repeated misclassifications indicate that a small set of pathways cannot fully represent the molecular heterogeneity of thyroid carcinoma.

To assess how well RNA expression reflects protein abundance in THCA tumors, **RNA and proteome data from matched samples were compared at both the gene and pathway level**. Overall, RNA expression showed only **partial agreement** with protein abundance. While a subset of genes exhibited moderate to strong RNA–protein correlations, concordance was considerably **weaker at the pathway level**, where only a small number of pathways displayed significant associations. These findings indicate that protein abundance and pathway activity are influenced by additional regulatory mechanisms beyond transcription and therefore cannot be reliably inferred from RNA expression alone.

## Repository structure

The repository is organized into the following directories and files:

- **[Data/](Data/)** – Input datasets and processed data used throughout the project.
- **[scripts/](scripts/)** – R Markdown notebooks and helper scripts required to reproduce the analyses.
- **[results/](results/)** – Figures and output files generated during the different analyses.
- **`topic02_team05.Rproj`** – RStudio project file used to open the repository with the correct working directory.
- **[README.md](README.md)** – Overview of the project, repository structure, and reproduction instructions.


## Reproducing the analysis

To reproduce the analyses, clone or download the repository and open the RStudio project file `topic02_team05.Rproj`. This ensures that all relative file paths are resolved correctly.

### 1. Install the required packages

Open the package-installation R Markdown file in the `scripts/` directory and run all code chunks once. This installs all required CRAN and Bioconductor packages. The installation only needs to be repeated when using a new computer or R environment.

### 2. Download the external data

The file `tcga_tumor_log2TPM.RDS` is not included in the repository because of its large file size. Download it from this [figshare repository](https://figshare.com/s/3c2bf4d766181a17a2e0) and place it in the `Data/` directory. 
The corresponding cleaned expression data can be found in this [additional figshare repository]((https://doi.org/10.6084/m9.figshare.32978285)).

### 3. View the analysis

The `scripts/` directory contains a final HTML report that combines all analyses into a single document. This report provides a complete overview of the project and can be viewed directly in a web browser.

- [Complete project report](scripts/%20THCA%20Project%20Analysis/)

In addition, separate reports are available for each of the four main project components:

- [Pan-cancer analysis](scripts/Pan_Cancer/)
- [THCA molecular heterogeneity](scripts/THCA_Clustering/)
- [Tumor versus normal pathway analysis](scripts/Tumor_Normal_Analysis/)
- [Proteome analysis](scripts/Proteom_Analysis/)
  
To reproduce or modify any part of the project, open the corresponding R Markdown file and execute the code chunks in order.

## Literature

Allgaier, J., & Pryss, R. (2024). Cross-Validation Visualized: A Narrative Guide to Advanced Methods. Machine Learning and Knowledge Extraction, 6(2), 1378–1388. https://doi.org/10.3390/make6020065

Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. Journal of the Royal Statistical Society: Series B (Methodological), 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

Cancer Genome Atlas Research Network. (2017). Comprehensive and Integrative Genomic Characterization of Hepatocellular Carcinoma. Cell, 169(7), 1327–1341.e23. https://doi.org/10.1016/j.cell.2017.05.046

Fawcett, T. (2006). An Introduction to ROC Analysis. Pattern Recognition Letters, 27(8), 861–874. https://doi.org/10.1016/j.patrec.2005.10.010

Hanahan, D., & Weinberg, R. A. (2011). Hallmarks of Cancer: The Next Generation. Cell, 144(5), 646–674. https://doi.org/10.1016/j.cell.2011.02.013

Hebrant, A., Dom, G., Dewaele, M., Andry, G., Trésallet, C., Leteurtre, E., Dumont, J. E., & Maenhaut, C. (2012). mRNA Expression in Papillary and Anaplastic Thyroid Carcinoma: Molecular Anatomy of a Killing Switch. PLoS ONE, 7(8), e37807. https://doi.org/10.1371/journal.pone.0037807

Hosmer, D. W., Jr., Lemeshow, S., & Sturdivant, R. X. (2013). Applied Logistic Regression (3rd ed.). John Wiley & Sons. https://doi.org/10.1002/9781118548387

Jia, D., Lu, M., Jung, K. H., Park, J. H., Yu, L., Onuchic, J. N., Kaipparettu, B. A., & Levine, H. (2019). Elucidating Cancer Metabolic Plasticity by Coupling Gene Regulation with Metabolic Pathways. Proceedings of the National Academy of Sciences, 116(9), 3909–3918. https://doi.org/10.1073/pnas.1816391116

Kapoor, S., & Narayanan, A. (2023). Leakage and the Reproducibility Crisis in ML-Based Science. Patterns, 4(9), 100804. https://doi.org/10.1016/j.patter.2023.100804

Kim, Y. H., et al. (2023). Integrative Multi-Omics Analysis Reveals Different Metabolic Phenotypes Based on Molecular Characteristics in Thyroid Cancer. Clinical Cancer Research: An Official Journal of the American Association for Cancer Research. https://doi.org/10.1158/1078-0432.CCR-23-2025

Landa, I., Ibrahimpašić, T., Boucai, L., Sinha, R., Knauf, J. A., Shah, R. H., Dogan, S., Ricarte-Filho, J. C., Krishnamoorthy, G. P., Xu, B., Schultz, N., Berger, M. F., Sander, C., Taylor, B. S., Ghossein, R., Ganly, I., & Fagin, J. A. (2016). Genomic and Transcriptomic Hallmarks of Poorly Differentiated and Anaplastic Thyroid Cancers. The Journal of Clinical Investigation, 126(3), 1052–1066. https://doi.org/10.1172/JCI85271

Liberzon, A., Birger, C., Thorvaldsdóttir, H., Ghandi, M., Mesirov, J. P., & Tamayo, P. (2015). The Molecular Signatures Database (MSigDB) Hallmark Gene Set Collection. Cell Systems, 1(6), 417–425. https://doi.org/10.1016/j.cels.2015.12.004

Shan, G. (2022). Monte Carlo Cross-Validation for a Study with Binary Outcome and Limited Sample Size. BMC Medical Informatics and Decision Making, 22(1), 270. https://doi.org/10.1186/s12911-022-02016-z

TCGA Research Network. (2026). TCGA pan-cancer RNA-seq, clinical annotation, tumor-normal, proteome and hallmark gene set datasets. Figshare repository. https://figshare.com/s/3c2bf4d766181a17a2e0
