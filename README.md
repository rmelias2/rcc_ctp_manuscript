# Clear cell renal cell carcinoma consensus transcriptomic programs reveal converging trajectories towards aggressive disease

Roy Elias, Vivek Nimgaonkar, Nicholas J. Salgia, Hua Zhong, Bingqing Xie, Bingrui E. Xie, Yuqi Zhang, Archana Balan,
Kathleen Noller, Nirmish Singla, Yasser Ged, Ezra Baraban,Genevieve L. Stein-O'Brien, Jason B. Muhitch, Payal Kapur, James Brugarolas, Michael F. Ochs,
Elana J. Fertig\*, Atul Deshpande\*, Srinivasan Yegnasubramanian\*
(\*co-senior authors)

bioRxiv 2026, <https://doi.org/10.64898/2026.06.24.734364>

This repository contains all code used to define the RCC consensus
transcriptomic programs (CTPs) and to generate every figure and table in the
manuscript. To facilitate application of these programs to external datasets,
we developed an R package (rC3TP, <https://github.com/rmelias2/rC3TP>) that
computes sample level CTPscores, CTP utilization, trajectory and transcriptomic
stage on user-supplied expression matrices using the workflow defined in the
manuscript.

## Summary

Clear cell renal cell carcinoma (ccRCC) follows a branching genomic trajectory in which early biallelic VHL inactivation splits into PBRM1- and BAP1-mutant lineages, but driver mutations alone do not explain its phenotypic heterogeneity. We developed a non-negative matrix factorization framework that identifies transcriptional programs recurring across factorization ranks and datasets, and applied it to three cohorts (2,163 specimens) to define 17 consensus transcriptomic programs (CTPs). Single-cell RNA sequencing and patient-derived tumorgrafts assigned CTPs to tumor-intrinsic, microenvironmental, and mixed sources. Tumor-intrinsic CTPs tracked with canonical drivers, including VHL, PBRM1, BAP1, PTEN/TSC1, and CDKN2A/TP53. Trajectory inference revealed PBRM1-like and BAP1-like branches that converge on a late transcriptomic stage (TS) marked by higher grade, additional driver alterations, and myeloid/stromal infiltration. Spatial, multiregional, and paired nephrectomy-relapse profiling showed that TS advances within tumors and over time, whereas trajectory is largely retained. Late TS was associated with shorter survival independent of clinical stage, grade, and BAP1/PBRM1 status, and with earlier recurrence after nephrectomy. Across three randomized trials of PD-L1 plus VEGF inhibition versus sunitinib, TS was prognostic regardless of treatment, whereas an endothelial microenvironment program (TME-Endo) predicted differential benefit. These findings link genotype, tumor-intrinsic state, and microenvironment remodeling, with implications for risk stratification and treatment selection.

## Repository layout

| Path | Contents |
|------|----------|
| `code/1.NN_dataprep_*.R` | Data preparation, one script per dataset |
| `code/2.NN_define_ctps_*.R` | CTP workflow (NMF, factor merge, graph, marker genes) |
| `code/3.NN_*.R` | CTP scoring, associations and derived classifications |
| `code/figN_*.R`, `code/figSN_*.R` | Panels of each main and supplementary figure |
| `code/figN.R`, `code/figSN.R` | Assembly of the panels into the final figure |
| `code/tableSN_*.R` | Supplementary tables |
| `code/functions/` | Helper functions, sourced explicitly by the scripts |
| `data/` | Raw inputs (not distributed, see Data availability) |
| `output/` | One folder per script (not distributed) |
| `rcc_ctp_manuscript.Rproj` | Project anchor for `here` |

Each script reads from the `output/` folder of an earlier script and writes
only to its own folder, `output/<script name>/`. Figure panel scripts write to
`output/figN/<script name>/` and the assembled figure is saved in
`output/figN/`. All paths are resolved with `here`, and every script ends with
`sessionInfo()`.

## Pipeline

| Level | Scripts | Purpose |
|-------|---------|---------|
| 1. Data preparation | `1.01` to `1.15` | Per-dataset objects for the discovery cohorts (TCGA, IMmotion151, JAVELIN Renal 101) and their unified expression, mutation and clinical tables (`1.04` to `1.06`); UTSW tumorgrafts; scRNAseq (Li, Zhang, Alchahin); CheckMate 009/010/025; TRACERx Renal; sarcomatoid RCC Visium; validation mutation matrices; IMmotion150. |
| 2. CTP definition | `2.00` to `2.03` | CoGAPS NMF on each discovery cohort across factorization ranks (`2.00`), merge of the factor matrices (`2.01`), factor correlation graph with Infomap community detection (`2.02`), and aggregate marker gene weights for the 17 CTPs (`2.03`). |
| 3. Scoring and derived objects | `3.01` to `3.13` | CTPscores, utilization, CTPmax, transcriptomic stage and trajectory for each dataset; cell type enrichment in scRNAseq; CTP and mutation associations; diffusion pseudotime; GSVA of published signatures; BAP1/PBRM1 subclusters; the analysis set for the randomized trials. |
| Figures | `fig1` to `fig7`, `figS1` to `figS15` | Panels and assembled figures. |
| Tables | `tableS*` | Supplementary tables generated from code. |

The scripts are run in numeric order (levels 1, 2 and 3), followed by the
figure and table scripts. Where a figure has a separate assembly script
(`figN.R`, `figSN.R`), the panel scripts are run first.

Two steps rely on frozen objects from the original analysis. The CoGAPS runs
(`2.00`) were performed on a high-performance computing cluster with CoGAPS
3.22.0, and `2.01` reads those results from `data/<cohort>/cogaps_tuning/`.
The unified discovery expression object written by `1.04` is likewise the
original object, because gene identifier conversion in `1.02` and `1.03`
depends on the `org.Hs.eg.db` version; `1.04` rebuilds the object from the
current annotation and reports the difference. `2.03` verifies that the marker
gene weights it derives are identical to `rC3TP::ctp_weights`.

## Requirements

All analyses were performed in R (v4.5.1) and RStudio. Scoring uses rC3TP
(v0.1.0), installed with `remotes::install_github("rmelias2/rC3TP")`. The
remaining packages are available from CRAN or Bioconductor.

- General: here, tidyverse, data.table, readxl, broom, matrixStats, Matrix, hdf5r, Hmisc
- Genomics: SummarizedExperiment, GenomicRanges, edgeR, DGEobj.utils, clusterProfiler, enrichplot, org.Hs.eg.db, GSVA, CoGAPS, NMF, destiny, Seurat
- Graphs and clustering: igraph, tidygraph, ggraph, dendextend, dendsort
- Survival and statistics: survival, ggsurvfit, gtsummary, pROC
- Figures and tables: ggplot2, ComplexHeatmap, circlize, patchwork, cowplot, ggpubr, ggrepel, ggrastr, scattermore, ggbeeswarm, ggforce, ggh4x, ggExtra, ggalluvial, RColorBrewer, viridisLite, scales, flextable, officer

## Data availability

Raw data are not redistributed in this repository. Processed bulk RNAseq
datasets and accompanying mutation and clinical annotations are publicly
available per the original studies, as are the processed single-cell and
spatial datasets. Each data preparation script lists the files it expects
under `data/` and their source.

| Dataset | Source |
|---------|--------|
| TCGA-KIRC | Genomic Data Commons, accessed with TCGAbiolinks; survival from the TCGA Pan-Cancer Clinical Data Resource (Liu et al., Cell 2018) |
| IMmotion151 | Motzer et al., Cancer Cell 2020; European Genome-phenome Archive EGAD00001006617 |
| JAVELIN Renal 101 | Motzer et al., Nat Med 2020, supplementary materials |
| IMmotion150 | McDermott et al., Nat Med 2018; European Genome-phenome Archive EGAD00001007585 and EGAD00001006630 |
| UTSW RCC tumorgraft platform | Elias et al., Cell Rep 2021, supplementary materials |
| CheckMate 009/010/025 | Braun et al., Nat Med 2020, supplementary materials |
| TRACERx Renal | Fernández-Sanromán et al., Cancer Discov 2025 |
| scRNAseq | Li et al., Cancer Cell 2022; Zhang et al., PNAS 2021; Alchahin et al., Nat Commun 2022 |
| Sarcomatoid RCC Visium | Salgia et al., Cancer Cell 2025 |
| IMmotion010 | CTP calls and clinical outcomes provided by the study investigators |

## Citation

Elias R, Nimgaonkar V, Xie BE, et al. Clear cell renal cell carcinoma consensus
transcriptomic programs reveal converging trajectories towards aggressive
disease. bioRxiv. 2026. <https://doi.org/10.64898/2026.06.24.734364>

## Contact

Requests for further information and resources should be directed to the lead
contact, Roy Elias (relias2@jhmi.edu). Additional corresponding authors are
Elana J. Fertig (EJFertig@som.umaryland.edu), Atul Deshpande
(adeshpande@jhmi.edu) and Srinivasan Yegnasubramanian (syegnasu@jhmi.edu).
