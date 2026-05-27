# Clear cell renal cell carcinoma consensus transcriptomic programs reveal converging trajectories towards aggressive disease

> Roy Elias\*, Vivek Nimgaonkar, Bingrui E. Xie, Yuqi Zhang, Archana Balan,
> Kathleen Noller, Nirmish Singla, Yasser Ged, Ezra Baraban, Payal Kapur,
> James Brugarolas, Genevieve L. Stein-O'Brien, Michael F. Ochs,
> Elana J. Fertig\*, Atul Deshpande\*, Srinivasan Yegnasubramanian\*
> _(\*corresponding authors)._ · bioRxiv, 2026

This repository contains the end-to-end pipeline that defines the RCC consensus
transcriptomic programs (CTPs) and reproduces every figure and table in the
manuscript. Scoring, trajectory, and transcriptomic-stage logic are distributed
as a companion R package, **rC3TP** (<https://github.com/rmelias2/rC3TP>).

**Study in brief.** Driver mutations alone do not explain the molecular and
phenotypic heterogeneity of ccRCC. We developed an NMF-based gene-expression
workflow that identifies recurrent programs across factorization
dimensionalities and across datasets, and applied it to three cohorts
(IMmotion151, n = 823; JAVELIN Renal 101, n = 726; TCGA, n = 614) to define
**17 consensus transcriptomic programs (CTPs)**. Mapping CTPs onto scRNA-seq and
patient-derived tumorgrafts assigns each program a cellular source
(tumor-cell-intrinsic, tumor-cell-extrinsic, or mixed) and links the intrinsic
programs to canonical drivers (VHL→R1, PBRM1→R2, BAP1→R4, PTEN/TSC1→R3,
TFE3/TFEB fusions→R5, NF2→R6, CDKN2A/TP53→MP-Prolif). Trajectory inference
resolves PBRM1-like and BAP1-like branches that converge on a shared aggressive
late **transcriptomic stage (TS)** — independently prognostic after adjusting
for stage, grade, and BAP1/PBRM1 status, and tied by spatial and multiregional
data to morphological progression and clonal evolution.

---

## Repository layout

```
rcc_ctp_manuscript/
├── code/
│   ├── 1.NN_dataprep_*.R     # data preparation (one per dataset)
│   ├── 2.NN_define_ctps_*.R  # CTP definition (NMF merge → graph → marker genes)
│   ├── 3.NN_score_ctps_*.R   # CTP scoring / association across cohorts
│   ├── figN_*.R / figSN_*.R  # main + supplementary figure scripts
│   ├── tableSN_*.R           # supplementary table scripts
│   ├── functions/            # reusable helpers, sourced explicitly by scripts
├── data/
│   ├── <raw cohorts>/        # untouched raw inputs (gitignored; not redistributed)
│   └── curated/              # small frozen artifacts needed for reproduction
├── output/<script-name>/     # one folder per script; holds that script's outputs
└── rcc_ctp_manuscript.Rproj  # project anchor (paths resolved via `here`)
```

**Conventions**
- Each script reads from a previous script's `output/<name>/` folder and writes
  only to its own `output/<this-script>/` folder.
- All paths are resolved with `here::i_am()` / `here()` — never hardcoded.
- Scripts are run interactively (stepped through in RStudio) and end with
  `sessionInfo()`.

---

## Pipeline overview

| Phase | Scripts | What it does |
|-------|---------|--------------|
| **1 — Data prep** | `1.01`–`1.13` | Build per-cohort objects: bulk RNA-seq (TCGA, IM151, JR101) + unified SE / mutation / metadata, PDX tumorgrafts, scRNA-seq (Li, Zhang, Alchahin), CheckMate-025, TRACERx Renal, Salgia spatial (Visium). |
| **2 — Define CTPs** | `2.01`–`2.03` | Merge per-cohort CoGAPS NMF factors → Pearson/Infomap community graph → aggregate marker-gene weights for the 17 CTPs. Defines the weights distributed as `rC3TP::ctp_weights`. |
| **3 — Score CTPs** | `3.01`–`3.09` | Score each cohort/modality on the 17 CTPs (raw → null-normalized z → utilization → CTPmax / transcriptomic stage / trajectory), plus mutation associations and pseudotime. |
| **Figures** | `figN_*`, `figSN_*` | Reproduce each manuscript figure panel from the `output/` artifacts above. |
| **Tables** | `tableSN_*` | Reproduce supplementary tables (cohort characteristics, marker weights, mutation frequencies, multivariable models). |

---

## CTP scoring engine — rC3TP

Scoring is delegated to the **rC3TP** package (<https://github.com/rmelias2/rC3TP>),
which bundles the reference marker weights (`ctp_weights`, defined here in `2.03`)
and the scoring / utilization / stage / trajectory functions. External cohorts
use `rC3TP::run_ctp()`; see `MIGRATION.md` (if present) for engine/mode details.

---

## Reproducing the analysis

1. Open `rcc_ctp_manuscript.Rproj` in RStudio (R `<version>`).
2. Install dependencies: `<core packages — tidyverse, here, SummarizedExperiment,
   Seurat, ComplexHeatmap, survival, fgsea, rC3TP, …>`.
3. Place raw data under `data/` (see **Data availability** below); `data/curated/`
   ships with the repo.
4. Run scripts in numeric order (`1.NN` → `2.NN` → `3.NN`), then the `fig*` /
   `table*` scripts. Each writes to its own `output/<script>/` folder.

---

## Data availability

Raw inputs are not redistributed here. Processed datasets are publicly available
per the original studies: `<TCGA, IMmotion151, JAVELIN Renal 101, UTSW Tumorgraft,
CheckMate 025/010/009, TRACERx Renal, Li 2022, Zhang 2021, Alchahin 2022, Salgia
spatial — add accessions / references>`. `<Note on how to obtain the source-data
bundle, if applicable.>`

## Citation

> Elias R, Nimgaonkar V, Xie BE, et al. Clear cell renal cell carcinoma
> consensus transcriptomic programs reveal converging trajectories towards
> aggressive disease. bioRxiv. 2026. `<DOI once available>`

## Corresponding authors

- **Roy Elias** — **relias2@jh.edu** (lead contact)
- Atul Deshpande — adeshpande@jhu.edu
- Srinivasan Yegnasubramanian — syegnasu@jhmi.edu
- Elana J. Fertig — EJFertig@som.umaryland.edu
