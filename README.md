# Single-cell TAM functional-program prognostic signature in lung adenocarcinoma

**Repository:** https://github.com/wangyixin0217/LUAD_TAM_Prognosis

Code accompanying the manuscript:

> **Multi-program imbalance of tumor-associated macrophages characterizes a hypoxia–NF-κB–glycolysis axis and prognostic signature in lung adenocarcinoma**
> Yi-Xin Wang, Yan-Xia Li, Liang Wang
> *Cancers* (MDPI), 2026 (submitted)

This repository contains the R scripts used to reproduce the analyses reported in the article: the single-cell
TAM atlas (GSE243013), NMF-derived functional programs, the seven-program LASSO-Cox signature, validation and
meta-analysis in three external cohorts, mechanistic analyses (Scissor, VIPER/DoRothEA, cisTarget motif validation,
HIF1A-knockout reanalysis, CellChat, NicheNet), the high-risk phenotype and clinical translation (nomogram,
drug-sensitivity prediction, ICB cohorts, model comparison), the pan-cancer analysis, and the supplementary
figures/tables.

## Repository layout

```
R/                 analysis scripts (run in the order given in MANIFEST.md)
figures/           final multi-panel figure assembly (Python + PyMuPDF); see figures/README.md
MANIFEST.md        script → figure/table map and run order
DATA.md            public data sources and expected local directory layout
sessionInfo.txt    R version and package versions used
LICENSE            MIT licence (code)
```

## How to run

1. Install **R 4.4.3** and the packages listed in `sessionInfo.txt` (Bioconductor packages are installed with
   `BiocManager::install()`; `Scissor` and `CellChat` were installed from GitHub as described in their repositories).
2. Download the public datasets listed in `DATA.md` and place them under the project root as described there.
   Raw data are **not** redistributed here.
3. Set the working directory to the repository root. Every script sets `base <- "."` (the project root) and builds
   all paths with `file.path()`; shared plotting style is loaded with `source(file.path("R", "theme_tam.R"))`.
4. Run the scripts in the order listed in `MANIFEST.md`. Early scripts write objects to `results/rds/`,
   `results/tables/`, `results/figures/` (and `validation_cohorts/`, `discovery/`, `cellchat/`); later scripts read
   those objects. Scripts with a `b` suffix (`41b_`, `44b_`, `49b_`, `50b_`, `51b_`, `37b_`, `redraw_3panels.R`,
   `nomogram_ggplot2.R`) are lightweight figure-redraw scripts that read saved results and do not repeat the
   heavy computations.

Notes:
- A few scripts were originally run on a server because of memory requirements (e.g., `10_build_discovery_seurat.R`,
  `42_nmf_robustness_across_k.R`, `62_cellchat_prep.R`, `63_cellchat_communication.R`); they use the same
  `base <- "."` convention and expect the corresponding raw files under the project root.
- The R scripts write panel-level vector PDFs to `results/figures/`. The 31 submission figures
  (Figure 1–9 and Figure S1–S20, including S3b and S9b) are assembled from these panels by
  `python figures/build_final_figures.py` (180-mm text width, Arial Bold 8 pt panel labels, 3-mm row gaps).
  See `figures/README.md` for details and requirements (Python 3 + PyMuPDF + numpy).
- Because the risk score is standardized with the TCGA training mean/sd, the same coefficients and scale are used in
  all validation cohorts; no per-cohort refitting is performed.
- The study is a secondary analysis of publicly available, de-identified data; no new data were generated.

## Data availability

All datasets analysed are publicly available (GEO, TCGA/GDC, UCSC Xena PanCanAtlas, cBioPortal, OSF, Zenodo;
see `DATA.md` for accessions). Processed intermediate objects (RDS/CSV) are available from the corresponding author
upon reasonable request.

## Reproducibility notes

- `sessionInfo.txt` lists the exact R and package versions used for the final analyses.
- Bootstrap analyses use fixed seeds (see the script headers; e.g., `set.seed(123)` for the LASSO-CV pipeline and
  `set.seed(20260908)` for the bootstrap loops).
- The scripts were written and executed on Windows (R 4.4.3, x86_64-w64-mingw32) and should also run on Linux/macOS
  with the same R/package versions.

## Licence and citation

Code is released under the MIT Licence (see `LICENSE`). The article and its figures are published under the
journal's licence (CC BY 4.0). If you use this code, please cite the article (citation will be updated upon
publication).

## Contact

Yan-Xia Li (corresponding author), Department of Respiratory and Critical Care Medicine, First Affiliated Hospital
of Dalian Medical University, Dalian, China — liyanxia001@163.com
