# Data sources and expected directory layout

All data analysed are publicly available. Raw data are not redistributed in this repository. Place downloaded
files under the project root as indicated; scripts build paths relative to the repository root (`base <- "."`).

## Public datasets

| Dataset | Source / accession | Used by | Expected location |
|---|---|---|---|
| Discovery scRNA-seq (LUAD TAMs; 38,211 cells, 61 patients) | GEO **GSE243013** | `10`, `25`, `26`, `42b`, `50`, `62`, `70`, `115`, `S12` | raw files (`GSE243013_NSCLC_immune_scRNA_counts.mtx.gz`, genes/barcodes/metadata) at repo root; `10` writes `discovery/GSE243013_LUAD_TAM_seurat.rds`; the annotated TAM object `GSE243013_LUAD_TAM_clustered.rds` is expected at repo root (see note) |
| TCGA-LUAD expression/survival/clinical | GDC / UCSC Xena (`https://gdc-hub.s3.us-east-1.amazonaws.com/`) | `00`, `01` | files at repo root (see `00_fetch_validation_cohorts.R` and `01_build_validation_cohorts.R`); outputs in `validation_cohorts/` |
| GSE68465, GSE72094, GSE31210 | GEO series matrices | `00`, `01` | downloaded by `01`; outputs `validation_cohorts/GSE*_eset.rds` |
| TCGA-LUAD mutation annotation (MAF) | cBioPortal PanCancer Atlas | `46_tmb_egfr_smoking.R` | repo root / `TCGA-LUAD_MAF/` |
| Pan-cancer expression and survival (28 TCGA cancer types, 9,263 tumours) | UCSC Xena PanCanAtlas (`EB++AdjustPANCAN`, `Survival_S1`) | `52`, `57` | `xena_pancan/` |
| ICB cohort 1 (NSCLC, anti-PD-1/PD-L1, PFS) | GEO **GSE135222** | `39`, `114` | `GSE135222/` |
| ICB cohort 2 (melanoma, anti-PD-1, response) | GEO **GSE91061** | `39`, `114` | `GSE91061/` |
| Mouse Hif1a-knockout BMDM RNA-seq | GEO **GSE131364** | `92`, `93`, `117`, `118` | `GSE131364/` |
| Full-TME NSCLC scRNA-seq | GEO **GSE131907** | `96`, `97`, `99`, `104` | `GSE131907/` (raw UMI matrix + cell annotation) |
| oncoPredict GDSC2 training data | OSF `https://osf.io/c6tfx/` | `44` | `oncoPredict_TrainingData/` |
| NicheNet ligand–target matrices | Zenodo record 3260758 (downloaded by script) | `104` | `nichenet_data/` |
| DoRothEA regulons | OmniPath (downloaded by script) | `50`, `82` | `results/tables/dorothea_regulons.rds` (cache) |
| cisTarget hg38 motif databases | Aerts lab (`resources.aertslab.org`) | `82` | path set in `82_motif_validate_regulons.R` |
| MSigDB Hallmark gene sets | `msigdbr` package | `48`, `64` | package data |
| TCGA-LUAD immune/clinical annotations | UCSC Xena / cBioPortal | `45`, `46`, `52` | files at repo root |

## Intermediate objects expected by later scripts

| File | Produced by | Consumed by |
|---|---|---|
| `discovery/GSE243013_LUAD_TAM_seurat.rds` | `10` | `26`, `50`, `51`, `62`, `83`, … |
| `GSE243013_LUAD_TAM_clustered.rds` (annotated TAM object at repo root) | prepared upstream (see note) | `25`, `26`, `31`, `41`, `42b`, `55`, `70`, `115`, `S12`, … |
| `program_score_per_patient.rds` (61 × 10 patient-level NMF usage at repo root) | prepared upstream (see note) | `25`, `31`, `115` |
| `nmf_k10.rds`, `program_genes_top50.csv` | `42b` (and `42`) | `20`, `25`, `40`, `50`, `64`, `70`, `94`, `104`, `114`, `115`, `117`, `S12`, … |
| `validation_cohorts/*.rds`, `validation_cohorts/bulk_program_scores.rds` | `00`/`01`, `20` | `21`–`58`, `44`, `51`, `52`, `105`, `106`, `111`–`113` |
| `results/rds/signature_results.rds`, `results/tables/lasso_coefficients.csv` | `21` | `22`–`58`, `31`, `36`, `39`, `60`, `70`, `114`, `115` |
| `results/tables/viper_p8_tf_activity.csv` | `50` | `50b`, `119` |
| `results/tables/gse131364_deseq2_full_*.csv`, `gse131364_deseq2_p8.csv` | `93` | `107`, `109`, `110`, `117`, `118` |
| `results/tables/icb_locked_*.csv` | `114`, `115` | `116` |
| `results/tables/gse131364_ko_*.csv` | `117` | `118` |
| `cellchat/cellchat_results.rds` | `63` | `68`, `95` |
| `results/GSE131907_reanalysis/GSE131907_tLung_seurat.rds` | `96` | `97`, `99`, `104` |
| `results/tables/dorothea_regulons.rds` | `50` | `82`, `83`, `94` |
| `results/motif_validated_regulons.rds` | `82` | `83` |

> Note: `GSE243013_LUAD_TAM_clustered.rds`, `program_score_per_patient.rds` and the two annotation objects were
> prepared in the authors' working environment; see `26_program_subtype_annotation.R` for how the annotation is
> applied. The scripts that consume these objects expect them under the paths listed above.

## Environment

- R version 4.4.3 (2025-02-28, x86_64-w64-mingw32); package versions are listed in `sessionInfo.txt`.
- `CellChat` was installed from its GitHub repository; `babelgene` (CRAN) and `fgsea` (Bioconductor) are used by
  `117`/`118`; `dorothea`/`viper` were installed from Bioconductor; `oncoPredict` from OSF/Zenodo as described
  in the respective script headers.
