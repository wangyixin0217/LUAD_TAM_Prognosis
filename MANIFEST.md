# Script manifest and run order

Run all scripts from the repository root (`base <- "."`). The order below follows the analysis logic:
data assembly → discovery → bulk scoring/signature → validation → mechanism → phenotype/clinical → pan-cancer.
Outputs are written to `results/rds/`, `results/tables/`, `results/figures/` unless stated otherwise.

Tier: **main** = main figures/tables; **supp** = supplementary figures/tables; **support** = sensitivity analyses
reported in the Methods/Results text.

`theme_tam.R` is the shared ggplot2 theme sourced by the figure scripts (no standalone output).
The R scripts below write **panel-level** PDFs to `results/figures/`. Twenty-nine of the 32 submission figures
are assembled by `python figures/build_final_figures.py` (see `figures/README.md`). Figure 5
(`119_figure5_viper.R`), Figure S3b (`116_locked_icb_figure.R`) and Figure S21 (`118_full_p8_ko_figure.R`) are
written directly by R scripts as final PDF/PNG files in `results/figures/` and are not part of the Python assembly.

## 0. Data assembly

| Script | Tier | Purpose / outputs |
|---|---|---|
| `00_fetch_validation_cohorts.R` | support | Download/assemble TCGA-LUAD and validation cohort source files (TCGA counts/survival; GEO series matrices). |
| `01_build_validation_cohorts.R` | support | Build clean expression/survival matrices for TCGA-LUAD, GSE68465, GSE72094 and GSE31210 → `validation_cohorts/*.rds`. |
| `10_build_discovery_seurat.R` | support | Build the GSE243013 discovery Seurat object: 38,211 TAMs from 61 LUAD patients → `discovery/GSE243013_LUAD_TAM_seurat.rds`. |
| `26_program_subtype_annotation.R` | support | Annotate the 11 TAM subtypes (used by Fig 1 and downstream analyses). |
| `42b_nmf_one_k.R` | support | NMF (k = 10) factorization → 10 functional programs, top-50 genes, `nmf_k10.rds`, `program_genes_top50.csv`. |

## 1. Discovery: single-cell atlas and functional programs

| Script | Tier | Figure/Table |
|---|---|---|
| `25_discovery_figures.R` | main | **Fig 1A–C**: UMAP of TAM subtypes, NMF program heatmap, program–subtype dot plot |
| `40_program_enrichment.R` | supp | **Fig S5**: functional enrichment of the 10 programs |
| `41_nmf_rank_selection.R`, `41b_redraw_rank_figure.R` | supp | **Fig S8**: NMF rank survey (cophenetic/dispersion/silhouette) |
| `42_nmf_robustness_across_k.R`, `43_robustness_compare.R`, `54_cross_k_validate_local.R`, `61_crossk_figures.R` | supp | **Fig S9** (cross-k) and **Fig S9b** (cross-algorithm) robustness |
| `55_program_subtype_enrichment.R` | support | Hypergeometric enrichment of programs across TAM subtypes |
| `76_program_correlation.R` | supp | **Fig S11**: program–program correlation |
| `S12_subtype_marker_dotplot.R` | supp | **Fig S12**: subtype-defining marker genes |
| `theme_tam.R` | — | Shared ggplot2 theme (sourced by plotting scripts) |

## 2. Bulk scoring, LASSO-Cox signature, validation and meta-analysis

| Script | Tier | Figure/Table |
|---|---|---|
| `20_bulk_program_scores.R` | support | Score the 10 programs in TCGA-LUAD and the three GEO validation cohorts → `validation_cohorts/bulk_program_scores.rds` |
| `21_lasso_cox_signature.R` | main | LASSO-Cox → seven-program signature (fixed coefficients), risk scores, **Table S4** |
| `27_lasso_figure.R` | main | **Fig 2**: cross-validation curve, coefficient paths, coefficient bar |
| `33_table1_cohorts.R` | main | **Table 1**: cohort characteristics |
| `32_bootstrap.R` | supp | **Fig S7**: bootstrap internal validation of the seven-program signature (optimism correction) |
| `22_km_curves.R` | main | **Fig 3** (four-cohort Kaplan–Meier) and **Fig S1** (combined KM) |
| `23_cox_analysis.R` | main | **Fig 4A** model data; **Table 2**; **Tables S2** (univariate Cox) and **S3** (multivariable Cox) |
| `28_forest_plots.R` | main | **Fig 4A**: multivariable forest plot; **Fig S2**: per-cohort HR forest |
| `29_meta_analysis.R` | main | **Fig 4B**: random-effects meta-analysis |
| `56_cindex_incremental.R`, `58_cindex_incremental_plot.R` | main | **Fig 4C**: incremental C-index over clinical variables |

## 3. Mechanistic analyses

| Script | Tier | Figure/Table |
|---|---|---|
| `50_viper.R` | support | DoRothEA A/B regulons + VIPER: P8-high vs non-P8 TF activity → `results/tables/viper_p8_tf_activity.csv` (source data for **Table S18**, the complete 117-TF ranking, and input for Fig 5); also draws an exploratory top/bottom-20 panel |
| `50b_redraw_viper.R` | support | Redraw the exploratory top/bottom-20 VIPER bar plot from the saved table (not used in final Fig 5) |
| `119_figure5_viper.R` | main | **Fig 5**: single-panel VIPER activity difference for selected regulators in P8-high vs non-P8 macrophages; writes `results/figures/Figure5.pdf/.png` directly |
| `64_regulon_enrichment.R` | supp | **Fig S10** + **Table S11**: DoRothEA regulon enrichment |
| `82_motif_validate_regulons.R`, `83_rescore_motif_regulons.R` | support | cisTarget motif validation of candidate regulons (HIF1A 66-target regulon; rescorings) |
| `69_regulon_ligand_check.R` | support | SPP1 = AP-1 (JUN) target; CXCL8/IL1B = NF-κB targets |
| `94_p8_dual_tf_regulon.R` | support | Formal dual-TF structure of P8 (HIF1A hypoxia arm vs RELA/NF-κB chemokine arm) |
| `95_cellchat_nfkb_incoming.R` | support | Immune-only CellChat: source of NF-κB-activating ligands |
| `96_gse131907_tlung_foundation.R`, `97_gse131907_macrophage_subcluster.R`, `99_gse131907_cellchat_ccl2.R` | support | Independent full-TME reanalysis (GSE131907): macrophage subclustering and CellChat ligand source |
| `104_nichenet_p8_driver_ligand.R` | support | NicheNet ligand–target modelling of P8 driver ligands |
| `92_hif1a_ko_gse131364_counts.R`, `93_hif1a_ko_gse131364_deseq2.R` | support | GSE131364 mouse Hif1a-knockout BMDM reanalysis (counts assembly + DESeq2; full DE tables are input to `107`, `109`, `110`, `117`, `118`) |
| `107_hif1a_ko_figure.R` | supp | **Fig S13**: HIF1A-knockout DESeq2 heatmap |
| `109_hif1a_ko_module_direction.R` | supp | **Fig S15**: HIF1A-knockout module-level direction |
| `110_hif1a_ko_tf_target_direction.R` | supp | **Fig S16**: HIF1A-knockout TF-target direction |
| `117_full_p8_ko_analysis.R`, `118_full_p8_ko_figure.R` | supp | **Fig S21**: full P8 top-50 ortholog analysis in GSE131364 Hif1a-knockout BMDMs (48 mapped orthologs; exploratory cross-species sensitivity analysis); `117` writes mapping/statistics/FGSEA tables, `118` writes the figure directly |
| `105_table_s13_program_vs_immune_content.R` | supp | **Table S13**: program score vs immune-content correlation |
| `106_risk_cold_decomposition.R` | supp | **Table S14**: decomposition of the risk score into adverse/protective components |
| `108_risk_cold_decomposition_figure.R` | supp | **Fig S14**: immune-cold decomposition |

## 4. High-risk phenotype and clinical translation

| Script | Tier | Figure/Table |
|---|---|---|
| `38_checkpoint_hla.R` | main | **Fig 6A**: immune-checkpoint/HLA scores; **Table S9** |
| `45_immune_scores.R`, `46_immune_scores_plot.R` | main | **Fig 6B**: cytolytic/IFN-γ/IPS immune scores; **Table S8** |
| `48_metabolism.R` | main | **Fig 6C**: glycolysis/hypoxia/OXPHOS scores |
| `46_tmb_egfr_smoking.R` | supp | **Fig S4**: KM by EGFR/smoking/TMB |
| `47_tmb_cold_quadrant.R` | supp | **Fig S18A**: TMB × cytolytic quadrant |
| `51_macrophage_subtype_bulk.R`, `51b_redraw_subtype.R` | supp | **Fig S6** (subtype key box plots), **Fig S18B** (subtype heatmap), **Table S7** |
| `36_nomogram.R`, `nomogram_ggplot2.R`, `redraw_3panels.R` | main | **Fig 7A** nomogram, **Fig 7B** time-dependent ROC and calibration, **Fig S19** DCA, **Table S10** |
| `44_drug_sensitivity.R`, `44b_redraw_drug_figure.R` | main | **Fig 8A**: oncoPredict drug sensitivity; **Table S6** |
| `31_icb_response.R` | supp | **Fig S3A**: discovery-cohort ICB response using the original patient-level NMF program-usage score (cohort-internal sensitivity; the primary locked-signature analysis is `114`–`116`) |
| `39_icb_external.R` | support | Cohort-internal (re-standardized) sensitivity analysis of the external ICB cohorts (GSE135222, GSE91061); the primary locked-signature analysis is `114`–`116` |
| `114_locked_icb_bulk.R` | supp | Locked TCGA-scaled signature in GSE135222 (PFS) and GSE91061 (response): fixed and cohort-internal score tables → `results/rds/icb_locked_bulk_scores.rds` |
| `115_locked_icb_gse243013.R` | supp | Patient-level pseudo-bulk adaptation of the locked signature in GSE243013 (61 patients; sensitivity excluding 3 patients without confirmed anti-PD-1) |
| `116_locked_icb_figure.R` | supp | **Fig S3b**: locked-signature ICB reanalysis across GSE135222, GSE91061 and GSE243013; writes `results/figures/FigureS3b.pdf/.png` directly |
| `60_icb_reduced_signature.R` | support | Reduced adverse-axis-only (P8/P9/P4) ICB sensitivity analysis using cohort-internal scores |
| `70_spp1_program_response.R` | supp | **Fig S20B**: SPP1 / P1 program in ICB non-responders vs responders |
| `37_ml_combination.R`, `37b_redraw_ml.R`, `59_xgboost_ml.R` | supp | **Fig S20A**: LASSO-Cox vs random survival forest vs XGBoost |
| `62_cellchat_prep.R`, `63_cellchat_communication.R`, `65_axis_diff.R`, `68_axis_barplot_final.R` | main | **Fig 8B**: differential macrophage–T cell communication axes; **Table S12** (axis probabilities) |

## 5. Pan-cancer and robustness analyses

| Script | Tier | Figure/Table |
|---|---|---|
| `52_pancancer.R` | main | **Fig 9A**: pan-cancer forest (P8); **Fig S17**: program × cancer-type heatmap; **Table S5** |
| `57_pancancer_sign_test.R` | support | Binomial sign test of directional consistency (28 cancer types) |
| `111_head_to_head_signatures.R` | supp | **Table S15**: head-to-head C-index vs published macrophage signatures |
| `112_cell_fraction_sensitivity.R` | supp | **Table S17**: marker-based cell-type abundance sensitivity |
| `113_program_vif_collinearity.R` | supp | **Table S16**: variance inflation factors (VIF) of the seven programs |

## Notes on excluded exploratory scripts

A number of exploratory analyses were performed during the study but are not reported in the final manuscript
(e.g., a CTSL/druggability screen, scTenifoldKnk virtual knockouts, early HIF1A-knockout attempts, GSE131907
trajectory analysis, CAF/ECM niche exploration, a gene-level LASSO comparison, and alternative visualizations). Those scripts are not part of this
repository; only the scripts that generate the results, figures and tables in the article are included.
