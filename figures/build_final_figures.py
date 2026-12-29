# -*- coding: utf-8 -*-
"""build_final_figures.py — compose the 29 submission figures assembled from panel PDFs
(Figures 1–4 and 6–9; Figures S1–S20; Figure S9b).

Three further submission figures are written directly by R scripts and are intentionally
not part of this assembly:
  Figure 5   -> R/119_figure5_viper.R  (results/figures/Figure5.pdf)
  Figure S3b -> R/116_locked_icb_figure.R (results/figures/FigureS3b.pdf)
  Figure S21 -> R/118_full_p8_ko_figure.R (results/figures/FigureS21.pdf)

Inputs
  Panel PDFs written by the R scripts into `<repo>/results/figures/`. If a font-embedded copy
  exists in `<repo>/figures/fixed/` (optional), it is preferred.
Outputs
  `<repo>/figures/final/<Figure>.pdf` (180-mm-wide vector PDFs, Cancers/MDPI text width) and
  `build_report.json` (panel widths/heights and effective minimum font sizes), plus PNG previews.

Usage
  python figures/build_final_figures.py
Optional environment overrides (e.g. when the R results live elsewhere):
  TAM_FIG_DIR   directory with the R-generated panel PDFs (default: <repo>/results/figures)
  TAM_FIXED_DIR directory with font-embedded panel copies (default: <repo>/figures/fixed)
  TAM_FIG_OUT   output directory (default: <repo>/figures/final)

Requires Python 3 with PyMuPDF (`pip install pymupdf`) and numpy.
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import fitz  # noqa: E402
from compose_lib import compose, crop_box, MM  # noqa: E402

FIG = os.environ.get("TAM_FIG_DIR", os.path.join(ROOT, "results", "figures"))
FIX = os.environ.get("TAM_FIXED_DIR", os.path.join(HERE, "fixed"))
OUT = os.environ.get("TAM_FIG_OUT", os.path.join(HERE, "final"))
os.makedirs(OUT, exist_ok=True)


def P(f):
    fp = os.path.join(FIX, f)
    return fp if os.path.exists(fp) else os.path.join(FIG, f)


def natural_mm(path):
    d = fitz.open(path)
    cb = crop_box(d[0])
    d.close()
    return cb.width / MM, cb.height / MM


def fit_w(path, cap=180.0, cap_h=225.0):
    w, h = natural_mm(path)
    return round(min(cap, cap_h * w / h), 1)


def one(p):
    return [[(p, None, fit_w(p))]]


SPEC = {
 "Figure1": [[(P("discovery_1_umap_subtypes.pdf"), "A", 88.5), (P("discovery_2_nmf_heatmap.pdf"), "B", 88.5)],
             [(P("discovery_3_program_subtype_dotplot.pdf"), "C", 180)]],
 "Figure2": [[(P("method_2a_cv_curve.pdf"), "A", 180)],
             [(P("method_2b_coef_path.pdf"), "B", 88.5), (P("method_2c_coef_bar.pdf"), "C", 88.5)]],
 "Figure3": [[(P("KM_TCGA-LUAD.pdf"), "A", 88.5), (P("KM_GSE68465.pdf"), "B", 88.5)],
             [(P("KM_GSE72094.pdf"), "C", 88.5), (P("KM_GSE31210.pdf"), "D", 88.5)]],
 "Figure4": [[(P("forest_multivariate.pdf"), "A", 168)],
             [(P("meta_forest.pdf"), "B", 168)],
             [(P("cindex_incremental.pdf"), "C", 145)]],
 "Figure6": [[(P("checkpoint_hla_boxplot.pdf"), "A", 88.5), (P("immune_scores_boxplot.pdf"), "B", 88.5)],
             [(P("metabolism_boxplot.pdf"), "C", 180)]],
 "Figure7": [[(P("nomogram.pdf"), "A", 148)],
             [(P("timeROC_all.pdf"), "B", 84.5), (P("calibration_all.pdf"), "C", 84.5)]],
 "Figure8": [[(P("drug_sensitivity_by_risk.pdf"), "A", 180)],
             [(P("axis_prob_diff_barplot_final.pdf"), "B", 180)]],
 "Figure9": [[(P("pancancer_p8_forest.pdf"), "A", 150)]],

 "FigureS1":  one(P("KM_combined.pdf")),
 "FigureS2":  one(P("forest_validation.pdf")),
 "FigureS3":  [[(P("icb_response_boxplot.pdf"), "A", 180)]],
 "FigureS4":  [[(P("egfr_km.pdf"), "A", 88.5), (P("smoking_km.pdf"), "B", 88.5)],
               [(P("tmb_km.pdf"), "C", 88.5)]],
 "FigureS5":  one(P("program_enrichment_dotplot.pdf")),
 "FigureS6":  one(P("macrophage_subtype_key_boxplot.pdf")),
 "FigureS7":  one(P("bootstrap_histogram.pdf")),
 "FigureS8":  one(P("nmf_rank_survey.pdf")),
 "FigureS9":  [[(P("crossk_overlap_heatmap.pdf"), "A", 180)]],
 "FigureS9b": [[(P("algorithm_overlap_heatmap.pdf"), "B", 180)]],
 "FigureS10": one(P("regulon_enrichment_p8.pdf")),
 "FigureS11": one(P("program_correlation_heatmap.pdf")),
 "FigureS12": one(P("subtype_marker_dotplot.pdf")),
 "FigureS13": one(P("figS13_hif1a_ko_deseq2.pdf")),
 "FigureS14": one(P("figS14_risk_cold_decomposition.pdf")),
 "FigureS15": one(P("figS15_hif1a_ko_module_direction.pdf")),
 "FigureS16": one(P("figS16_hif1a_ko_tf_target_direction.pdf")),
 "FigureS17": one(P("pancancer_program_heatmap.pdf")),
 "FigureS18": [[(P("tmb_cyt_quadrant.pdf"), "A", 88.5), (P("macrophage_subtype_heatmap.pdf"), "B", 88.5)]],
 "FigureS19": one(P("dca.pdf")),
 "FigureS20": [[(P("ml_combination_cindex.pdf"), "A", 88.5), (P("spp1_p1_response.pdf"), "B", 90)]],
}


def main():
    report = []
    for name, rows in SPEC.items():
        info = compose(rows, os.path.join(OUT, name + ".pdf"))
        report.append({"name": name, **info})
    json.dump(report, open(os.path.join(OUT, "build_report.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    for r in report:
        flag = "OK " if r["fits"] else "OVER"
        print(f"{r['name']:11s} {r['w_mm']:5.1f}x{r['h_mm']:6.1f} {flag}  " +
              " ".join(f"{p['label'] or '-'}{p['eff_pt']}" for p in r["panels"]))
    print(f"{len(report)} figures written to {OUT}")


if __name__ == "__main__":
    main()
