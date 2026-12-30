# Final figure assembly (multi-panel layout)

The R scripts in `R/` write **panel-level** vector PDFs to `results/figures/`. This folder contains
the Python scripts that assemble 29 of the 32 submission figures (Figures 1–4 and 6–9; Figures
S1–S20; Figure S9b) at the 180-mm text width used for the manuscript figures (A4 layout with
1.5-cm side margins). Three figures are generated directly in R and are **not** assembled here:
Figure 5 (`R/119_figure5_viper.R`), Figure S3b (`R/116_locked_icb_figure.R`) and Figure S21
(`R/118_full_p8_ko_figure.R`). Those scripts write their final PDF/PNG files to `results/figures/`.

| File | Role |
|---|---|
| `compose_lib.py` | Layout engine: crops each panel to its ink bounding box, scales panels proportionally or to a fixed width, adds 3-mm row gaps and 4.5-mm label bands, puts **Arial Bold 8 pt** panel labels (A, B, C, …) at the top-left, writes a vector PDF plus a PNG preview. |
| `build_final_figures.py` | Figure specification (`SPEC`): which panel PDFs go into each figure, their order, and their widths; writes `<out>/<Figure>.pdf`, `<out>/build_report.json` (panel sizes and effective minimum font sizes), and `<out>/*_preview.png`. |

## Requirements

- Python 3
- `pymupdf` (`pip install pymupdf`)
- `numpy`
- Arial Bold (or a substitute bold sans font found automatically: Liberation Sans Bold / DejaVu Sans Bold)
  for the panel labels. If none is available, the built-in Helvetica-Bold is used.

## Usage

```bash
# after running the R scripts (see ../MANIFEST.md), so that results/figures/ is populated:
python figures/build_final_figures.py
```

Outputs are written to `figures/final/` (ignored by git). The script prints each figure's size and
checks that it fits within the 230-mm height limit; `build_report.json` records the same information.
It writes the 29 assembled figures only; Figure 5, Figure S3b and Figure S21 are produced by the R
scripts listed above.

Optional environment overrides, e.g. when the R results are stored outside the repository:

```bash
TAM_FIG_DIR=/path/to/results/figures TAM_FIG_OUT=/path/to/out python figures/build_final_figures.py
```

`TAM_FIXED_DIR` (default `figures/fixed/`) may contain font-embedded copies of individual panel
PDFs; they take precedence over the copies in `results/figures/` when present.

## Notes

- The R scripts that produce the panel PDFs are listed in `../MANIFEST.md`; redraw scripts
  (`41b_`, `44b_`, `50b_`, `51b_`, `37b_`, `redraw_3panels.R`, `nomogram_ggplot2.R`) regenerate
  individual panels from saved objects without repeating the heavy computations.
- `R/119_figure5_viper.R` writes the single-panel Figure 5 directly; `R/116_locked_icb_figure.R`
  writes Figure S3b (three panels, locked-signature ICB reanalysis) directly; `R/118_full_p8_ko_figure.R`
  writes Figure S21 (full P8 top-50 ortholog analysis in GSE131364) directly. None of these three
  files is listed in the builder's `SPEC`.
- `redraw_3panels.R` re-exports three panels at their final widths (Fig 1B heatmap 88 mm;
  Fig 9A pan-cancer forest 150 mm; Fig 7A nomogram 150 mm) into `results/figures/`; the assembly
  script reads the files from that directory, so run `redraw_3panels.R` before building.
- The embedded raster image in Figure 1A is the UMAP output of `25_discovery_figures.R`; all other
  panels are vector graphics.
