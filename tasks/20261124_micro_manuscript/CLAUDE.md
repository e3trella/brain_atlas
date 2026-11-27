# Microglia Manuscript Figures

Figures produced in this folder go into the final version of the manuscript. Every figure must meet the standard of a high-impact journal (e.g. Nature, Cell, Science) and be ready to place in a figure panel without manual touch-up.

This folder holds many subtasks. Each subtask follows the conventions in the root `AGENTS.md` (`TASK.md`, `config.yaml`, `scripts/`, `results/`, `logs/`). The rules below apply to all of them.

## Figure Style

- Output: vector PDF for every figure; add a PNG (300 dpi or higher) only for quick viewing. In plots with many points, such as UMAPs, rasterize the point layer only (e.g. `ggrastr`) and keep axes, text and legends as vectors.
- Size: set the final physical size in the script (mm or inches), using journal column widths, e.g. 89 mm single column and 183 mm double column. Do not rely on scaling the figure afterwards.
- Text: sans-serif font (Arial or Helvetica), 5–8 pt at final size, consistent across all figures. Embed fonts in PDFs.
- Lines: axis lines and ticks about 0.25–0.5 pt; no thick borders.
- Theme: clean and minimal; white background, no grey panel background, no gridlines unless they help reading values, no in-plot titles (titles belong in the figure legend).
- Color: one fixed color for each cell type, cell state, disease and region, reused identically across all figures and subtasks. Prefer color-blind-friendly palettes; avoid red–green contrasts as the only distinction. Use sequential palettes for continuous values and diverging palettes centred at a meaningful value (e.g. 0 for log fold change).
- Labels: readable axis labels with units; gene names in italics; no raw column names, underscores or code abbreviations in any visible text.
- Statistics: state the test, the multiple-testing correction and the unit of `n` (cells, samples or donors). Show significance as exact adjusted p-values or a documented star convention.
- Layout: align panels, keep legends compact, and do not leave large empty areas. Avoid 3D effects, shadows and unnecessary decoration.

## Shared Palettes

Decided 2026-11-24, reassigned 2026-11-25 (Mike). Use these exact values in every subtask (copy them into the subtask's `config.yaml`).

- Disease (Paul Tol muted, extended; related diseases share a hue family):
  - FTLD, AD, PD (red–purple): AD `#CC6677`, PD `#882255`, FTLD `#AA4499`
  - ALS, MS (blue): ALS `#6699CC`, MS `#88CCEE`
  - ASD, PTSD, MDD (green): ASD `#117733`, PTSD `#999933`, MDD `#44AA99`
  - Others: Healthy `#8C8C8C`, COVID-19 `#DDCC77`, Drug `#E69F00`, Huntington `#332288`, Alcohol `#661100`
- Healthy by age (darker with age): 0–19 `#D4D4D4`, 20–39 `#AFAFAF`, 40–59 `#808080`, ≥60 `#525252`
- Immune subtype, `mg_level3` (decided 2026-11-25; Paul Tol colours, none identical to a disease colour; C11_IRF4_striatum is excluded from the figures and has no colour):
  - Homeostatic (blue–cyan–mint): C1_Homeo_CX3CR1 `#4477AA`, C0_Homeo_LowFeature `#BBCCEE`, C9_Homeo_PCDH9 `#99DDFF`, C10_Homeo_GPR183 `#44BB99`
  - Inflammatory (red–orange): C3_Inflam_TMEM163 `#EE8866`, C7_Inflam_IL1B `#BB5566`
  - Other states: C6_Stress_HSP `#EECC66`, C2_Lipid_GPNMB `#9970AB`, C4_Ribo_MHC `#BBCC33`, C12_Prolif_MKI67 `#FFAABB`
  - Non-microglia: C8_BAM_LYVE1 `#66A061`, C5_T_NK_CD8 `#AA7744`

## Working Rules

- Ask before choosing a palette or naming convention that will be shared across figures, and record the decision in the relevant `TASK.md`.
- I often edit plotting code directly on the cluster. Re-read a script immediately before editing it, and keep my changes to styling.
- After producing a figure, view the PNG with the Read tool and check text size, overlaps, clipping and legend placement before reporting it as done.

## Plotting Interfaces

When I ask for a plotting interface (画图的接口), I will draw the figure myself in RStudio and adjust it by hand. Deliver it as follows:

- Split the work in two. A data script, run through `remote.sh`, does all heavy computation (loading Seurat objects, statistics, aggregation) and saves a small, tidy plot-ready table to the subtask's `results/` (`.rds` or `.csv`). The interface itself only reads that table and draws, so it runs in seconds in an interactive session.
- The interface is an R script under the subtask's `scripts/` that defines a plotting function returning a `ggplot` object (or a `patchwork` object). It does not save files or print the plot, so I can add layers, change the theme and call `ggsave()` myself.
- Expose the things I am likely to change as function arguments with sensible defaults: colors (defaulting to the shared palettes above), the order of groups, point and text sizes, which groups or genes to show, and labels. Keep the code inside the function plain ggplot2 so I can edit it directly.
- Put a short usage example at the end of the script, inside `if (FALSE) { ... }`, showing how to load the table, call the function and save the figure at its final size. Use paths relative to the repository root and say that RStudio's working directory must be the repository root.
- Render the figure once with the default arguments, view the PNG and check it against the Figure Style rules above, so the defaults already give a usable figure.
