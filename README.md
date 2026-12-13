# R-Plots

R scripts for generating statistical plots, including 3D scatter plots,
dimension-reduction examples, and visualizations of outliers and robust
regression.

## Repository layout

- `src/` contains the current plotting scripts, shared helpers, and generated
  images.
- `bsc_backup/` contains earlier research scripts, reports, and plot exports.

## Requirements

Install R, then install the packages used by the examples you want to run:

```r
install.packages(c(
  "scatterplot3d",
  "latex2exp",
  "ggplot2",
  "patchwork",
  "cellWise"
))
```

Some scripts use only a subset of these packages. For example, the standalone
base R outlier plot does not need `cellWise`, while the DDC examples do.

## Running examples

Run commands from the repository root so that the scripts' relative `source()`
paths resolve correctly. For example:

```sh
Rscript src/simple_3d_plot.R
Rscript src/sdr/sdr_vs_var_sel.R
Rscript src/robust/ols_outliers.R
Rscript src/robust/ddc_plot.R
Rscript src/robust/ddc_ols_outliers.R
```

The scripts save PNGs under `src/sdr/images/` or `src/robust/images/` and
print the output path when finished. The 3D scatter example writes to
`src/images/`.

## Plot examples

- `src/simple_3d_plot.R` creates a simulated 3D scatter plot.
- `src/sdr/sdr_vs_var_sel.R` compares predictor-plane and reference-cube
  geometries for simulated sufficient dimension reduction data.
- `src/robust/ols_outliers.R` illustrates marginal and structural outliers and
  their effect on ordinary least squares.
- `src/robust/ddc_plot.R` visualizes clean, contaminated, and DDC-imputed data.
- `src/robust/ddc_ols_outliers.R` compares OLS fits before and after DDC-based
  outlier handling.

Shared plot styling is defined in `src/theme.R`, and 3D plotting helpers are
in `src/3d_scatter_plot.R`.
