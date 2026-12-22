# Gridded χ² test: paper vs. `src/workflow/gridded_chi.R`

Source paper: Li, Cook & Nachtsheim (2005), JRSS-B 67(2), 285-299, "Model-free variable selection" (pp. 289-290).

## Paper's method
- Screening step 1: smooth y and x1 on X2, then take residuals. Uses OLS first-order residuals e_y|2 and e_1|2 (OLS residual coverage condition, Proposition 2).
- Cost of first-order OLS: it can leave nonlinear dependence in the residuals, so it can keep a few non-contributing predictors. This is accepted, since model-based selection refines the result later.
- Screening step 2: gridded χ² test of independence between two 1-D variables U and V.
  - For each k = 2..K (K = 10 in the simulations), cut U and V at k-1 equally spaced values, giving k² classes.
  - Run a χ² test for each k, then take the lower quartile of the K-1 p-values as the dependence measure.
  - Alternatives tried (Kallenberg-Ledwina rank test, quartile gridding) did worse than equal-spaced gridding.

## Matches in code
- Equal-width bins: `bin_variable` uses `seq(min, max, length.out = k + 1)` + `cut(include.lowest = TRUE)`.
- Loop `for (k in 2:K)`, default `K = 10`.
- One `chisq.test` per k.
- Result is `quantile(p_vals, 0.25)`.

## Code additions not in the paper
- `acceptSparseFlag`: drops zero-sum rows and columns (`remove_sparse_rows_cols`). Tables smaller than 2x2 are skipped, so p_vals can have fewer than K-1 entries.
- Warning fallback: when `chisq.test` warns, it reruns with `simulate.p.value = simulate` (Monte Carlo). The p-values are random, and no `set.seed` is in this file.
- `earlyEscapeFlag`: the loop `break`s on the first NaN p-value.
- Factor/character inputs are not binned; their levels are used directly.
- `bin_variable` errors on zero-variance continuous input.
- Returns `NA` if no valid test ran.
- `warning()`s (emitted regardless of `verbose`) for: empty rows/columns removed, a table below 2x2 skipped, a NaN p-value ending the loop, observations with NA excluded, and fewer than K-1 valid p-values. NaN arises from a zero expected count (empty row/column kept when `acceptSparseFlag = FALSE`) or non-finite input.
- `verbose` prints Reject/Accept at 0.05 and per-k p-values, with `(!)` marking warning-triggered ones.
- Optional plotting (`plotFlag`) of the contingency table.

## Concerns
- Lower quartile is taken over the kept p-values only, not all K-1. Skips or an early exit change the quartile. A warning is now raised when this happens.
- Untestable predictors (`NA` p-value) are never eliminated in `select_variables_w_gridded_chi`.
- `simulate = TRUE` gives random p-values unless `seed` is passed (to `gridded_chi_squared` or `select_variables_w_gridded_chi`), which calls `set.seed` once at the start.
- `Inf` in the data is rejected by `bin_variable` with a clear error. A predictor column named `target` is handled by `get_ols_res`.
- Early exit means later k are never tested.
- Min-max equal-width bins with outliers give many empty cells, and sparse-row removal then changes the table shape.
- This file does NOT do the OLS residual step. The caller must pass e_y|2 and e_1|2 as `u` and `v`.

## Related files
- `src/workflow/gridded_chi.R` (analyzed)
- `src/workflow/gridded_chi_select.R` (tagged later, not yet reviewed)
- Helpers: `methods/utils.R` (`create_contingency_table`, `bin_variable`, `remove_sparse_rows_cols`). A copy is at `bsc_backup/methods/utils.R`.
