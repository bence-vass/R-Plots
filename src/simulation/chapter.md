# Simulation study

Draft chapter based on the simulations in `src/simulation/`. All numbers are taken from the results in `src/simulation/v2/` (200 replications per scenario). Figures are produced by `src/simulation/plots/plot_results.R`.

## 1. Purpose

The gridded Chi-Squared variable selection (model-free backward elimination in the spirit of Li, Cook & Nachtsheim, 2005) assumes clean data. This study asks:

1. How much does cellwise contamination damage the selection?
2. Does cleaning the data with DDC (Rousseeuw & Van den Bossche, 2018) before the selection recover the loss?
3. Under which conditions does cleaning help, and when does it not?

## 2. Data

- Benchmark: Friedman #1, `y = 10 sin(pi x1 x2) + 20 (x3 - 0.5)^2 + 10 x4 + 5 x5 + eps`, `eps ~ N(0, sd^2)`.
- Ten predictors uniform on [0, 1]; only x1–x5 influence y, x6–x10 are noise. The truth is therefore known: a selection is correct when it equals {x1, ..., x5}.
- Default setting: n = 100, p = 10, noise sd = 1.

## 3. Contamination model

The cellwise contamination paradigm of Alqallaf, Van Aelst, Yohai & Zamar (2009) is used:

`X_tilde = (1 - B) X + B Z`, with `B ~ Bernoulli(epsilon)` drawn independently for every cell.

- The outlying values are `Z ~ N(mean_j + shift * sd_j, (sigma * sd_j)^2)`, so `shift` and `sigma` are in standard deviations of column j and do not depend on the scale of the data.
- Defaults: `epsilon = 0.1`, `shift = 3`, `sigma = 0.5`.
- Because every cell is hit independently, the share of rows with at least one outlier is `1 - (1 - epsilon)^p`. With p = 10 this is 9% at epsilon = 0.01, 40% at 0.05, 65% at 0.1 and 89% at 0.2. Methods that delete rows would therefore lose most of the data.
- The clean data, the corrupted data and the indices of the contaminated cells are all kept, so detection can be evaluated cell by cell.
- The casewise (rowwise) paradigm, in which a whole row is replaced, is used in one experiment for comparison.

## 4. Pipelines compared

All pipelines use the same data and the same gridded Chi-Squared backward elimination (alpha = 0.05, grid sizes k = 2, ..., 10, lower quartile of the p-values, asymptotic p-values).

| Pipeline | Input |
|---|---|
| Oracle | the clean data (upper bound) |
| Non-robust | the corrupted data |
| Robust | the corrupted data after DDC, using the imputed matrix |

## 5. Design

Seven experiments, each varying one factor around the default scenario:

| # | Factor | Values |
|---|---|---|
| 1 | contamination probability epsilon | 0.01, 0.02, 0.05, 0.1, 0.2 |
| 2 | outlier distance `shift` (sd) | 1, 2, 3, 5, 10 |
| 3 | sample size n x number of variables | n = 100, 200, 500, 1000; p = 10, 20 |
| 4 | noise sd of y | 0.5, 1, 2 |
| 5 | contaminated variables | all, only x1–x5, only noise |
| 6 | contaminated response | no, yes (DDC then runs on [X, y]) |
| 7 | paradigm at epsilon = 0.05 | cellwise, casewise |
| 2b | outlier distance, finer grid (follow-up to 2) | 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 8 sd |
| 1b | contamination probability with shift = 5 (follow-up to 1) | 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3 |

Experiments 2b and 1b were added after experiments 1–7. In experiment 2 DDC recall jumped from 0.18 (shift 3) to 0.99 (shift 5), and with the default shift of 3 the effect of cleaning in experiment 1 was small. Experiment 2b locates the jump with a finer grid (section 7.8), and experiment 1b repeats experiment 1 with outliers that DDC detects (shift = 5, section 7.9).

- 200 replications per scenario. Replication r uses seed r, so the three pipelines see the same data, and the scenarios of an experiment share the same clean data (paired design).
- Epsilon = 0 and shift = 0 are not simulated, because the oracle pipeline already is the clean case.
- Experiment 8 of the plan (other cleaning baselines) was not run.

## 6. Evaluation

Per replication and pipeline: selected set, true positives (TP), false positives (FP), false negatives (FN), TPR, FPR, F1, exact recovery (selection equals {x1, ..., x5}), Jaccard similarity to the oracle, runtime. For DDC: precision and recall of the flagged cells against the known contaminated cells, and the mean squared imputation error on the contaminated cells.

Results are reported as means over the replications. The standard error of an exact-recovery rate is at most 0.035 with 200 replications, so differences below about 0.07 in the unpaired means should not be interpreted. To compare the robust with the non-robust pipeline, the difference in F1 is computed per replication (both pipelines use the same data) and tested with a paired t-statistic (mean difference divided by its standard error; |t| > 2 is taken as a difference at roughly the 5% level, without correction for the number of scenarios). The number of replications in which the robust pipeline recovers the true set exactly while the non-robust one does not, and the reverse, is also counted.

## 7. Results

The oracle at the default setting (n = 100, p = 10) has exact recovery 0.755, TPR 0.978, FPR 0.033 and F1 0.973. It is not perfect because alpha = 0.05 produces occasional false positives and the test has limited power at n = 100 (it reaches TPR 1.0 from n = 200 on).

### 7.1 Contamination level (experiment 1, Figure 1)

| epsilon | rows with outlier | exact recovery: non-robust / robust | F1: non-robust / robust | DDC recall | DDC precision |
|---|---|---|---|---|---|
| 0.01 | 9% | 0.615 / 0.700 | 0.949 / 0.962 | 0.58 | 0.80 |
| 0.02 | 18% | 0.410 / 0.575 | 0.913 / 0.947 | 0.53 | 0.84 |
| 0.05 | 40% | 0.205 / 0.350 | 0.853 / 0.894 | 0.38 | 0.86 |
| 0.10 | 66% | 0.075 / 0.095 | 0.746 / 0.778 | 0.18 | 0.87 |
| 0.20 | 90% | 0.020 / 0.015 | 0.626 / 0.623 | 0.02 | 0.71 |

- Without cleaning, the exact recovery rate falls from 0.755 (clean data) to 0.410 at epsilon = 0.02 and to 0.020 at epsilon = 0.2. At epsilon = 0.02 the TPR falls from 0.98 to 0.88, while the FPR changes little (0.033 to 0.041).
- With DDC the exact recovery is higher than without cleaning for epsilon from 0.01 to 0.1, by 0.085, 0.165, 0.145 and 0.020. At epsilon = 0.2 the two pipelines are equal (0.015 against 0.020). The robust pipeline stays below the oracle at every epsilon.
- DDC recall decreases from 0.58 at epsilon = 0.01 to 0.02 at epsilon = 0.2 (Figure 7). Precision is between 0.80 and 0.87 for epsilon up to 0.1 and 0.71 at epsilon = 0.2.

### 7.2 Outlier size (experiment 2, Figure 2)

| shift (sd) | exact recovery: non-robust / robust | F1: non-robust / robust | DDC recall | DDC precision |
|---|---|---|---|---|
| 1 | 0.405 / 0.405 | 0.899 / 0.898 | 0.00 | 0.03 |
| 2 | 0.140 / 0.155 | 0.817 / 0.820 | 0.02 | 0.34 |
| 3 | 0.075 / 0.095 | 0.746 / 0.778 | 0.18 | 0.87 |
| 5 | 0.010 / 0.485 | 0.649 / 0.925 | 0.99 | 0.96 |
| 10 | 0.000 / 0.490 | 0.498 / 0.927 | 1.00 | 0.96 |

- For shift 1 and 2 the robust and non-robust pipelines give the same result (exact recovery 0.405 and 0.405 at shift 1; 0.140 and 0.155 at shift 2). DDC recall is 0.00 and 0.02.
- At shift 3 DDC recall is 0.18 and the exact recovery is 0.075 without and 0.095 with cleaning.
- At shift 5 and 10 DDC recall is 0.99 and 1.00. The F1 is 0.649 without and 0.925 with cleaning at shift 5, and 0.498 and 0.927 at shift 10. The exact recovery of the non-robust pipeline falls to 0.010 and 0.000, and that of the robust pipeline is 0.485 and 0.490.
- At shift 10 the robust pipeline stays below the oracle (exact recovery 0.490 against 0.755, TPR 0.90 against 0.98). The imputation error on the contaminated cells is 0.09, and 66% of the rows contain at least one contaminated cell.

### 7.3 Sample size and number of variables (experiment 3, Figure 3)

Exact recovery (oracle / non-robust / robust):

| n | p = 10 | p = 20 |
|---|---|---|
| 100 | 0.755 / 0.075 / 0.095 | 0.665 / 0.035 / 0.085 |
| 200 | 0.830 / 0.400 / 0.490 | 0.715 / 0.305 / 0.345 |
| 500 | 0.875 / 0.770 / 0.765 | 0.730 / 0.525 / 0.570 |
| 1000 | 0.830 / 0.760 / 0.825 | 0.635 / 0.505 / 0.505 |

- The exact recovery of the non-robust pipeline increases with n: at p = 10 from 0.075 (n = 100) to 0.760 (n = 1000), against 0.755 to 0.830 for the oracle. The gain from cleaning is +0.020, +0.090, -0.005 and +0.065 for n = 100, 200, 500 and 1000.
- At p = 20 all pipelines are lower than at p = 10 for the same n, and the gap between the oracle and the other pipelines is larger at n = 1000 (0.635 against 0.505 for both).
- The runtime per selection is about 0.9 s at p = 10 and about 4 s at p = 20.
- At n = 100 the difference between robust and non-robust (0.020 at p = 10, 0.050 at p = 20) is of the size of the Monte Carlo error (standard error of one rate up to 0.035).

### 7.4 Noise level of the response (experiment 4)

| noise sd | exact recovery: oracle / non-robust / robust | F1: non-robust / robust |
|---|---|---|
| 0.5 | 0.815 / 0.075 / 0.125 | 0.768 / 0.796 |
| 1 | 0.755 / 0.075 / 0.095 | 0.746 / 0.778 |
| 2 | 0.520 / 0.020 / 0.025 | 0.688 / 0.716 |

The exact recovery of the oracle falls from 0.815 to 0.520 when the noise sd of y increases from 0.5 to 2. The non-robust pipeline stays between 0.075 and 0.020. The F1 gain from DDC is +0.028, +0.032 and +0.028.

### 7.5 Where the contamination hits (experiments 5 and 6, Figure 5)

| contamination | exact recovery: non-robust / robust | F1: non-robust / robust |
|---|---|---|
| all variables | 0.075 / 0.095 | 0.746 / 0.778 |
| only x1–x5 | 0.050 / 0.105 | 0.755 / 0.787 |
| only x6–x10 (noise) | 0.685 / 0.630 | 0.964 / 0.959 |
| y clean | 0.075 / 0.095 | 0.746 / 0.778 |
| y contaminated too | 0.010 / 0.030 | 0.623 / 0.700 |

- Contaminating only x6–x10 gives an exact recovery of 0.685 (non-robust) and 0.630 (robust), against 0.755 for the oracle. Contaminating all variables or only x1–x5 gives 0.075 and 0.050 without cleaning and 0.095 and 0.105 with cleaning. With noise-only contamination the FPR is 0.050 (non-robust) and 0.058 (robust).
- With the response y also contaminated, the exact recovery is 0.010 (non-robust) and 0.030 (robust), the TPR 0.49 and 0.58, and the F1 0.623 and 0.700.

### 7.6 Cellwise versus casewise (experiment 7, Figure 5)

At epsilon = 0.05 (about 40% of the rows affected in both cases):

| paradigm | exact recovery: non-robust / robust | F1: non-robust / robust | DDC recall / precision |
|---|---|---|---|
| cellwise | 0.205 / 0.350 | 0.853 / 0.894 | 0.38 / 0.86 |
| casewise | 0.000 / 0.000 | 0.279 / 0.268 | 0.00 / 0.00 |

- With casewise contamination the F1 is 0.279 (non-robust) and 0.268 (robust), and the exact recovery is 0.000 for both. DDC flags none of the contaminated cells (recall 0.00, precision 0.002), although about 40 of the 100 rows are contaminated.
- With cellwise contamination at the same epsilon the F1 is 0.853 and 0.894.

### 7.7 Variable selection frequencies (Figure 6)

At epsilon = 0.05 the oracle has TPR 0.98 and FPR 0.03, the non-robust pipeline TPR 0.80 and FPR 0.06, and the robust pipeline TPR 0.85 and FPR 0.03. Figure 6 shows the selection frequency of each variable x1–x10 for the three pipelines.

### 7.8 Finer outlier-distance grid (experiment 2b, Figure 9)

Default setting (epsilon = 0.1, sigma = 0.5, n = 100, p = 10), shift varied in steps of 0.5 standard deviations. `dF1` is the paired gain in F1 (robust minus non-robust).

| shift (sd) | DDC recall | DDC precision | F1: non-robust / robust | exact recovery: non-robust / robust | dF1 (t) |
|---|---|---|---|---|---|
| 2 | 0.02 | 0.34 | 0.817 / 0.820 | 0.140 / 0.155 | +0.002 (0.6) |
| 2.5 | 0.05 | 0.78 | 0.787 / 0.810 | 0.075 / 0.140 | +0.023 (2.7) |
| 3 | 0.18 | 0.87 | 0.746 / 0.778 | 0.075 / 0.095 | +0.031 (2.9) |
| 3.5 | 0.47 | 0.93 | 0.725 / 0.805 | 0.045 / 0.105 | +0.080 (6.5) |
| 4 | 0.79 | 0.95 | 0.695 / 0.868 | 0.045 / 0.260 | +0.174 (14.0) |
| 4.5 | 0.95 | 0.96 | 0.661 / 0.903 | 0.030 / 0.410 | +0.243 (18.7) |
| 5 | 0.99 | 0.96 | 0.649 / 0.925 | 0.010 / 0.485 | +0.276 (22.2) |
| 6 | 1.00 | 0.96 | 0.613 / 0.927 | 0.015 / 0.490 | +0.314 (21.5) |
| 8 | 1.00 | 0.96 | 0.554 / 0.927 | 0.005 / 0.490 | +0.373 (24.0) |

- DDC recall rises from 0.05 at 2.5 standard deviations to 0.47 at 3.5, 0.79 at 4 and 0.95 at 4.5, and is 0.99 or higher from 5 on. Half of the contaminated cells are detected at about 3.6 standard deviations.
- Precision is 0.78 or higher from 2.5 on.
- The F1 gain from cleaning is significant from 2.5 standard deviations (t = 2.7), exceeds +0.08 at 3.5 and +0.17 at 4, and levels off at about +0.3 from 5 on.
- The F1 of the non-robust pipeline falls steadily with the shift (0.817 to 0.554). The F1 of the robust pipeline decreases from 0.820 at shift 2 to 0.778 at shift 3, rises to 0.927 at shift 6 and stays there.
- The exact recovery of the robust pipeline stays at 0.49 from shift 5 on, against 0.755 for the oracle.

### 7.9 Contamination level with outliers at 5 standard deviations (experiment 1b, Figures 10 and 11)

Shift = 5, sigma = 0.5, n = 100, p = 10, epsilon varied.

| epsilon | rows with outlier | exact recovery: non-robust / robust | F1: non-robust / robust | TPR: non-robust / robust | FPR: non-robust / robust | DDC recall / precision | dF1 (t) |
|---|---|---|---|---|---|---|---|
| 0.01 | 9% | 0.405 / 0.800 | 0.913 / 0.976 | 0.886 / 0.975 | 0.049 / 0.021 | 1.00 / 0.85 | +0.063 (9.2) |
| 0.02 | 18% | 0.175 / 0.735 | 0.843 / 0.968 | 0.792 / 0.962 | 0.072 / 0.022 | 1.00 / 0.88 | +0.125 (14.4) |
| 0.05 | 40% | 0.045 / 0.650 | 0.742 / 0.955 | 0.648 / 0.943 | 0.076 / 0.028 | 1.00 / 0.92 | +0.213 (19.3) |
| 0.1 | 65% | 0.010 / 0.485 | 0.649 / 0.925 | 0.533 / 0.889 | 0.067 / 0.026 | 0.99 / 0.96 | +0.276 (22.2) |
| 0.15 | 81% | 0.005 / 0.210 | 0.598 / 0.851 | 0.458 / 0.784 | 0.029 / 0.038 | 0.95 / 0.98 | +0.253 (18.7) |
| 0.2 | 90% | 0.000 / 0.050 | 0.528 / 0.727 | 0.395 / 0.619 | 0.030 / 0.044 | 0.81 / 0.98 | +0.199 (11.0) |
| 0.3 | 97% | 0.000 / 0.000 | 0.469 / 0.477 | 0.335 / 0.341 | 0.024 / 0.029 | 0.25 / 0.97 | +0.007 (0.5) |

The oracle has exact recovery 0.755, F1 0.973, TPR 0.978 and FPR 0.033.

- With detectable outliers DDC detects all outlying cells up to epsilon = 0.05 (recall 1.00) and 99% at epsilon = 0.1. Recall falls to 0.95, 0.81 and 0.25 at epsilon = 0.15, 0.2 and 0.3. Precision stays between 0.85 and 0.98.
- The robust pipeline has the higher exact recovery and F1 at every epsilon up to 0.2, with t of 9.2 and more. At epsilon = 0.3 the two pipelines do not differ (t = 0.5).
- At epsilon = 0.01 the robust pipeline reaches an exact recovery of 0.800 and F1 0.976, equal to the oracle within the Monte Carlo error (0.755 and 0.973).
- The share of the F1 loss (oracle minus non-robust) that cleaning recovers is 105% at epsilon = 0.01, 96% at 0.02, 92% at 0.05, 85% at 0.1, 67% at 0.15, 45% at 0.2 and 2% at 0.3.
- The F1 gain is largest at epsilon = 0.1 (+0.276) and decreases to +0.199 at 0.2.
- The non-robust FPR rises to 0.049 to 0.076 at epsilon from 0.01 to 0.1 (oracle 0.033), while the robust FPR is 0.021 to 0.028. The non-robust TPR falls from 0.886 to 0.335, and the robust TPR from 0.975 to 0.341.
- Compared with experiment 1 (shift 3), exact recovery of the robust pipeline at epsilon = 0.05 is 0.650 instead of 0.350, and at epsilon = 0.1 it is 0.485 instead of 0.095.

### 7.10 Quality of the selected variable sets (Figures 12–14)

The previous sections report F1 and exact recovery. The tables below look at the selected sets directly: are all five relevant variables found, how many noise variables are selected, and which single variables are lost. Values are over 200 replications (`quality_*.csv` and `frequency_*.csv` in the figure folder).

**Contamination level with outliers at 5 standard deviations (experiment 1b)**

| epsilon | all 5 relevant found (oracle / non-robust / robust) | mean false positives | no false positive | mean number selected (true: 5) |
|---|---|---|---|---|
| 0.01 | 0.90 / 0.52 / 0.89 | 0.17 / 0.25 / 0.11 | 0.84 / 0.81 / 0.90 | 5.06 / 4.68 / 4.98 |
| 0.05 | 0.90 / 0.07 / 0.75 | 0.17 / 0.38 / 0.14 | 0.84 / 0.69 / 0.88 | 5.06 / 3.62 / 4.86 |
| 0.1 | 0.90 / 0.03 / 0.53 | 0.17 / 0.34 / 0.13 | 0.84 / 0.73 / 0.88 | 5.06 / 3.00 / 4.58 |
| 0.2 | 0.90 / 0.00 / 0.06 | 0.17 / 0.15 / 0.22 | 0.84 / 0.87 / 0.79 | 5.06 / 2.13 / 3.32 |

**Selection frequency of the relevant variables (experiment 1b)**

| epsilon | pipeline | x1 | x2 | x3 | x4 | x5 | highest noise variable |
|---|---|---|---|---|---|---|---|
| 0.05 | oracle | 1.00 | 1.00 | 0.95 | 1.00 | 0.95 | 0.06 |
| 0.05 | non-robust | 0.84 | 0.84 | 0.17 | 0.99 | 0.41 | 0.12 |
| 0.05 | robust | 1.00 | 1.00 | 0.82 | 1.00 | 0.90 | 0.05 |
| 0.1 | non-robust | 0.62 | 0.69 | 0.15 | 0.99 | 0.24 | 0.09 |
| 0.1 | robust | 1.00 | 1.00 | 0.65 | 1.00 | 0.81 | 0.04 |
| 0.2 | non-robust | 0.44 | 0.39 | 0.09 | 0.87 | 0.20 | 0.05 |
| 0.2 | robust | 0.79 | 0.74 | 0.18 | 0.99 | 0.40 | 0.07 |

**Outlier distance (experiment 2b, epsilon = 0.1)**

| shift (sd) | all 5 relevant found (non-robust / robust) | mean false positives (non-robust / robust) | mean number selected (non-robust / robust) |
|---|---|---|---|
| 3 | 0.09 / 0.12 | 0.18 / 0.15 | 3.36 / 3.54 |
| 4 | 0.05 / 0.32 | 0.23 / 0.16 | 3.13 / 4.19 |
| 5 | 0.03 / 0.53 | 0.34 / 0.13 | 3.00 / 4.58 |

At the default setting of experiment 1 (shift 3) all five variables are found in 0.27 (non-robust) and 0.41 (robust) of the replications at epsilon = 0.05, and in 0.09 and 0.12 at epsilon = 0.1 (oracle: 0.90).

- The non-robust pipeline selects too few variables. At epsilon = 0.1 and shift 5 it selects 3.0 variables on average instead of 5, and finds all relevant variables in 3% of the replications.
- Cleaning with DDC brings the set size back to 4.6 to 5.0 for epsilon up to 0.1, and raises the share of replications with all five variables found from 0.07 to 0.75 (epsilon = 0.05) and from 0.03 to 0.53 (epsilon = 0.1).
- Which variables are lost differs. x4 is found in at least 0.87 of the replications in all pipelines. x3 is lost first (0.15 at epsilon = 0.1 without cleaning, 0.65 with cleaning, 0.95 for the oracle), followed by x5 (0.24, 0.81, 0.95) and x1 and x2 (0.62 and 0.69 without cleaning, 1.00 with cleaning).
- The mean number of false positives of the non-robust pipeline is 0.25 to 0.38 for epsilon from 0.01 to 0.1 (oracle 0.17). With cleaning it is 0.11 to 0.14, which is not higher than the oracle. No noise variable is selected in more than 0.12 of the replications.
- At epsilon = 0.2 the robust pipeline finds all five variables in 0.06 of the replications, selects 3.3 variables on average and has more false positives (0.22) than the non-robust pipeline (0.15), which selects only 2.1 variables.

## 8. Statements supported by the results

Paired comparison of the robust (DDC + gridded Chi-Squared) and the non-robust pipeline, 200 replications per scenario (`paired_tests.csv`, Figure 8). `dF1` is the mean gain in F1, `t` the paired t-statistic, and "better/worse" counts the replications in which only the robust or only the non-robust pipeline recovers the true set exactly.

| Scenario | dF1 | t | exact recovery: robust better / worse |
|---|---|---|---|
| epsilon 0.01 | +0.013 | 2.9 | 37 / 20 |
| epsilon 0.02 | +0.034 | 5.5 | 57 / 24 |
| epsilon 0.05 | +0.041 | 4.6 | 44 / 15 |
| epsilon 0.1 (default) | +0.031 | 2.9 | 12 / 8 |
| epsilon 0.2 | -0.002 | -0.3 | 0 / 1 |
| shift 1 | -0.001 | -1.0 | 0 / 0 |
| shift 2 | +0.002 | 0.6 | 5 / 2 |
| shift 5 | +0.276 | 22.2 | 95 / 0 |
| shift 10 | +0.429 | 27.1 | 98 / 0 |
| n = 200, p = 10 | +0.017 | 2.9 | 40 / 22 |
| n = 500, p = 10 | +0.001 | 0.2 | 23 / 24 |
| n = 1000, p = 10 | +0.007 | 1.9 | 34 / 21 |
| n = 100, p = 20 | +0.046 | 4.6 | 14 / 4 |
| n = 1000, p = 20 | +0.004 | 0.6 | 43 / 43 |
| only x1–x5 contaminated | +0.032 | 3.0 | 16 / 5 |
| only noise contaminated | -0.005 | -1.4 | 14 / 25 |
| y also contaminated | +0.077 | 5.2 | 6 / 2 |
| casewise contamination | -0.011 | -0.9 | 0 / 0 |

Statements:

1. The robust pipeline is better than the non-robust one for contamination of 1% to 10% of the cells (epsilon 0.01 to 0.1): F1 gains of +0.013 to +0.041, all with t > 2.9.
2. The robust pipeline is clearly better for outliers 5 and 10 standard deviations away: F1 gain +0.28 and +0.43, and in 95 and 98 of 200 replications only the robust pipeline recovers the true set. There is no replication in which only the non-robust pipeline does.
3. At the default setting (shift 3) the gain is small (+0.031) but significant (t = 2.9), and the robust pipeline recovers the true set exactly in 12 replications where the non-robust one does not, against 8 in the reverse direction.
4. The robust pipeline is better when the response is contaminated too (+0.077, t = 5.2), and when only the informative variables are contaminated (+0.032, t = 3.0).
5. The gain is not different from zero for epsilon = 0.2, for shift 1 and 2, for casewise contamination, and for noise-only contamination. For samples of 500 and more, the gain is not different from zero in most cases (t below 2 in 5 of the 6 scenarios with n = 500 or 1000).
6. For n = 100 and n = 200 the robust pipeline is better (+0.017 to +0.046, t from 2.0 to 4.6 for both p).
7. The robust pipeline is not significantly worse than the non-robust one in any scenario (smallest t = -1.4).
8. The gain is similar for all noise levels of y (+0.028, +0.031, +0.028).
9. In no scenario of experiments 1–7 does the robust pipeline reach the oracle, except for large n with p = 10 (n = 1000: exact recovery 0.825 against 0.830).
10. DDC starts to detect the outliers at about 3 standard deviations (recall 0.18) and detects half of them at about 3.6 standard deviations. Below 2.5 standard deviations it detects almost none (recall 0.05 or less). From 4.5 standard deviations the recall is 0.95 or higher (experiment 2b).
11. The gain from cleaning follows the recall: the robust pipeline is better from 2.5 standard deviations on (t = 2.7), clearly better from 3.5 (dF1 = +0.08, t = 6.5), and the gain stays at about +0.3 in F1 from 5 standard deviations on (experiment 2b).
12. With outliers at 5 standard deviations the robust pipeline is better than the non-robust one at every contamination level from 1% to 20% of the cells (dF1 from +0.063 to +0.276, t from 9.2 to 22.2). The gain is largest at 10% (experiment 1b).
13. At 1% contamination with shift 5 the robust pipeline is as good as the oracle (exact recovery 0.800 against 0.755). With 5% it recovers 92% of the F1 loss, with 10% 85% and with 20% 45%.
14. The robust pipeline reduces the false positive rate as well as raising the true positive rate when the outliers are at 5 standard deviations: FPR 0.021 to 0.028 against 0.049 to 0.076 (non-robust) for 1% to 10% contamination (experiment 1b).
15. At 30% contamination (97% of the rows affected) the robust and non-robust pipelines do not differ (dF1 = +0.007, t = 0.5), because DDC recall has dropped to 0.25 (experiment 1b).
16. The effect of cleaning depends on the outlier distance, not only on the contamination rate: at 5% contamination the exact recovery of the robust pipeline is 0.350 with shift 3 and 0.650 with shift 5.
17. With outliers at 5 standard deviations, cleaning improves the variable selection itself: the share of replications in which all five relevant variables are found rises from 0.07 to 0.75 at 5% contamination and from 0.03 to 0.53 at 10% (experiment 1b, section 7.10).
18. Cleaning does not cost false positives: the mean number of selected noise variables is 0.11 to 0.14 with cleaning against 0.25 to 0.38 without, and 0.17 for the oracle (epsilon 0.01 to 0.1, experiment 1b).
19. The non-robust selection is too small rather than too large: it selects 3.0 variables on average at 10% contamination (true: 5), mostly because x3, x5, x1 and x2 are lost. After cleaning x1 and x2 are found in all replications, x5 in 0.81 and x3 in 0.65.
20. At 20% contamination the robust pipeline still misses relevant variables (all five found in 0.06 of the replications) and has slightly more false positives than the non-robust one (0.22 against 0.15).

About 30 scenarios were tested without correction for multiple testing, so values of t close to 2 (for example n = 200 with p = 20, t = 2.05) are weak evidence.

## 9. Summary of the results

- Contamination of 2% of the cells lowers the exact recovery of the non-robust selection from 0.755 to 0.410, and 10% to 0.075.
- DDC raises the exact recovery above the non-robust level at epsilon from 0.01 to 0.1 and for shift of 5 and 10 standard deviations. The largest gains are +0.165 (epsilon = 0.02) and +0.475 (shift 5). It stays below the oracle in all scenarios.
- DDC gives no gain at epsilon = 0.2, at shift 1 and 2, with casewise contamination, and with noise-only contamination. For the sample sizes, the change in exact recovery is -0.005 at n = 500 (p = 10) and 0.000 at n = 1000 (p = 20).
- DDC recall is 0.99 or higher at shift 5 and 10, 0.18 at shift 3, and at most 0.02 at shift 1 and 2 and for casewise contamination. On the fine grid it is 0.47 at 3.5 and 0.79 at 4 standard deviations.
- With outliers at 5 standard deviations, DDC cleaning gives a higher F1 and exact recovery at all contamination levels up to 20% of the cells, recovers 85% of the F1 loss at 10% contamination, and has no effect at 30%.
- The runtime of the robust pipeline is within about 0.1 s of the non-robust pipeline in most scenarios (1.2 s against 1.1 s at n = 1000, p = 10; 5.5 s against 4.5 s at n = 1000, p = 20).

## 9. Limitations

- One benchmark (Friedman #1) with uniform predictors. DDC assumes roughly elliptical data, and the uniform distribution is only an approximation.
- Only normal outliers in one direction (positive shift).
- One selection method and one cleaning method; no other robust alternatives were tested (experiment 8 not run).
- Asymptotic p-values were used for speed. Monte Carlo p-values may change the selections on sparse tables.
- Paired t-statistics are used without a correction for the many scenarios, and with only 200 replications the differences at n = 100 are small.
- The scenarios were varied one factor at a time, so interactions (for example epsilon and shift together) were not studied.

## 10. Figures to include

Implemented in `src/simulation/plots/plot_results.R` (files in `src/simulation/v2/figures/`):

| Figure | File | Content | Message |
|---|---|---|---|
| 1 | `fig1_contamination_level.png` | exact recovery and F1 against epsilon, three pipelines | quick breakdown of the non-robust selection, DDC gain for small epsilon |
| 2 | `fig2_outlier_size.png` | F1 against shift (left), DDC precision and recall against shift (right) | sharp detection threshold between 3 and 5 sd |
| 3 | `fig3_sample_size_dimension.png` | exact recovery against n, panels for p = 10 and 20 | damage shrinks with n |
| 4 | `fig4_response_noise.png` | exact recovery and F1 against the noise sd of y | gain is the same at all noise levels |
| 5 | `fig5_contamination_placement_response_paradigm.png` | F1 bars for the contaminated variables, the response, and the paradigm | damage comes from the informative variables; casewise breaks DDC |
| 6 | `fig6_selection_frequency.png` | heatmap of how often each variable is selected | which variables are lost and which are added |
| 7 | `fig7_ddc_quality_vs_epsilon.png` | DDC precision and recall against epsilon | breakdown of the cleaning step |
| 8 | `fig8_paired_f1_gain.png` | gain in F1 from DDC (robust minus non-robust) with 95% interval, all scenarios | robust is better in many scenarios and significantly worse in none |
| 9 | `fig9_outlier_size_fine.png` | F1, DDC precision and recall against shift on the fine grid (experiment 2b) | where DDC starts to detect |
| 10 | `fig10_contamination_level_shift5.png` | exact recovery and F1 against epsilon with shift = 5 (experiment 1b) | effect of cleaning when the outliers are detectable |
| 11 | `fig11_ddc_quality_vs_epsilon_shift5.png` | DDC precision and recall against epsilon with shift = 5 | breakdown point of DDC |
| 12 | `fig12_variable_sets_vs_epsilon_shift5.png` | share with all 5 relevant variables found, mean false positives, mean set size against epsilon (experiment 1b) | does cleaning improve the selected set |
| 13 | `fig13_variable_sets_vs_shift.png` | same three measures against the outlier distance (experiment 2b) | where the selection starts to improve |
| 14 | `fig14_selection_frequency_shift5.png` | selection frequency of x1–x10 for four contamination levels (experiment 1b) | which variables are lost and recovered |

`summary_<experiment>.csv` in the same folder contains the means and standard errors for the thesis tables.

Existing figures that fit this chapter (`src/out/`, from `src/robust/`): `contamination.png` (cellwise versus rowwise contamination pattern), `ddc_plot.png` and `ddc_plot_residuals_ti.png` (what DDC flags and imputes), `ddc_ols_outliers.png` (effect on an OLS fit).

Suggested additional figures (not yet implemented):

- Box plots of the paired F1 difference per replication (the mean and interval are in Figure 8).
- Heatmap of exact recovery over epsilon and shift (needs the two-factor grid, not run yet).
- Scatter plot of one Friedman variable against y for the clean, corrupted and DDC-imputed data.
- Table of runtime per pipeline and scenario.

## 11. References

- Alqallaf, F., Van Aelst, S., Yohai, V. J., & Zamar, R. H. (2009). Propagation of outliers in multivariate data. *Annals of Statistics*, 37(1).
- Li, L., Cook, R. D., & Nachtsheim, C. J. (2005). Model-free variable selection. *Journal of the Royal Statistical Society B*, 67(2), 285–299.
- Rousseeuw, P. J., & Van den Bossche, W. (2018). Detecting deviating data cells. *Technometrics*, 60(2).
- Friedman, J. H. (1991). Multivariate adaptive regression splines. *Annals of Statistics*, 19(1).
