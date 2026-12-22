# exp1b_contamination_level_shift5

Contamination level epsilon (0.01 to 0.3) with outliers at 5 standard deviations, which DDC detects reliably (experiment 2). Shows the effect of cleaning at different contamination levels and where DDC breaks down.

## Setup

- Data: Friedman #1 (x1-x5 informative, remaining variables noise), predictors uniform on [0, 1]
- Contamination: cellwise paradigm of Alqallaf, Van Aelst, Yohai & Zamar (2009), X_tilde = (1 - B) X + B Z, B ~ Bernoulli(epsilon), Z ~ N(mean + shift * sd, (sigma * sd)^2) per column
- Cleaning: DDC (Rousseeuw & Van den Bossche, 2018)
- Selection: model-free backward elimination (Li, Cook & Nachtsheim, 2005) with the gridded Chi-Squared test
- Significance level alpha: 0.05
- Monte Carlo p-values (simulate): FALSE
- Replications per scenario: 200 (seed = 1 + replication - 1)
- Scenarios: 7
- Created: 2026-12-22 20:45:50, R version 4.6.2 (2026-10-29 ucrt)
- Each scenario x replication has 3 rows in the CSV, one per pipeline

## Settings that are the same in all scenarios of this experiment

- n = 100
- extra_noise = 0
- noise_sd = 1
- shift = 5
- sigma = 0.5
- placement = all
- contaminate_y = FALSE
- paradigm = cellwise

## Varied in this experiment

- epsilon

## Columns

- `experiment`: Experiment name.
- `scenario_id`: Scenario number within the experiment.
- `n`: Sample size.
- `extra_noise`: Pure-noise variables added on top of the 10 Friedman #1 variables.
- `noise_sd`: Noise sd of y in the Friedman #1 model.
- `epsilon`: Cellwise contamination probability (Alqallaf et al., 2009); for casewise, the row probability is 1 - (1 - epsilon)^(number of contaminable columns).
- `shift`: Distance of the outlier mean from the column mean, in column standard deviations (outliers ~ N(mean + shift * sd, (sigma * sd)^2); the same for y).
- `sigma`: Sd of the outliers, in column standard deviations.
- `placement`: Which X columns may be contaminated: all, informative (x1-x5) or noise (x6 onwards).
- `contaminate_y`: Whether the response was also contaminated (DDC then runs on [X, y]).
- `paradigm`: cellwise or casewise contamination.
- `n_variables`: Number of predictors p.
- `alpha`: Significance level of the gridded Chi-Squared backward elimination.
- `simulate`: Whether Monte Carlo p-values were used for sparse tables (FALSE = asymptotic p-values).
- `n_replications`: Replications per scenario.
- `true_variables`: Variables that truly drive y.
- `pipeline`: oracle = clean data; nonrobust = corrupted data; robust = DDC-cleaned data. All use gridded Chi-Squared selection.
- `selected`: Space-separated names of the selected variables.
- `tp`: True variables selected.
- `fp`: Noise variables selected.
- `fn`: True variables missed.
- `tpr`: tp / number of true variables.
- `fpr`: fp / number of noise variables.
- `f1`: 2tp / (2tp + fp + fn).
- `exact_recovery`: 1 if the selection equals the true set exactly.
- `jaccard_vs_oracle`: Jaccard index between this selection and the oracle selection.
- `runtime`: Elapsed seconds of the pipeline (robust includes DDC).
- `failed`: TRUE if the selection or DDC raised an error (counted as an empty selection / no cleaning).
- `ddc_precision`: Robust rows only: share of DDC-flagged cells that are truly contaminated.
- `ddc_recall`: Robust rows only: share of truly contaminated cells that DDC flagged.
- `ddc_flagged_cells`: Robust rows only: number of cells flagged by DDC (whole rows flagged count all their cells).
- `imputation_mse`: Robust rows only: mean squared error of the DDC-imputed X cells vs. the original, over contaminated cells.
- `contaminated_cells`: Number of contaminated cells (in X, plus y if contaminated).
- `contaminated_rows`: Number of rows with at least one contaminated cell.
- `replication`: Replication number within the scenario.
- `seed`: Random seed used for this replication (SEED + replication - 1, SEED = 1); identical across pipelines and scenarios, so data are paired.
- `r_version`: R version used.
