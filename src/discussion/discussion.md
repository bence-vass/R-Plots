# Discussion

Draft discussion based on the simulation study (see `src/simulation/chapter.md`). Statements marked *(to check)* are interpretations that the simulations do not test directly.

## 1. Main findings

- Cellwise contamination hurts the gridded Chi-Squared selection a lot, even at a low rate. With 2% contaminated cells the rate of exactly recovering the true set halves (0.755 to 0.410).
- Cleaning with DDC before the selection helps when DDC can detect the outliers. At 4.5 or more standard deviations from the column mean DDC finds 95% or more of the contaminated cells. With such outliers the cleaning recovers 92% of the F1 loss at 5% contaminated cells, 85% at 10% and 45% at 20%, and it stops working at 30% (experiments 1b and 2b). At 1% contamination it is as good as the clean data.
- The default outliers at 3 standard deviations are at the edge of what DDC detects (recall 0.18, half of the cells are detected at about 3.6 standard deviations). There the gain is small (+0.03 in F1, significant), which explains why the robust and non-robust pipelines were close in experiment 1.
- The cleaning rarely fully restores the oracle result. With perfect detection at 10% contamination (shift 10) the exact recovery is 0.49 against 0.755 for clean data. The exceptions are 1% contamination with outliers at 5 standard deviations (0.800) and large n with p = 10.
- The variable selection itself improves, not only the detection. At 5% contamination with outliers at 5 standard deviations the share of replications with all five relevant variables found rises from 0.07 to 0.75 (oracle 0.90), the mean number of false positives falls from 0.38 to 0.14 (oracle 0.17), and the mean set size rises from 3.6 to 4.9 (true: 5). The non-robust selection is too small, because x3 (quadratic) and x5 are lost first, followed by x1 and x2. Cleaning recovers x1, x2 and x4 completely and x3 and x5 mostly (0.82 and 0.90).
- The benefit is small or zero for outliers close to the data (3 standard deviations or less), for contamination of 20% of the cells, for whole-row (casewise) outliers, and when only noise variables are contaminated.
- The damage decreases with the sample size, so the benefit of cleaning is concentrated in small and medium samples.

## 2. Answers to the research questions

1. *How much does contamination damage the selection?* A lot: mainly through missed true variables (TPR falls from 0.98 to 0.64 at 10% contamination), while the false positive rate stays about the same.
2. *Does DDC recover the loss?* Partly. In the best cases it recovers most of the F1 but not the exact recovery.
3. *When does it work?* When DDC can detect the outliers. Its detection recall is 0.99 at 5 standard deviations, 0.18 at 3 and close to 0 at 1 to 2. The selection result follows the detection quality (compare Figures 2 and 7).

## 3. Interpretation

- **Detection is the bottleneck.** The robust pipeline is only as good as the cell detection. Where recall is low the robust and non-robust selection coincide. The transition is smooth but narrow: recall is 0.05 at 2.5 standard deviations, 0.47 at 3.5, 0.79 at 4 and 0.95 at 4.5, and the F1 gain follows it (Figure 9). The location of the transition is a property of DDC's cut-off, not of the selection method. *(to check: DDC standardises with a robust scale, which for uniform data is larger than the ordinary standard deviation, so an outlier at 3 ordinary standard deviations is only about 2.3 robust units away; this would explain why the transition lies above the 2.58 cut-off.)*
- **Breakdown point.** With detectable outliers DDC keeps a recall of 0.81 at 20% contaminated cells (90% of the rows) and breaks down between 20% and 30% (recall 0.25 at 30%). The gain from cleaning is largest at 10% (+0.28 in F1) and shrinks at higher rates because both detection and imputation get worse (Figures 10 and 11).
- **Cleaning also reduces false positives for the noise variables.** With outliers at 5 standard deviations the non-robust pipeline selects noise variables more often than the oracle (FPR 0.05 to 0.08 against 0.03), and DDC brings the rate to 0.02 to 0.03. A possible reason is that outliers create spurious dependence between noise variables and y, which cleaning removes. *(to check.)*
- **Which relevant variables are lost.** x4 (linear, largest coefficient) is almost always found, also on contaminated data. x3 (quadratic) and x5 (smallest coefficient) are lost first, and x1 and x2 (which enter only through the product sin(pi x1 x2)) next. A possible reason is that the first-order OLS residuals capture the nonlinear x3 effect and the weak x5 effect poorly, so their dependence on y is already hard to see on clean data (x3 and x5 are found in 0.95 of the oracle replications) and small disturbances remove it. *(to check.)*
- **The non-robust selection is too small, not too big.** Contamination mainly makes the test miss dependences (selected 3.0 instead of 5 variables at 10% contamination), and it adds only a few false positives. Cleaning gives back the true variables and at the same time keeps the false positives at the oracle level, so the improvement is not bought by selecting more variables.
- **Many contaminated cells.** At 20% contamination the cleaned selection is still smaller than the true set (3.3 variables) and finds all relevant variables only in 6% of the replications, so the cleaned result should not be trusted there.
- **Informative variables matter.** Contaminating only the noise variables barely changes the selection (exact recovery 0.685 against 0.755), contaminating the informative ones destroys it. The contamination mostly masks true dependences (TPR falls much more than FPR rises), although far outliers also raise the false positive rate of the non-robust pipeline (see below). *(to check: the test statistic on the residuals of the other variables may also amplify this effect.)*
- **Imputation is not free.** With a high share of affected rows (65% at epsilon = 0.1), a large part of the data is imputed, and the imputed values carry less information about the relation to y than the real ones. This explains why even perfect detection does not reach the oracle. The imputation error (about 0.09) is small in absolute terms but it enters the dependence test.
- **High false-positive protection.** DDC's precision is high (0.86 to 0.96 when outliers are detectable), so clean cells are rarely changed. Cleaning is therefore low-risk when contamination is moderate, with one exception: cleaning slightly hurt when only noise variables were contaminated (exact recovery 0.630 against 0.685). *(to check: within Monte Carlo error.)*
- **Cellwise versus casewise.** DDC is designed for cellwise outliers. Whole-row outliers were not detected at all (recall 0), and the selection broke down (F1 0.28). In practice the type of contamination has to be known or checked first.
- **Sample size.** With n = 1000 the non-robust selection is close to the oracle (exact recovery 0.76 against 0.83), because the contaminated cells become a small disturbance relative to the signal. The robust pipeline is not worse, but also has little to add.
- **Dimension.** More variables lower the recovery rate of all pipelines and increase the share of rows with at least one outlier (89% at p = 20, epsilon = 0.1), which supports using a cellwise repair rather than deleting rows.

## 4. Concerns about the methods

The study used the methods as they are. These are their known weaknesses (see also `src/workflow/gridded_chi_vs_paper.md`), and several of them show up in the results.

Gridded Chi-Squared test and backward elimination:
- **Equal-width bins are sensitive to outliers.** The grid is built between the minimum and the maximum of each variable. A few far-away values stretch the grid, most observations fall into a few cells, and many cells stay empty. Sparse rows and columns are then removed, which changes the shape of the table. This is probably the main mechanism behind the loss of power on contaminated data *(to check: not tested separately)*. The paper's alternative of quantile gridding did worse on clean data, so robustness to outliers was not the criterion.
- **First-order OLS residuals can leave nonlinear dependence.** Li et al. accept this, because it can only keep a few non-contributing variables. In the Friedman #1 data with its sine and quadratic terms it may also hide true variables, and it adds to the imperfect oracle (exact recovery 0.755 at n = 100).
- **Lower quartile over the kept p-values only.** Skipped tables (below 2x2) or an early exit reduce the number of p-values, and the quartile then differs from the one in the paper. This happens more on sparse tables, which are more frequent with outliers.
- **Early exit.** After the first NaN p-value later grid sizes k are never tested.
- **Untestable predictors are never removed.** A predictor with an `NA` p-value stays in the model.
- **Asymptotic versus Monte Carlo p-values.** The study used asymptotic p-values. For sparse tables (small expected counts) they are less reliable. With Monte Carlo p-values the result is random unless the seed is fixed.
- **No multiple-testing control.** Backward elimination at alpha = 0.05 tests every remaining variable in every step. This may explain the false positives of the oracle (FPR about 0.03 for the noise variables).
- **Cost grows with the number of variables.** Every step re-tests all remaining variables, so the runtime was about 4 times higher with 20 instead of 10 variables.
- **No OLS step inside the test.** The test only gets the two residual vectors. The residual step is done in the selection function.

DDC:
- **Detection depends on the outlier distance.** DDC flags cells from standardised cell residuals with a fixed cut-off (the 0.99 quantile). Outliers inside the normal range of the data are not flagged (recall 0.02 or less at 2 standard deviations or below).
- **Designed for cellwise outliers.** Whole-row outliers shifted in the same direction were not detected (recall 0).
- **Assumes roughly elliptical data and linear dependence between the variables.** The uniform predictors and the nonlinear Friedman relation are only an approximation. In this study the predictors were nearly independent, so DDC had little information to predict a cell from the other cells. *(to check: more correlated data may make DDC work better.)*
- **Breakdown with many contaminated cells.** At 20% contaminated cells (89% of the rows affected) recall was 0.02.
- **Imputation adds error.** Replacing a cell by a predicted value changes the relation to y. Even with perfect detection the imputation error on the contaminated cells was 0.09.
- **The response was not cleaned by default.** DDC ran on X only, except in experiment 6.

## 5. Relation to existing work

- Cellwise contamination and the propagation of outliers: Alqallaf et al. (2009). The results show this propagation in practice. A contamination of 10% of the cells touches 65% of the rows, and rowwise robust methods would not have enough clean rows.
- DDC (Rousseeuw & Van den Bossche, 2018) is designed for this setting, and its detection behaviour in the study (strong for far outliers, weak for outliers within the data range) agrees with the way it flags standardised cell residuals.
- Model-free variable selection (Li, Cook & Nachtsheim, 2005): the study adds the question of robustness to outliers, which is not part of the original procedure.
- *(to add)* Comparison with robust variable selection methods that handle outliers directly (for example robust regression based selection) as a literature review item.

## 6. Practical recommendations

- Screen the data for outlying cells before running the gridded Chi-Squared selection. If cells deviate by about 4 or more standard deviations from the column mean, clean with DDC first. DDC then detects most of them (recall 0.79 at 4, 0.95 at 4.5 standard deviations).
- Check the DDC output: low recall (few flagged cells in a data set that is known to be dirty), or a very high share of flagged rows, means that cleaning will not be reliable.
- For whole-row outliers use a rowwise detection method first.
- Expect cleaning to work well up to about 10% contaminated cells with detectable outliers (85% or more of the F1 loss recovered), only partly at 15% to 20% (67% and 45%), and not at all at 30%. Report the selection with care above 10%.
- For small samples (n of about 100) the selection is unstable under contamination, so a stability analysis (selection frequencies over resamples) is advisable.

## 7. Limitations

- One benchmark with uniform predictors; DDC assumes roughly elliptical data. Results for other distributions and nonlinear relations may differ.
- Outliers were normal and shifted in one direction. Other forms (heavy tails, both directions, correlated outliers) were not tested.
- Asymptotic p-values were used; Monte Carlo p-values might change the results for sparse tables.
- One-factor-at-a-time design. Interactions (for example epsilon with shift) are unknown.
- No paired significance tests yet. Differences of about 0.07 in exact recovery (for example at n = 100) are within the Monte Carlo error of 200 replications.
- The oracle itself is not perfect at n = 100 (exact recovery 0.755), so part of the difference between settings is due to the selection method.
- Only DDC was used as cleaning method; other robust alternatives were not compared.

## 8. Future work

- Paired tests and confidence intervals for the robust minus non-robust differences.
- A two-factor grid for epsilon and shift (heatmap of exact recovery) to find the working region of the cleaning step.
- Other outlier models: heavier tails, both directions, correlated cellwise outliers.
- Comparison with other robust preprocessing (for example winsorising, row deletion, other imputation methods) and with variable selection methods that are robust by construction.
- Joint handling of cellwise and casewise outliers.
- Tuning of DDC (tolerance level) with respect to the selection result instead of the detection quality.
- Application to a real data set with known data quality problems.

## 9. Conclusion

- Cellwise outliers are a real risk for model-free variable selection with the gridded Chi-Squared test.
- DDC cleaning is a useful, low-risk first step when the outliers are far away from the data and not too many. It reduces the damage, but it does not remove it, and it fails when the outliers cannot be detected.
