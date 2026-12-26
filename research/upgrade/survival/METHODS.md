# Overall survival with continuous grade effects

**Question.** Does the published whole-tissue score have an association with overall survival after allowing the stromal association to vary over follow-up? This exploratory reanalysis uses the same colon cases. The prior proportional-hazards diagnostics and post hoc split were known before signing the local addendum. There is no external validation. The survival analysis does not replace the original paired grade endpoint.

## Reproduction

In the project root containing paired/cache/manual_paired.csv, activate the pinned Python environment and place g++ 14.2.0 with OpenMP on PATH. Run in order.

    python -B upgrade/survival/fit.py
    python -B upgrade/survival/verify.py
    python -B upgrade/survival/plot.py

Tested on Windows x64. These steps took approximately 13, 6 and 4 seconds on the build machine. The first script compiles efron.cpp and creates local coefficient arrays under cache/. No downloads. The compiler and array files are excluded from the distribution. The local addendum identifies the exact ordered input SHA-256, environment, random seed and criteria. If the reproduced input file hash changes, reconcile the data release, row order, CSV encoding and numerical precision before further calculation.

## Model

At each failure day t the coefficient of stromal grade was β₀ + β₁ log((t+30)/395.25). The year-one value equals β₀. The stratified analysis used the same form for the intraepithelial coefficient, separate baseline hazards for MSS and MSI-high including MSI-H/POLE, and an additional adjustment for differentiation. Both models included age per decade, sex, stage indicators and both ordinal grades. Each was fitted with and without the AI percentage per ten percentage points. We subtracted half the sum of squared time-interaction coefficients from the Efron partial log likelihood. The time function uses the common risk-set event day. See [Therneau, Crowson and Atkinson](https://web.mit.edu/~r/current/lib/R/library/survival/doc/timedep.pdf).

Each cohort used 10,000 participant bootstrap draws with paired model refits and PCG64 seed 25122607. The solver treated repeated observations as separate individuals even in the Efron death sums. Resamples with singular information were counted and excluded from percentile intervals. In the 366-person cohort there were 9,820 valid pairs and 180 singular draws. In the 340-person MSI subset there were 9,812 valid pairs and 188 singular draws. Intervals are conditional on estimable resamples. Rare-event uncertainty may be understated. The plot covers the fifth to 95th percentiles of death times and displays pointwise 95% intervals with original numbers at risk.

We tested the interaction of stromal grade with log time in the AI-included 366-person cohort and the corresponding intraepithelial interaction in the AI-included 340-person stratified subset. The score tests used a one-step ordinary information projection to adjust for nuisance shrinkage, with Holm correction across two tests. For the residual diagnostics, we tested omitted products of predictors with centred midranks of event times, projecting off all fitted terms including the time interactions. This is a risk-set score diagnostic related to [Grambsch and Therneau](https://doi.org/10.1093/biomet/81.3.515). It differs from the earlier scaled Schoenfeld test for the two-period model. We also provide unpenalised score diagnostics with the same log-time design. All diagnostic p values are approximate and descriptive. No diagnostic was used to select another model.

## Results

| Quantity in AI-included models | Colon series | MSI-stratified subset |
|---|---:|---:|
| Patients and deaths | 366 and 79 | 340 and 74 |
| AI hazard ratio per 10 percentage points, 95% interval | 1.025 (0.738 to 1.365) | 1.011 (0.678 to 1.403) |
| Stromal log-time coefficient, 95% interval | −0.471 (−0.828 to −0.152) | −0.490 (−1.020 to 0.002) |
| Intraepithelial log-time coefficient, 95% interval | Constant term only | −0.397 (−0.981 to 0.117) |
| Prespecified score check, raw and Holm p | Stromal 0.0071 and 0.0142 | Intraepithelial 0.1571 and 0.1571 |
| Global residual trend p | 0.356 | 0.368 |
| Intraepithelial residual trend p | 0.583 | 0.458 |

The exploratory stromal trend criterion was met in the larger cohort. Its pointwise log hazard ratio at one year was 0.225 (−0.314 to 0.790) and at three years −0.268 (−0.874 to 0.311). Neither interval establishes the sign at that time. A downward slope is insufficient to infer a protective late effect. The epithelial interaction in the stratified subset was inconclusive. The colon stage IV component retained an unadjusted residual trend (p = 0.033, joint stage block p = 0.143). Global tests have limited sensitivity with these event counts. The uncertainty in the AI coefficient allows effects in either direction. Prognostic utility is not established by these association models.

## Numerical checks and file map

The compiled solver accumulates weighted risk moments by grade. An independent Python implementation expands explicit failure-day risk sets and solves score equations from zero with a hybrid root solver. An Efron log-likelihood comparison covered the constant, continuous penalised, continuous unpenalised and post hoc two-period specifications, with and without AI in both populations. Across 16 full-data fits the largest absolute coefficient difference was 1.04 × 10⁻¹² or less. The largest central finite-difference gradient discrepancy was below 1.97 × 10⁻⁸ and the corresponding information discrepancy below 2.78 × 10⁻⁹. The verification tolerance was 10⁻⁶.

- results/inputs.csv records ordered design and resampling digests. results/refits.csv gives convergence counts.
- results/coefficients.csv reports log hazard coefficients, exponentiated values and bootstrap intervals. For interaction terms the exponential is a ratio of hazard ratios per unit of transformed time.
- results/bands.csv supplies all plotted estimates and numbers at risk for results/effects.pdf.
- results/time_tests.csv gives the two score tests and Holm-adjusted p values. results/diagnostics.csv reports residual trends with and without the penalty.
- results/verification.csv gives numerical discrepancies. results/split_sensitivity.csv reports post hoc 730.5-day sensitivity fits with Wald intervals, including the earlier single split for stromal grade. No new split was selected.
- results/replicate_checks.csv verifies the handling of duplicated individuals. As an additional implementation check after the planned fits, the first, middle and final bootstrap samples in both cohorts and both AI specifications were refit by explicitly replicating records in Python. The largest absolute coefficient discrepancy across the 12 checks was below 1.12 × 10⁻¹¹.

