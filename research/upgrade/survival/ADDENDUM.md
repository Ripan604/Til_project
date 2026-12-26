# Overall survival analysis details
25 December 2026 | Locked before new data analysis | Phase 2

This specifies the implementation of item 5 in the previously locked plan, SHA-256 5cf0cd33cc87fc10c6158a16b1ab7519febfee1456b3c8ab137dc7dc17be31eb. All analyses are post hoc and exploratory. Only aggregate results and code will be exported. No treatment decision or replication is implied. No validation folds are needed for these explanatory models.

## Inputs and computing

- Preserve the participant order of paired/cache/manual_paired.csv (SHA-256 3549b74a83b49c86ab6497455a297e27f50446defef312e85efd8b2494f55a1f). Retain the archived eligibility rules and covariates from survival_update/stromal.py (1cf1002846212a768561507eeef6c07921c2ef37ff1f8b8e2499fa1eafc2be04) and survival_update/check.py (adc132f5d86b2d13303208ab405cdecc33984edf0cb73aa306d18be728adcee2). Keep the original file intact.
- Windows x64, Python 3.10.11, numpy 1.26.2, pandas 2.1.4, scipy 1.15.3, matplotlib 3.10.8, g++ 14.2.0 with OpenMP. Use double precision, at most two C++ threads and one BLAS thread. No fast-math assumptions.

## Model and estimation

Primary explanatory population is the previous complete-case 366-person colon overall survival cohort. The earlier nested 340-person sensitivity population requires differentiation and known MSI status (MSI-H including dual MSI-H/POLE versus MSS). Draw times from recorded overall survival in days, censor living participants at last contact and retain persons censored on event days in the risk set. Use Efron death ties within each MSI stratum in the sensitivity analysis. Include age per decade centred at 65, sex, indicator terms for stages II–IV versus I, original numeric epithelial and stromal grades per step, plus differentiation per step in the MSI analysis. Compare each specification with and without the Saltz score per ten percentage points. Keep scores continuous. Reference time is one year, 365.25 days.

For event day t use g(t) = log((t+30)/395.25). Include S × g(t) in both cohorts, plus E × g(t) in the stratified analysis. Maximise partial log likelihood minus 0.5 times the sum of squared time-interaction coefficients. No additional penalty. Death risk sets use common event time for everyone at risk. Report coefficients, hazard ratios and bootstrap uncertainty. Report the earlier two-year post hoc split as sensitivity only, never as a decision threshold.

## Diagnostic and inferential rules

Two exploratory interaction checks in the models including AI are the stromal log-time term in the 366 cases and the epithelial log-time term in the 340 cases. Compute two-sided, one-df score tests for each omitted interaction, retaining all other planned terms. Project the ordinary Efron score for the omitted term off the nuisance score using the ordinary risk-set information (one-step correction for nuisance shrinkage). Apply Holm to these two p values. Directional evidence requires a pointwise interval excluding zero and an adjusted p value under 0.05. The other model coefficients are descriptive with uncertainty.

Report the global, stage-block and individual diagnostic score tests for added interactions of baseline predictors with pooled centred midranks of event days within the cohort, accounting for tied failures and stratified risk sets. Use the same ordinary risk-set nuisance projection with the existing log-time terms included. Alongside this diagnostic at the penalised fit, calculate a conventional score diagnostic at an unpenalised refit with the identical covariate design. Diagnostic p values are approximate and descriptive, with no model revision if an omitted trend persists. Provide constant-effect conventional tests for comparison. No further time bases or subgroup searches.

## Bootstrap, plotting and checks

Use 10,000 nonparametric whole-participant draws with replacement within the two separate analysis populations. Use PCG64 seed 25122607 in cohort order (366 followed by 340), int64 draws. Use the same resamples across both AI variants in each cohort. Treat duplicates as replicated individuals in the Efron sums. Compute paired pointwise percentile 95% intervals from draws in which both fits converge. Flag and count failures including separation, singularity and nonconvergence, without replacement draws. Treat uncertainty as unstable if over 5% of draw pairs fail. Do not interpret the interval as a simultaneous band. Plot over the fifth to 95th event-day percentiles with observed numbers at risk. Export a uniform grid plus fixed 0.5-, 1-, 2-, 3- and 5-year evaluations inside that range.

Optimise via Newton steps with backtracking and a score or step convergence test. Require finite parameters, well-resolved information and convergence for each stored draw. Independently evaluate explicit Python risk sets without the compiled routine's grouping, refit by a separate numerical solver, compare gradients, information and penalties and check objective derivatives by central differences. The maximum absolute discrepancy for new point-estimate log coefficients must be below 0.000001. Cross-check the unpenalised, retrospective two-year split with a separate implementation as a sensitivity. Archive failures and discrepancies. Never search for a model that passes diagnostics.

