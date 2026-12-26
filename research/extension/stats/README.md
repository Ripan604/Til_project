# What the uneven grade counts can explain

This is a retrospective exploratory check on the same 392 colon adenocarcinomas. The original four-grade Spearman contrast remains the primary result. Model choices for this extension were written down in [DESIGN.md](DESIGN.md) before computing the additional estimates. No separate validation cohort was used.

## Main findings

Uneven category counts produced a mean stromal advantage of 0.0257 when the two latent associations were constrained to be equal. The observed gap of 0.1460 was uncommon in this model. Several alternative calibration choices also gave small tail fractions. The simulations do not exclude other explanations, including measurement error, a misspecified latent distribution, different tissue sections or differences in how the reader assigned grades.

| Check | Intraepithelial | Stromal | Stromal minus intraepithelial, paired 95% bootstrap interval |
|---|---:|---:|---:|
| Polyserial, four levels | 0.327 | 0.468 | 0.141 (0.063 to 0.219) |
| Polyserial, grades 1 and 2 combined | 0.330 | 0.476 | 0.146 (0.016 to 0.281) |
| Increment in sample R² after including the other grade | 0.0060 | 0.0907 | 0.0848 (0.0438 to 0.1286) |

The fitted polyserial interval remained above zero after merging the intermediate grades. Both empirical rank approaches previously gave intervals crossing zero for this recoding. The discrepancy matters because the polyserial model estimates latent associations under stronger assumptions. Seven patients in each compartment had grade 3. The regressions cannot resolve how grades were assigned or which cells triggered the AI score.

## Simulation

For each patient generate three standard normal variables. Give each latent grade a correlation of 0.39731 with the latent AI score, the arithmetic mean of the two normal-score polyserial point estimates. Set the latent correlation between grades to 0.85608. This value solves for the observed between-grade midrank correlation of 0.65355 using integrated bivariate normal cell probabilities at empirical category thresholds. The corresponding residual correlation given AI is 0.82910. Each sample contains 392 independent simulated patients. Assign the observed histograms by sorting the latent grades separately. This fixes the two marginal counts exactly, including all ties. The score has no ties. The joint grade table can vary across draws.

The model reproduces the overall between-grade association closely (simulation mean 0.65247). It does not reproduce every cell. For example, two patients had epithelial grade 1 and stromal grade 0, compared with an expectation of 0.05 under the fitted fixed-threshold distribution. See grade_fit.csv. The fixed-threshold model provides the calibration. Simulations subsequently fix the margins by sorting.

| Scenario | Draws | Mean gap | Central 95% of simulated gaps | Directional fraction | Absolute fraction |
|---|---:|---:|---:|---:|---:|
| Calibrated | 200,000 | 0.0257 | −0.0510 to 0.1024 | 0.0930% | 0.0935% |
| Both AI correlations reduced by 0.10 | 20,000 | 0.0197 | −0.0603 to 0.0986 | 0.065% | 0.070% |
| Both AI correlations raised by 0.10 | 20,000 | 0.0309 | −0.0425 to 0.1048 | 0.125% | 0.125% |
| Latent grade correlation reduced by 0.10 | 20,000 | 0.0255 | −0.0617 to 0.1108 | 0.255% | 0.260% |
| Latent grade correlation raised by 0.10 | 20,000 | 0.0254 | −0.0380 to 0.0892 | 0.020% | 0.020% |
| Two-step polychoric fit of 0.81160 | 20,000 | 0.0253 | −0.0555 to 0.1067 | 0.175% | 0.180% |

The directional count was 186 out of 200,000 at or above the observed unrounded difference of 0.14602331535. Its Wilson 95% Monte Carlo interval was 0.0806% to 0.1074%. The absolute count was 187 out of 200,000 at or above that magnitude (0.0810% to 0.1079%). These intervals quantify finite simulation error only. Calibration uncertainty is excluded. These conditional model diagnostics are neither clinical probabilities nor confirmatory p-values. The unequal margins shift the centre of the simulated contrast above zero, so the absolute tail fraction need not equal twice the directional value. The alternative dependence estimate uses [Olsson's two-step polychoric approach](https://doi.org/10.1007/BF02296207).

## Ordinal and categorical models

The AI normal score is the standard normal quantile of (midrank − 0.5) divided by sample size, with the division occurring inside the quantile. For each ordered grade the cutpoints are normal quantiles of cumulative observed frequencies. Maximising the conditional probability of observed categories given AI yields a two-step [polyserial correlation](https://doi.org/10.1007/BF02294164) on the transformed scale. We resampled patient rows together 10,000 times, recomputing normal scores, cuts and correlations on each draw. The 2.5th and 97.5th percentiles provide pointwise limits. Combining grades 1 and 2 was a sensitivity check because the earlier analyses had already shown attenuation for this recoding.

The additive linear model used raw AI percentage as outcome, an intercept and six indicators for nonzero grades, with each reference at grade 0. The two 3-df heteroscedasticity-consistent HC3 Wald tests gave 90.01 for stroma (P < 0.001) and 2.88 for epithelium (P = 0.411). See the [jackknife covariance literature](https://doi.org/10.1016/0304-4076(85)90158-7). The full in-sample R² was 0.1620. Each unique increment subtracts the R² of the model retaining only the other grade. Their difference also equals the difference in the two marginal R² values. No coefficient assumes equal spacing across levels. These are descriptive sample fits and do not establish predictive gain. Twenty-one resamples lacked full design rank. The least-squares fitted values remain unique in those samples, so we retained them for the R² calculations. Do not use a bootstrap lower limit on a single nonnegative increment to test against zero.

## Reproduction and checks

Use Python 3.10.11 with the versions in requirements.txt. Generate the patient file following the parent analysis instructions. Source measurements are the [Saltz study](https://doi.org/10.1016/j.celrep.2018.03.086), [TCGA clinical resource](https://doi.org/10.1016/j.cell.2018.02.052) and [Grasso pathology tables](https://doi.org/10.1158/2159-8290.22532702.v1). From the analysis root run the two commands below. Both accept an optional path to the same patient CSV if it is elsewhere.

    python extension/stats/ordinal.py
    python -B extension/stats/check.py

The simulation seed is 840129, incremented by one per scenario. The paired bootstrap seed is 840128. The code checks all margins, grade counts, uniqueness, probability mass and selected simulated Spearman correlations. The independent numerical checks use an alternative probit-slope parameterisation, reversed ranks, regressions omitting every individual in turn for HC3, separate reduced least-squares models, symmetric calibration and exported aggregate results. No patient identifiers or individual clinical data are in the exported tables.
