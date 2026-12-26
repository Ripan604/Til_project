# Post hoc scale and design checks

The local specification in ../REVIEW_EXTENSIONS.md preceded these two calculations. The original comparisons and observed subgroup difference were known. Both checks are exploratory. Their estimates and intervals do not alter the primary analysis or the original multiplicity families.

From the research directory, run `python upgrade/structure/review_extension.py` after preparing the input caches and running the original structure/msi.py script. The code checks the locked input fingerprints, reuses the original functions and prints only aggregate values. It requires Python with assertions enabled. The two random generators use NumPy PCG64 directly with the integer seeds shown below.

## A common latent scale

Use the same 391 primary tumours as the paired transcript comparisons. The five expression indicators are mean log-transformed expression over primary-tumour vials per patient. The image indicator is the Saltz score. Transform each of the six indicators to a standardised normal score using the inverse normal distribution evaluated at the sample mid-distribution function. For each grade, estimate three latent standard-normal cut points by adding 0.5 to each of the four category counts and transforming cumulative proportions with the inverse standard normal distribution.

For an indicator Z and ordinal grade G coded 0 through 3, the estimate divides the empirical covariance of Z and G (divisor n) by the sum of the standard-normal densities at the three cut points. Under a bivariate Gaussian model with a latent grade Y, the conditional mean of Z given Y is the latent correlation times Y. Integrating above each threshold gives this moment identity. The calculation uses the six-by-two indicator–grade moments from latent.targets before fitting any constrained factor model. It estimates a model-dependent association. It cannot correct measurement unreliability because no repeatability data are available.

Subtract the epithelial correlation from the stromal correlation for each indicator, then subtract the transcript difference from the AI difference. In 10,000 patient bootstrap draws (seed 26122601) sample 391 entire patient records with replacement. Re-estimate all normal scores, thresholds and correlations within each draw. Pointwise 95% percentile intervals use the 2.5th and 97.5th percentiles. All 10,000 were valid. The implementation cross-checks all 12 moments against an independent direct calculation with SciPy ranks on the full sample and selected expanded bootstrap samples.

| Indicator | Stromal | Epithelial | Difference | AI minus indicator difference (pointwise 95% interval) |
|---|---:|---:|---:|---:|
| Saltz | 0.464 | 0.312 | 0.152 | — |
| CD3E | 0.498 | 0.518 | −0.021 | 0.173 (0.067 to 0.279) |
| CD8A | 0.474 | 0.577 | −0.103 | 0.255 (0.147 to 0.364) |
| CD3D | 0.506 | 0.492 | 0.014 | 0.137 (0.028 to 0.244) |
| CD8B | 0.247 | 0.321 | −0.074 | 0.225 (0.111 to 0.340) |
| PTPRC | 0.351 | 0.364 | −0.014 | 0.166 (0.055 to 0.279) |

The Saltz difference was 0.152 (0.076 to 0.230). All five paired differences retained the same direction on this scale. Differences use unrounded estimates. The five intervals are pointwise and should not be read as a simultaneous confidence statement. A larger difference does not mean that the AI association with stroma is stronger than the gene association with stroma. In particular, CD3E, CD8A and CD3D each had a higher point estimate for stromal association than Saltz.

The table results and all interval limits are in results/common_scale.csv.

## Negative-direction design scenario

Among 392 cases, 59 MSI-high and two MSI-high/POLE cases formed the 61-case high group. The stable group included 302 cases. Eighteen cases had unknown status and 11 were POLE-only. Both latter groups remained in the primary analysis.

Use the original simulation model in msi.py. The two groups share the pooled grade probabilities of the 363 classified cases and latent between-grade correlation 0.60. The target population Spearman correlations in the 61-case group are 0.30 plus half the target difference for stroma and 0.30 minus half for epithelium. Both stable-group targets equal 0.30. The calibration therefore matches the observed difference between gaps, without requiring the simulated group gaps or grade distributions to equal the observed ones. The script checks the target against the source ranks and regenerates the original 10,000-draw null cutoff (1.9607361 for the absolute studentised statistic).

With target −0.2979825, 10,000 simulated studies (seed 26122602) yielded a mean estimated difference of −0.294. All were valid and 5,434 crossed the cutoff, or 54.34% (95% Wilson Monte Carlo interval 53.36% to 55.31%). A separate Wilson implementation verified both limits. The previously simulated positive target of +0.30 gave 56.49%. The two input magnitudes are slightly different. Neither the comparison nor the rejection frequency supplies additional evidence for the observed interaction. Monte Carlo uncertainty conditions on the fixed null cutoff and model assumptions.

The negative scenario is in results/negative_scenario.csv. The positive scenarios remain in results/power.csv.

