# Structure, MSI status and tissue source sites

This is an exploratory reanalysis of existing TCGA colon adenocarcinoma data. The implementation record is ADDENDUM.md, locked separately with SHA-256. The source study used one reader, a four-code spreadsheet and a three-category description without a confirmed mapping. No original grades or records were altered. The paired outcome D is the stromal minus intraepithelial Spearman correlation with Saltz. All uncertainty intervals are pointwise, not simultaneous.

## Reproduction

Run from the research project root with the recorded Python environment. Each script resolves paths relative to its own location. The two required input digest checks refer to paired/cache/manual_paired.csv and extension/rna/cache/extract.json. Local participant data do not belong in a shared archive. Run without optimisation to retain checks.

    python upgrade/structure/inputs.py
    python upgrade/structure/msi.py
    python upgrade/structure/sites.py
    python upgrade/structure/latent.py
    python upgrade/structure/validate.py
    python upgrade/structure/plot.py

NumPy PCG64 seeds are 25122603 for factor models, 25122605 for MSI and 25122606 for sites. The first command records fixed fold indices for the 391 sorted participants with matched expression. No patient IDs are exported. One BLAS thread was used. With the original local caches, the MSI and site tasks took tens of seconds and the ordinal bootstrap approximately four minutes. The final plotting command requires matplotlib. It reads only the aggregate site results.

## MSI interaction and sensitivity to sample size

The at-risk comparison here refers to the size of a rank correlation difference, without survival modelling. The MSI-high group included dual MSI/POLE tumours. D was −0.106 in 61 MSI-high tumours and 0.192 in 302 microsatellite-stable tumours. The other 29 retained their contribution to the primary estimate. The high-minus-stable difference was −0.298, with a 95% interval from −0.495 to −0.100 based on 10,000 stratified participant resamples.

The exact delete-one jackknife standard error was 0.1013. Studentising the group difference gave −2.941. On 10,000 random label permutations fixing the two sample sizes, 29 absolute statistics met or exceeded the observed magnitude. The two-sided plus-one probability was 0.0030, unchanged by the singleton Holm adjustment. All bootstrap draws and permutations were estimable. Group exchangeability is questionable if their grade frequencies or other distributions differ. Studentisation addresses scale differences but does not restore exact randomisation inference under a weak null.

For size and power, the prespecified Gaussian copula used pooled grade frequencies in 363 patients and latent grade correlation 0.60. The absolute studentised critical value came from 10,000 independent null simulations. Each additional grid value used 10,000 independent trials. The size estimate was 4.79%. Power at target differences 0.05, 0.10, 0.20 and 0.30 was 6.50%, 10.61%, 27.77% and 56.49%, respectively. These percentages approximate power under one specified population model. The positive scenarios do not reproduce the observed direction. The RNA-complete or survival samples were not substituted for these groups. Only one MSI interaction was tested and smaller effects were poorly detectable.

Files are results/interaction.json, copula.json and power.csv. The CSV includes Monte Carlo Wilson intervals. The high category count uses “high” and the upper bootstrap limit uses “high_limit”.

## Heterogeneity across collection sites

The 16 tissue source sites represented 2 to 143 participants each. Re-estimating the aggregate D after removing each site in turn gave values between 0.123 and 0.160. The largest site accounted for 143 cases. Each leave-one-site-out bootstrap was valid in all 10,000 draws. The relative stability of the pooled association does not establish a common site-level effect.

For 11 eligible sites representing 374 cases, random-effects restricted maximum likelihood gave a mean D of 0.109. The Hartung–Knapp 95% interval was −0.008 to 0.225 and the approximate 95% prediction interval was −0.129 to 0.347. The estimated between-site standard deviation was 0.091. With the Hartung–Knapp scale floored at one, the corresponding confidence limits were −0.009 to 0.227. This summary changes the weighting and excludes tiny sites from the synthesis only. The smaller-site estimates should be interpreted cautiously. Two of the 16 single-site contrasts were undefined because a grade was constant. At one eligible site (DM) 402 of 10,000 bootstraps were undefined. Its uncertainty is conditional on the 9,598 valid replicates. Unstable estimates, missing intervals and counts for all sites are explicit in results/sites.csv. A zero width at a two-participant site reflects degenerate resampling, not high precision.

Files are results/sites.csv, heterogeneity.json and site_sensitivity.pdf. REML minimises the negative restricted log likelihood, including a direct comparison with zero heterogeneity. An independent contrast-matrix implementation reproduced the mean, variance and confidence interval within 10⁻⁷.

## Ordinal latent structure

Five log-transformed RNA measurements were averaged across primary-tumour vials per patient before ranking. Continuous variables used empirical normal scores. The shared unit-variance factor was oriented towards CD3E. Both models allowed CD3E–CD3D and CD8A–CD8B residual correlations. A nested model added a Saltz–stromal residual correlation. This is a dependence parameter after accounting for the shared factor. With pooled measures it cannot locate a cell or isolate a biological mechanism.

Fit used unweighted least squares on 28 pairwise latent correlation moments. Continuous–ordinal moments divide the observed covariance with a standardised normal score by the sum of the normal densities at the grade thresholds. The ordinal–ordinal moment solves the thresholded Gaussian covariance equation for the original four-level codes. Thresholds derive from training counts with a 0.5 pseudocount in each of four categories. An analytic profiled residual-correlation fit and a separate nonlinear least-squares solver agreed to less than 10⁻⁸ in objective value for each original fit and twenty randomly weighted checks. Both original models were locally identified (Jacobian ranks 10 and 11), with positive definite covariance matrices. The original root mean squared error across the off-diagonal target moments declined from 0.1081 to 0.0967. Residual misspecification remains.

The five fixed folds held 79, 78, 78, 78 and 78 patients. Each training split alone defined both normal-score transforms and ordinal thresholds. For each held-out participant the conditional log density of the transformed Saltz score given RNA and both grades equals its log density conditional on RNA plus the log ratio of the grade rectangle probabilities given RNA with versus without Saltz. The bivariate rectangle integration used Gauss–Legendre quadrature with tail truncation at 12 standard deviations. On all original held-out cases the maximum absolute discrepancy versus adaptive integration was below 2 × 10⁻¹² for the probabilities. The same transformed scale was used for both models. A held-out log-score gain describes statistical prediction of the pooled score within this cohort, without any implication of clinical benefit.

Files are results/folds.json, factor_fits.csv and factor_summary.json. Fold −1 denotes the full-sample measurement model. The five held-out comparisons all favoured the expanded specification. Results are conditional on the fixed fold assignment. Bootstrap samples resampled within these folds with all copies kept together and paired models refitted throughout.

