# Overall survival with stromal grade in each model

Run the following from the research package root after building paired/cache/manual_paired.csv. Both scripts use packages pinned in the clinical environment.

    python survival_update/stromal.py
    python survival_update/check.py

These are exploratory analyses of the previously examined public patient series. No split, variable choice or clinical utility claim was prospectively registered. All times are measured from diagnosis in days. Death from any cause is the event and a living person is censored at last contact. The 366 patients with known positive survival time, marker data, stage, sex and age had 79 deaths. Each comparison uses the same patients within its cohort.

## Model definitions

The reference model includes age per decade, sex with female as reference, stages II, III and IV versus I, and numerical stromal grade per level. The AI model adds the Saltz percentage per 10 percentage points. The epithelial model adds the intraepithelial grade per level. The model labelled both includes all three tissue measurements. The MSI subset includes 340 patients and 74 deaths. Models in that subset also use the ordered differentiation code and an indicator of MSI-high status. Dual MSI-H/POLE cases count as MSI-high, with MSS as reference. POLE-only and unclassified cases are omitted. The extra sensitivity model uses separate baseline hazards for MSS and MSI-high after diagnostic checks suggested a time trend in the MSI association.

Constant models fit all terms as common effects over follow-up. In the split models only the stromal slope varies across the intervals through and after 730.5 days. This retrospective choice follows the initial finding of non-proportional hazards. A patient contributes to the second interval only if followed beyond its start. Interval contributions are evaluated within a single time-dependent Cox model. Effects common across intervals are estimated jointly. The late-to-early stromal hazard ratio contrast uses the covariance of both log-hazard coefficients. The models use Efron ties and model-based two-sided Wald intervals. Treatment, MMR assay results and lymphovascular invasion are outside these models. Estimates are observational associations. A treatment recommendation cannot be inferred from them.

## Interpretation of outputs

- coefficients.csv contains all coefficients and hazard ratios. PH_rank_p is the lifelines test of scaled Schoenfeld residuals against ranked event time, computed only for constant models.
- stromal_interaction.csv gives the common versus split stromal likelihood-ratio test, the late-to-early hazard ratio contrast and the corresponding two-sided Wald test. Significance in a time interaction does not imply that either interval estimate individually excludes unity.
- nested.csv compares nested marker models of the same form in the same patients. For example, epithelial versus both tests the additional AI coefficient given both pathologist grades. Such tests measure association in the fitted data. Incremental predictive performance requires held-out assessment.
- MSI_stratified.csv contains the full split model with MSI-stratified baseline hazards.
- independent_verification.csv compares the fitted log-hazard coefficients, model standard errors and log partial likelihoods with those from a second implementation. The second solver uses one row per person and updates the stromal covariate at each event time. It reconstructs Efron risk sets directly.
- rank_score.csv uses the same independent solver to test additional time interactions. The time transform is the centered fractional midrank among observed deaths, with deaths sharing a time assigned the same value. For each event time, the solver augments the risk-set design with baseline covariates multiplied by the transformed time. It evaluates their score vectors at the fitted coefficients and uses the Schur complement of the nuisance information for their covariance. The global row tests all these interactions jointly and stage_block tests all stage interactions jointly. Under a split model, the diagnostic tests a common residual trend in stromal grade after allowing its two interval effects. The score-test implementation and handling of ties differ from the single-term scaled-residual procedure. These exploratory diagnostics should be identified separately.

Unadjusted exploratory diagnostic P values are sensitive to the choice of time transformation, sparse late risk sets and multiple comparisons. The split model does not establish a biological change at two years. The smaller patient series is nested within the larger one and provides no external validation.
