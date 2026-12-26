# Update for version 1.3.0

See [the pathology review](../pathology/REVIEW.md) and [analysis notes](../pathology/README.md). The current manuscript includes ten supplementary pages, nine supplementary figures, 884 checked entries in 274 groups, 69 DigestPath regions, the full-slide pilot replay and case-selection checks. The sensitivity analysis replays the grade draws as post hoc contrasts. The original equivalence family is unchanged. The public GitHub record does not supply a DOI. No investigator verification or clinical approval is implied. The older audit below documents the state of version 1.2.0, including at that point no public deposit. Its statements about correspondence do not establish current correspondence status.

---

# Scientific revision and audit record

**Whole-Tissue AI Scores and Compartment-Specific Lymphocyte Grades in Colon Cancer**

Govind Bhatia, Vanshika Miglani and Ripan Konar

## Integration of the 20-slide technical pilot

The primary cohort remains 392 and the primary difference remains 0.146 (0.072 to 0.219). A distinct pilot on 20 slides tested file matching, spatial map reconstruction and physical calibration of random fields. Seventeen patients also contributed to the main cohort. Five slides were in the map-guided experiment. Those experiments used different selection rules and counting windows. We did not pool them or use them as independent validation.

Sections II-F and III-E describe the two sampling designs and their results. Section IV-B addresses how cell type, sampled area and tissue selection limit comparison. Supplement S5 contains the full slide table (S4) and a new prediction overlay (Fig. S6). The new illustration uses the first four sampled fields on S01. It reproduces the model counts and predicted pixels from those fields without embedding a source scan. It is illustrative and supplies no human labels.

## Revision following methodological review

* Sections II-B and S2 distinguish retrospective selection, dated local plans, later exploratory checks and the Finnish timing exception. Inspect provenance/README.md at the archive root.
* Section III-C reports a paired stromal minus epithelial ranking probability of 0.069 (95% interval −0.003 to 0.139). The 49 inflamed and 61 excluded cases contribute to both estimates. The ordering is uncertain.
* Section IV-B and S3 show higher median AI scores in MSI-high tumours. The pairwise tie counts are descriptive. They cannot rule out range restriction. Section IV-A covers reliability and range differences in the RNA comparison.
* Table IV marks the nuclear endpoint as not tested. Table V lists eight practical checks. The largest adjusted RNA probability rounds to 0.0311 throughout.
* Only known authorship and study facts are stated in the article. Only Ripan Konar’s university and student address are documented. Remaining affiliations, ORCIDs, designation of the corresponding author, funding, interests, author roles, ethics determination and human verification still require author input. The checklist identifies reporting gaps. No DOI or institutional decision is asserted here.

## Additional checks on 26 December 2026

The common-scale analysis of 391 tumours estimated a difference of 0.152 (0.076 to 0.230). All five pointwise contrasts with gene-specific differences were positive. Three genes individually had a higher stromal correlation than the score. This does not correct measurement error. A separate model calibrated to the observed negative subgroup difference rejected the null in 5,434 of 10,000 draws. This is a design sensitivity check. See structure/REVIEW_METHODS.md and REVIEW_EXTENSIONS.md.

The article reports the limits of the grading map and section match. It does not assume a reply from the investigators. The reference audit in CITATION_REVIEW.md distinguishes full text, abstracts and metadata. The numerical inventory separates checked sequences from values requiring contextual review.

## Evidence by phase

| Phase | Work and files under research/upgrade | Finding, decision and limitation |
|---|---|---|
| 0 | ANALYSIS_PLAN.md, literature/, Reference_Index.html and the earlier feasibility review | Targeted searches returned 207 records, 163 after deduplication. Ten were marked for comparison. No paired CPTAC field was verified. The article supplied by the students has an accessible supplement but a public individual-level release of its original series remains unverified. |
| 1 | paired_tests.py, error_channels.py, structure/, results/ | Four codes and 392 patients retained. Original difference 0.146 (0.072 to 0.219). The latent residual 0.371 (0.264 to 0.474) and held-out gain 0.058 (0.025 to 0.093) met the joint exploratory criterion. The five AI versus RNA contrasts passed Holm. The high-minus-stable difference was −0.298 (−0.495 to −0.100). Site-weighted interval −0.008 to 0.225. Human inflamed versus excluded ranking 0.564 (0.452 to 0.669) was inconclusive. No independent confirmation. |
| 2 | survival/fit.py, efron.cpp, verify.py, plot.py, METHODS.md | Stromal log-time coefficient −0.471 (−0.828 to −0.152), supported. Stratified epithelial interaction −0.397 (−0.981 to 0.117), inconclusive. Global diagnostic probabilities 0.356 and 0.368. Residual stage IV trend and sparse events limit conclusions. Extended two-year AUC change −0.011 (−0.032 to 0.023) from earlier paired refits. |
| 3 | imaging/design.py, validate.py, finnish.py and results/ | The 80-slide compartment study was planned only. The map-guided and technical pilots had separate protocols. Raw stroma precision was 59.8% (55.6–63.9) and 70.3% (64.6–75.5). Both classifiers failed the joint benchmark gate. External Finnish recall 90.4% (88.4–92.1) versus 69.2% (66.2–72.0) is descriptive. Nuclear localisation was not tested. The field proxy was inconclusive. |
| 4 | literature/cptac.json, original feasibility review | No validated combined compartment and cell pipeline. No CPTAC density, survival, RNA or grade replication is claimed. Linked follow-up and event counts remain unverified. |
| 5 | Figs. 4 and 6, main Table IV, Section IV-C | Construct validity audit. Paired comparison of two grades, three overlapping external workbooks and five molecular measures. No claim of a new compartment detector, calibrated clinical tool or reader agreement. |
| 6 | Separate Overleaf project, main.tex and supplement.tex | Eight-page article and nine-page supplement. Six main and eight supplementary figures, five main and five supplementary tables, TRIPOD+AI and REMARK maps. Remaining author details, roles, institutional determination, funding, interests and author verification remain outstanding. |
| 7 | build.py, audit.py, links.py, results/metric_ledger.csv and reference_check.csv | 795 numerical entries in 235 checks compared with underlying sources. Zero mismatches at reported precision. No overfull box exceeding 5 pt, unresolved reference or missing citation. All 36 main bibliography destinations match the source records. Some sites challenged automated access. No claim of universal accessibility or complete human verification. |

## Locked decisions and deviations

* The original contrast and historical inspections predate this revision. The local plan was recorded on 25 December 2026 at 15:48:55 IST in the earlier repository at 65932f38669a8ff9f42542a5bc9271eff0aefcf3. A copy is preserved by SHA-256. The current analysis specification was committed at 19:27:02 IST in 28e877f. The three module addenda preceded the corresponding aggregate outputs. The detailed Finnish exception follows below. No public registration or external timestamp.
* The imaging addendum at 5943294 named the Finnish check before benchmarking. The more detailed Finnish file was saved at 19:38:17 and hashed at 19:38:18. Inference logging began at 19:38:25 and results were saved at 19:42:13. The Git commit 6b71c17 occurred at 19:48:14 **after** inference. Its subject incorrectly suggests the commit itself preceded inference. File times are local evidence only. The analysis remains exploratory.
* The previously reported adjacent grade merger remains descriptive. The original paired resampling vectors were unavailable. No recoding was repeated to generate a new equivalence result. A fourth slot was reserved with no rejection for both families. Unrounded contrasts and independent resampling streams explain small differences between historical and revised intervals.
* A single-factor measurement model with an additional residual correlation replaced an unidentifiable free stromal factor, as documented in the original plan. The comparison measures residual dependence. Site and participant estimands have different weights.
* The 80-slide planning exercise used a balanced draw over stage, site, file size and score strata. Three of 28 margins exceeded an absolute standardised difference of 0.10. Maximum 0.114. Expected full transfer was 50,146,346,153 bytes. No slides were downloaded for that 80-slide protocol. At between-slide SD 0.25 and 10% loss, simulated correct classifications at true 0, −0.20 and +0.20 were 83.29%, 91.39% and 91.64%. At ±0.15 they fell below 40%. These are design calculations, not observations.
* No verified paired compartment masks or typed cell reference on the analysed tissue was available. Tissue patches cannot supply valid densities or error bounds for individual cells. The compartment-specific per-mm² comparison, multi-model nuclear agreement, density prediction and CPTAC steps were not executed. No reader was simulated or recruited. The prior student classifier demonstration is separate from the clinical analysis. The technical pilot uses the fixed compact U-Net for pixel area. Its separate training benchmark is outside the paper.
* For clinical links the private crosswalk can be rebuilt locally with source checks. Rights for redistribution of the combined patient-level table and author approval are unverified. Only aggregate data, public reference information and code are delivered. No patient identifiers, images from original TCGA slides for retraining, or pretrained weights are included as data. No authors were contacted. No files were deposited publicly.
* The symptom reported as a dollar sign before 12 was absent in the original source. S12, S23, the original NCT DOI and both parenthesis pairs were already intact. Reference numbering was rebuilt. The reference manager shortcuts were removed. The current bibliography uses canonical DOI links and one NCI documentation link. Registry probes in the prior review returned 23 matches and two errors. The two previously blocked article records were cross-checked against saved metadata. The new archive adds primary XML or dataset provenance. The numbered HTML index provides backup routes.
* The code checks selected metric sequences, matrix arithmetic, paired output identities and model calculations. Layout parameters, dates, source descriptions and all labels inside rendered figures are outside a comprehensive automated numerical proof. A clean rerun of all downloads and legacy slide extraction has not been certified.

## Editorial changes

| Earlier version | Current version |
|---|---|
| Main contrast followed by partly disconnected secondary analyses | One paired endpoint. Separate tests of competing interpretations, anchored to the same patients. |
| Differences between RNA and AI inferred informally | Direct paired comparisons with five-test correction and new conditional measurement model. |
| Historical grade regrouping and tissue denominator interpretations | Explicit coding uncertainty, graded error scenarios, paired equivalence tests and inconclusive denominator effect. |
| A post hoc survival split in the main analysis | Continuous time-varying effects with pointwise bands. Historical split appears in S6. |
| File-size-selected image pilot | Original bias disclosed. Full benchmark and external Finnish patches test the tissue models. No extension of failed classifiers to nuclear location. |
| Unknown stage counts omitted and decision units mixed | Table I includes 11 unknown stages. All reported net benefits use a scale per 100. |
| Secondary colorectal and map questions in the main narrative | S5 and S6 hold the separate spatial and broader colorectal results. References close the article. |

| Dimension | What changed | What still needs new evidence |
|---|---|---|
| Strength of main finding | Paired tests, additional human scoring, RNA, residual dependence, misclassification and site sensitivity now quantify several competing explanations. | A pathologist and the source authors must resolve coding and section identity. Multiple readers and an independent cohort are required for reproducibility. |
| Novelty | A pooled score is examined against evidence about tumour contact, immune abundance, tissue area and site variation. | Existing compartment-specific methods limit algorithmic novelty. Validated joint tissue and cell labels, external data and more clinical events are needed for localisation and utility. |
