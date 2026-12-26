# Pathology review and decision record

**Study** — Whole-Tissue AI Scores and Compartment-Specific Lymphocyte Grades in Colon Cancer  
**Investigators named on the manuscript** — Govind Bhatia, Vanshika Miglani and Ripan Konar  
**Scope** — Exploratory secondary analysis and technical feasibility. This is a critical self-review, not a pathologist's opinion, review approval or authorship attestation.

## Questions about the clinical question and data

| Likely question | What the evidence permits | Where to check |
|---|---|---|
| What was the one primary question? | For the same patient, does pooled patch positivity correlate more strongly with the stromal grade than with the grade over malignant epithelium? The contrast was selected after seeing data. | Main II-B, III-A, Fig. 3, original plans |
| Was there an AI-assisted reader comparison? | No. The index measure is a published AI output and the reader grades were already recorded. There was no assisted arm, timing study or reader randomisation. | Article title and II-A, reader protocol |
| Is this a colorectal cohort or a colon cohort? | All 392 paired tumours are colon adenocarcinomas. None of 141 linked rectal cases had both grades. The broader colorectal survival comparison is separate. | Fig. 2, S6 |
| Did we use the hospital slides from Cai et al.? | No. The publication motivates the clinical question. Its CD3/CD8 locations, tumour centre and margin, are different axes from stroma and epithelium. No hospital training set was inferred from the article. | Main I, reference 3, pilot sources |
| Is the clinical denominator defensible? | The source audit reconstructs 556 AI records, 555 joined clinical records, 414 colon cases and 392 with paired grades. Median age differs between graded and ungraded patients. Selection bias remains possible. | S1, selection.py, independent.py |
| Were the exact same slides graded? | Barcode linkage identifies patients. Single diagnostic files in 389 patients reduce ambiguity without confirming the section. The 324 paired AI methods match at slide level. | II-A, III-A and III-B |
| Could Grasso's genomic exclusions matter? | Seventeen of the 392 are in S23. Restriction to 375 listed in S1 leaves a positive gap. The workbook and paper still differ on both counts and coding. Do not choose a merger solely by effect size. | S1 and results/source_exclusions.csv |
| Is grade 0 negative or missing? | Zero is a released grade for absent infiltration. Missing pairs were excluded. The study retains the four observed codes and tests all three monotone adjacent mergers. Only the original study records can establish the intended coding. | grading/audit.py, grades.py, Fig. 3 |
| Could ties or the same reader generate this pattern? | Kendall, polyserial modelling and Gaussian simulations address some distributional effects. The error grid is hypothetical. Correlated or differential reader errors and unequal reliability remain possible. | Table II, S1 and S2 |
| Does the binary comparison prove one grade is better? | No. The paired AUC difference spans zero and uses different target labels. It does not measure interchangeability. | Table II |
| Could the score reflect overall inflammation alone? | Human phenotype comparisons separate sparse from inflamed states better than contact with tumour cells. Bulk RNA has no spatial resolution. Compartment localisation remains untested. | III-C, Fig. 4, S2 |
| Is MSI an explanation? | The subgroup contrast is exploratory. The 61 MSI-high cases, differences in tie frequencies and possible restricted ranges limit interpretation. It is not a treatment interaction. | III-D, IV-B and S3 |
| Does the tissue denominator explain the attenuation? | Within the Zhang method the change was small and uncertain. A change across algorithms cannot isolate a denominator effect. | III-B and Table S1 |
| Are sites independent external validations? | No. Leave-one-site-out, site-weighted estimates and transfer of tissue labels answer different questions. The site prediction interval includes zero. | III-D and S3 |

## Questions about the microscope and the implementation

| Likely question | Resolution | Evidence |
|---|---|---|
| Were 20 actual H&E slides read? | Yes. The 20 open diagnostic SVS files each represent a different patient, with individual byte and checksum checks. The scan roster was selected by file size. | pilot20/source20.py, PLAN.md, S5 |
| How representative are those slides? | Five sites supplied them, one contributing half. The other 327 scans came from 16 sites. File size and native spacing matter even when map score medians overlap. | selection.py and results/selection.csv |
| Do the two pilots provide 32 independent observations? | No. Five scans overlap. Seventeen of the 20 patients also appear in the 392. The earlier pilot balances map-positive and map-negative fields. The later pilot screens tissue without labels. | III-E, S5 and pilot20/overlap.py |
| Are dark tissue pixels enough for QC? | They allow deterministic exclusion of much background, not proof of focus, tumour, absence of artefacts or usable margins. The tighter screens reuse accepted fields without replacement. The viewer records visibility and a reason for ungradable fields. | robustness/ and reader/ |
| Is 48 fields per slide enough? | Feasibility was met. Random split-half rankings change appreciably. The median difference between halves and field sensitivity are supplied. Forty-eight fields do not guarantee adequate clinical precision. | S5, split_halves.csv and field_resample_widths.csv |
| What is the denominator? | Each density divides predicted inflammatory nuclei by calibrated core area. U-Net is a pixel fraction. Neither estimates cells per square millimetre of tumour stroma. The two medians should not be subtracted as an agreement statistic. | Table S4 and Fig. S6 |
| Is an inflammatory nucleus a TIL? | Never assume so. The DigestPath analysis pairs all types before looking at the labels, counts misses and unmatched predictions and separates class 3 from broader immune labels. | Fig. S7, cells.py and results/cell_metrics.csv |
| Could the validation be circular? | Lizard used algorithmic assistance and expert refinement. DigestPath was held out of U-Net fitting and threshold choice, but whole-region performance was already examined. PanNuke contains some TCGA material. Exact pretraining overlap cannot be excluded. This is an annotation correspondence check. | PLAN.md and S5 |
| Why no validated tumour or stroma masks? | Both patch classifiers failed predefined checks. Even passing would identify a predominant patch label, not the location of a single nucleus. No cell compartment was assigned. | S4 and Table IV |
| Was a transformer trained or a complete clinical pipeline implemented? | Frozen feature demonstrations and statistical prediction are separate. The study did not train all proposed networks end to end, generate calibrated diagnostic heatmaps, grade the invasive margin or produce a decision-support product. | WORKFLOW.md and III-E |
| Where is the next check? | An offline viewer supports independent marking of 200 unique fields plus 20 delayed repeats with wider context. The reviewer has no predictions. No ratings exist. Both response quality and uncertainty are retained. | reader/Protocol.md and reader/summarise.py |

## Prognosis, reproducibility and blocking decisions

| Likely question | Answer | Evidence |
|---|---|---|
| Is there added prognostic value? | No clear gain in two-year performance after stage and both grades, with or without the extended covariates. Censoring, modest event counts and incomplete treatment data preclude a definitive negative conclusion. | Main III-F, Tables III–IV, S6 |
| Did proportional hazards hold? | The constant stromal effect violated the assumption. Continuous time effects, a stage diagnostic and pointwise uncertainty remain visible. The prediction analysis is a separate, internally evaluated penalised model. | Fig. 5, S6, survival/METHODS.md |
| What was independently recalculated? | A separate implementation rejoined source workbooks and checked grades, events, the primary bootstrap, matched measures, time-varying coefficients, risk sets and 20 prediction point estimates. This is software verification, not an independent clinical cohort or human sign-off. | independent.py, results/independent.txt |
| Does a local plan prove preregistration? | No. The chronology explicitly records post hoc checks and the Finnish timing exception. No DOI or public preregistration is claimed. | provenance/README.md, PLAN.md, SELECTION.md |
| Can anyone run it? | Offline checks use coded and aggregate outputs. Full inference requires the original data, compatible software and checkpoints. No protected images, predictions linked to personal identifiers or review data are uploaded. | Project README and technical instructions |
| What should happen before submission? | Resolve institutional review, author details, CRediT, interests, funding, rights, target journal, final human verification and public archive identifier. GitHub is a live repository. No publication or author consent can be inferred. | declarations.tex and reporting items 17–19 |

## Decisions a pathologist can make

1. **Cell reference.** Decide whether definite H&E lymphocytes are the primary reference or whether the aim requires an immunophenotyped T-cell reference. For feasibility use definite lymphocytes, preserve ambiguous cells and other inflammatory cells, and report each separately. For T-cell claims obtain co-registered CD3/CD8 sections and quantify alignment error.
2. **Anatomical reference.** Approve the counting boundary, exclude or label necrotic, benign, mucinous and lymphoid aggregate regions, define the invasive margin and agree on an edge convention. The conservative choice is to defer per-compartment densities until expert full-section regions and verified area measurements are available.
3. **Reader exercise.** Approve independent calibration cases, the proposed three-reader protocol, washout and disagreement handling. A single reader can assess usability and repeatability. Between-reader estimates require multiple readers. Keep ungradable fields missing, not zero.
4. **Clinical endpoint.** Choose whether validation should target spatial measurement or patient risk. Establish measurement validity first. Any prognostic extension needs a new case series, treatment and risk factors, outcome adjudication and a precision-based plan with the clinical team.

The original authors must resolve their coding and section linkage. The institution must determine research review requirements. Only contributors can verify their details, roles and final approval. No requests were sent on anyone's behalf during this audit.
