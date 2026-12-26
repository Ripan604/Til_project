# Whole-Tissue AI Scores and Compartment-Specific Lymphocyte Grades in Colon Cancer

Govind Bhatia, Vanshika Miglani and Ripan Konar

## Research review · version 1.3.0

[Faculty brief](research/pathology/MEETING.md) · [IEEE paper](reports/Colon_Cancer_Lymphocyte_Assessment.pdf) · [Supplement](reports/Measurement_Validity_and_Prognostic_Analyses.pdf) · [Review questions](research/pathology/REVIEW.md) · [Editable IEEE sources](manuscript) · [Data sources](research/pilot20/SOURCES.md)

**Research use only.** The authors' final verification, complete disclosures and institutional review determination are outstanding. No clinical validation, regulatory authorisation, external patient validation, DOI or peer review is claimed.

| Question | Finding |
|---|---|
| Which grade tracked the pooled score? | In 392 patients the stromal minus epithelial correlation difference was 0.146 (95% interval 0.072 to 0.219). The difference weakened after combining the middle grades. |
| Did the image implementation run? | All 20 scans passed. A complete second pass reproduced all 960 field totals. There was patient overlap with the main analysis. |
| Is an inflammatory prediction a lymphocyte? | In annotated DigestPath biopsy fields, 761 of 1,147 matched a lymphocyte. This recovered 31.5% of the labelled lymphocytes. These figures cannot calibrate TCGA measurements. |
| Is there demonstrated prognostic gain? | Added two-year discrimination and clinical net benefit were not established. |

The [technical review](research/pathology/README.md) gives commands to rerun all new analyses. To reproduce the main uncertainty checks and reader tooling, use a fresh environment as specified there. The reader [protocol](research/pathology/reader/Protocol.md) and viewer generator ship without any images, keys, approvals or real ratings. The public manuscript omits private contact details and uses a design schematic in Fig. S4 in place of the local tissue thumbnail. The original data and precomputed parameters are subject to source-specific restrictions. The [reference index](manuscript/Reference_Index.html) contains fallback routes for sources that block automated retrieval. Download it before opening locally.

### Offline checks

Starting in a clean clone before generating any output, run

    python -B verify_archive.py
    python -B research/pilot20/verify.py
    python -B research/upgrade/refit.py offline
    python -B provenance/verify_history.py

With the scientific environment installed, also run

    python -B research/pathology/test.py

[Source selection](research/pathology/results/selection.csv) · [Grade sensitivity](research/pathology/results/grade_changes.csv) · [Cell estimates](research/pathology/results/cell_metrics.csv) · [Pilot robustness](research/pathology/robustness/results) · [Independent reconstruction](research/pathology/results/independent.txt) · [Numerical review](research/upgrade/results/number_review.txt)

## Study and provenance

Analysis software and aggregate results for a retrospective study of paired histological grades in 392 TCGA colon adenocarcinomas. The analysis compares published whole-tissue AI scores against two separate grades. It includes a secondary mortality analysis, tissue classification benchmarks and two image pilots. This work does not validate cell localisation, clinical use or an individual prediction tool.

## Verification from the extracted directory

Use CPython 3.10.11 with assertions enabled. The first two commands use the Python standard library. The third requires Git. No network access is needed.

    python verify_archive.py
    python research/upgrade/refit.py offline
    python provenance/verify_history.py

Read provenance/README.md for the dated plans, commit corrections and limits of the evidence. Local plans were not publicly preregistered. The code checks 884 numerical entries across 274 groups. To compare the results with the supplied LaTeX, use python research/upgrade/audit.py manuscript in a fresh working copy. The latter operation updates the local metric ledger.

## Contents

* research/upgrade/REPRODUCIBILITY.md gives the source-data workflow, package versions and seeds. The full workflow requires a separate working copy, original repositories, licensed access as applicable and sufficient storage.
* research/upgrade/Reference_Index.html links to the journal and dataset records. The article bibliography and access checks are listed in research/upgrade/results/reference_check.csv.
* research/upgrade/results contains the metric ledger, group summaries, patient-level association estimates in aggregate, nonlinear measurement checks, and post-review checks. See msi_margins.csv, phenotype_grade_difference.csv and the two further checks in structure/results/common_scale.csv and structure/results/negative_scenario.csv.
* research/upgrade/structure, survival and imaging contain the corresponding scripts and aggregate outputs. The earlier comparisons use the other modules in research. Distributed source records are limited to metadata. Data supplied by TCGA and contributing investigators remain subject to their respective access and use terms. Do not attempt re-identification.

## Twenty-slide technical feasibility pilot

Coded slide and field results, original local plan records and source acquisition instructions are in research/pilot20. Check the 960 sampled fields offline with

    python research/pilot20/verify.py

Run python research/upgrade/pilot_artwork.py in the analysis environment to rebuild Figure S6 and the rows of Table S4 from saved predictions. Original images are required for new inference. The project checkpoint for the compact U-Net is in the separate faculty package and is omitted from this archive. See research/pilot20/README.md for the limitations and exact inputs. These 20 slides share five scans with the map-guided pilot. Do not combine the counts.

## Map-guided image pilot

The 12-slide pilot needs original images and additional storage. After assembling the primary data, the historical order within research/extension was slides/single.py, slides/verify_masks.py, slides/acquire.py for indices 0 through 12, slides/pairs.py, then vision/pilot.py, colour.py, alignment.py and visuals.py in vision. The image pipeline requires its source checkpoints. Only the 12 smallest eligible slides out of 13 selected for convenience supplied both patch classes. The exported summaries support the reported field comparison. Nuclear compartment was not tested.

## Scope

The study used published scores and new model predictions on sampled tissue. No new reader, clinical or external patient validation is claimed. OpenAI Codex assisted with retrieval, programming, statistics, figures and drafting. The automated checks do not substitute for human verification. No original patient linkage, individual images, trained weights, journal texts or teaching examples are included. File versions and distribution terms for original data remain with their source providers.

# How to inspect the analysis chronology

These are **local, unsigned records** for the colon cancer TIL study. Original results had already been seen. The additional analyses and the later checks are exploratory. Dates are in Indian Standard Time (UTC+05:30) on 25 December 2026 unless otherwise stated. No prior public registration, trusted time authority, third-party witness or proof of the first execution is implied.

## Inspect the two original plan histories

From the extracted archive root with Python and Git installed, run

    python provenance/verify_history.py

The script checks the Git objects and commit chain, compares the plans with the distributed files and verifies the recorded aggregate file hashes. It clones two small bundles in a temporary directory. To read the histories manually in new directories, use

    git clone -b plan provenance/phase0.bundle criteria-history
    git clone -b plan provenance/analysis.bundle methods-history
    git -C criteria-history show 65932f3:ANALYSIS_PLAN.md
    git -C methods-history log --reverse --format=fuller
    git -C methods-history show 28e877f:ADDENDUM.md
    git -C methods-history show 5943294:imaging/ADDENDUM.md
    git -C methods-history show 6b71c17:imaging/FINNISH_LOCK.md

The same original plan has SHA-256 5cf0cd33cc87fc10c6158a16b1ab7519febfee1456b3c8ab137dc7dc17be31eb in both repositories. The text exports phase0-history.txt and analysis-history.txt give full identifiers and local commit dates. The file output_times.csv records the local modification times and fingerprints of selected original results relative to research/upgrade. ZIP extraction times are immaterial.

## Chronology

The primary comparison dates to 24 December 2026 and the field pilot to 25 December according to retained local file dates. Their findings informed the later criteria. There is no claim that the primary comparison was prespecified.

| Time | Evidence | Scope |
|---|---|---|
| 15:48:55 | 65932f3 | Original decision criteria in the first repository, with earlier results known. |
| 19:27:02 | 28e877f | Identical plan, human comparisons, statistical procedures and input fingerprints in the analysis repository. |
| 19:27:11 | 6ab3808 | Survival specifications. |
| 19:32:47 | 5943294 | Imaging design, including the general Finnish check. |
| 19:32:54 | a6bc3aa | Measurement model, MSI and site specifications. |
| 19:34:01–19:34:44 | Aggregate files | Image design at 19:34:01, survival coefficients at 19:34:07, MSI test at 19:34:25 and human linkage at 19:34:44. Earlier cache writes included model arrays. |
| 19:38:17–19:42:13 | Local files | Detailed Finnish specification last written at 19:38:17, SHA-256 record at 19:38:18, local log created at 19:38:25, Finnish confusion counts saved at 19:42:13. |
| 19:48:14 | 6b71c17 | **After Finnish inference.** The subject of this commit incorrectly suggests the commit itself preceded inference. The general plan predates the saved counts. |
| 20:15:54 | 15e6ec5 | Original manuscript revision and results. Commit body corrects the Finnish timing. |
| 20:20:34 | c8f5131 | Post hoc descriptive checks requested after seeing the earlier associations. See research/upgrade/REVIEW_CHECKS.md. |
| 20:21:22–20:21:23 | Local files | Group distributions and paired phenotype probability difference. |
| 20:28:29 | 2ced6b6 | Updated article, checks and two new aggregate tables. |

The record continues on 26 December 2026.

| Time | Evidence | Scope |
|---|---|---|
| 12:55:13 | 5cfd7c6 | REVIEW_EXTENSIONS.md records two post hoc checks after the first findings were known. |
| 13:18:42 | c47805f | Common-scale RNA and negative subgroup scenario outputs, revised manuscript and audit. |
| 13:58:12 | b8de614 | Separate pilot repository. Plan for 20 slides after the primary and map-guided results were known. |
| 14:32:45 | f654754 | Separate pilot repository. Coded field counts, map results and technical checks. |
| 15:50:47 | 9fbe2a7 | Article integration, Table S4, four-field prediction overlay and numerical audit. |

For the separate pilot history, run python research/pilot20/verify.py. This verifies the recorded plan and results. The cohort overlap check and choice to illustrate the first four accepted fields of slide S01 were made after the pilot. The two pilot samples overlap and must not be pooled.

The six analysis commits from 15e6ec5 through 9fbe2a7 are supplied as raw Git commit objects, top-level tree objects and results-tree objects. They can be inspected without redistributing the older manuscript and historical graphics. The verification script checks the parent chain, both review plans and five result blobs. These are partial object records. The two bundles contain the complete earlier plan histories through their stated endpoints.

**Interpretation.** An ordered Git history gives evidence about the preserved versions. Local dates and file modification times can be changed. The chronology cannot rule out an earlier unrecorded examination of the data. Subsequent archival publication cannot retrospectively preregister this study.

