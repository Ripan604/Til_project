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

