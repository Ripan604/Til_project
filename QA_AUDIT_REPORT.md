# Checks for the public IEEE documents

The article and supplement report an exploratory analysis. They have not been accepted for publication. The authors have yet to confirm contributions, funding, individual disclosures, the institutional determination and final scientific sign-off.

## Public package

The public rendering omits author contact information. Figure S4 uses the sampling schematic already present in the repository. The manuscript links to this code and the prior v1.3.0 baseline. The numerical tables and input datasets are unchanged from the corresponding analyses. Source-line locations in the result ledger are relative to manuscript/. The record of earlier research remains under research/ and provenance/.

| Check | Outcome |
|---|---|
| Integrity | Run verify_archive.py before rebuilding. It checks the tracked files against SHA256SUMS.txt. |
| Build | Eight main pages, 13 supplement pages. The seven compiler and bibliography calls succeeded. No unresolved references or overfull boxes. |
| Manuscript | 198 abstract tokens by whitespace with numerical macros counted once, 39 references, 17 figures. |
| Results | 531 ledger entries. The legacy selectors check 274 result groups. Table S7 adds 16 estimates and 32 interval endpoints. See [the recorded run](audit/qa.txt). |
| Regression | The checker detects a sign flip and a denominator change on temporary copies. It compares normalised text and ordered numbers across all pages. The rendering check also compares 200 dpi RGB page hashes under the pinned local environment. |
| Replay | [Refit comparisons](audit/rerun_comparisons.csv) cover 71 full outputs at tolerance and two survival tables checked for the relevant fields after a naming change. An initial map run lacked a private cache. The historical audit expected different labels after refitting. See [map run](audit/maps.txt), [sampling run](audit/sampling.txt) and [schema checks](audit/replay.txt). |
| References | The 38 DOI identifiers matched registry records. The remaining reference links to GDC. [Direct access](audit/registry_checks.csv) was incomplete. Publisher or institutional access is still needed for some full texts. |

## Boundaries

A locked source context detects changes to a reviewed line. It does not establish each plotted value independently. The study does not have an independent reader, same-section anatomical reference, independent clinical replication or evidence of an incremental clinical benefit. No original slides, patient crosswalks, weights, correspondence, private declarations or local delivery archive are provided.

See [reproduction instructions](REPRODUCIBILITY.md), [figure sources](audit/FIGURES.md), [study inventory](audit/MODULES.md) and [the external validation plan](EXTERNAL_VALIDATION.md).
