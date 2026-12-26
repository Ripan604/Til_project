# Reproducing the colon TIL analyses

Use Python 3.10.11 with assertions enabled. The aggregate checks work offline. Do not overwrite the supplied results. Use a fresh working copy for refits. From the archive root run

    python verify_archive.py
    python research/upgrade/refit.py offline
    python provenance/verify_history.py

The third check requires Git. No source images, third-party weights, frozen training matrices, patient linkage, caches, clinical records, private correspondence or signed author forms are supplied. The source-level runs retrieve the original inputs. The fold assignments are regenerated using the structure code. The earlier teaching exercise is outside this statistical archive.

## Plans and additional checks

From the archive root, run python provenance/verify_history.py with Git installed. See provenance/README.md for the distinction between local history and a public preregistration, including the Finnish exception. The post-review checks in REVIEW_CHECKS.md use unmodified historical grade codes. From research, python upgrade/review_checks.py requires the prepared source records. The human route also runs it. The results are msi_margins.csv and phenotype_grade_difference.csv. The latter reproduces the original paired bootstrap streams and verifies the individual estimates and limits before subtraction. Neither step changes the original multiplicity families.

## Technical pilot in 20 slides

See research/pilot20/README.md for source preparation, the exact local chronology, model requirements and overlap checks. These commands run from the extracted archive root.

    python research/pilot20/verify.py
    python research/upgrade/pilot_artwork.py

The second command uses ReportLab 4.4.10 and writes pilot-output/pilot-cores.pdf and pilot-output/pilot-rows.tex inside research/upgrade. It checks the four displayed sets of centroids and masks against the recorded field counts and reproduces all 20 rows. Fig. S6 and Table S4 are already in the separate Overleaf package. To re-extract the prediction geometry, use a fresh working copy with original pilot inputs and parameter files and run the second command with --extract. This optional step reruns slide S01 and retains only four sets of predictions. The aggregate release omits model weights. No patient-linked source image is embedded in the new pilot figure.

## Full computational routes

Reserve a fresh extraction for these steps. The commands below assume that the working directory has changed to research as shown. The first three lines install the computational environment. Full versions are listed separately in requirements.txt, vision-requirements.txt and upgrade/environment.txt. Torch CPU packages and a matching torchvision must be available for the image runs. The local installation used the additional package path in extension/vision/cache/packages for torchvision. C++ calculations require g++ 14.2 with OpenMP on PATH. A full scientific refit cannot be run from aggregates alone.

    cd research
    python -m pip install -r requirements.txt
    python -m pip install -r vision-requirements.txt PyMuPDF==1.27.2.2
    python upgrade/refit.py inputs
    python upgrade/refit.py human
    python upgrade/refit.py structure
    python upgrade/refit.py survival
    python upgrade/refit.py design

Inputs retrieves the source workbooks, reproduces the original linkage and molecular extraction and checks their byte fingerprints in upgrade/inputs.json. Source files and working copies remain in local cache folders. The original linkage script includes its own previously defined summaries. None of those changes the source coding used for this revision. Where a provider blocks retrieval, use the named release and checksums in the original guide. A different ordering, newline convention, data release or precision can change the hash. Inspect mismatches before interpreting reruns. The 392-case CSV and the 391-case RNA extract must match the locked versions.

Human estimates the grade-error surface, paired RNA contrasts, alternate scores, phenotypes and visual stromal area. Structure executes seven scripts including review_extension.py immediately after msi.py. See upgrade/structure/METHODS.md and upgrade/structure/REVIEW_METHODS.md. Survival executes the three scripts in upgrade/survival/METHODS.md. Design uses the public GDC file inventory, without downloading diagnostic slides. The roster is private. The optional next command obtains only the external patch inputs and weights for benchmarking, subject to provider access and enough disk space. The NCT sampler uses range requests. Never substitute a full 100K download under the 8 GB limit.

    python upgrade/refit.py patches

The image benchmark run used 4 CPU threads on CRC-VAL and 2 for the Finnish collection. The training member order and image inventory matter. See upgrade/imaging/LOCK.json and FINNISH_LOCK.sha256. Raw, Reinhard and Macenko took about 324, 334 and 306 seconds respectively for both models, excluding downloads. Finnish processing took approximately 200 seconds. Timing columns vary. To force genuinely new predictions use a fresh working extraction. The analysis loads saved Raw, Reinhard and Macenko predictions if present. No file under cache is distributed. The standalone imaging manifest describes the original local source tree including prior mask checks and the unmodified legacy probes script. It is a provenance check for that tree, not an installer.

For the earlier comparisons, use these optional commands after the input stage. The previously run grouping summaries remain in the archive. No reclassification of the original four codes was needed in this revision.

    python survival_update/stromal.py
    python survival_update/check.py
    python prediction/risk.py
    python analysis/paired_checks.py .
    python extension/stats/ordinal.py
    python extension/stats/check.py
    python extension/clinical/checks.py
    python extension/clinical/pfi_time.py
    python extension/clinical/crude.py
    python replication/spatial.py

The historical image pilot requires original slides. See README.md at the archive root for its selection and execution order. Only its exported results and plot are required to compile this release. An exact fresh download of every old source, model and slide was not repeated. The original study code can use more disk than the current incremental cap. No command above launches a whole-slide batch.

## Typesetting and redraw

Unzip the Overleaf archive directly into research/upgrade/paper, so that main.tex is in that folder. In Overleaf select main.tex, then supplement.tex as a separate root. Both use pdfLaTeX. The main paper uses BibTeX and the standard IEEEtran class and bibliography style. No remote figures, shell escape or private records are required. A complete TeX installation must include hyperref and its dependencies. In this workspace MiKTeX used the existing tmp/latex-support folder via TEXINPUTS and BSTINPUTS. For local reproduction from research use these commands.

    python upgrade/build.py
    python upgrade/audit.py upgrade/paper
    python upgrade/links.py

The first step runs three LaTeX passes per root with BibTeX for the article. The last step retests live links, so network outcomes will vary. To regenerate vector artwork using saved aggregates before typesetting, run the next commands from research. The legacy renderer uses standard Windows Calibri and Cambria fonts.

    python upgrade/refit.py artwork
    python upgrade/legacy_figures.py

The second command saves FigS2.pdf as the source of colorectal-survival.pdf and Fig4.pdf as the source of tumour-maps.pdf under upgrade/legacy-output. The latter requires the spatial cache from replication/spatial.py. Copies of both are in the Overleaf archive. For the archived alignment figure use extension/vision/alignment.py after the original source pilot. The portable plotting scripts preserve underlying data. Exact PDF bytes may depend on fonts and creation metadata.

| Output | Source and generator | Approximate CPU time, excluding downloads |
|---|---|---|
| Main I, II and Fig. 3 | paired/manual.py, analysis/paired_checks.py, upgrade/flow.py and upgrade/plot-source/draw.py | Seconds to minutes |
| Main III, S6, Table S5, Fig. S8 | prediction/risk.py and risk.cpp, upgrade/plot-source/draw.py | Minutes for refits, seconds for artwork |
| Main IV | extension/stats/results/simulations.csv, revised RNA and MSI outputs, field_contrasts.csv and performance.csv | Table checked with audit.py in under a second |
| Main Figs. 1, 2 | upgrade/plot-source/draw.py and upgrade/flow.py | Seconds |
| Main V | Section IV-C | Interpretive checklist, no additional fitted model |
| Main Fig. 4 and S1, S2 tables | upgrade/paired_tests.py, sources.py and figures.py | Minutes for paired inference, seconds for plotting |
| Main Fig. 5 | upgrade/survival/fit.py, verify.py and plot.py | About 13, 6 and 4 seconds |
| Main Fig. 6 | upgrade/summary_figure.py using original_contrasts, contrasts and heterogeneity | Seconds |
| Fig. S1 | upgrade/error_channels.py and figures.py | Minutes for grid, seconds for plot |
| Fig. S2 and S3 text | upgrade/structure scripts | Tens of seconds for sites and MSI, about 4 minutes for factor refits |
| Table S3 and Fig. S3 | upgrade/imaging/validate.py, finnish.py and upgrade/figures.py | Approximately 20 minutes for inference plus plotting |
| Fig. S4 | extension/vision/alignment.py and the original paired fields | Original complete slide runtime unverified |
| Figs. S5 and S9 | replication/spatial.py and prognosis/survival.py with upgrade/legacy_figures.py | Seconds to draw from a prepared cache |
| Main II-F, III-E and IV-B, S5, Table S4, Fig. S6 | pilot20/verify.py, upgrade/pilot_artwork.py | Seconds for verification or drawing from released measurements |
| S7 and S8 reporting maps | reporting.tex and remark.tex, earlier extension/clinical/crude.csv | Editorial checks, no new model |

## Recorded randomness and fingerprints

The primary bootstrap seed was 20261274. Additional original seeds include 20261224 plus per-analysis offsets in paired/manual.py, 891230 in analysis/paired_checks.py, 840128 and 840129 for ordinal and calibrated simulations, 73051 for prediction folds and 8497/8498 for prediction resampling. The probe selection streams use 12085 and 12095 plus the class index. Additional patient resampling uses PCG64 seeds 25122601 for human comparisons, 25122602 for grading error, 25122603 for latent models, 25122604 for RNA, 25122605 for MSI, 25122606 for sites, 25122607 for survival and 25122608 for imaging. The phase plan and each module's specification govern the exact streams. The external CPTAC stream was unused.

SHA-256 fingerprints for the released configuration follow. The installed-environment snapshot includes unrelated packages. Use the smaller installation lists above.

    requirements.txt          63983d4d85f8c81aec5059dbea1424aa27a35937ca46d2e7b91e8b3465b420ee
    vision-requirements.txt   43efedd331324a3c651d0bb2d0037fa42f11a5d5b660db26d5ab394a28705122
    upgrade/environment.txt   53ee5408b956ad0659cd0e905483333741a51248f33873a4cca39ba1c0b60a96

The complete manifest is SHA256SUMS.txt at the archive root. The program checks numerical groups at their printed precision and verifies a distinct set of data identities. A pass does not certify every sentence, patient-level observation, figure label or external reference. The reporting maps document where human judgement is still required.

## Numerical checks on the extracted IEEE sources

From the archive root, supply the directory containing article.tex as the last argument in both commands.

    python research/upgrade/audit.py path/to/extracted-overleaf
    python research/upgrade/number_inventory.py path/to/extracted-overleaf

The first compares 884 rounded numerical entries across 274 groups. The second scans all TeX files for numerical candidates and lists unmatched or ambiguous tokens. Review results/metric_ledger.csv, results/number_inventory.csv and results/number_review.txt under research/upgrade. Printed figures, rounded repeats and contextual interpretation need separate review.

## Pathology audit in version 1.3.0

See ../pathology/README.md for the independent source audit, S1 paired coding changes, field robustness, computational replay and Fig. S7. The public Fig. S4 is a sampling schematic. The local manuscript retains the diagnostic overview and the spatial alignment. The public project does not distribute reader sessions or source slides.
