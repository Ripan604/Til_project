# Reproduction guide

## 1. Check the delivered edition

Use a fresh extraction, before compiling. No patient data or network is needed for this check if the software is installed. The local environment was Windows x64, CPython 3.10.11, PyMuPDF 1.27.2.2, Git 2.53 and MiKTeX 25.12. See audit/ENVIRONMENT.txt, audit/*.inputs and manuscript/tex-support/SOURCES.md. Do not use Python optimisation flags. Install from the pinned requirements in an isolated environment where necessary.

    python -m pip install -r requirements-qa.txt
    python -B verify_archive.py
    python -B qa_verify_final.py
    python -B provenance/verify_history.py
    python -B research/upgrade/refit.py offline
    python -B build.py
    python -B qa_verify_final.py
    python -B revision/check_render.py

The build runs in a clean temporary directory and replaces the two output PDFs and compiler records in the extraction. It needs standard LaTeX fonts, pdfLaTeX and BibTeX. The supplement uses the article's numbered bibliography. The last command checks the dimensions and SHA-256 of each rendered RGB page at 200 dpi against audit/render_sha256.json. The second QA pass compares normalised extracted text, signed numerical sequences and positions by page with the inspected edition. Different font metrics or extractor versions may change the fingerprints. Investigate such changes visually. Do not regenerate checksums just to pass the test. PDF dates and run times can change even when content is identical. Use a new extraction to verify the original bytes.

## 2. Review aggregates and the evidence chain

Use Python 3.10.11 and the shipped versions in research/requirements.txt. The pilot and vision environments have separate locks in research/pilot20/requirements.txt and research/vision-requirements.txt. Keep these environments separate if binary wheels conflict. Git is needed to reconstruct the limited local history. The compiled survival and prediction routines need a suitable C++ compiler with OpenMP. Use one OpenBLAS thread and two MKL threads for the local replay conditions.

    python -m pip install -r research/requirements.txt
    python -B revision/metrics.py --check
    python -B research/pilot20/verify.py
    python -B research/pathology/test.py
    python -B revision/replicate.py --self-test

The last command uses synthetic inputs for the future replication software only. It cannot establish independence. The matching test includes exhaustive small examples and compares aggregate classifications with the stored metrics. Neither command infers new cell classes from images.

Start with audit/context.csv. Use a TeX file relative to manuscript/ and line to obtain a result ID, then look up the full record in results_ledger.csv. L entries retain the earlier field-selector order in research/upgrade/audit.py. Their archived values include estimates superseded by paired recomputation. C entries are the harmonised component series. S7CI1–S7CI4 give the four Table S7 models and the 32 endpoints of their bootstrap ranges. The input labels epithelial and both include both grades, respectively without and with the AI measure. Use revision/metrics.py --write only in a working copy to regenerate the rows. RASTER, GEOMETRY, THRESHOLD and PILOT_REPLAY denote the additional analyses. BALANCE and PRECISION are planning calculations. G entries refer to the figure map. The other short codes identify counts, linkage and selection checks. Blank numerator or denominator cells denote non-fraction quantities or values defined within the named fields. The JSON in full_precision preserves the resolution available from each source. Legacy coding and any differences are described in audit/NUMERICAL_CHANGELOG.md.

## 3. Refit using private inputs

Preserve the reference extraction. Create a separate full working copy and prepare the paths in DATA_ACQUISITION.md. Input digests and dates are in audit/baseline_inputs.csv and research/upgrade/inputs.json. The latter records paths relative to research/upgrade. Check these before interpreting differences. Scripts in the historical project can fetch data if caches are absent. Inspect paths and licence terms first. Do not run acquisition, imaging or training jobs merely to build the paper.

From the working copy's research directory, use the following sequence with matching local caches. Some scripts write new outputs. The fetch-only step is for initial input preparation if needed. The original Git trees and the reference extraction must stay separate.

    python -B paired/manual.py --fetch-only
    python -B prognosis/survival.py
    python -B paired/manual.py
    python -B replication/contrast.py
    python -B replication/spatial.py
    python -B grading/audit.py
    python -B analysis/paired_checks.py .
    python -B extension/stats/ordinal.py
    python -B extension/stats/check.py
    python -B extension/clinical/checks.py
    python -B extension/clinical/crude.py
    python -B extension/clinical/pfi_time.py
    python -B extension/rna/molecular.py
    python -B extension/slides/single.py
    python -B extension/slides/verify_masks.py
    python -B upgrade/paired_tests.py
    python -B upgrade/review_checks.py
    python -B upgrade/error_channels.py
    python -B upgrade/flow.py
    python -B upgrade/structure/inputs.py
    python -B upgrade/structure/msi.py
    python -B upgrade/structure/review_extension.py
    python -B upgrade/structure/latent.py
    python -B upgrade/structure/sites.py
    python -B upgrade/structure/validate.py
    python -B survival_update/stromal.py
    python -B upgrade/survival/fit.py
    python -B upgrade/survival/verify.py
    python -B prediction/risk.py
    python -B pathology/selection.py
    python -B pathology/grades.py
    python -B pathology/test.py
    python -B pathology/independent.py
    python -B ../revision/joint.py
    python -B ../revision/intersections.py
    python -B ../revision/eligibility.py

Clinical tables require both original workbooks. The interaction and latent work needs the original RNA extract and the selected published human workbooks in upgrade/cache. Prepare the folds before the latent fit. The pathology selection and validation scripts also use the pilot records. See research/upgrade/REPRODUCIBILITY.md for the source-specific routes. Do not interpret historical plot scripts as instructions to replace this revision's figures.

For the two further scripts below, use the private input tree with the Saltz and Zhang map ZIPs, GDC listings and installed OpenSlide runtime. The header check uses the actual cached scans, the local pilot index in pilot20/cache/local_only.json and the corresponding coded slide filenames. The pilot replay also needs the twelve SHA-keyed field summaries in extension/vision/cache. The software checks the geometry of the available collection. A different inventory changes the feasibility result.

    python -B ../revision/maps.py
    python -B ../revision/sampling.py

Return to the pristine reference root for a comparison, substituting the path to the **regenerated** research directory. This compares 73 regenerated tables, including two explicitly restricted comparisons. The comparison uses relative tolerance 1e-9 and absolute tolerance 1e-11. Its historical selector pass normalises two row names in memory. It cannot distinguish a copied output from a refit without the associated run record. See audit/execution.csv, audit/rerun_comparisons.csv and audit/replay.txt. The two revision script paths in the original execution log reflect the analysis workspace. The corresponding scripts now live in revision/.

    python -B revision/check_replay.py PATH_TO_WORKING_COPY/research

Run the following from a separate graphics copy of the top-level package. They use the retained aggregates and write numerical TeX and plots. See audit/FIGURES.md. The mask overlays are produced by maps.py.

    python -B revision/display.py
    python -B revision/km.py

## 4. Decisions, seeds and resources

Local times below use UTC+05:30. A local commit can identify content or relative history. It cannot independently timestamp execution.

* 24 December 2026. The primary contrast followed inspection. The map-guided 12-slide work followed on 25 December.
* 25 December. General criteria at 15:48:55 (65932f3), further specifications from 19:27:02 to 19:32:54 (28e877f through a6bc3aa). The Finnish specification was last written at 19:38:17, checksum at 19:38:18, inference log created at 19:38:25 and confusion counts saved at 19:42:13. The detailed commit 6b71c17 at 19:48:14 followed inference. See the correction in 15e6ec5. The c8f5131 checks at 20:20:34 were post hoc.
* 26 December. The separate feasibility plan b8de614 preceded its fields and the f654754 analysis. See provenance/README.md and audit/history.txt. The current revision's PLAN.md and PLAN.time record a local specification at 19:12:58, after the original analyses and reviewer leads were known. Replays of earlier work had started. The additional joint comparisons, nominal raster comparison and new sampling feasibility assessment followed that record. There was no prospective public registration.
* Seeds are recorded per result or in the named original script. The paired 10,000-draw primary and matched streams use 20261274 and 25122601 respectively. The map audit uses 26122614 restarted per summary. The original field bootstrap uses 411289. The provisional design uses 26122615. The planned field bootstrap would use 26122616. The stored clinical and structural analyses use their separate documented streams. Use unrounded inputs and linear percentile limits unless the named method specifies otherwise.
* Measured wall times in seconds included 233.94 for latent modelling, 79.53 for ordinal simulation, 49.08 for prediction, 40.92 for paired tests, 23.20 for MSI, 15.06 for the joint analysis, 45.83 for the full map audit and 18.32 for the sampling replay. Jobs overlapped. No GPU benchmark was run for this revision. The seven compiler calls took about 17 seconds on the review system.
* All 25 locally calibrated candidates had already been screened. The 50-file provisional draw among 367 remaining records would transfer 30,580,773,267 bytes, with a largest file of 1,919,176,771 bytes. Those are metadata estimates. No such transfer or new field experiment occurred. Recheck the eligible population and redraw before extraction. Serial downloads would need space for the largest slide plus decoding, temporary and output space. Prefer approved range reads and the existing aggregate route.

## 5. What belongs outside the package

Keep raw images, patient and section crosswalks, keyed RNA, cache paths containing identifiers, trained weights, reader keys and correspondence private. Inspect terms before any further use or distribution. The aggregate package enables the offline checks above. Exact retraining, blind clinical rereading and independent replication require resources beyond this extraction.
