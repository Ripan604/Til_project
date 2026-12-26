# Coordinator protocol for independent readers

**Status** — Proposed feasibility exercise. No review, consent determination, timing result or adjudication is implied. The protocol is open for amendment before scoring. Catalogue access does not determine local permission for reader research.

## Decisions before opening the cases

* Ask a gastrointestinal pathologist to approve the inflammatory-cell definitions and examples. The suggested primary count is definite lymphocytes on H&E. Report other identifiable inflammatory cells separately and preserve possible cells as uncertain. For the HoVer-Net comparison use the broad count first. A lymphocyte-only comparison explicitly probes class mismatch. No CD3 or CD8 assignment is possible from these images.
* Approve or amend the tissue criteria. The proposed default describes the majority of the counting square and distinguishes mixed, other and insufficient context. Use separate visibility and compartment fields. The 512 µm context cannot reliably establish an invasive front. If tissue boundaries are essential, obtain expert polygons on the full sections, an explicit boundary rule and measured compartment area before reporting intratumoral or stromal density.
* The clinical lead should set qualification criteria, training examples, a washout interval and adjudication standards before scoring. We propose three independent GI pathologists, off-study calibration, at least 14 days between sessions, and independent assessment before any consensus. These are design choices. Document a different interval if clinically preferred. Preserve first calls, final consensus and unresolvable disagreement separately.
* Obtain institutional review and confirm the local permission to use open-source slide material and recruit readers. Record actual dates, assigned codes, experience groups, changes, withdrawals, device and display conditions. Protect linkage and response records. Keep all names outside the exports. Version and sign the accepted protocol before collecting results. If criteria change after scoring begins, retain both versions and report that departure.

## Sampling and blinding

One private random seed selects ten distinct fields by simple random sampling from the 48 accepted fields on each of 20 slides. The first five go to A, the other five to B. B also contains one randomly chosen A field from each slide. Each phase is shuffled and every presentation receives a new opaque identifier. Session A has 100 fields, B has 120. Separate delivery is essential. No model predictions, linkage, diagnoses, outcomes or repeated-field flags appear in the viewer. The coordinator must retain the seed, key and outputs separately. Repeats estimate repeatability only. No reader is a reference by construction.

The enlarged view spans approximately 64 µm, with a 32 µm square for centre-based counts. Original sampled area is retained in the key. The surrounding view spans approximately 512 µm. It is downsampled and any off-slide border is padded grey. Never classify that padding. The analysis unit is a field within a slide, with 20 patient clusters. These slides were selected by file size. The reader sample is an internal technical review, not an independent clinical cohort. No one is required to infer a compartment where context is inadequate.

## Recording

For countable fields mark definite lymphocytes (L), other identifiable inflammatory cells (O) and uncertain candidates (U). The central square includes the upper and left edges and excludes lower and right edges. Avoid counting debris, apoptotic bodies or bare stain. If ungradable, record the primary reason and leave counts missing. A confirmed zero means none of the three categories was seen. For definite lymphocytes give the location category only where interpretable. This is field-level location, not a nucleus-level reference mask. Save final JSON for each reader to preserve point annotations. Keep the CSV for analysis. Never relabel uncertain as negative or impute an ungradable field.

## Analysis after all readers have finished

Use Python with NumPy. From the private coordinator directory, for example

    python summarise.py R01_A.csv R01_B.csv R02_A.csv R02_B.csv R03_A.csv R03_B.csv --out ReviewResults

Use actual export paths. The script validates one complete A and B per reader, pack, field IDs, counts and categories. First readings only contribute to between-reader analyses. Report ungradable reasons and eligible denominators. For each pair, report agreement and unweighted Cohen kappa for visibility and context, and for location only when both detected definite lymphocytes. Use mean signed and absolute differences per jointly countable core for L and L+O. Signs are first minus second reader, later minus earlier session and model minus reader. Compare model counts only to each reader, not a manufactured consensus. Report the total uncertain count separately. A single reader yields no inter-reader conclusions.

Resample 20 complete slide clusters with replacement 10,000 times. Report percentile 95% intervals, the valid count and NA when fewer than 9,500 valid draws remain or the denominator is zero. Interpret rare-class kappa alongside raw agreement. Resampling fields independently would overstate precision. Twenty repeat observations per reader give descriptive estimates. No superiority test, clinical cutpoint, sample-size sufficiency, or claim of equivalence is planned.

## Next study

For the whole-slide question acquire matched sections with verified identifiers, tissue masks, invasive-margin definition, typed cells and independent CD3/CD8 annotation where available. For aided versus unaided reading use a separate randomised crossover with balanced order and prospectively specified case-level endpoints, a reference established without the index test, timing and washout. The supplied blind viewer cannot estimate performance gain from assistance. The 20 slides cannot support independent outcome validation.
