# Audit of the conventional histology grades

Run `python grading/audit.py` from the project root after `paired/manual.py`. This reads the version-locked workbook and the linked data in the local cache. It produces two aggregate files in `grading/results`. No external contact is required to run the audit.

## What can be reconciled

[Grasso et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5984687/) report 429 pathology slides in the results. Their methods describe three levels of lymphocytic reaction. They distinguish lymphocytes over malignant epithelium from a reaction in the tumour stroma. The histological assessment for TCGA came from a single reader blinded to other data.

The [deposited workbook, version 1](https://doi.org/10.1158/2159-8290.22532702.v1), Table S12, row 4, defines a four-level scale. Columns F and G hold the two reactions separately. In both columns, codes 0, 1, 2 and 3 represent absent, mild, moderate and severe reaction. Each of the 595 records has a unique case identifier. For 170, both grades are absent from the table, distinct from a recorded score of zero. All other 425 patients have both grades.

Of these 425, 404 appear in molecular Table S1 and 21 in the genomic exclusion list S23. Of the 392 linked patients in the present histological comparison, 375 appear in S1 and 17 in S23. Exclusion from molecular analysis alone does not invalidate the recorded histology. We therefore report a restriction to S1 separately. S12 also contains differentiation, budding and several other morphological variables. It does not report lymphovascular invasion or treatment exposure.

## What remains unresolved

The case identifiers in S12 cannot establish the number of slides per person or whether readers used the same sections as the automated pipelines. Subtracting the number of graded patients from the reported number of slides gives no reliable count of missing or repeated readings. The study article and S12 do not provide a verified conversion from the four codes to the three categories. Crossref metadata and the Europe PMC exact-title search identified no linked correction resolving these questions. Direct confirmation from the original investigators is outstanding.

## Sensitivity analyses

The main analysis retains the two recorded four-level scales. The audit collapses each possible pair of adjacent codes in both compartments, one pair at a time. Grouping 0 and 1 most closely resembles the lowest category in the article. These are exploratory alternative encodings. None is verified as the original authors' method.

For each sample, 10,000 patient draws are shared by all encodings. Each draw reranks the data, calculates both Spearman correlations, and subtracts the epithelial correlation from the stromal correlation. The interval is bounded by the 2.5th and 97.5th percentiles of that difference. The original analysis and the audit use different random seeds, so the main results should use the original analysis interval. The audit reports its own resampling interval for all rows.

The file `counts.csv` cross-tabulates availability, membership of S1 or S23 and counts by grade. In `recoding.csv`, the column **scheme** identifies the two codes combined, **ep** and **st** in the term column denote the two marginal correlations, and **st_minus_ep** denotes their difference.

## Unsent questions for the original investigators

1. How many distinct cases contributed the 429 slides, and what inclusion or aggregation rule produced the 425 case-level pairs of grades in S12?
2. Did the three categories in the methods apply to TCGA as well as the other cohorts? If so, which S12 codes were combined in each compartment?
3. Can a public slide-to-case crosswalk identify the exact sections the reader evaluated and any aggregation over multiple sections?
