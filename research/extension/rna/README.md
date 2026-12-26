# Bulk immune gene expression in primary colon cancer

## Finding

The Saltz score correlated positively with the two planned principal markers, CD3E and CD8A, in 391 of the 392 patients. Both manual grades also correlated positively with these transcripts. The stromal grade had a slightly higher correlation with CD3E and the epithelial grade had a higher correlation with CD8A. Neither paired interval excluded zero. The molecular results support an immune association but cannot establish where the cells are located or whether one compartment predominates.

The comparison uses a separate assay in overlapping TCGA patients. RNA may originate from a different specimen or tissue portion. The assay aggregates cell types and cannot substitute for CD3/CD8 immunohistochemistry, a matched-section count or an external validation cohort.

## Results

All entries are Spearman correlations or their paired differences with pointwise 95% patient bootstrap intervals. The difference subtracts the epithelial correlation from the stromal correlation for the same transcript. It is distinct from the primary contrast against the AI score. CD3D, CD8B and PTPRC provide context. There was no selection on observed expression and no multiplicity adjustment.

| Marker | Saltz AI score | Epithelial grade | Stromal grade | Difference |
|---|---:|---:|---:|---:|
| CD3E | 0.282 (0.188, 0.371) | 0.423 (0.336, 0.503) | 0.437 (0.354, 0.514) | 0.014 (-0.059, 0.088) |
| CD8A | 0.270 (0.174, 0.362) | 0.454 (0.368, 0.533) | 0.414 (0.332, 0.492) | -0.040 (-0.112, 0.032) |
| CD3D | 0.300 (0.205, 0.389) | 0.410 (0.321, 0.492) | 0.451 (0.372, 0.522) | 0.041 (-0.030, 0.111) |
| CD8B | 0.159 (0.059, 0.256) | 0.232 (0.135, 0.325) | 0.229 (0.134, 0.322) | -0.003 (-0.079, 0.077) |
| PTPRC | 0.139 (0.038, 0.237) | 0.305 (0.214, 0.392) | 0.301 (0.208, 0.390) | -0.004 (-0.081, 0.074) |

## Sources and matching

The [UCSC Xena platform](https://doi.org/10.1038/s41587-020-0546-8) provides the public [GDC TCGA-COAD STAR TPM matrix](https://gdc.xenahubs.net/download/TCGA-COAD.star_tpm.tsv.json), version string 05-09-2024. The analysis uses the [GENCODE v36 annotation](https://gdc.xenahubs.net/download/gencode.v36.annotation.gtf.gene.probemap) and the supplied log2(TPM + 1) scale. Refer to the [GDC mRNA processing description](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) and the [NCI sample type definitions](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes).

The public Xena query returned 514 records. Selecting primary solid tumour code 01 left 471 vial-level entries from 458 distinct patients. Linkage to the 392 graded colon cancers on 12-character identifiers yielded 402 entries for 391 patients with complete measurements across all five genes. One eligible patient lacked a matching primary RNA record. There were 380 patients with one vial and 11 with two. The primary analysis averages their supplied log expression by patient before ranking. Retaining only the alphabetically first vial changed each point estimate by less than 0.011. These aggregation rules were set after checking sample multiplicities and before estimating correlations.

Every bootstrap draw retained the five genes, two manual grades and AI measurement together. Ranks with tied values averaged were recalculated in each of 10,000 draws. The intervals use the 2.5th and 97.5th percentiles. The seed was 867241.

## Reproduction and verification

Run the following from the analysis root after generating the original paired table. Use the optional flag --paired to specify the table path if the folder layout differs. The results directory contains the full-precision estimates, source fingerprints, software versions and a vector figure. No raw RNA or patient records are needed to redraw the figure.

    python extension/rna/molecular.py
    python extension/rna/verify.py
    python extension/rna/draw.py

The network steps use the public query endpoint with the entire source sample list. Local clinical records are never sent to Xena. Direct archive retrieval was unavailable, so the script requests only the five planned genes. A separate keyed query reproduced all 2,570 expression values. A second implementation verified the 40 observed estimates under both aggregation rules and independently reconstructed the CD3E difference intervals within 1e-12. These checks establish computational agreement on the same data.

The study used Python 3.10.11 with the versions in requirements.txt. Plot rendering uses Windows Calibri if available and otherwise Helvetica. Do not distribute the local cache. Source checksums will stop the analysis if the version has changed.
