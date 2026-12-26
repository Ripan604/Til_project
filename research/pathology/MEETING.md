# Faculty review | Colon cancer lymphocyte assessment

**Govind Bhatia, Vanshika Miglani and Ripan Konar** · 26 December 2026 · Research review, version 1.3.0

## What has been implemented?

We ran an image analysis on 20 distinct open TCGA colon adenocarcinoma slides, using one diagnostic H&E scan per patient. We reproduced the matched Zhang map counts, then sampled tissue without using the map labels. The separate 392-patient analysis compares published AI scores with compartment-specific human grades. Seventeen of the 20 patients were also in that analysis. Five scans were used in another pilot. We kept these analyses separate.

| Evidence | Observed result | Interpretation |
|---|---|---|
| Slide processing | 20 of 20 passed. Of 3,664 grid positions, 960 met the screen and stopping rule. | The program ran on this convenience sample. Scanner differences, staining, blur and tumour content still need review. |
| Cell measurements | HoVer-Net classified 528 of 6,562 nuclei as inflammatory. The median slide estimate was 385 per mm² of sampled core area. U-Net median nuclear area was 0.86%. | A count, a pixel fraction and a stromal density have different denominators. None establishes a compartment-specific TIL density. |
| Reproducibility | A complete second run on the original slides matched both nuclear counts and U-Net positive pixel counts in 960 of 960 fields. | Repeating a prediction cannot establish cell identity. |
| Cell identity | On 1,035 cores from 69 separately annotated DigestPath regions, 761 of 1,147 inflammatory predictions matched a labelled lymphocyte. They recovered 761 of 2,413 labelled lymphocytes. | The broader inflammatory class included plasma cells. Recovery was limited. The annotations used machine assistance and expert refinement. Do not use these fractions to correct the TCGA counts. |
| Main question | The stromal minus intraepithelial correlation gap was 0.146 (95% interval 0.072 to 0.219). Combining mild and moderate grades gave 0.063 (−0.042 to 0.168). | The finding depends on grading and scoring choices. Neither anatomical localisation nor added prognostic value has been demonstrated. |

## Questions for the pathology lead

1. **What should count as a lymphocyte?** Start with definite lymphocytes on H&E. Record other inflammatory cells and uncertain candidates separately. Require immunostaining before making T-cell subtype claims.
2. **Can the compartment be read reliably?** Allow insufficient context. Request full-section tumour and stromal outlines before estimating compartment density. A tissue patch cannot establish the invasive margin.
3. **Can the reader study proceed?** A local protocol covers three independent readers, 200 unique fields and 20 delayed repeats. The institution must determine the applicable review and access conditions. No pathologist ratings have been collected.

The review pack contains the questions, protocol and data sources. The original slides and scoring sessions remain on the local workstation.

## Data and code

* [TCGA-COAD project at NCI GDC](https://portal.gdc.cancer.gov/projects/TCGA-COAD) supplies diagnostic slides. Use the file manifest and processing script for exact selection.
* [Zhang et al. map and measurement release](https://zenodo.org/records/21985179) supplies the matching maps and published quantities.
* [Lizard publication](https://arxiv.org/abs/2108.11195) and [public data record](https://www.kaggle.com/datasets/aadimator/lizard-dataset) document the annotated biopsy data.
* [Grasso pathology workbook](https://doi.org/10.1158/2159-8290.22532702.v1) provides existing grades in Table S12. The discrepancy with the article is unresolved.
* [Clinical background article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10876244/) describes the motivation. Its hospital records were not used.
* [Research repository](https://github.com/Ripan604/Til_project) contains scripts, source records, measurements, estimates and verification instructions. Source-specific terms apply.
