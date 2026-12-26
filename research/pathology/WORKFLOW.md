# Review against the proposed 12-step workflow

## Scope of the clinical proposal and the pilot

| Step | What is available | What remains |
| --- | --- | --- |
| 1. Retrospective cohort | 20 distinct open TCGA-COAD cases matched to the Zhang map release, one diagnostic image per case. | Define the full study population, including whether to include rectal cases. The 300-patient design is a separate study. |
| 2. Stain and scan | Existing H&E whole-slide images. We read native physical pixel spacing. | We did not prepare or scan any specimens or assume that all slides were scanned at 40×. |
| 3. Image quality | File integrity, image readability and pixel spacing checked. A simple colour threshold screens for sufficient tissue. | A pathologist should check blur, folds, pen, necrosis and stain quality. This workflow does not remove every artefact. |
| 4. Processing and annotation | Fixed random sampling from a nonoverlapping grid, with no TIL label used to pick fields. | No new expert outlines, clinical tissue segmentation or annotation agreement. |
| 5. Compartment classes | Published tumour-level patch maps and supplied stromal density. | No accepted epithelial, stromal, invasive-margin, necrosis or artefact masks for the sampled fields. |
| 6. Neural networks | HoVer-Net fast PanNuke for nuclear classes and a previously trained compact U-Net for lymphocyte nuclear area. | The U-Net is not a tumour segmentation model. The separate CNN and transformer patch benchmarks do not validate these slide-level outputs. No whole-slide transformer was fitted here. |
| 7. TIL quantification | Recomputed tumour patch positivity. Separate published stromal density, sampled inflammatory nuclei per mm² and predicted lymphocyte nuclear area. | Lymphocyte-specific counts per mm² within verified tumour compartments need expert cell and region labels. |
| 8. Explanation | A local inspection utility shows the first four accepted fields per slide with predictions. | No formal saliency validation. |
| 9. Pathologist review | Local blinded review is prepared for 200 fields plus 20 repeats. The images and coordinator key are excluded from this repository. | No pathologists have graded these matched fields. |
| 10. Clinical data | No new patient records were requested. | The earlier survival analysis is separate. |
| 11. Prognostic modelling | Excluded by design for these 20 slides. | A clinical study needs a justified event count and independent validation. |
| 12. Decision support | No patient classifications or treatment recommendations. | No clinical deployment. |
