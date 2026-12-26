# Citation access and bibliographic checks

The 26 December 2026 review covered all 36 references in the IEEE article. The [access log](results/source_access.csv) identifies each work, its primary link, the response received through that link and a separate record of the material actually retrieved. The reference numbers follow the main article.

## What the checks establish

* All 35 cited DOIs matched title records from Crossref (31) or DataCite (4). The remaining item was the National Cancer Institute's barcode documentation. Title comparison ignored capitalisation, punctuation, typographic dashes and the distinction between an ampersand and the word “and”. The normalised titles matched.
* For the original 34 records, fourteen direct probes returned HTTP 200 without a detected challenge, including some redirect pages. Eight returned 403, nine returned 503, two returned 202 with no content and one returned a challenge page with HTTP 200. The probe status alone does not establish whether a reader can access a source. Separate routes supplied the evidence below.
* File digests identify the bytes used for the source checks. For [15] the digest belongs to the previously acquired workbook. For [19] it belongs to the OpenAlex metadata response. Live HTML or API output can change.
* These are automated retrieval, identifier and bibliographic checks. No human author verification is implied. The review did not establish unrestricted access to all articles or verify every source claim from a full text.

| Material inspected | Number | References |
|---|---:|---|
| Article XML with matching DOI and full body | 19 | 3–14, 21–25, 35, 36 |
| Full author preprint PDF with matching title | 2 | 31, 32 |
| Article PDF from a university host with matching title | 2 | 27, 28 |
| Abstract in Europe PMC or on the publisher page | 6 | 1, 2, 18, 30, 33, 34 |
| Archived workbook with matching table headers | 1 | 15 |
| Official documentation | 1 | 16 |
| Dataset landing page or repository metadata | 4 | 17, 20, 26, 29 |
| DOI and indexing metadata plus a publisher search excerpt | 1 | 19 |

## Points requiring particular attention

**[8] Koh and colleagues.** The [publisher's article](https://link.springer.com/article/10.1007/s00262-026-04409-9) and [archived XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13139513.1/PMC13139513.1.xml) identify volume 75, article 163. Crossref lists issue 6. Online publication was 4 May 2026.

**[14] and [15] Grasso and colleagues.** The [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5984687/) describes frequent lymphocytic infiltration in MSI-high colorectal cancers in the abstract. The main text also discusses T-cell infiltration in this subtype. This supports the biological background sentence. It does not establish grade compression or explain the subgroup contrast in the present reanalysis. The article's category count and the [released workbook](https://doi.org/10.1158/2159-8290.22532702.v1) remain discrepant. A new Figshare request returned 403. Inspection used the local copy of Table S12. No inference about unobserved slide identity follows from those data.

**[19] Zhang and colleagues.** [Crossref](https://api.crossref.org/works/10.1038/s41597-026-09096-w) and [OpenAlex](https://api.openalex.org/works/W7253916375) both record 21 December 2026. Neither record supplied a volume, article number or page range on the review date. The bibliography gives the online date, early-access designation and DOI. The [publisher record](https://www.nature.com/articles/s41597-026-09096-w) appeared in search results. Its full text was unavailable through the tested routes. Check the version of record for new publication details at submission.

**[20] and [26] Zenodo.** The [pathomics dataset](https://zenodo.org/records/21985179) lists 18 creators in the order in the bibliography source and a publication date of 17 August 2026. The [NCT dataset](https://zenodo.org/records/1214456) lists Jakob Nikolas Kather, Niels Halama and Alexander Marx, in that order, for version 0.1 dated 7 April 2018. The IEEE bibliography abbreviates longer bylines. The NCT DOI now forms one unbreakable box. The title's closing quotation and the exact DOI were both present in the recompiled PDF text.

**[27] Reinhard and colleagues.** Crossref currently reports issue 4. The [article PDF](https://www.cs.tau.ac.il/~turkel/imagepapers/ColorTransfer.pdf) gives September/October 2001 and the [University of Bristol record](https://research-information.bris.ac.uk/en/publications/color-transfer-between-images/) lists volume 21, issue 5, pages 34–41. The manuscript retains issue 5.

**[31] and [32] Pilot methods.** The U-Net and Lizard entries were added with the 20-slide experiment. Crossref verified both published titles and page ranges. The publisher probes returned 503 and 202 respectively. Full texts were retrieved from the [U-Net author preprint](https://arxiv.org/pdf/1505.04597) and [Lizard author preprint](https://arxiv.org/pdf/2108.11195). These establish the architecture and source labels only. The compact implementation and the field results are project-specific. The access log gives PDF checksums and the reference index includes the alternate links.

**Human sign-off.** Each author should check the final article, figures, analyses, cited claims and any publisher updates. The access log is a guide to that review.
