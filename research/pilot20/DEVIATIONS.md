# Implementation and QC log

The exploratory sample and analysis rules were recorded locally on 26 December 2026 at 13:58:12 UTC+05:30 (Git b8de614). The included SHA-256 fingerprint covers the exact PLAN.md bytes. A dated local commit is not prospective public registration. Earlier analyses, including the 12-slide patch exercise, were already known.

The original GDC HTTP 206 header used the form start-end/size without the optional-looking unit prefix expected by our first downloader. We rejected the first such response. The range parser now verifies exact offsets and file size with or without the 'bytes ' prefix. The fixed roster and endpoint did not change. Every complete slide is checked against the catalogue MD5 before use. A fresh network test of the GDC catalogue, Zenodo maps and workbooks reproduced the same 20-file fingerprint. Five scans were already cached locally and reused after verification.

One transfer (S17) timed out after 40 MiB. The same scan resumed in 1 MiB chunks. Its total byte count and full MD5 matched GDC. No substitute slide was used. The supplied downloader supports resuming those partial files.

The pixel window width was rounded to a multiple of four native pixels for exact concentric sampling. The area was computed using both native axis spacings, not an assumed pixel size. HoVer-Net uses the inner 164-pixel output of a 256-pixel input. We counted centroids from 18 inclusive to 146 exclusive on each output axis. A 64 by 64 pixel U-Net core corresponds to the same 32 µm square. The models were not fine-tuned. U-Net preprocessing used within-field standardisation.

The scikit-image connected-component filter reported that some inputs had only one label. TIAToolbox had already converted the image to integer component labels. The upstream algorithm and size thresholds were retained. No field was dropped for this warning. The tissue screen does not guarantee sharpness, tumour content, stain quality or the absence of artefacts. Some native fields required interpolation. Do not use model labels as a pathologist reference.

No changes to specimen selection, image thresholds, field count, endpoints or interpretation criteria were made after viewing results. No pathologist, institutional or clinical approval is claimed.
