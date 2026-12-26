Public edition. The slide summary omits scan width and height. Its remaining counts and calibration are checked against the field summaries. The original object digest covers the fuller local table. For the Lizard reference use https://arxiv.org/abs/2108.11195 if the saved source link fails.

# Technical feasibility in 20 diagnostic colon slides

This is an exploratory image analysis within the colon cancer study. It does not increase the primary sample size. Seventeen of the twenty patients belonged to the 392-patient histology series. Five of the twenty scans also contributed to the separate 12-slide positive-versus-negative field experiment. Stay within the source-specific terms in SOURCES.md. Do not attempt to identify any participants.

## Offline verification

Run the commands below from the extracted research/pilot20 directory with Python 3.10 and assertions enabled. To check the aggregate calculations, plan and file digests without downloads or third-party libraries, run

    python -B verify.py

This checks the supplied results, including field counts, physical denominators, slide summaries and linear quartiles. The accompanying field rows use study-specific labels. The mapping to repository identifiers remains local. An offline pass cannot confirm cell identity or recreate private joins.

## Source-level checks

Keep the supplied version intact. Perform all retrieval and refits in a separate working copy with the original directory structure. Review SOURCES.md and use only data and models you have permission to access. Allow approximately 2.36 GB for the twenty public SVS scans and additional storage for Python, models, downloads and intermediate files. Never distribute the cache folders. The original CPU run used Windows, CPython 3.10.11 and PyTorch 2.5.1 on CPU. In a fresh environment run

    python -m pip install -r requirements.txt
    python -B recheck_maps.py

The second command reads the 347-map catalogue and source workbooks, reproduces the fixed 20-slide selection and checks the reported map counts and estimates. It requires network access if the GDC catalogue and Zenodo data are absent. It does not require whole-slide images or neural network parameters.

### Recalculating overlap

After preparing the three study caches, run

    python -B overlap.py --research ..

The research root must contain paired/cache/manual_paired.csv, extension/slides/cache/pairs.csv, extension/slides/cache/files.json, extension/vision/cache/fields.csv and pilot20/cache/local_only.json. The last file is created by recheck_maps.py. For the first four, see the primary and 12-slide workflows in the parent archive. The script identifies the 12 contributing slides from 288 classified fields, excluding the unused candidate among 13. It checks the original 12-character patient keys for cohort overlap and complete slide filenames including UUID, GDC file identity, file size and MD5 for slide overlap. Only group counts are printed. The supplied results/overlap.csv was calculated after the image analysis and is outside the original plan.

## Image inference

This weight-free archive supports offline numerical verification and direct map reanalysis. Exact U-Net image inference requires the original project checkpoint, which is omitted here. If authorised, copy it from the faculty research archive into this directory. Access to that copy is not guaranteed.

The required U-Net file is named network_1800.pt. Its SHA-256 is

    5eb8be80f752c6a5d4ecff1a08ee7df808234a973f5fecafad73d4d5fd0c32e7

Check a candidate file before any rerun with

    python -c "from pathlib import Path; import hashlib; print(hashlib.sha256(Path('network_1800.pt').read_bytes()).hexdigest())"

The CPU model loader verifies this exact digest. The separate HoVer-Net fast PanNuke weights and TIAToolbox v1.6.0 architecture definitions are fetched from the upstream sources via lib/fetch.py and lib/models.py, with pinned digests. No third-party pretrained weights, annotated images or case linkage files are distributed. In the working copy only, once the exact U-Net parameters are available, run

    python -B source20.py
    python -B run20.py
    python -B check_counts.py --write
    python -B check_sources.py

The first command downloads missing diagnostic images, checks file digests and retains data only locally. The inference step reuses existing analysis files whose inputs and run script match. Use a fresh working copy for an uncached rerun. The third command writes summary.csv from the new fields and slides. The last checks original image checksums, visualisation arrays, nonoverlapping centres and map colours. Compare the resulting tables with the untouched archive. Differences in software builds and machine arithmetic can affect outputs.

### Optional training and local inspection

The compact U-Net architecture and fitting code are in lib/network.py and training/. To reproduce its historical Lizard training, use a separate working copy of training, with extra space for source data, then run the following inside it

    python download.py
    python prepare.py
    python network.py
    python evaluate.py

This uses the historical class-3 nuclear masks, training split and evaluation script. The applied threshold was 0.80. Retraining may not reproduce the exact parameter bytes. Any alternate checkpoint gives a separate experiment whose differences should be recorded.

For local inspection after complete image inference, return to research/pilot20 and run

    python -B review_local.py

This creates cache/review/01_Review.html with eighty fields, four per slide. The overlays are in 02_Predictions.html. The script also generates a blank Reader_sheet.csv and a local-only key. Save any annotations separately before regenerating the viewer because the script overwrites its blank sheet. Keep the key and predictions separate from blinded review. There are no completed reader assessments.

## Measurement definitions

* **tumour_positive_pct** is 100 times til divided by tumor. Each map pixel denotes a patch. The numerator counts double-positive patches. The source field til% stores a fraction. **source_pct** converts that fraction to a percentage. The map labels describe areas with a predicted signal, not the number of cells.
* **source_stromal_inflammatory_mm2** is the published sTIL estimate from Zhang and colleagues. The denominator is their estimated cancer-associated stroma. We did not reconstruct that denominator or independently check the cell labels.
* **field_inflammatory_mm2** divides the number of HoVer-Net inflammatory nuclei with centroids inside the sampled cores by the actual total square millimetres of those cores. The denominator includes all sampled pixels. The cores can contain normal tissue, and the model's inflammatory class can include other immune cells.
* **unet_area_pct** is 100 times the fraction of sampled core pixels with a lymphocyte nuclear probability of at least 0.80. This U-Net was trained separately on Lizard fields. No threshold or weight was fitted on the twenty slides.
* **examined** counts grid positions inspected until the stopping rule. **accepted** counts nonoverlapping eligible fields. **hover_upsampled** flags native 64 µm inputs containing fewer than 256 pixels per side before resizing. **pass_technical** requires passing source, file, map and calibration checks plus 24 or more inferred fields. No clinical thresholds were used.
* Sampling was independent of the TIL map. There is no claim of spatial registration between the measured cores and the map's tumour mask. Do not treat any difference between the three readouts as evidence of over- or under-counting.

## Provenance

The history folder holds raw object records from the local technical pilot repository. The first commit b8de614e2ec7b048c6b8a11727b7259e54fbfcb8 dated 26 December 2026 at 13:58:12 UTC+05:30 records PLAN.md and its SHA-256. The direct child f654754693e038422165e09eb26ec694ba2c70e1 at 14:32:45 records the scripts and four original result tables. verify.py checks object identifiers, parentage, recorded times and selected blobs. The history is partial, unsigned and local. These are neither public preregistration records nor independent evidence of execution times. The file check_counts.py is the unmodified original verify.py.

The technical study overlaps prior TCGA work. No formal external validation or clinical utility is claimed. OpenAI Codex assisted with programming, analysis, source checks and technical writing.
