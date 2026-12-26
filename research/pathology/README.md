# Additional measurement checks

The main study remains a retrospective patient-level analysis of 392 colon cancers. See [review questions and decisions](REVIEW.md) and the [clinical workflow](WORKFLOW.md). Code here tests the interpretation of the image measurements and the effect of case selection. It does not license clinical use or provide reader results.

## Run without raw patient inputs

From the repository root with the scientific dependencies in research/pilot20/requirements.txt, run

    python -B research/pathology/test.py
    python -B research/pathology/artwork.py cell-check.pdf

The tests recompute the regional bootstrap, slide and field stability summaries and compare aggregate identities. The plot regenerates Fig. S7. The tests do not perform new inference, read a slide, contact a server or validate the accuracy of the underlying labels.

## Source-based replication

Use a separate working copy. Follow research/upgrade/REPRODUCIBILITY.md for the original patient input releases. Follow research/pilot20/README.md to build pilot20/cache with the exact twenty scans, metadata, maps and view files. From the research directory run

    python -B pathology/independent.py
    python -B pathology/grades.py
    python -B pathology/selection.py

The first script is an independent implementation of selected workbook joins, rank calculations and survival point estimates. It needs the original Saltz, TCGA-CDR and Grasso files, prepared paired/manual data and replication maps. It does not recreate every confidence interval. The other scripts compare the original input calculations with saved aggregate results without changing the historical data. With --write they write the tables in a working copy. Slide dimensions are not in the public summary. Full replay reads dimensions directly from the scans and additionally compares them if present locally.

The new experiment used the same checkpoint digests as pilot20/run20.py. DigestPath in the [Lizard data release](https://www.kaggle.com/datasets/aadimator/lizard-dataset) is the dpath subset. Verify Lizard.zip per training/download.py before use. Keep data, heavy packages and code outputs outside the repository or in a fresh copy. For new inference, obtain authorised model checkpoints and the model definitions first. If the project U-Net is unavailable, the direct image runs cannot start. Region estimates and all plotted results can still be verified without weights.

    python -B pathology/cells.py --infer PATH_TO_LIZARD_ZIP --cuda --dest NEW_RESULTS_DIRECTORY
    python -B pathology/robustness/raw_audit.py --pilot pilot20 --out NEW_SHORT_CHECK.json
    python -B pathology/robustness/full_replay.py --pilot pilot20 --out NEW_FULL_CHECK.json

Remove --cuda for the CPU option in cells.py. The full replay chooses CUDA if available. Supply a working matched torch and torchvision installation. The new GPU runs used Python 3.10.11, torch 2.5.1+cu124 and torchvision 0.20.1+cu124 with float32, TF32 disabled and deterministic cuDNN convolutions. CPU and GPU kernels can differ at boundaries. The original pilot and 80-field subset rerun used CPU. The complete GPU audit read the 20 original scans, checked 3,664 positions, compared all accepted coordinates and repeated both model calculations. All 960 field totals matched for total nuclei, inflammatory nuclei and positive pixel counts. The test does not establish pixel-by-pixel identity or clinical validity.

The 69 biopsy regions are Lizard annotations with linked algorithmic provenance. Aggregated region counts and metrics are derived for noncommercial research. Credit Graham and colleagues, [Lizard](https://arxiv.org/abs/2108.11195), and respect [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) where applicable. No original images or cell coordinates from Lizard are supplied. See the source metadata for licensing of individual resources. Do not use these results to rescale TCGA counts.

## Reader review

Only authorised local staff with a complete private pilot working copy should create a pack. From research, run

    python -B pathology/reader/build.py --root . --out PRIVATE_DIRECTORY
    python -B pathology/reader/check_reader.py PRIVATE_DIRECTORY

Keep outputs outside the repository. See reader/Protocol.md before distributing session A. Do not send the coordinator key, original slides, scoring files, local reader files or derived images to GitHub. The reader check validates the images and runs disposable software tests without claiming clinical data. The optional Node control test uses a stub DOM and expects outputs/local_reader_review under its working directory. It does not test human usability. The clinical team must review the viewer and definitions before any readings. Always preserve the first session separately from the second.

## Local timing and interpretation

Local project records in India time on 26 December 2026 include the robustness plan 3c80d01 at 15:54:45, the annotation and coding plan 7767e22 at 15:56:33 and the selection review d339cfa at 18:00:26. The records in history verify those plan files and object identities. Local timestamps cannot prove prospective registration or complete execution order. Earlier measurements had already been seen. We replayed grade contrasts descriptively without adding a test to the original Holm family. All additional checks are post hoc. The full GPU replay extended the original 80-field check to every accepted field. An initial CPU rerun of the new biopsy experiment was stopped once the complete GPU results were obtained. Only the complete GPU experiment generated the 69-region table.
