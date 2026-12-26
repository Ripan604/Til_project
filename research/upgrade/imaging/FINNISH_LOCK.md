# External tissue test specification

25 December 2026, 19:38 IST. The public source release and annotation counts are known. No Finnish predictions were examined before this specification. Liisa Petäinen, v1, 3 April 2023. Public release checksum is in results/Finnish_source.json.

Each of the 2,770 Finnish patch names includes a class-specific index and label. The release supplies no verifiable slide or patient key. There is no reliable grouping for slide bootstrap. Patches overlap by 64 pixels. Report full count matrices, accuracy, macro F1, stroma precision, recall and pointwise 95% Wilson working intervals for precision and recall. These ignore within-slide dependence and must not be interpreted as patient-level intervals. No formal tests or model choice based on Finnish performance.

Feed the supplied RGB values as received (already Macenko-normalised by the authors) to the two fixed models, without further stain transfer. Map the winning 9-class output TUM to Tumor, STR to Stroma and all other predictions to Other. Keep all images. Check exact pixel hashes against training inputs where available. Never infer subject disjointness from absence of duplicate pixels.
