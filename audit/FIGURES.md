# Figure and page inspection

This public edition uses a design schematic for Fig. S4. No diagnostic thumbnail is distributed. Source and input hashes are in figure_map.csv and verified_inputs.json. Each graphic is checked using the G identifier in results_ledger.csv. The PNG-like image content inside PDFs consists of the original illustrations, slides or masks as applicable. No whole manuscript page serves as an editable figure.

| ID and page | Content | Evidence or generation route |
|---|---|---|
| G01 M1 | Measurement schematic | Retained explanatory drawing, no patient observation. |
| G02 M2 | Participant flow | Original figure compared with upgrade/results/flow.json and the three-source join. |
| G03 M4 | Grade cross-tabulation and mergers | Retained vector plot compared with revision/grades.csv and the paired grade replay. |
| G04 M5 | Matched components | Rebuilt in revision/display.py from components.csv. Paired series, intervals and zero line. |
| G05 M5 | Summary of contrasts | Rebuilt in revision/display.py. Numeric plotting records in revision/forest.csv. Checked the left edge and limits. |
| G06 M6 | Phenotype and RNA comparisons | Retained comparator plot with the paired probability and RNA outputs. Different estimands by panel. |
| G07 S1 | Error-channel sensitivity | Retained one-grade slices of the joint error grid. |
| G08 S4 | Site estimates | Retained site display compared with the replayed sites and heterogeneity outputs. |
| G09 S5 | Finnish transfer | Retained confusion matrices compared with the saved class counts. |
| G10 S6 | Map and field alignment | Public sampling schematic with field counts and physical dimensions. It cannot verify the grader’s section. |
| G11 S6 | Zhang boundary examples | Preserved recoloured published masks. Diagram scale differs by example. |
| G12 S7 | Four pilot cores | Preserved native image examples and prediction overlay. No adjudicated cell labels. |
| G13 S8 | DigestPath cell and pixel outcomes | Retained interval plot. Verified aggregate counts, regions, precision and recall. |
| G14 S9 | Quartile-selected overlays | Rebuilt with revision/maps.py using original masks, nominal normalised coordinates and nearest-neighbour sampling. Three fixed quantile examples. |
| G15 S10 | Time-varying grade effects | Retained coefficient bands with risk sets. Checked negative endpoints. |
| G16 S11 | Two-year decision curves | Retained model differences and uncertainty. No clinical threshold selected. |
| G17 S11 | Colorectal survival | Rebuilt in revision/km.py using the original risk table and Kaplan–Meier steps. |

Historical scripts under research/ include upgrade/plot-source/draw.py, upgrade/flow.py, upgrade/figures.py, upgrade/structure/plot.py, upgrade/survival/plot.py, upgrade/imaging/draw.py, upgrade/pilot_artwork.py and pathology/artwork.py. The retained assets, rather than a new reconstruction from memory, define the reviewed edition. Some require the original private image inputs to regenerate. For the new numerical figures, separate shapes, direct labels, position or line styles complement colour. The overlaid masks have an explicit categorical key. No formal colour-vision reader trial was performed.

## Render review

Both PDFs were rasterised at approximately 200 dpi. The pages and 17 standalone figures were reviewed using scaled render previews, including reinspection after layout edits. This was a visual check for layout and legibility, without a new pathological interpretation or a pixel-by-pixel reconstruction of each archived graphic.

* M1–M3. Checked the opening paragraph, linkage text, equation sequence, column ends and Table I. M4–M6. Checked the grade matrix, Table II, matched estimates and intervals, left label margin and figure captions. M7–M8. Checked Tables III–IV, declarations and final bibliography continuation, including line breaks in links.
* S1–S4. Checked the grid, S1–S3 including the two parts of Table S3, reliability qualifiers, minus signs, fold summaries and site plot. S5–S9. Checked the Finnish class labels, legend, original field annotations, core table, biopsy forest and common-support illustration. S10–S11. Checked risk sets, time equation, survival steps and decision curves. S12–S13. Checked both reporting headings above their rows and updated main/supplement pointers.
* No clipped title, blank page, visibly detached heading or colliding equation was identified in this edition. Expanded necrosis, pathway and orthogonal panels were absent. No inspection of nonexistent panels is claimed. A future template or reference change requires another visual pass.
