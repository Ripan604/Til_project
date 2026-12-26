# Source for the new and revised figures

The parent project ships with all figures already rendered. To redraw Figures 1, 2, 3, 5 and 13 offline, install reportlab==4.4.10 and run python draw.py from this folder. The original build used Calibri from Windows. The script falls back to Helvetica if Calibri is unavailable. Font metrics can vary between platforms.

- Figure 1 is a measurement schematic. The drawn patches and cells are illustrative.
- Figure 2 uses aggregate inclusion counts from the study. The AI and clinical data include both colon and rectal cancer. The paired pathology sample contains colon cancer only.
- Figure 3 illustrates the comparison between the two models of interest. The squares show how folds rotate across a single repeat.
- Figure 5A reads paired-grades.csv, a copy of paired/results/grade_counts.csv. The rows are epithelial grades and the columns are stromal grades.
- Figure 5B reads grade-contrast.csv. The four-grade estimate and percentile limits are from paired/results/manual_summary.json. The three recodings are from grading/results/recoding.csv for the paired sample. Estimates are the stromal minus intraepithelial Spearman correlations.
- Figure 13 reads incremental-benefit.csv from prediction/results/decisions.csv. The source comparison named “both minus epithelial” adds AI to a model containing both manual grades. All curves are displayed per 100 patients. The pointwise percentile bounds come from refitted patient bootstrap samples.

The separate analysis archive includes the clinical calculations. No patient-level tables are included here.