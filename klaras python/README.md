# Klara's Python analyses

Eight scripts for variance, differential expression, progression and PCA analyses.
They read the repository's existing `data/cml_data.csv` and `data/cml_data_clean.csv`.
Run notebook `00_data_cleaning.ipynb` first if the cleaned CSV is unavailable.

From the repository root, install the dependencies and run:

```powershell
python -m pip install -r "klaras python/requirements.txt"
python "klaras python/code.py"
python "klaras python/welches.py"
python "klaras python/gene_phase_progression.py"
python "klaras python/plot_gene_phase_profiles.py"
python "klaras python/plot_combined_volcano.py"
python "klaras python/pca_svd.py"
```

The plotting scripts accept `--no-show` to save figures without opening windows.
Outputs are written to `klaras python/results/`, which is ignored by Git.

| Script | Output |
| --- | --- |
| `code.py` | Per-gene within-stage sample variances and a boxplot on a logarithmic y-axis |
| `welches.py` | Pairwise Welch tests, Benjamini-Hochberg adjustment and three volcano plots |
| `gene_phase_progression.py` | A CP -> AP -> BC table and expression-pattern classifications |
| `plot_gene_phase_profiles.py` | All increasing and decreasing gene profiles in two panels |
| `plot_combined_volcano.py` | Three volcano plots arranged two above and one centered below |
| `pca_svd.py` | Annotated full-SVD PCA, encounter scores, explained variance, gene weights and overview plots |
| `plot_pca_scree.py` | First-20-component scree plot with the four retained PCs marked |
| `plot_pca_pairs.py` | All six pairs of PC1-PC4, colored by progression stage/sample group |

AP and AP_cyto are combined into AP. Welch tests use observed raw measurements for
the retained genes and encounters; variance plots use cleaned, imputed measurements.
The unnamed gene column is mapped between the notebook's `unknown_gene_26` name and
the scripts' `UNANNOTATED_COLUMN_27` placeholder.

Benjamini-Hochberg correction is applied jointly across all genes and all three
comparisons, with adjusted p < 0.05. There is no additional minimum effect-size
cutoff. This differs from the Bonferroni and effect-size selection used in the
repository's Part I notebook. The progression labels summarize adjacent pairwise
tests; they are not separately tested longitudinal trajectories.

For the profile figure, each gene is centered on its CP mean. The two panels have
independent linear y-axis ranges, and the dark curve is the median across genes.

## PCA with full SVD

`pca_svd.py` explains each step in numbered comments. It fits PCA on all retained
genes and all cleaned encounters, without selecting genes by Welch significance.
Patient IDs and phase labels are excluded from the fit. PCA centers each gene;
the default preserves the supplied expression scale without another log transform.

Run with `--standardize` to compare a version that also gives genes unit variance.
The two versions save to separate `results/pca_centered/` and
`results/pca_standardized/` folders. Outputs include PC1-PC2 and PC1-PC3 plots,
scree and cumulative variance plots, encounter scores for the four retained PCs,
the full diagnostic variance spectrum, weights for the first four PCs, and the
top-weighted genes in the first three PCs. Four PCs were chosen after reviewing
the scree plot and pairwise views, retaining approximately 43.0% of centered variance.
Weights identify influences on expression variation, not significant or causal genes.

Run `pca_svd.py` as the entry point; it automatically generates the scree plot,
four-PC dataset, gene weights, pairwise scatterplot matrix and overview. Its logical
flow is: prepare the cleaned matrix, exclude metadata, fit full-SVD PCA, inspect the
variance spectrum, apply the documented four-PC choice, then color the resulting
scores by stage. Four PCs are an analyst choice following scree review, not an automatic
or statistically significant cutoff. Labels never guide the fitted PCA axes.

The two plotting scripts can also regenerate figures from saved results without
refitting PCA. `plot_pca_pairs.py --progression-only` displays CP, AP and BC alone
in the existing PCA coordinates; it does not refit PCA on that subset. By default,
107 encounters from CP, AP, BC and Imatinib are shown; CD34+ and BC_rem are hidden
only from display. The fitted PCA still uses all 117 encounters. Add
`--include-reference-groups` to display those two groups again.
