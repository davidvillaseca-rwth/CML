# Klara's Python analyses

Five standalone scripts for the variance, differential expression and progression analyses.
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
