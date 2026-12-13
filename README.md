# CML therapy: can we stop disease progression?

Group project for Systems Biology (WS 26/27, Institute for Computational Biomedicine). We analyse gene expression in
chronic myeloid leukemia (CML) patients to see how the disease changes from chronic phase to blast crisis, and what
the profiles of patients on Imatinib look like. The full assignment is in [`cml_therapy.pdf`](cml_therapy.pdf).

## Data

`data/cml_data.csv` holds expression values for 6,384 genes from 118 patient encounters. The last column, `phase`,
gives the disease phase or treatment:

| Label | Meaning |
|---|---|
| `CP` | chronic phase |
| `AP` | accelerated phase |
| `AP_cyto` | accelerated phase with cytogenetic abnormalities |
| `BC` | blast crisis |
| `BC_rem` | blast crisis remission |
| `Imatinib` | patient treated with Imatinib |
| `CD34+` | not in the assignment's legend; probably CD34+ progenitor cells |

The values are log10 ratios against a reference sample, capped at -2 and 2 (a 100-fold change).

## Repository layout

```
data/
  cml_data.csv                         raw data (never modified)
  cml_data_clean.csv                   cleaned data, written by notebook 00
00_data_cleaning.ipynb                 Part 0: missing values, imputation, description of the data
01_part1_statistical_analysis.ipynb    Part I: differential expression, volcano plots, co-regulation, Imatinib
02_part2_data_driven_analysis.ipynb    Part II: clustering, dimensionality reduction, classification
results/
  part1/                               gene tables and figures from Part I
  part2/                               figures and predicted probabilities from Part II
cml_therapy.pdf                        assignment description
```

Part III (mechanistic model) will go in `03_part3_...ipynb`.

## How to run

Python 3.11 or newer (pandas 3 needs it).

```
pip install -r requirements.txt
jupyter lab
```

Run the notebooks in order (00, 01, 02). Each one reads the output of the one before it: 01 needs
`data/cml_data_clean.csv`, and 02 needs the tables in `results/part1/`. Settings such as thresholds sit in the first
code cell of each notebook.

## What each part does

### Part 0: cleaning

- Genes missing in more than 15 % of patients are dropped (88 genes). Their missing values depend on the phase, so filling
  them in would create fake differences between phases.
- Patients missing more than 10 % of genes are dropped (one AP patient, ID 99).
- The remaining 3,569 missing values are filled with KNN imputation (k = 5). The imputer never sees the `phase` column.
- Result: 117 patients and 6,296 genes, with no missing values.
- One gene column has no name in the raw file. It's kept as `unknown_gene_26`.

### Part I: statistical analysis

- AP and AP_cyto showed no detectable difference, so they're merged into one AP group (17 patients).
- Every gene is tested with Welch's t-test for CP vs AP, AP vs BC and CP vs BC. We compare Bonferroni and
  Benjamini-Hochberg corrections. The gene lists used from then on are the genes that pass **Bonferroni** and change by at
  least 0.3 in log10 fold change (about two-fold).
- CP samples have a much smaller spread than all other groups (probably a CP-like array reference). That makes almost
  any shift look significant against CP, which is why the effect cutoff is needed.
- Co-regulation: correlations between the significant genes after removing the phase effect (partial correlation),
  then clustering into modules.
- A progression score (mean of BC-up genes minus mean of BC-down genes) shows where Imatinib patients sit between CP
  and BC.

| Comparison | Bonferroni genes | up | down |
|---|---|---|---|
| CP vs AP | 32 | 23 | 9 |
| AP vs BC | 273 | 40 | 233 |
| CP vs BC | 1,162 | 629 | 533 |

Main points: nearly every gene that changes from CP to AP or from AP to BC also changes from CP to BC, in the same
direction, so AP looks like a step on the way to blast crisis. The genes lost in BC are largely neutrophil maturation
genes (LTF, LCN2, CEACAM8, DEFA4). The co-regulated genes form two big opposing blocks: maturation genes against
genes for protein production and energy metabolism. Imatinib patients sit about halfway between CP and BC.

### Part II: data-driven analysis

- Ward clustering on the 1,000 most variable genes, with enrichment tests for phase and Imatinib. The number of
  clusters is chosen with silhouette scores and bootstrap stability only, never with the labels.
- PCA, MDS and t-SNE, judged by variance explained and by how often a patient's nearest neighbours share its label.
- Classifiers for CP vs AP vs BC (and separately AP vs BC), with feature selection inside repeated cross-validation.
  A model that only knows each patient's overall spread serves as a baseline.
- A depth-2 decision tree to get readable rules.
- Comparison with Part I, and phase probabilities for the AP and Imatinib patients.

Main points: the patients don't form sharp clusters, but at k = 4 the clusters line up with the phases, and 11 of 15
Imatinib patients cluster with BC patients. The best classifier reaches about 0.92 balanced accuracy on CP/AP/BC
(spread-only baseline 0.60) and about 0.94 on AP vs BC. Most genes the random forest relies on are Part I Bonferroni
genes. Two patients (IDs 50 and 11) look like BC in every analysis even though they are labelled CP and AP_cyto.

## Limitations

- The array reference sample isn't stated in the data description.
- Small groups: 17 AP patients, 4 BC_rem, 6 CD34+.
- No follow-up or response data, so "risk" here means similarity to a phase, not a measured risk of progression.
