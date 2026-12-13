"""Build reports/Part_II_data_driven_analysis.pdf. Run after 02_part2_data_driven_analysis.ipynb."""
import os
from report_common import *

R2 = os.path.join(ROOT, "results", "part2")
out = os.path.join(ROOT, "reports", "Part_II_data_driven_analysis.pdf")

s = []
s += [P("Clustering, dimensionality reduction and classification of CML expression profiles", title),
      P("Part II: data-driven analysis", subtitle),
      P("Systems Biology, WS 26/27 &nbsp;|&nbsp; Authors: [group members]", subtitle),
      Spacer(1, 10)]

s += [P("<b>Abstract.</b> We asked whether CML patients group by disease phase without using the labels, how well "
        "low-dimensional projections represent the data, and how accurately the phase can be predicted. Hierarchical "
        "clustering finds only weak structure (silhouette at most 0.28), but a four-cluster cut lines up with the phases "
        "(adjusted Rand index 0.54) and places 11 of 15 Imatinib patients in one cluster together with BC patients. "
        "The first principal component is almost the same as the progression score from Part I (r = -0.94). "
        "Cross-validated classifiers reach 0.92 balanced accuracy for CP vs AP vs BC and 0.94 for AP vs BC, well above "
        "a baseline that only knows the overall spread of each profile. The genes the classifiers rely on are mostly the "
        "Part I Bonferroni genes, and the same two patients stand out as mislabelled or atypical in every analysis.",
        abstract)]

# 1 -------------------------------------------------------------------------
s += [P("1. Introduction", h1),
      P("Part I compared predefined groups gene by gene. Here we turn the question around and let the data speak: do "
        "the patients form groups of their own, and do these match the phases or Imatinib treatment? Can a few "
        "dimensions capture the variation? Can a classifier predict the phase, ideally with simple rules? We then check "
        "whether the statistical, clustering and classification results agree, and what they suggest about the risk of "
        "progression and about patients on Imatinib.")]

# 2 -------------------------------------------------------------------------
s += [P("2. Methods", h1),
      P("2.1 Data", h2),
      P("We used the cleaned data from Part I (117 patients, 6,296 genes, log10 expression ratios; AP and AP with "
        "cytogenetic abnormalities merged into one AP group). The reference gene set is the 1,176 genes that passed "
        "Bonferroni and the two-fold effect cutoff in at least one Part I comparison. One property of the data shapes "
        "every method below: CP profiles have a much smaller overall spread than all other groups (median per-patient "
        "SD 0.14 against 0.34 to 0.46). Methods based on distances can therefore recognise CP by the loudness of a "
        "profile alone, so we added checks for this shortcut."),
      P("2.2 Clustering", h2),
      P("We selected the 1,000 most variable genes by variance alone, never from the Part I lists, so that enrichment "
        "for phase is not built in. Genes were standardised and clustered with Ward linkage on Euclidean distance [2]. "
        "The number of clusters k was chosen without labels, from the silhouette score and from stability over 100 "
        "bootstrap resamples (mean adjusted Rand index, ARI, between the full-data and resampled clusterings). "
        "Enrichment of each group in each cluster was tested with one-sided Fisher exact tests, corrected with BH and "
        "Bonferroni, and the whole cluster-by-group table with a permutation test of the chi-square statistic "
        "(10,000 label shuffles). As robustness checks we repeated the clustering with k-means and with Ward on profiles "
        "centred and scaled per patient, which ignores overall loudness."),
      P("2.3 Dimensionality reduction", h2),
      P("We applied PCA, metric multidimensional scaling (MDS) and t-SNE [3] with perplexities 5, 15 and 30. Besides "
        "variance explained, we measured how often the five nearest neighbours of a patient share its label, in the "
        "full space and in each projection."),
      P("2.4 Classification", h2),
      P("The target was CP vs AP vs BC (92 patients); BC in remission, Imatinib and CD34+ samples were held back. All "
        "models were evaluated with 5-fold stratified cross-validation repeated five times, with feature selection and "
        "scaling inside each training fold. We report balanced accuracy and macro F1. The models had fixed settings "
        "chosen beforehand: a majority-class baseline; logistic regression on each patient's profile SD only (the "
        "loudness shortcut); the 50 genes with the highest F-statistic followed by regularised logistic regression; "
        "L1-penalised logistic regression on all genes; a random forest with 500 trees [4]; logistic regression on 10 "
        "principal components; and a decision tree of depth 2 to obtain readable rules. Because CP can be found by "
        "loudness, the same models were also evaluated on AP vs BC alone. Rule stability was assessed by recording the "
        "first split of the tree in each of the 25 training folds."),
      P("2.5 Agreement and risk", h2),
      P("We compared the 45 genes with non-zero L1 coefficients and the random forest's 45 most important genes with "
        "the Part I Bonferroni genes (hypergeometric test). Misclassified patients were compared with their cluster and "
        "progression score. To describe risk, we used out-of-fold class probabilities for CP, AP and BC patients, and "
        "the model trained on all 92 patients for the held-back groups. All analyses used scikit-learn [5].")]

# 3 -------------------------------------------------------------------------
s += [P("3. Results", h1),
      P("3.1 Clustering", h2),
      table([["k", "2", "3", "4", "5", "6", "7", "8"],
             ["silhouette", "0.28", "0.26", "0.16", "0.16", "0.17", "0.17", "0.17"],
             ["bootstrap stability (ARI)", "0.77", "0.57", "0.71", "0.72", "0.74", "0.75", "0.79"]],
            "Table 1. Label-free criteria for the number of clusters (Ward, 1,000 most variable genes).",
            col_widths=[4.2 * cm] + [1.5 * cm] * 7),
      P("Silhouette scores are low for every k (Table 1), so the patients do not fall into well-separated groups. The "
        "best score, at k = 2, separates a block of 30 patients, mostly BC, from everyone else (ARI with phase 0.15). "
        "We therefore also examined the finer cut at k = 4, which is nearly as stable (0.71) and more informative "
        "(Figure 1, Table 2)."),
      figure(os.path.join(R2, "clustering_dendrogram.png"),
             "Figure 1. Left: silhouette and bootstrap stability for k = 2 to 8. Right: Ward dendrogram coloured by the "
             "four-cluster cut; the bar underneath shows each patient's group."),
      table([["Cluster", "CP", "AP", "BC", "BC_rem", "Imatinib", "CD34+", "Enriched for (Fisher, Bonferroni)"],
             ["1", "0", "3", "<b>19</b>", "2", "3", "3", "BC, p = 2.4e-6"],
             ["2", "0", "<b>10</b>", "3", "2", "0", "0", "AP, p = 4.8e-7"],
             ["3", "<b>41</b>", "3", "0", "0", "1", "0", "CP, p = 9.4e-26"],
             ["4", "1", "1", "11", "0", "<b>11</b>", "3", "Imatinib, p = 1.1e-5"]],
            "Table 2. Patients per group in the four Ward clusters. All four enrichments remain significant after "
            "Bonferroni correction.",
            col_widths=[1.5 * cm, 1.0 * cm, 1.0 * cm, 1.0 * cm, 1.8 * cm, 1.9 * cm, 1.5 * cm, 5.3 * cm]),
      P("At k = 4 the clusters match the phases fairly well (ARI 0.54; permutation p = 1e-4, the smallest value possible "
        "with 10,000 shuffles). Each cluster is enriched for one group: BC, AP, CP and Imatinib. The CP cluster is the "
        "tightest, with a median progression score of 0.03 and a profile SD of 0.14. The Imatinib cluster also holds 11 "
        "BC and 3 CD34+ patients. It has a strongly reduced neutrophil maturation module (median -0.47, close to the BC "
        "cluster's -0.73) but only a weak rise in the growth-related module (0.25 against 0.62 in the BC cluster). "
        "Genes lowest in this cluster include DEFA4, TCN1, LTF and CTSG; genes highest include several "
        "platelet-associated genes such as GP1BA and CLU. The AP-rich cluster is set apart by genes such as PTGS2 and "
        "TGFA."),
      P("The result depends partly on the method. k-means agrees with Ward moderately well (ARI 0.66), and clustering "
        "the per-patient scaled profiles less so (ARI 0.42, ARI with phase 0.36). The scaled version merges most BC "
        "patients into one cluster, but it again groups 11 of the 15 Imatinib patients with BC (29) and CD34+ (6) "
        "patients, so this finding does not depend on the loudness of the profiles."),
      P("3.2 Dimensionality reduction", h2),
      P("PC1 explains 22.6 % of the variance, PC2 8.5 % and the first ten components 58.4 %; 29 components are needed "
        "for 80 %. PC1 is almost identical to the Part I progression score (r = -0.94) and is also strongly tied to "
        "profile spread (r = -0.76), so the main axis of variation is the CP to BC axis. PC2 is unrelated to both. "
        "In the projections (Figure 2) CP forms a compact group in every method, while AP, BC and the other groups "
        "overlap. Imatinib patients sit together, near BC, in PCA and in all t-SNE runs."),
      figure(os.path.join(R2, "dimensionality_reduction.png"),
             "Figure 2. Two-dimensional projections of all 117 patients with PCA, metric MDS and t-SNE at three "
             "perplexities. Distances and cluster sizes in t-SNE are not interpretable."),
      table([["Space", "all genes", "PCA, 2 PCs", "PCA, 10 PCs", "MDS", "t-SNE 5", "t-SNE 15", "t-SNE 30"],
             ["5-NN label agreement", "0.61", "0.61", "0.68", "0.63", "0.61", "0.65", "0.64"]],
            "Table 3. Share of a patient's five nearest neighbours with the same label. Random neighbours would give "
            "0.25.", col_widths=[3.6 * cm] + [1.9 * cm] * 7),
      P("Two principal components keep as much neighbourhood information as all 6,296 genes, and ten components keep "
        "more (Table 3), presumably because they drop noise. Non-linear methods do not improve on PCA. PCA is therefore "
        "suitable for this data, although it mostly recovers the progression axis that Part I already describes."),
      P("3.3 Classification", h2),
      table([["Model", "CP/AP/BC bal. acc.", "macro F1", "AP vs BC bal. acc."],
             ["majority class", "0.33", "0.21", "0.50"],
             ["profile SD only", "0.60 (0.08)", "0.59", "0.50 (0.15)"],
             ["top 50 genes + logistic", "<b>0.92</b> (0.06)", "0.91", "0.91 (0.07)"],
             ["L1 logistic", "0.87 (0.07)", "0.87", "<b>0.94</b> (0.07)"],
             ["random forest", "0.90 (0.06)", "0.91", "0.93 (0.09)"],
             ["PCA (10) + logistic", "0.82 (0.08)", "0.82", "0.87 (0.09)"],
             ["decision tree, depth 2", "0.79 (0.13)", "0.78", "0.86 (0.14)"]],
            "Table 4. Cross-validated performance (5-fold, 5 repeats; SD across folds in brackets). Balanced accuracy is "
            "the mean recall over classes.", col_widths=[5 * cm, 4 * cm, 2.5 * cm, 4 * cm]),
      P("The spread-only model reaches 0.60 for the three-class problem, so part of the task can be solved by "
        "loudness alone, but it is at chance for AP vs BC (Table 4). All gene-based models are far above both baselines. "
        "The best three-class model (top 50 genes with logistic regression) reaches 0.92, and AP vs BC is separated with "
        "up to 0.94 balanced accuracy, so expression clearly carries progression information beyond the CP shortcut. "
        "Recall is highest for CP (0.98) and lowest for AP (0.82 to 0.88 for the two best models, 0.59 for the tree), "
        "the smallest and most intermediate class (Figure 3)."),
      figure(os.path.join(R2, "confusion_matrices.png"),
             "Figure 3. Out-of-fold confusion matrices for three models (one 5-fold run).", width=0.85 * W),
      P("The depth-2 tree fitted to all patients gives a simple rule: if FKBP1A &gt; -0.18 the patient is CP; otherwise "
        "the patient is BC if BST1 &lt;= -0.31 and AP if not. FKBP1A was the first split in only 7 of the 25 "
        "cross-validation trees (ZNF263 in 5, nine other genes in the rest), so the specific genes of such a rule are not "
        "stable, even though the tree's accuracy (0.79) is reasonable. With 92 patients many genes carry nearly the same "
        "information, and a single rule picks one of them almost at random."),
      P("3.4 Agreement between Parts I and II", h2),
      P("40 of the random forest's 45 most important genes (89 %) are Part I Bonferroni genes, against 18.7 % expected "
        "by chance (hypergeometric p = 1.9e-24). The L1 model overlaps less, 22 of 45 (p = 3.9e-6), which fits how L1 "
        "works: from a group of correlated genes it keeps one, not necessarily the most significant. 10 of the 11 genes "
        "used as first splits are Part I genes. The six misclassified patients connect the analyses. Patient 50 is "
        "labelled CP but predicted BC with probability 0.98; Part I flagged it as the only CP patient with a wide "
        "profile, and it falls in the Imatinib/BC cluster. Patient 11 is labelled AP_cyto but predicted BC with "
        "probability 1.00, has the highest progression score of any AP patient (1.49) and clusters with BC. The other "
        "four errors are borderline AP/BC cases."),
      P("3.5 Risk of progression and Imatinib", h2),
      figure(os.path.join(R2, "phase_probabilities.png"),
             "Figure 4. Predicted phase probabilities. CP, AP and BC patients are scored out-of-fold; BC_rem, Imatinib "
             "and CD34+ samples by the model trained on all 92 patients."),
      P("Among AP patients, the out-of-fold probability of BC ranks patient 11 (1.00) and patient 4 (0.54) far above "
        "the rest (0.22 or lower). Applied to the held-back groups (Figure 4), the model calls all six CD34+ samples BC, "
        "three of the four remission samples AP and one CP, and 10 of the 15 Imatinib patients BC and five AP. No "
        "Imatinib patient is called CP; the highest probability of CP among them is 0.16.")]

# 4 -------------------------------------------------------------------------
s += [P("4. Discussion", h1),
      P("The data-driven methods recover the same main axis as the statistics in Part I: a continuum from CP to BC, "
        "with AP in between and hardest to classify. There are no sharp, natural patient groups, but the clusters that "
        "exist are enriched for single phases, and the classifier uses mostly the genes Part I identified. The three "
        "approaches thus support each other. PCA is a suitable reduction because its first component is this axis; "
        "t-SNE and MDS add nothing measurable."),
      P("The most interesting result concerns Imatinib. These patients form their own cluster, which is robust to the "
        "clustering method, and the classifier calls most of them BC. This should not be read as progression. The "
        "cluster combines a loss of neutrophil maturation genes, as in BC, with only a weak rise in the growth-related "
        "genes that mark blasts. A plausible explanation is that treatment reduces mature granulocytes, which makes the "
        "profiles look BC-like to a model that never saw treated patients. That CD34+ progenitor samples are also called "
        "BC supports the view that the BC signature partly measures cell immaturity."),
      P("For risk assessment, the class probabilities can flag AP patients whose profile already resembles BC (patients "
        "11 and 4) and patients whose label may be wrong (patient 50). Whether Imatinib can be stopped cannot be judged "
        "from these data, because they contain no response or follow-up information; this question is addressed with "
        "the mechanistic model in Part III.")]

# 5 -------------------------------------------------------------------------
s += [P("5. Limitations", h1),
      bullets(["Only 92 patients are available for training, 17 of them AP; cross-validation estimates vary by about "
               "0.06 to 0.14 between folds.",
               "Part of what separates CP is the overall loudness of its profiles. The spread-only baseline and the AP vs "
               "BC task limit, but do not remove, this effect.",
               "The model settings were fixed in advance rather than tuned. Tuning in a nested cross-validation could "
               "change the ranking of the models slightly.",
               "Predictions for Imatinib, BC in remission and CD34+ samples come from a model that never saw such "
               "samples. They describe similarity to a phase, not a calibrated probability.",
               "There is no outcome data, so 'risk' here means similarity to BC, not a measured risk of progression or "
               "relapse.",
               "Clusters depend on the gene set, scaling and linkage; the robustness checks show moderate agreement "
               "between reasonable choices."])]

s += [P("References", h1)] + [P(f"[{i}] {REFS[k]}", ref) for i, k in
                              enumerate(["radich", "ward", "tsne", "rf", "sklearn"], 1)]

build(out, s, "CML therapy project | Part II: data-driven analysis")
print(out)
