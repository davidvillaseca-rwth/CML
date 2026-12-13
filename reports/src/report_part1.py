"""Build reports/Part_I_statistical_analysis.pdf. Run after 01_part1_statistical_analysis.ipynb."""
import os
from report_common import *

R1 = os.path.join(ROOT, "results", "part1")
out = os.path.join(ROOT, "reports", "Part_I_statistical_analysis.pdf")

s = []
s += [P("Gene expression changes along CML progression", title),
      P("Part I: statistical analysis", subtitle),
      P("Systems Biology, WS 26/27 &nbsp;|&nbsp; Authors: [group members]", subtitle),
      Spacer(1, 10)]

s += [P("<b>Abstract.</b> We compared genome-wide expression profiles of 117 CML patient samples across chronic phase "
        "(CP), accelerated phase (AP) and blast crisis (BC). Each of 6,296 genes was tested with Welch's t-test and "
        "corrected for multiple testing with Bonferroni and, for comparison, Benjamini-Hochberg (BH). Using Bonferroni "
        "together with a minimum two-fold change, 32 genes differ between CP and AP, 273 between AP and BC and 1,162 "
        "between CP and BC. Nearly all genes that change in either step also change between CP and BC in the same "
        "direction, so AP behaves like an intermediate stage. Genes of neutrophil maturation are lost in BC. After "
        "removing the phase effect, the significant genes still form two large, opposing co-regulated blocks. Patients "
        "on Imatinib sit about halfway between CP and BC on a progression score.", abstract)]

# 1 -------------------------------------------------------------------------
s += [P("1. Introduction", h1),
      P("Chronic myeloid leukemia (CML) progresses from a chronic phase through an accelerated phase to blast crisis. "
        "Imatinib, a tyrosine kinase inhibitor, keeps most patients in chronic phase, but treatment is lifelong. "
        "Knowing which genes change with progression is a first step towards judging a patient's risk and the chance of "
        "stopping therapy. Following the project description, this part asks how CP, AP and BC differ across the "
        "genome, which genes are up- or down-regulated between phases, whether these genes are co-regulated, and what "
        "the data say about patients on Imatinib. The data come from the study of Radich et al. [1].")]

# 2 -------------------------------------------------------------------------
s += [P("2. Methods", h1),
      P("2.1 Data and preprocessing", h2),
      P("The raw table holds 6,384 genes for 118 patient encounters. Values are log10 ratios against a reference "
        "sample, capped at -2 and 2, that is a 100-fold change (0.7 % of values sit on the cap). About 1 % of values "
        "were missing. Missingness depended strongly on phase for the worst genes (B2M, for example, is missing in "
        "100 % of AP samples, 79 % of CP samples and 27 % of Imatinib samples), so imputing those genes would have "
        "created artificial phase differences. We therefore removed the 88 genes missing in more than 15 % of patients "
        "and the one patient (ID 99, AP) missing more than 10 % of the remaining genes. The other 3,569 missing values "
        "were filled by K-nearest-neighbour imputation with k = 5 [2], which uses expression values only and never the "
        "phase label. One gene column without a name was kept. The cleaned data contain 117 patients and 6,296 genes."),
      P("2.2 Groups", h2),
      P("AP (n = 8) and AP with cytogenetic abnormalities (n = 9) were first tested against each other. No gene passed "
        "BH or Bonferroni correction (524 genes had raw p &lt; 0.05, against about 315 expected by chance), so both were "
        "merged into one AP group of 17. The main comparisons are CP (n = 42) vs AP (n = 17), AP vs BC (n = 33) and CP "
        "vs BC. BC in remission (n = 4), Imatinib (n = 15) and CD34+ samples (n = 6) were kept for Section 3.3."),
      P("2.3 Differential expression", h2),
      P("Each gene was tested with Welch's t-test [3], which does not assume equal variances. This matters here: CP "
        "profiles have a median per-patient standard deviation of 0.14, against 0.34 to 0.46 in the other groups, "
        "most likely because the array reference resembled chronic-phase material. Because of that low spread, even "
        "small shifts against CP become highly significant. With 6,296 tests per comparison, p-values were corrected "
        "with Bonferroni (family-wise error rate) and BH (false discovery rate) [4]. Because the values are log10 "
        "ratios, the difference between two group means is a log10 fold change. A gene was called up- or "
        "down-regulated only if it passed <b>Bonferroni</b> at alpha = 0.05 <i>and</i> its absolute log10 fold change "
        "was at least 0.3, that is at least about two-fold. BH results are reported for comparison only. A gene was "
        "called monotone with progression if it passed this test for CP vs BC and its AP mean lay between the CP and "
        "BC means."),
      P("2.4 Co-regulation", h2),
      P("Two genes that both rise in BC appear correlated across pooled samples simply because of the phase effect. "
        "To test co-regulation beyond that, we subtracted each phase's mean from every gene (CP, AP and BC patients, "
        "n = 92), which gives the partial correlation controlling for phase (n - 4 degrees of freedom). All 1,176 genes "
        "passing Bonferroni in at least one comparison were included, giving 690,900 gene pairs, each tested and "
        "Bonferroni-corrected. Genes were clustered on 1 - r (average linkage) into six modules. Each module was "
        "summarised by its first principal component and compared across phases with a Kruskal-Wallis test."),
      P("2.5 Imatinib patients", h2),
      P("A progression score was defined per patient as the mean of the 629 BC-up genes minus the mean of the 533 "
        "BC-down genes from the CP vs BC comparison. Groups were compared with Mann-Whitney tests. In addition, the "
        "Imatinib group was compared with CP gene by gene (Welch, Bonferroni, same effect cutoff), and for each "
        "progression gene we computed where the Imatinib mean lies on a scale from the CP mean (0) to the BC mean (1). "
        "All analyses were done in Python with pandas, SciPy and scikit-learn [5].")]

# 3 -------------------------------------------------------------------------
s += [P("3. Results", h1),
      P("3.1 Genes that differ between the phases", h2),
      figure(os.path.join(R1, "bonferroni_vs_bh.png"),
             "Figure 1. Number of significant genes per comparison (alpha = 0.05) under BH and Bonferroni, without and "
             "with the effect cutoff (|log10 fold change| of at least 0.3, about two-fold).", width=0.82 * W),
      P("Figure 1 shows how much the choice of correction matters. Bonferroni requires a raw p below 7.9e-6 in every "
        "comparison, while the BH threshold depends on how many genes carry signal: raw p up to 0.012 for CP vs AP and "
        "up to 0.034 for CP vs BC, where two thirds of all genes pass. Bonferroni keeps 12 % of the BH genes for CP vs "
        "AP and 52 % for CP vs BC. The effect cutoff removes many more genes from the CP comparisons than from AP vs BC, "
        "as expected from the low spread of CP profiles. The Bonferroni lists with the effect cutoff are the ones used "
        "from here on: 32 genes for CP vs AP (23 up, 9 down in AP), 273 for AP vs BC (40 up, 233 down in BC) and 1,162 "
        "for CP vs BC (629 up, 533 down in BC)."),
      figure(os.path.join(R1, "volcano_plots.png"),
             "Figure 2. Volcano plots. Blue: passes Bonferroni and the effect cutoff; orange: passes BH only; grey: not "
             "called. The solid and dashed lines mark the raw p-value needed for Bonferroni and BH; dotted lines mark the "
             "two-fold effect cutoff. The eight most significant Bonferroni genes are labelled."),
      P("The three comparisons are strongly nested. 28 of the 32 CP vs AP genes and 262 of the 273 AP vs BC genes are "
        "also called in CP vs BC, all of them in the same direction, and 1,095 of the 1,162 CP vs BC genes have their AP "
        "mean between CP and BC (601 rising, 494 falling with progression). The two steps differ in character, though "
        "(Figure 2). The step from CP to AP is small and mostly switches genes on, with RNF2, MBTPS1 and RALGDS among "
        "the strongest. The step from AP to BC mostly switches genes off, with much larger effects. The genes lost most "
        "strongly in BC are granule proteins and markers of maturing neutrophils: LTF (log10 fold change -1.80 vs CP, "
        "about 60-fold lower), DEFA4 (-1.74), LCN2 (-1.67), ORM1 (-1.60) and CEACAM8 (-1.18), together with MNDA and "
        "MS4A3 in the AP vs BC comparison. The strongest gains in BC include RALGDS (+0.71, about five-fold), BCAT1 "
        "(+0.97, about nine-fold) and LPIN1 (+0.83), and many genes of protein synthesis, protein turnover and "
        "mitochondria (PSMA1, TIMM9, VDAC1, LRPPRC)."),
      P("3.2 Co-regulation among significant genes", h2),
      P("Across pooled samples 398,791 of 690,900 pairs (57.7 %) pass Bonferroni, which mostly reflects the shared "
        "phase effect. After removing it, the median |r| falls from 0.56 to 0.20, and 36,549 pairs (5.3 %) remain "
        "significant under Bonferroni, far more than chance. Clustering gives two large modules that are negatively "
        "correlated with each other (Figure 3): M6 (523 genes, 519 of them falling in BC) holds the neutrophil maturation "
        "genes, and M1 (449 genes, all rising in BC) holds the protein synthesis and mitochondrial genes. Two smaller "
        "BC-up modules (M2, 139 genes, which contains RALGDS; M3, 45 genes) are more loosely connected, and M4 and M5 "
        "contain 5 and 15 genes. All six module scores differ between CP, AP and BC (Kruskal-Wallis, Bonferroni-corrected "
        "p &lt; 1e-12), but this is expected because the genes were selected for differing between phases."),
      figure(os.path.join(R1, "coregulation_heatmap.png"),
             "Figure 3. Within-phase (partial) correlation between the 1,176 Bonferroni genes, ordered by average-linkage "
             "clustering. Black lines separate the six modules.", width=0.55 * W),
      P("3.3 Patients on Imatinib", h2),
      P("The progression score separates CP (median 0.03) from BC (1.21) and places AP in between (0.39), with one AP "
        "patient at a typical BC value (Figure 4). Imatinib patients form a tight group with a median of 0.64. They "
        "differ from both CP (Mann-Whitney p = 1.5e-8) and BC (p = 3.9e-7), and only 1 of 15 falls inside the CP range. "
        "BC in remission (median 0.34) resembles AP, and CD34+ samples score like BC (median 1.21)."),
      figure(os.path.join(R1, "progression_score.png"),
             "Figure 4. Progression score (mean of BC-up genes minus mean of BC-down genes) per group. Each point is "
             "one patient.", width=0.68 * W),
      P("Gene by gene, Imatinib patients are not detectably different from CP for 909 of the 1,162 progression genes, "
        "are shifted in the BC direction for 253, and in the opposite direction for none. Not detectable does not mean "
        "normal: on those 909 genes the Imatinib mean still lies a median 38 % of the way from CP to BC, against 87 % on "
        "the 253 significant genes (48 % over all progression genes). Many of the genes that stay BC-like are "
        "granulocyte and eosinophil genes that are low under treatment, as in BC: PRG2, PRG3, EPX, PRTN3, IL8RA and "
        "IL8RB.")]

# 4 -------------------------------------------------------------------------
s += [P("4. Discussion", h1),
      P("The expression changes follow a single direction from CP over AP to BC. AP shares its significant genes with "
        "the CP to BC transition and shows smaller effects, which supports seeing it as an intermediate state rather than "
        "a distinct biological program. This agrees with the picture of progression reported by Radich et al. [1]. "
        "The largest change is the loss of neutrophil maturation genes together with a gain in genes linked to growth "
        "and metabolism, which fits blast crisis as a block in myeloid differentiation with immature blasts replacing "
        "mature cells."),
      P("Bonferroni and BH answer different questions. BH would give a much longer list for CP vs BC (1,706 genes with "
        "the effect cutoff), at the cost of up to 5 % false discoveries. We used Bonferroni because we wanted genes that "
        "can be trusted one by one. With the effect cutoff added, the Bonferroni lists still contain more than a "
        "thousand genes for CP vs BC, so the loss of power costs little where the signal is strong. It costs most for "
        "CP vs AP, where only 32 genes remain."),
      P("The co-regulation analysis shows that the two large gene blocks vary together even within a phase. A likely "
        "explanation is that patients in the same phase differ in their share of blasts and mature granulocytes. Part "
        "of this co-regulation is therefore a cell-composition effect, which bulk expression data cannot separate from "
        "genes regulating each other."),
      P("Patients on Imatinib do not look like CP patients in this data: they sit about halfway to BC. Their remaining "
        "abnormalities are dominated by low granulocyte and eosinophil genes, which could reflect fewer mature "
        "granulocytes under treatment, for example through the drug's effect on the bone marrow, rather than "
        "progression. Because CD34+ progenitor samples score like BC, the progression score partly measures cell "
        "immaturity, and it should not be read as a risk score for individual patients.")]

# 5 -------------------------------------------------------------------------
s += [P("5. Limitations", h1),
      bullets(["The data description does not state the reference sample. CP profiles sit close to it, so "
               "significance against CP is inflated, and the two-fold effect cutoff is a pragmatic correction for it.",
               "The groups are small (17 AP, 15 Imatinib, 4 BC in remission), which limits power, especially under "
               "Bonferroni.",
               "Nothing is known about the Imatinib patients' phase at diagnosis, treatment duration or response, so we "
               "can describe where they sit but not why.",
               "Bulk expression mixes cell types. Differences between phases and co-regulation partly reflect changes "
               "in cell composition.",
               "The modules depend on the clustering method and on the number of modules chosen."])]

s += [P("References", h1)] + [P(f"[{i}] {REFS[k]}", ref) for i, k in
                              enumerate(["radich", "troyanskaya", "welch", "bh", "sklearn"], 1)]

build(out, s, "CML therapy project | Part I: statistical analysis")
print(out)
