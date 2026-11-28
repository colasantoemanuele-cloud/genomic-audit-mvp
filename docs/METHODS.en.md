# Methods

This document is for a scientific reviewer. For every exposed estimator it gives the formula, the
assumptions, the reference, the calibration (band declared before running, and measured value) and
the limitations. Measured values are in the files cited; the bands are in the test docstrings.
Italian original: [`METODI.md`](METODI.md); file paths and code identifiers are the same.

> Research tool. It is not a medical device and must not be used for clinical decisions about
> individual patients.

## 1. Common principle: the patient is the unit

Cells, clones and clone-compartment pairs of the same patient are not independent observations.
Every interval is therefore computed over patients, and every count of "independent units" counts
patients. Below 5 patients the tool produces no intervals (`MIN_PATIENTS_FOR_CI_DEFAULT = 5`),
because the calibration starts at 5.

## 2. Cluster-robust t interval (Module B)

**Where.** Every Module B interval: the discordance excess (also with equal weights and per
compartment pair), the error rate per compartment in both conventions, and the paired differences
between compartments (`core/stats.py::cluster_t_interval`).

**Point estimate.** Mean of all observations, i.e. the mean of patients weighted by number of
observations: θ̂ = Σ_g S_g / N, with S_g the sum of the values of patient g, n_g the number of
observations, N = Σ n_g.

**Variance.** CR2 cluster-robust variance of the intercept-only regression (Bell and McCaffrey
2002): V̂ = Σ_g e_g² / ((1 − n_g/N) N²), with e_g = S_g − θ̂ n_g the sum of the residuals of patient
g. The factor 1/(1 − n_g/N) is the CR2 leverage correction for this model.

**Degrees of freedom.** Bell-McCaffrey with an independent, homoscedastic working model:
ν = (tr M)² / tr(M²), M = A^½ K A^½, K = diag(n) − n nᵀ/N, A = diag(1 / ((1 − n_g/N) N²)). With
patients of equal size ν = G − 1; with different sizes ν < G − 1 (Imbens and Kolesár 2016).

**Interval.** θ̂ ± t_{ν, 0.975} √V̂. For rates (values in [0, 1]) the interval is computed for
logit(θ̂) with the delta method (standard error √V̂ / (θ̂ (1 − θ̂))) and reported on the original
scale. With θ̂ = 0 or 1, or with zero variability between patients, no interval is given.

**Assumptions.** Independent patients; no assumption on the within-patient structure (clones, cells
of the same clone). The t approximation worsens with very skewed distributions between patients:
the logit scale is used for rates for this reason.

**Calibration** (`tests/test_stats_calibration.py`). Band: fraction of 95% intervals that miss the
true value under H0 between 2% and 8%; 1000 replicates per case; 5, 8, 10 and 15 patients of
different sizes. Scenarios:
- normal (3-14 observations per patient), with heterogeneity between patients;
- per-cell rate modelled on GSE278694 (40-1000 cells, per-patient rate with mean 0.09 and s.d. 0.06,
  cells grouped in clones);
- per-clone rate (5-60 units, mean 0.18, s.d. 0.125);
- discordance excess (13-285 pairs, half zeros).

Measured: 3.6%-6.3% in all 20 cases (`revisione/log/a1_calibrazione.txt`). Power with a 0.5 s.d.
effect and 10 patients: 0.97.

**Why not the percentile bootstrap.** The percentile cluster bootstrap (Davison and Hinkley 1997),
used before the review, is too narrow with few groups: 14.5% of intervals miss the true value with 5
patients in the normal scenario (calibration test). In the exploratory simulations that guided the
choice of method, the miss rate was 18% with 5 patients and 9% with 10, and BCa 17% with 5
(`revisione/REGISTRO.md`, Phase 1). The percentile method stays in the code (`cluster_bootstrap`)
only to reproduce the thesis numbers and for the experimental CD8 fraction.

## 3. Discordance excess (Module B)

For each patient, T-cell clone (nucleotide CDR3 of TRB) and pair of compartments A, B with at least
2 cells on each side:
- D_A = 1 − Σ_k n_k (n_k − 1) / (n (n − 1)): probability that two DISTINCT cells of the clone in A
  carry different labels (without replacement, unbiased);
- D(A×B) = 1 − Σ_k p_{A,k} p_{B,k}: probability that a cell of A and a cell of B carry different
  labels;
- weighted excess (main estimate): D(A×B) − (n_A D_A + n_B D_B)/(n_A + n_B);
- equal-weight excess (sensitivity): D(A×B) − (D_A + D_B)/2.

Expected values. The equal-weight excess has expected value ½‖p_A − p_B‖²: zero if the label
proportions coincide, positive otherwise. The weighted excess has expected value
w_A‖p_A‖² + w_B‖p_B‖² − p_A·p_B. It is zero under H0, but negative when the proportions differ and
n_A ≠ n_B. Example: 3 cells in blood, all correct, and 60 in the tumour with 40% errors. The excess
is about −0.06 if the wrong cells all carry the same label, and about −0.13 if they split equally
between two labels (the simulated case in `tests/test_input_errors.py`: −0.131). A weighted interval
entirely below zero therefore does not indicate an absence of errors, and the summary shows it in
yellow.

**Biological assumption.** The same clone has the same CD4/CD8 lineage. Exceptions: CD4 cells with
CD8αα, MAIT, NKT and γδ cells, T-NK doublets, compartment-specific ambient RNA. Cytotoxic CD4 cells,
which express programmes typical of CD8 cells, are NOT an exception. They remain CD4 lineage, and a
CD8 label on them is a lineage error that the module counts correctly. The thesis (pdac-ml project)
names them as a possible cause of part of the CD8 calls on CD4 clones in the GSE278694 tumour. Only
lineage labels are supported, not state labels.

## 4. Error rate via markers (Module B)

**Clone.** A clone is defined within patient: nucleotide CDR3 of the TRB chain, i.e. the same
sequence in the same patient, even across different libraries of that patient. Alternatively
(`--clone-col`) the clone is the value of an already computed `adata.obs` column, for example
scirpy's `clone_id`, always understood within patient; cells without a value are excluded.

**Reference identity of the clone.** It is estimated only from the reference compartment (usually
blood). It needs at least 3 cells of the clone, i.e. all cells of the clone in that compartment,
whatever their label. For each label, it uses the fraction of these cells positive for the label's
markers.
- A cell is positive for a label's markers if **at least one** of its genes has count > 0 in the
  raw integer counts (for CD8T: CD8A or CD8B).
- Positivity is not exclusive: a cell can be positive for both CD4 and CD8. The exception is the
  `--clone-marker-priority` option of the per-clone convention.
- Identity = the label with the highest fraction, if its margin over the second is at least 0.20.
  The comparison uses a tolerance of 1e-9, because in floating point 3/5 − 2/5 = 0.1999….
- With two equal fractions at the top the margin is 0 and the clone has no reference.

**Per-cell convention.** Unit = a cell of a clone with a reference, outside the reference
compartment, with a label among the marker-map keys; error if the label differs from the identity.

**Per-clone convention** (the thesis definition). Unit = a clone-compartment pair with at least 3
cells; error if the majority label differs from the identity.
- Allowed labels outside the map (default: all) count as errors.
- With `--clone-marker-priority` positivity is exclusive, in that order.
- Majority ties (two or more labels with the same maximum count): the majority label is undefined
  and the unit is excluded from the rate, as in the thesis (progetto-ml, `10_loco.py`). The number
  of ties is reported next to each rate.
- As sensitivity, `--tie-rule error` counts ties as errors and `--tie-rule correct` as correct: the
  two sensitivities use the same units plus the ties.
- The rule does not depend on row order.

**Contig choice.** Only TRA and TRB chains are used; other rows, for example `Multi`, are discarded.
If the columns exist, only `is_cell`, `high_confidence`, `productive` and `full_length` contigs are
kept. If a cell has several contigs of the same chain, the one with most UMIs wins, then the one with
most reads, then the alphabetically smallest **nucleotide** CDR3. The thesis kept the first after a
non-stable sort by UMI: in GSE278694, 155 cells get a different TRB CDR3 and 879 a different TRA
CDR3. With the tie-exclusion rule the per-clone rate (TRB) still matches the thesis. The single
extra unit (PA12, tumour) is a tie (`validation/results/a1_moduleB.json`, section `fedelta_S5`).

Intervals: section 2, on the logit scale. Calibration: the "cell" and "clone" scenarios of section 2.

**Relation to scirpy and to a simple control.** The tool's clone definition coincides with scirpy
0.26 with `receptor_arms="VDJ", dual_ir="primary_only"` (adjusted Rand index 1.000 on GSE278694 and
GSE200996). scirpy's default definition (all chains) gives an index of 0.88-0.89. scirpy defines
clones but does not check label consistency between compartments.

A simple control estimates the clone identity from the markers of all the clone's cells, without a
margin. It agrees with the tool on the cells judged by both (kappa 1.0 on GSE278694 and GSE200996).
But it judges 2.9 times more cells on GSE278694, because it also estimates the identity from the
cells it then judges. Because of this circularity its rate of units in error drops from 0.13 to
0.09. With the identity from blood only but without a margin, kappa is 0.90.

**Clone list.** With `--export-flags` the tool also writes `<name>_audit_clones.csv`, one row per
clone-compartment unit of the per-clone convention (reference identity, majority label, number of
cells, error, tie). The mean of the non-missing errors of a compartment is the point estimate of the
per-clone rate.

**Limitations of sections 3-4 on real data.** The formulas are calibrated on simulated data
(section 2). On real data Module B was run on two datasets:
- GSE278694, the dataset it was built on (fidelity check);
- GSE200996 (external technical validation). An implementation written only from these sections
  gives the same counts and estimates, within 1e-15; the negative control and the sensitivities
  passed (`validation_esterna_B/GSE200996/REPORT.md`).

The positive control with injected errors could not be evaluated on real data: in GSE200996 there
were 3 units with CD4 identity. GSE139555 was not eligible with a blood reference
(`validation_esterna_B/REPORT.md`).

**Comparison with a protein reference (GSE253723).** GSE253723 (He et al. 2024) has CITE-seq and TCR
on the same blood cells, and scRNA-seq and TCR of colon biopsies from the same 13 patients. Criteria
were written before the download, and the module was run once per direction.
- With blood as reference, 45 colon cells were flagged (out of 531 judged, 12 patients). All were
  labelled CD4T, in clones whose protein identity in blood is CD8 (CD4 and CD8 antibodies, called
  with a Gaussian mixture per pool): 45/45 confirmed. But they came from only 7 clones of 7
  patients, and 37 cells from a single clone.
- On the 93 clones with an identity from both transcripts and proteins, agreement is 100% (88 CD8,
  5 CD4).
- In the opposite direction (biopsy as reference, protein on the judged cell) only 3 cells were
  flagged: not evaluable.
- An independent implementation written only from this section gives the same flags on all 43,588
  cells.

Limitation: the protein is measured only in blood. In the colon it confirms the clone's reference,
not the single cell. The authors' blood labels also use the proteins.

## 5. Module A

**Schemes.**
- Per-patient split: `StratifiedGroupKFold` with min(5, patients) folds, shuffle and seed 0.
- Random split (negative control): `StratifiedKFold` with min(5, cells of the rarest class) folds.
- Pipeline fitted on the training set of each fold only: CPM at 1e4 and log1p, the 2,000
  highest-variance genes, scaling without centring. Logistic regression (C = 1, balanced weights)
  works on the genes; random forest and gradient boosting work on 50 SVD components.
- Training subsampled to about 20,000 cells per fold, with per-patient quotas proportional to size
  (rounded down, minimum 1).
- Macro-F1 over the classes present in the test fold only.

**Numerical reproducibility.** The logistic regression uses lbfgs with scikit-learn's default
tolerances (tol 1e-4, max_iter 1000). It converges in all folds tried (GSE144735, 40 classes:
200-311 iterations; with max_iter 10,000 the result does not change). Where it stops, however,
depends on the order of floating-point sums, and therefore on the number of BLAS threads. In one
fold the macro-F1 was 0.7111 with 12 threads and 0.7186 with 1. With tol 1e-6 the difference drops
to 0.0011, but the time grows 7-fold.

Fit and predict of each fold therefore run with 1 BLAS thread (`threadpoolctl`). OpenMP stays free,
and folds can still run in parallel. The numbers are then the same on machines with the same BLAS,
whatever `OMP_NUM_THREADS` or `OPENBLAS_NUM_THREADS` is. A sensitivity of the order of 0.01 per fold
to numerical details remains (a different BLAS, a different scikit-learn version). It is smaller
than the gap threshold (0.05), but not than the differences between close models. The same holds for
Module C's logistic regression.

**Gap.** Mean of the random split minus mean of the per-patient split.
- Within ±0.05 it is considered noise and its direction is not given.
- Above +0.05 the summary flags it in red; below −0.05 in yellow (unexpected direction: variability
  between folds, absent classes or few patients).
- With fewer than 5 patients no Module A row is green: the threshold was tested only with 19
  patients (GSE125449).

The threshold is a declared choice, not an estimate.

**No interval for the macro-F1.** Fold scores are correlated (overlapping training sets): the
standard deviation between folds is not a valid estimate of uncertainty, and the ratio of the two
standard deviations is reported as descriptive.

**Model comparison.** With at least 8 patients, `LeaveOneGroupOut`. Each model is compared against
the logistic regression, which was fixed as reference before seeing the data. Exposed: the
difference of the means, and the number of patients in which the model does better, worse or equal.
**No p-value is exposed.**

**Calibration of the tests in the regime of use** (`tests/test_stats_calibration.py`). Band of false
positives under H0 between 2% and 8%; 400 replicates; 8, 10, 15, 20 patients with 15-60 cells. Two
logistic regressions are fitted on different, exchangeable halves of the features: equally good in
expectation, and trained on the same training sets.

| Test | 8 | 10 | 15 | 20 | Outcome |
|---|---|---|---|---|---|
| Nadeau and Bengio (2003), ratio of means n_test/n_train | 0.018 | 0.007 | 0.007 | 0.005 | out of band (conservative): `xfail(strict=True)`, not exposed |
| Paired Wilcoxon | 0.060 | 0.083 | 0.072 | 0.045 | out of band at 10: `xfail(strict=True)`, not exposed |
| Uncorrected paired t (contrast only) | 0.065 | 0.077 | 0.080 | 0.043 | in band, not used |

Values in `revisione/log/a2_calibrazione.txt`. In LeaveOneGroupOut the differences between folds
are almost uncorrelated, whereas the Nadeau-Bengio correction assumes an n_test/n_train correlation
and almost doubles the variance. The Wilcoxon method is chosen explicitly: exact without ties, exact
sign permutation with ties up to 13 pairs, normal approximation beyond.

**Stability of explanations.** Jaccard index between the 50 genes with the largest coefficient
across folds: descriptive, without a threshold.

**Relation to scikit-learn.** The core of Module A is a scikit-learn pipeline
(`StratifiedGroupKFold`, `StratifiedKFold`, `LeaveOneGroupOut`, `LogisticRegression`). Rewritten by
hand in about twenty lines it gives the same macro-F1 on GSE125449 (differences ≤ 0.0012 in 2 folds
out of 10). The tool adds:
- the side-by-side negative control;
- the declared gap threshold;
- the macro-F1 over the classes present in the fold;
- preprocessing inside the fold;
- the descriptive model comparison;
- the report.

The common practice is to compute variable genes and PCA once on all cells and then use GroupKFold.
On GSE125449 it gives a lower per-patient macro-F1 (0.678 vs 0.779) and an almost doubled gap
(+0.211 vs +0.116).

## 6. Design audit

**Structural facts** (deterministic): constant, row identifier, nesting (each level of A in a single
level of B), one-to-one, outcome determined by a factor, technical unit (technical factor 1:1 with
the patient-tissue pair). These are checks on the table, not estimates.

**Cramér's V** with Bergsma's (2013) bias correction:
φ̃² = max(0, χ²/n − (k−1)(r−1)/(n−1)), r̃ = r − (r−1)²/(n−1), k̃ = k − (k−1)²/(n−1),
V = √(φ̃² / min(k̃−1, r̃−1)).
- It is evaluable only with at least 20 rows and, on average, at least 2 rows per cell
  (n/(r c) ≥ 2).
- It raises an alarm at V ≥ 0.5 if the pair has no structural fact.
- The 20-row threshold is the smallest calibrated sheet: with 10-12 rows the false alarms under
  independent factors exceed 5% (0.096 at 10 rows, 2×2; independent reviewer's simulation, round 1).
- An "estimable" comparison is flagged in yellow if a technical factor is strongly associated with
  the two levels, or if that association is not evaluable.

**Calibration** (`tests/test_design_audit_calibration.py`, `revisione/log/design_calibrazione.txt`):
- independent factors, 80 rows: at least one alarm in 1/200 replicates (band 0-5%);
- independent factors, sheets of 20, 30 and 40 rows with 2 or 3 levels: alarms per evaluable pair
  0.0%-0.7% (band 0-5%, 400 replicates per case);
- injected nesting and patient-outcome confounding: detected 200/200;
- power (3×3, 60 rows, a single configuration): 0.02 at V = 0.3; 0.46 at V = 0.5; 0.98 at V = 0.7.

**Comparisons.**
- Paired if at least one patient has both levels. Units = patients with both; minimum exact
  Wilcoxon p-value 2/2^k.
- Otherwise, between patients only for a patient-level outcome (minimum exact Mann-Whitney p-value
  2/C(n_a+n_b, n_a)); not estimable for tissue and technical factors.
- Low power below 5 units or with a minimum p-value above 0.05 (with 5 pairs the power at 0.05 is
  zero).
- A technical factor that perfectly separates the two levels makes the comparison not estimable.

**Relation to limma and scPower.** For within-patient comparisons the estimability check coincides
with `limma::nonEstimable` on the model ~ patient + technical factors + factor. On four datasets
(10 comparisons) both give "not estimable" in the same 4 cases. That model declares patient-level
outcomes not estimable, whereas the tool evaluates them between patients: with limma one has to
choose the right model for each comparison. A power tool such as scPower (Schmid et al. 2021)
estimates the power of an estimable design but does not check confounding. On the same data it gives
a power between 0.30 and 0.74 even for the 4 non-estimable comparisons. The two checks are
complementary.

**Variance decomposition.** Implemented (method of moments on pseudobulk) but not exposed: the
coverage of the interval for the tissue share is 1.000, outside the band [0.90; 0.99]
(`xfail(strict=True)`).

## 7. CD8 fraction (experimental)

Inversion of a 2×3 confusion matrix (true CD4/CD8 → called CD4/CD8/other), estimated on the cells
with a reference and aggregated across patients.
- Uncertainty: patient resampling (percentile bootstrap scheme) and Beta(n_CD8 + ½, n_CD4 + ½) for
  the counts; three error scenarios (0.5x, 1x, 2x).
- Rejection if J < 0.2 or its interval includes zero, and if the observed fraction falls outside the
  invertible interval [b4/(a4+b4), b8/(a8+b8)] (before the review it was truncated).
- Calibration in the band [0.90; 0.99] only when the error of the cells with a reference is
  representative of the others. With a non-representative error no scenario guarantees coverage
  (`tests/test_cd8_robustness.py`).

Command line only (`--sperimentale-cd8`).

## 8. Module C: non-linear interactions and pathways (exploratory)

**Question.** In a classification task with at least 8 patients, does a non-linear model do better
than Module A's logistic regression on the same genes, evaluated per patient? If so, which genes does
it use, which gene pairs interact in the model, and which gene sets do the stable genes belong to?
The module arises from the request to infer pathways from the classifications in which logistic
regression cannot represent interactions between genes. Everything is exploratory and every output
says so.

**Gate** (`core/pathway_audit.py`). LeaveOneGroupOut by patient.
- In each fold, fitted on the training set only: log-CPM (1e4), the 2,000 highest-variance genes and
  the 20,000-cell limit (per-patient subsampling, as in Module A).
- Reference: Module A's logistic regression (C = 1, balanced weights, scaling without centring).
- Non-linear model: LightGBM (Ke et al. 2017; 300 trees, learning rate 0.05, 31 leaves, at least 20
  cells per leaf, subsampling 0.8 of cells and 0.5 of genes, balanced weights, seed 0). It works on
  the same genes, not on SVD components, so that they can be interpreted.
- Macro-F1 over the classes present in the left-out patient.
- The gate is open if Δ = mean(LightGBM) − mean(logistic) ≥ 0.03 **and** LightGBM does better in more
  patients than those where it does worse.
- The threshold and all the parameters of this section were fixed and written down before running
  the module on real data.
- No p-value: tests on LeaveOneGroupOut folds are not calibrated (section 5).
- Before the gate, patients with fewer than 200 cells are excluded (`MIN_CELLS_PER_PATIENT`, derived
  from the calibration, section 8.1; changeable with `--min-cells-per-patient`). The result lists the
  excluded patients and how many cells they had. If fewer than 8 patients remain, the module is not
  run.

**What the gate measures, and what it does not.** A positive Δ indicates a non-linear advantage. It
can come from interactions between genes, but also from non-linear thresholds on a single gene. On
synthetic data with a weak additive effect on a single gene, LightGBM beats the logistic regression
by about 0.03 without any interaction (`tests/test_pathway_audit.py`, docstring). The control with
interaction terms (below) serves to tell the two cases apart. In the calibration study (section 8.1)
the gate opens without true differences in 20-30% of cases with 50 cells per patient (outside the
declared band). With an additive effect and no interactions it opens almost always when training
cells are few.

**Importance and stable genes.**
- The 2,000 most variable genes are computed once on all cells, without using the labels: they are
  the universe for enrichment.
- StratifiedGroupKFold with 5 folds by patient (seed 0). In each fold, LightGBM is fitted on the
  training set (limit 20,000).
- Permutation importance (Breiman 2001; Fisher et al. 2019) is computed on the cells of the test
  patients (at most 2,000, stratified by class and patient). It is the increase of the log-loss
  weighted to balance the classes, with 3 permutations per gene.
- Genes never used by the trees have importance 0 without permuting them (the prediction does not
  change).
- A gene is **stable** if it is among the top 100 by importance, with positive importance, in at
  least 4 folds out of 5.

**Interactions.** LightGBM is refitted on the 50 genes with the highest mean importance, on all cells
(limit 20,000). SHAP interaction values (TreeExplainer, Lundberg et al. 2020) are computed on 1,000
cells stratified by class and patient. Score of a pair (i, j) = 2 × the mean over cells of |φ_ij|,
summed over classes if there are more than 2. On the 2,000 genes the computation is not feasible:
the interaction matrix has 1,000 × 2,000 × 2,000 values per class (32 GB in double precision). Time
and peak memory of the process are reported.

**Interaction control.** Logistic regression on the 2,000 genes plus, as added columns, the products
of the log-CPM values of the top 10 pairs (then scaled with the other genes), with the same folds as
the gate. Share of the gap closed = (F1(logistic + interactions) − F1(logistic)) /
(F1(LightGBM) − F1(logistic)). The pairs are chosen on all patients: the share is an upper bound
(optimistic).

**Enrichment.** One-sided hypergeometric test of the stable genes against the universe of 2,000 genes.
- Gene sets: Hallmark, Reactome and GO Biological Process from MSigDB v2025.1.Hs (Liberzon et al.
  2015), shipped with the tool (`core/data/gene_sets/`, CC BY 4.0 licence), hence no network needed.
- Only sets with 5-500 genes in the universe.
- Benjamini and Hochberg (1995) FDR, separate per collection; sets with FDR < 0.05 are reported.
- Users can pass their own GMT files.

**Limitations.** With 8-20 patients the gate is noisy. Permutation importance splits the weight
among correlated genes and depends on the model. A SHAP interaction describes the trained model, not
a mechanism. Enrichment depends on the universe and on the stability threshold, and the most
variable genes are already enriched in some functions relative to the genome. A result must be
confirmed in an independent cohort.

### 8.1 Calibration

Synthetic data (`core/synthetic.make_interaction_dataset`, 200 genes, two classes):
- 8, 12 and 20 patients; 50 or 200 cells per patient; 10 replicates per cell (seeds 0-9);
- the gate is computed with the tool's functions (same folds, models and threshold), without the
  explanation.

Band declared before running: gate open under the null (XOR with effect 0) ≤ 0.10 for every cell
with ≥ 8 patients. Measured values:

| Scenario | 50 cells/patient (8 / 12 / 20 patients) | 200 cells/patient (8 / 12 / 20) |
|---|---|---|
| null (XOR, effect 0) | **0.3 / 0.3 / 0.2 (out of band)** | 0.1 / 0.0 / 0.0 |
| XOR, effect 1 | 0.2 / 0.1 / 0.4 | 0.0 / 0.3 / 0.4 |
| XOR, effect 2 | 0.6 / 0.9 / 1.0 | 0.9 / 1.0 / 1.0 |
| additive, effect 1 (no interaction) | 1.0 / 1.0 / 0.9 | 1.0 / 0.5 / 0.3 |
| additive, effect 2 (no interaction) | 1.0 / 1.0 / 0.9 | 1.0 / 0.1 / 0.0 |

Two consequences.

1. With 50 cells per patient the per-patient macro-F1 is noisy: the standard deviation of Δ under
   the null is 0.05 with 8 patients, against 0.02 with 200 cells. The gate opens by chance in 20-30%
   of the replicates, so the band is not met. The Δ threshold was not changed; a minimum number of
   cells per patient was added, derived and confirmed with new seeds (below).
2. Without any interaction the gate opens almost always when training cells are few: LightGBM picks
   the two informative genes out of 200, logistic regression with C = 1 does not. The gate therefore
   measures an advantage of LightGBM, not an interaction; the control with product terms tells the
   two cases apart. With the true pair (XOR, gate open, 2-3 replicates per cell), the share closed
   ranges from 0.27 to 2.12. Above 1, the logistic regression with the product beats LightGBM.

Script: `analisi/script/C1_calibrazione.py`; the files (`risultati/C1/C.csv`) are regenerated by `analisi/riproduci.sh`.

**Minimum cells per patient.** The rule was written before running
(`analisi/criteri/C1b_minimo_cellule_moduloC.md`). Candidate densities are 50, 100, 150 and 200
cells per patient. The minimum is the smallest of them with gate open under the null ≤ 0.10 at 8, 12
and 20 patients (seeds 0-9). It is then confirmed with 50 replicates and new seeds. If the
confirmation fails, the next density is tried with other seeds.

| Cells per patient | Derivation, seeds 0-9 (8 / 12 / 20 patients) | Confirmation, 50 replicates (8 / 12 / 20) |
|---|---|---|
| 50 | 0.3 / 0.3 / 0.2 | — |
| 100 | 0.2 / 0.0 / 0.0 | — |
| 150 | 0.0 / 0.0 / 0.0 | seeds 1000-1049: **0.12** / 0.06 / 0.00 (failed) |
| 200 | 0.1 / 0.0 / 0.0 | seeds 2000-2049: 0.08 / 0.02 / 0.00 (passed) |

With 150 cells the derivation (10 replicates) looked sufficient, but the confirmation with 50
replicates gave 0.12 at 8 patients (95% Wilson interval 0.06-0.24): ten replicates are not enough to
tell 0.0 from 0.1. With 200 cells the confirmation is in band (0.08, interval 0.03-0.19), although
the upper limit of the interval remains above 0.10. With a strong interaction (XOR, effect 2) the
gate opens in 10 replicates out of 10 at every sample size. The minimum is necessary, not
sufficient: in the synthetic data the two classes are balanced within each patient, and with
unbalanced classes the per-patient macro-F1 is noisier.

## 9. References

- Bell R. M., McCaffrey D. F. (2002). Bias reduction in standard errors for linear regression with
  multi-stage samples. *Survey Methodology* 28(2):169-181.
- Imbens G. W., Kolesár M. (2016). Robust standard errors in small samples: some practical advice.
  *Review of Economics and Statistics* 98(4):701-712.
- Cameron A. C., Miller D. L. (2015). A practitioner's guide to cluster-robust inference.
  *Journal of Human Resources* 50(2):317-372.
- Nadeau C., Bengio Y. (2003). Inference for the generalization error. *Machine Learning*
  52(3):239-281.
- Bergsma W. (2013). A bias-correction for Cramér's V and Tschuprow's T. *Journal of the Korean
  Statistical Society* 42(3):323-328.
- Davison A. C., Hinkley D. V. (1997). *Bootstrap Methods and their Application*. Cambridge
  University Press (cluster bootstrap, percentile and BCa intervals).
- Holm S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal
  of Statistics* 6(2):65-70.
- Ke G. et al. (2017). LightGBM: a highly efficient gradient boosting decision tree. *Advances in
  Neural Information Processing Systems* 30.
- Lundberg S. M. et al. (2020). From local explanations to global understanding with explainable AI
  for trees. *Nature Machine Intelligence* 2:56-67.
- Breiman L. (2001). Random forests. *Machine Learning* 45:5-32 (permutation importance).
- Fisher A., Rudin C., Dominici F. (2019). All models are wrong, but many are useful. *Journal of
  Machine Learning Research* 20(177):1-81.
- Liberzon A. et al. (2015). The Molecular Signatures Database Hallmark gene set collection. *Cell
  Systems* 1(6):417-425.
- Benjamini Y., Hochberg Y. (1995). Controlling the false discovery rate. *Journal of the Royal
  Statistical Society B* 57(1):289-300.
- Schmid K. T. et al. (2021). Design and power analysis for multi-sample single cell genomics
  experiments. *Nature Communications* 12:6625 (scPower).
- Ritchie M. E. et al. (2015). limma powers differential expression analyses for RNA-sequencing and
  microarray studies. *Nucleic Acids Research* 43(7):e47.
- Sturm G. et al. (2020). Scirpy: a Scanpy extension for analyzing single-cell T-cell receptor-
  sequencing data. *Bioinformatics* 36(18):4817-4818.
- He J. Y. et al. (2024). Dysregulation of CD4+ and CD8+ resident memory T, myeloid, and stromal cells
  in steroid-experienced, checkpoint inhibitor colitis. *Journal for ImmunoTherapy of Cancer*
  12:e008628 (GSE253723).
