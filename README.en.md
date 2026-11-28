# genomic-audit

> **Research tool. It is not a medical device and must not be used for clinical decisions about
> individual patients.**

**Version 0.10.0 — prototype for a pilot study.** It is meant to be tried on a pilot study by people
who can read its limitations, not for routine use. Module B has an external technical validation and
a comparison with CD4/CD8 proteins measured in blood (few clones), Module C is exploratory, and the
tool has not been tried by external users. What is missing for 1.0 is in
[`docs/ROADMAP.md`](docs/ROADMAP.md) (Italian). Italian original of this page: [`README.md`](README.md).
Other English documents: [`docs/USER_GUIDE.en.md`](docs/USER_GUIDE.en.md),
[`docs/METHODS.en.md`](docs/METHODS.en.md). Messages and reports are in Italian by default and in
English with `audit-sc --lang en` (or `GENOMIC_AUDIT_LANG=en`).

## In brief

`genomic-audit` is a checking tool for single-cell transcriptomics studies on small clinical cohorts
(10–100 patients), where the patient, not the cell, is the independent unit. It addresses four
problems:
1. **experimental design and confounding**: which comparisons the design allows to estimate, and
   with how many independent patients;
2. **inflated accuracy** when cells of the same patient end up in both the training and the test set
   of a classifier;
3. **consistency of T-cell annotations**, checked with the TCR as a reference independent of
   clustering, under a declared biological assumption (section
   [Assumptions and limitations](#assumptions-and-limitations));
4. (exploratory) **non-linear interactions and pathways**: if a non-linear model classifies better
   than logistic regression evaluated per patient, which genes, gene pairs and gene sets it uses.

It runs **locally only**: no data leave the machine, there are no accounts and no external services.
It is a reusable check, never a judgement on the work of a group. The guide for people who use it on
their own data is [`docs/USER_GUIDE.en.md`](docs/USER_GUIDE.en.md).

## Quick start

Python 3.12 or later is needed. With [uv](https://docs.astral.sh/uv/):

```bash
uv sync --extra dev --extra pathway                              # install (pathway: Module C)
uv run audit-sc --lang en demo --out results/demo_report.html    # demo: self-contained HTML report
uv run pytest -n auto                                            # test suite, in parallel
```

Without uv, with `venv` and `pip`:

```bash
python3 -m venv .venv && source .venv/bin/activate && pip install -e ".[dev,pathway]"
audit-sc --lang en demo --out results/demo_report.html
pytest -n auto
```

Local web interface (Italian only): `uv run audit-sc serve`, which opens `http://localhost:8501`.

## Results on public data

**1. Design audit — GSE278694** (pancreatic ductal adenocarcinoma; Chen M-M et al., *Cancer Cell*
2025;43(9):1656-1676.e10). On the metadata (37 libraries, 22 patients) the comparison between
scRNA-seq and snRNA-seq protocols is not estimable, because no patient was measured with both
(`validation/results/cli_design_real.txt`, Italian output).

**2. Module A — GSE125449** (primary liver cancer; Ma L. et al., *Cancer Cell* 2019;36(4):418-430.e6;
9,946 cells, 19 patients, 8 cell types). The random split of cells gives a higher macro-F1 than the
per-patient split: 0.895 vs 0.779, a gap of +0.116 beyond the declared noise threshold (±0.05)
(version 0.10.0). In GSE125449 each patient has a single sample, sequenced on one of two platforms:
the gap therefore also includes the change of platform, not only of patient.

**3. Module B — GSE278694.** Error rate of the T-cell annotation in the tumour, relative to the clone
identity estimated in blood, with the two conventions side by side
(`validation/results/cli_tcr_real_conventions_tesi.txt`): per cell 0.093 (95% CI [0.043, 0.188],
10 patients); per clone, with the thesis options (NK labels counted as errors, exclusive positivity
CD8T > CD4T), 0.170 (95% CI [0.100, 0.274], 10 patients, 277 units, 11 tied units). The two values
measure different things, so the tool always reports them together, each with its definition.
Removing the NK labels from the per-clone convention lowers the rate from 0.170 to 0.115.

**Fidelity of the port.** With the same options and the same tie rule, the final version of the
thesis from which the tool was ported reports 0.170 on 277 clones and 10 patients in the tumour; the
tool gives the same estimate on the same 277 clones. The interval differs because the method differs
(cluster-robust t interval [0.100; 0.274] vs the thesis bootstrap [0.095; 0.252]). The thesis values
are quoted from the project the tool was ported from, not produced by this code.

## Verification and validation

| Dataset | What was checked | Outcome |
|---|---|---|
| GSE132465, colorectal cancer | design audit, criteria D1-D4, against an independent script that imports nothing from `core/` | first run: **D2 and D4 failed** (a defect in reading missing values, fixed in commit `7bb30ca`); after the fix: met |
| GSE131907, lung adenocarcinoma | design audit, criteria D1-D4 | met at the first run |
| GSE125449, primary liver cancer | design audit (D1-D4) and Module A (A1-A4: run, independent check, negative control with 20 permutations, format robustness) | design: met. Module A, first run: **A1 did not finish after 5 h 26 min, A4c failed**; with the rewritten engine: A1-A4 met on the full dataset (19 patients). On the cohort reduced to 10 patients the independent check A2 is **not met** in LeaveOneGroupOut (0.7530 vs 0.7127: in 7 folds out of 10 the left-out patient does not have all classes) |
| GSE278694, pancreatic adenocarcinoma | **fidelity check of the port**: with the thesis rules the code reproduces the thesis numbers. It is the dataset the method was built on: not a validation | per-clone rate in the tumour 0.170 on 277 clones and 10 patients, equal to the final thesis version |
| GSE253723, checkpoint-inhibitor colitis (blood CITE-seq + TCR, colon scRNA + TCR, 13 patients) | Module B against CD4/CD8 proteins measured in blood (criteria written before the download), independent implementation | blood as reference: 45/45 flagged colon cells confirmed by the protein identity of their clone, but in 7 clones of 7 patients; transcript/protein agreement on the identity of 93 clones: 100%; opposite direction: not evaluable (3 flagged cells); independent implementation: identical flags on 43,588 cells |

The "independent" scripts check that the code follows the declared rules, not that the rules are
right. **Verdict of the external validation, in both versions:** with the original criteria, written
before touching the data, **NOT READY** (first run); with the criteria modified twice after seeing the
results, **READY** (`validation_esterna/REPORT.md`, Italian).

Module B also has an external technical validation on GSE200996 (18 patients, another laboratory):
run, independent implementation, negative control and sensitivity passed; positive control not
evaluable (`validation_esterna_B/GSE200996/REPORT.md`).

## Calibration study

Synthetic data with a known effect (generators in `core/synthetic.py`), with 3, 5, 8, 12 and 20
patients and two densities; criteria and bands written before running; seeds 0..R−1. Flag frequency
(under the null: false positives):

| Module (flag) | Scenario | Patients 5 / 8 / 12 / 20, low density | high density | Band under the null |
|---|---|---|---|---|
| A (gap > 0.05), 20 replicates, 50 or 200 cells/patient | no patient signature | 0.00 / 0.00 / 0.00 / 0.00 | 0.00 / 0.00 / 0.00 / 0.00 | ≤ 0.05: met |
| | signature 1.0 | 1.00 in every cell | 1.00 in every cell | |
| B (CI of the weighted excess > 0), 50 replicates, 3-10 or 3-30 cells/clone | no injected error | 0.00 / 0.02 / 0.02 / 0.02 | 0.00 / 0.00 / 0.00 / 0.00 | 0-0.08: met |
| | injected excess 0.10 (weighted) | 0.06 / 0.16 / 0.28 / 0.38 | 0.14 / 0.28 / 0.32 / 0.60 | |
| | injected excess 0.10 (equal weights) | 0.10 / 0.36 / 0.50 / 0.82 | 0.34 / 0.64 / 0.90 / 1.00 | |
| | injected excess 0.35 (weighted) | 1.00 in every cell | 0.98 / 1.00 / 1.00 / 1.00 | |
| C (gate open), 10 replicates, 50 or 200 cells/patient | null (XOR, effect 0) | — / 0.3 / 0.3 / 0.2 | — / 0.1 / 0.0 / 0.0 | ≤ 0.10: **not met with 50 cells** |
| | XOR, effect 2 | — / 0.6 / 0.9 / 1.0 | — / 0.9 / 1.0 / 1.0 | |
| | additive, effect 1 (no interaction) | — / 1.0 / 1.0 / 0.9 | — / 1.0 / 0.5 / 0.3 | |
| C, minimum cells: confirmation with 50 replicates and new seeds | null, 150 cells/patient | — / **0.12** / 0.06 / 0.00 | | ≤ 0.10: not met |
| | null, 200 cells/patient | — / 0.08 / 0.02 / 0.00 | | met: minimum = 200 |

With 3 patients no module produces a result (expected). In Module B the equal-weight excess is more
sensitive than the weighted one, with the same false-positive rate. Module C has two negative results
(METHODS §8.1):
- with 50 cells per patient the gate opens by chance in 20-30% of the replicates;
- without any interaction it opens almost always when training cells are few, because LightGBM
  selects the informative genes better than logistic regression.

From the first result comes a minimum of 200 cells per patient, below which the patient is excluded
from Module C. It was derived with a rule written in advance and confirmed with new seeds; 150 cells,
which looked sufficient in the derivation, failed the confirmation. A gate opening is therefore not,
by itself, evidence of an interaction: it is only if the product terms close the gap. Scripts are in
`analisi/script/`; tables and plots are regenerated by `analisi/riproduci.sh`.

![Calibration of Modules A, B and C](docs/img/fig1_calibrazione.png)

## Study on public datasets

Criteria written before selection and downloads (`analisi/criteri/C2_*`). There are 29 datasets:
- 20 drawn at random (seed 0) from the eligible CELLxGENE collections: human tumours, at least 5
  donors, 10x assays, 10,000-300,000 cells, primary data, one dataset per collection;
- 6 GEO datasets already used (GSE278694, GSE200996, GSE125449, GSE144735, GSE132465, GSE131907);
- 3 GEO datasets with TCR (GSE253723, GSE139555, GSE176021), added with criteria written in advance
  because only one of the 20 CELLxGENE datasets had a usable TCR and at least 5 TCR datasets were
  needed.

All are analysed with default settings and seed 0. The code of Modules A and B and of the design audit
was frozen before starting. Each result records the SHA-256 hash of the `core/` files and version
0.10.0; the hash is the same in all 29 results. The study is descriptive, without success criteria.
Total compute time 2.1 h; peak memory 18.6 GB.

**Module A** (target: the authors' cell type; 5 to 44 patients, median 18).
- The gap between random and per-patient split has median +0.043 (quartiles +0.016 and +0.074),
  ranging from −0.005 to +0.145.
- It exceeds the +0.05 threshold in 10 of 29 datasets. These include all 5 datasets with at most 8
  patients, against 5 of 24 above 8 patients.
- The per-patient macro-F1 ranges from 0.43 to 0.99.

**Design audit.** The 37 automatically requested comparisons (normal tissue vs disease, assays, cell
vs nucleus, tissues) include 15 that are not estimable, in 12 datasets. For example, assay or tissue
coincides with the patient, or no donor has both levels.

**Module B** (6 datasets with TCR; reference given for each, default conventions):

| Dataset | Reference | Discordance excess [95% CI], patients | Per-cell rate in tissue [95% CI] | Per-clone units in error |
|---|---|---|---|---|
| GSE278694 (pancreas) | blood | +0.059 [+0.020; +0.098], 11 | tumour 0.093 [0.043; 0.188] | 54 / 409 |
| GSE200996 (oral cavity) | blood | +0.015 [−0.000; +0.030], 18 | tumour 0.006 [0.001; 0.033] | 1 / 114 |
| GSE139555 (several tumours) | adjacent normal tissue | +0.005 [−0.001; +0.012], 14 | tumour 0.147 [0.070; 0.285] | 50 / 405 |
| GSE176021 (lung) | normal lung | +0.003 [−0.001; +0.007], 11 | tumour 0.130 [0.031; 0.409] | 61 / 1,491 |
| GSE253723 (colitis, non-tumour) | blood | +0.044 [−0.157; +0.245], 8 | colon 0.085 [0.006; 0.594] | 0 / 7 |
| CELLxGENE ca140407 (stomach) | blood | +0.142 [+0.003; +0.281], 5 | lymph node 0.130 [0.017; 0.561] | 2 / 22 |

The discordance excess is above zero in 2 of 6 datasets. The per-cell error rate varies a lot between
datasets (0.006 to 0.147). The reference is not the same everywhere: 4 datasets use blood, 2 normal
tissue.

In GEO three VDJ files of GSE176021 have a misspelled suffix (`.vdt`, `.tdj`); the build script
recognises them, and this is declared. After the code was translated into English (strings only),
two datasets (GSE125449 and GSE200996) were re-run: the numbers are identical.

![Module A gap on the 29 datasets](docs/img/fig2_divario_C2.png)

## Module C on real data

Parameters and success criteria were written before each run (`analisi/criteri/B2_*`).

**Positive control — GSE278694, CD4 vs CD8 vs NK** (14 patients, 143,895 cells; all patients above
the minimum of 200 cells).
- Logistic regression 0.890, LightGBM 0.942: Δ +0.052, LightGBM better in 14 patients out of 14, gate
  open.
- 40 stable genes, 48 gene sets at FDR < 0.05.
- Cytotoxic gene sets were expected, and 9 were found (e.g. GOBP_CELL_KILLING, q = 4.2·10⁻⁴).
- Lineage markers were also expected, and CD8A, CD8B, GZMH, GZMK, KLRD1, NKG7 and PRF1 are among the
  stable genes: both criteria are met.
- The products of the top 10 SHAP pairs close 3% of the gap: LightGBM's advantage here does not come
  from interactions between pairs of genes, but from how it uses single genes.
- Time 3.1 h, peak memory 11.4 GB.

**Case — GSE131907, tumour vs normal lung, per cell type** (12 patients; 8 cell types with at least 8
patients). The gate is closed in all 8 types: Δ between +0.001 (epithelial) and +0.027 (T
lymphocytes). LightGBM does better in more patients than worse, but not by 0.03. With the minimum of
200 cells per patient, introduced after this run, 3 types would not even have passed the check:
endothelial cells (3 patients above the minimum), fibroblasts (6) and mast cells (5).

**Forced explanation (post hoc, declared)** on the three types with most cells. In all three the top
genes are immunoglobulins (IGKC, IGHA1, IGLC2, IGHG*) and lung epithelial genes (SFTPC, SCGB1A1).
They carry 70-82% of the total importance. In lymphocytes and myeloid cells these genes are not
expressed by the cell: they are the sign of ambient RNA or doublets, different between tumour and
normal lung. Removing them (list fixed in advance, `analisi/criteri/B2c_*`), 50 of 73 gene sets remain
in T lymphocytes. The B-cell, complement and Fc-receptor sets disappear; the inflammatory, hypoxia,
activation and cytotoxicity sets remain:
- higher in the tumour: CXCL13, ICOS, TNFRSF4 (OX40), TNFRSF18 (GITR), CD27, DUSP4, RGS1, LDHA, GAPDH;
- higher in normal lung: GZMA, NKG7, FGFBP2, ANXA1, S100A4.

This is consistent with activated, tumour-reactive T cells with glycolytic metabolism, against
cytotoxic effector T cells in normal lung. But the gate was closed: these genes describe the model,
not a non-linear advantage. The stable genes also include myeloid genes (C1QA, TYROBP, FCGR3A). In
myeloid and epithelial cells, after removing the ambient genes, 0 and 2 gene sets remain.

![Module C: gate per analysis](docs/img/fig4_moduloC.png)

## Comparison with existing tools

The same datasets were analysed with the tool and with the closest alternatives (scikit-learn 1.9.1,
scanpy 1.13.0, scirpy 0.26.1, limma with R 4.3.3, scPower 1.0.4; seed 0). Where an existing tool
already does the work of a module, we say so.

| Function | genomic-audit | scikit-learn | scanpy | scirpy | limma | scPower |
|---|---|---|---|---|---|---|
| Per-patient split | yes | yes | — | — | — | — |
| Side-by-side negative control, with a declared threshold | yes | by hand | — | — | — | — |
| Preprocessing (HVG, scaler, SVD) inside the fold | yes | by hand (Pipeline) | usually on all cells | — | — | — |
| TCR clone definition | TRB nt, or from `adata.obs` | — | — | yes, several definitions | — | — |
| CD4/CD8 consistency within clone across compartments, with per-patient intervals | yes | — | — | no | — | — |
| Estimability of a comparison | yes | — | — | — | yes, on the model chosen by the user | no |
| Independent units and minimum attainable p-value | yes | — | — | — | no | no |
| Statistical power | no | — | — | — | — | yes |
| Non-linear interactions and pathways | yes (exploratory) | partly (`permutation_importance`) | — | — | — | — |

**Module A.** The core is scikit-learn: a hand-written pipeline with `StratifiedGroupKFold` and the
same choices (M1) gives the same numbers, fold by fold. Mean macro-F1, per-patient / random split /
gap (version 0.10.0, logistic regression with 1 BLAS thread):

| Dataset | genomic-audit | sklearn, same pipeline (M1) | common scanpy practice: HVG and PCA on all cells (M2) |
|---|---|---|---|
| GSE125449 (8 types, 19 patients) | 0.779 / 0.895 / +0.116 | equal (maximum difference per fold 0) | 0.677 / 0.888 / +0.211 |
| GSE144735 (40 subtypes, 6 patients) | 0.727 / 0.846 / +0.119 | equal (maximum difference per fold 0) | 0.688 / 0.828 / +0.140 |

In the first run (0.9.1) M1 differed from the tool by up to 0.012 in one fold of GSE144735. The
hypothesis was that lbfgs did not converge, but a check refuted it: lbfgs converges in all folds
(200-311 iterations out of 1,000 allowed; same result with 10,000). The difference came from the
number of BLAS threads, which changes where lbfgs stops: in the same fold the macro-F1 was 0.7111
with 12 threads and 0.7186 with 1. Fit and predict of the logistic regression now always run with 1
BLAS thread, and the numbers no longer depend on the environment. Compared with 0.9.1, the
per-patient macro-F1 of GSE144735 went from 0.732 to 0.727 and the gap from +0.114 to +0.119 (METHODS
§5). sklearn's default macro-F1 counts classes absent from the fold as zero and drops to 0.720. The
tool adds the negative control, the rules, the declared absent classes and the report, not a new
estimator.

**Module B.** The tool's clone (nucleotide CDR3 of TRB) coincides with scirpy's
`define_clonotypes(receptor_arms="VDJ", dual_ir="primary_only")`: adjusted Rand index 1.000 on
GSE278694 and GSE200996. With scirpy's default definition, which uses both chains, the index is 0.880
and 0.895. scirpy does not check label consistency within a clone. A simple hand-written control
takes the clone identity from the markers of all its cells. It flags the same cells as the tool among
those judged by both (kappa 1.000: 8,293 cells on GSE278694, 1,117 on GSE200996). But it judges 2.9
times more cells on GSE278694 and 7.6 times more on GSE200996, because it also uses as reference the
cells it judges: this is the circularity the tool avoids by estimating the reference in a separate
compartment.

**Design audit** (10 comparisons on 4 datasets). With the patient in the model,
`limma::nonEstimable` marks the same 4 comparisons as the tool as not estimable. It also marks as
not estimable the 3 between-patient comparisons on an outcome (stage, tumour type), which the tool
classifies as estimable with their number of independent units. Without the patient in the model
limma judges them all estimable, including the 4 confounded with the patient: the answer depends on
the model, which the user must choose. scPower estimates power assuming an estimable design: for the
4 non-estimable comparisons it returned between 0.30 and 0.74. The tools are complementary, and the
tool does not estimate power.

## What it does

**Design and confounding audit (metadata only).** It reads a table with one row per sample or
library (or `adata.obs`, reduced to the distinct combinations of the factors) and the role of each
column: patient, tissue, technical factors (library, batch, chemistry, protocol, date), outcomes. It
reports:
1. the structural facts of the design: nestings, coinciding factors, outcomes determined by a
   factor, technical factors in 1:1 correspondence with the patient-tissue pair. These are
   deterministic checks on the table, useful as a checklist. The only inferential element of the
   audit is Bergsma-corrected Cramér's V, reported for each pair of factors ("not evaluable" below 20
   rows or with fewer than 2 rows per cell on average), with an alarm at V >= 0.5;
2. for each requested comparison, the number of independent units (patients) and the class
   estimable / estimable with low power / not estimable. A level that does not appear in the data is
   flagged as an input error.

It also works before sequencing, on the sample sheet.

**Module A — Patient-level leakage audit.** For a classification task of the user's choice, it
compares an evaluation with a 5-fold split grouped by patient (`StratifiedGroupKFold`) with a
negative control: a random split of single cells, which leaves cells of the same patient in both
training and test. The gap between the two measures how much a pipeline that does not group by
patient would change the macro-F1; within ±0.05 it is considered noise and its direction is not
given. With at least 8 patients it repeats the evaluation with `LeaveOneGroupOut` on three models
(logistic regression, random forest, gradient boosting), each compared with logistic regression,
fixed as reference before seeing the data. The comparison is **descriptive**: neither Nadeau-Bengio
nor Wilcoxon is calibrated with one patient per fold, so no p-value is shown.

The engine is designed for real data. The matrix stays sparse. In each fold, fitted on the training
set only, it computes log-CPM, the 2,000 most variable genes and (for random forest and gradient
boosting) 50 SVD components. The training set is limited to about 20,000 cells per fold, with
declared subsampling stratified by patient. The macro-F1 is computed on the classes present in the
test fold only, and absent classes are declared.

**Module B — Annotation check via TCR.** It uses the T-cell receptor repertoire as a reference
independent of clustering. Cells of the same T-cell clone (same CDR3 sequence of the TRB chain) may
receive different lineage labels (CD4/CD8) depending on the compartment. An excess of such
discordance over the within-compartment noise is compatible with an annotation error, but also with
the biological exceptions listed in the limitations. The main excess is weighted by number of cells.
With very unbalanced compartments it can be negative even when there are errors, so it is always shown
next to the equal-weight version, whose expected value is ½‖pA − pB‖² ≥ 0. With a label → marker
genes map it also computes the error rate per compartment. It uses a single compartment (typically
blood) as reference, to avoid the circularity of estimating the reference on the same data that are
then judged. Every interval is a cluster-robust t interval over patients (CR2 variance,
Bell-McCaffrey degrees of freedom; on the logit scale for rates), calibrated with 5-15 patients; below
5 patients there is no interval.

The error rate is reported with two conventions side by side (`--convention both|cell|clone`):
- *per cell*: each judged cell is a unit; the cells judged are those with a label among the keys of
  the marker map;
- *per clone*: one unit per clone-compartment pair with at least 3 cells, majority label. By default
  it counts as an error **every** label outside the map, including myeloid or B;
  `--clone-error-labels NK` restricts the allowed labels to NK, as in the thesis. If two or more
  labels share the maximum count the unit is excluded, as in the thesis, and the number of ties is
  reported; `--tie-rule error|correct` counts them as errors or as correct.

Module B also handles the inputs as follows:
- **Barcodes.** Before any computation it reports the fraction of VDJ barcodes found in the
  metadata. It normalises the "-N" suffix when needed, and declares it; below a 50% match it stops.
  Several libraries for the same patient-compartment pair require the library column
  (`--library-col`); duplicate keys are an error.
- **Per-cell flags.** It writes to a COPY of the AnnData (`<name>_audited.h5ad`) and to a CSV two
  columns per cell: `audit_reference_label` (clone identity estimated in blood) and
  `audit_label_vs_reference` (True/False if the label disagrees or agrees). `NA` means the cell could
  not be checked, not "correct".
- **Already defined clones.** `--clone-col` takes the clone from a column of `adata.obs`, e.g.
  scirpy's `clone_id`. With `--export-flags` the tool also writes `<name>_audit_clones.csv`, the
  list of clone-compartment units: the flagged clones.

**Module C — Non-linear interactions and pathways (EXPLORATORY).** `audit-sc pathways`. It needs at
least 8 patients with at least 200 cells each; the other patients are excluded and declared
(`--min-cells-per-patient`). Leaving one patient out at a time, it compares Module A's logistic
regression with LightGBM on the same 2,000 most variable genes (not on SVD components). LightGBM
must do better by at least 0.03 macro-F1, and in more patients than those where it does worse
(threshold fixed before the validation data). If so, it computes:
- permutation importance of the 2,000 genes on unseen patients, and the stable genes (top 100 in at
  least 4 folds out of 5);
- SHAP interactions (TreeExplainer) of a model on the top 50 genes, on 1,000 cells stratified by
  class and patient, with time and memory;
- how much of the gap closes when the products of the top 10 pairs are added to the logistic
  regression;
- enrichment of the stable genes in Hallmark, Reactome and GO Biological Process (MSigDB v2025.1.Hs,
  files shipped with the tool: it works offline), with FDR per collection and universe = the 2,000
  genes.

`--forza-spiegazione` (`--force-explain`) computes the explanation also with a closed gate, for a
positive control, and the report declares it. Everything is labelled exploratory.

**CD8 fraction with propagated error (EXPERIMENTAL, CLI only, Italian output).**
`audit-sc tcr ... --sperimentale-cd8 Tumor` prints per patient the fraction of cells labelled CD8 and
three intervals after inverting a confusion matrix. On the real data of GSE278694 it is not usable.

## Assumptions and limitations

**Module B — biological assumption.** All results assume that cells of the same T-cell clone share
the CD4/CD8 lineage. Known exceptions, which the module does not distinguish from an annotation
error:
- CD4 cells expressing CD8αα;
- MAIT, NKT and γδ cells, which a clonotype defined by TRB only does not separate;
- T-NK doublets;
- compartment-specific ambient RNA.

Cytotoxic CD4 cells are **not** an exception: they remain CD4 lineage, and a CD8 label on them is a
lineage error that the module counts correctly. The discordance excess is interpretable only with
**lineage** labels (CD4/CD8), not state labels (e.g. effector vs exhausted).

**Module B — real-data evidence.**
- On GSE278694 the reproduction of the thesis numbers checks the fidelity of the port, not the
  correctness of the method.
- On GSE200996 the external technical validation checks run, independent recomputation, negative
  control and sensitivity.
- On GSE253723 the flagged cells were compared with CD4/CD8 proteins measured in blood: all
  confirmed, but in only 7 clones. The protein is missing in the judged tissue (colon), so the
  direction "the flagged cell really has the other protein" is not evaluable.

A positive control with protein measured in the tissue remains to be done: a search (GEO and literature) for
datasets with RNA, CD4/CD8 CITE-seq and TCR in tissue plus blood from the same patients found none eligible
(`analisi/ricerca/D1_ricerca_proteine_tessuto.md`).

**Malignancy from CNVs (not included).** A feasibility test of a module based on CNVs inferred from RNA
(infercnvpy, immune and stromal reference per patient) did not meet the criterion written in advance: on
GSE131907 the AUC between malignant cells and normal epithelial cells is 0.73 (threshold 0.80), and the score
also separates normal epithelial cells from the reference (AUC 0.79): it partly measures cell type, not only
CNVs (`analisi/criteri/D0_fattibilita_CNV.md`, `analisi/script/D0_cnv.py`). The module was not built.

**Module A.** The standard deviation across 5 folds is not a valid estimate of uncertainty. The gap
includes everything that distinguishes patients (on GSE125449 also the platform). Fold scores retain
a sensitivity of the order of 0.01 to numerical details (a different BLAS or scikit-learn version).

**Module C.** It is exploratory, and the gate can open also because of non-linear thresholds on a
single gene. The minimum of 200 cells per patient is calibrated on synthetic data with balanced
classes. Genes, pairs and pathways describe the model, not a mechanism. In tumour vs normal
comparisons, ambient RNA and doublets can dominate the explanation (GSE131907).

**Design audit.** The power of Cramér's V at the 0.5 threshold was measured in a single simulated
configuration (3×3 table, 60 rows): 0.46 at V = 0.5. "Estimable with low power" with 5 pairs means
that no exact test can go below 0.05. The tool does not check that a column declared as outcome is
really at patient level.

**In general.** With few patients power is low: "not significant" does not mean "equivalent". No
section modifies the original labels: the tool flags, it does not correct. It is not an independent
biological verification (cytometry, sorting).

## Summary of checks

The summary (`core/verdict.py`) is not a verdict on the study or on the work of those who produced
it. Each row describes **one check** and says what the data allow to estimate. There is no overall
colour. The rules read classes and thresholds already computed by the modules, with no new
computation.

| State | Text | Meaning |
|---|---|---|
| green | no limitation detected by the rules | the check was run and no rule flags a limitation; it does **not** mean the estimate is correct |
| yellow | estimate with limitations | the estimate exists, but must be read together with the stated limitation |
| red | estimate not possible with these data | the data do not contain the necessary information |
| grey | check not run or not evaluable | not requested, not evaluable or blocked by an input error |

The full rules are printed in each report and in the Italian README.

## Use with your own data

Full instructions, conversion from Seurat and how to read results:
[`docs/USER_GUIDE.en.md`](docs/USER_GUIDE.en.md).

```bash
# Design audit (metadata only: CSV/TSV with one row per sample, or --h5ad)
uv run audit-sc --lang en design --meta samples.csv --patient-col patient --tissue-col tissue \
    --technical batch=run --technical protocol=protocol \
    --compare tissue:Tumor:Adjacent_normal --out results/design_report.html

# Module A (--rapido: without model comparison; --max-train-cells: limit per fold)
uv run audit-sc --lang en leakage --h5ad data.h5ad \
    --target-col celltype --patient-col patient_id --out results/leakage_report.html

# Module B: CSV manifest (path,patient,compartment[,library]) for the Cell Ranger VDJ files
uv run audit-sc --lang en tcr --h5ad data.h5ad --vdj-manifest vdj_manifest.csv \
    --patient-col patient_id --compartment-col tissue --celltype-col celltype \
    --barcode-col barcode --marker-map markers.json --reference-compartment PBMC \
    --export-flags --out results/tcr_report.html
# alternative to the VDJ files: --clone-col clone_id (clone already defined, e.g. with scirpy)

# Module C (exploratory; uv sync --extra pathway)
uv run audit-sc --lang en pathways --h5ad data.h5ad --target-col tissue --patient-col patient_id \
    --export-tables --out results/pathway_report.html
```

## Tests

```bash
uv run pytest -n auto                  # full suite
uv run pytest -n auto -m "not slow"    # without the long calibrations
```

Calibrations declare their bands in the docstring before running; a band is never widened to make a
number pass, and an estimator out of band is marked `xfail(strict=True)` and not exposed. Results of
the latest runs are in the "Test" section of the Italian README. The CI workflow
(`.github/workflows/test.yml`) was run locally on Linux with Python 3.12 and 3.13; tested on Linux
(CI on Ubuntu); Windows and macOS not verified.

## Reproducing the article analyses

`analisi/` contains the scripts, the criteria written before each run and `riproduci.sh`. Copy the
folder outside the repository (it writes data and results next to itself, about 45 GB) and run
`REPO=/path/to/genomic-audit-mvp ./riproduci.sh`.

## Author and context

**Emanuele Colasanto.** The project comes from the author's thesis on GSE278694 (scRNA-seq and
scTCR-seq of pancreatic ductal adenocarcinoma): the checks needed there for a single dataset were
generalised into a reusable tool. Users of the datasets cited here must cite the original papers
(listed in the Italian README), not this project.

## License

Code released under the [MIT](LICENSE) license. The data in `data/demo/` belong to their authors and
are redistributed under NCBI GEO conditions (see `data/demo/README.md`). Cite this software via
[CITATION.cff](CITATION.cff).
