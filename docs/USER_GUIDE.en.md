# User guide

This guide is for people who run `genomic-audit` on their own data: a biologist, a clinician or a
bioinformatician who did not develop the tool. It explains what the inputs are, how to run each
part, how to read the results and what the results do **not** say. Italian original:
[`GUIDA_UTENTE.md`](GUIDA_UTENTE.md).

> **Research tool. It is not a medical device and must not be used for clinical decisions about
> individual patients.**

## 1. What it does, one sentence per part

| Part | Question it answers | What it needs |
|---|---|---|
| Design audit | Which comparisons can the study design estimate, and with how many independent patients? | Only the sample sheet (CSV/TSV) |
| Module A | How much does the accuracy of a cell classifier change if the evaluation mixes cells of the same patient between training and test? | An `.h5ad` with raw counts, patient and label |
| Module B | Do cells of the same T-cell clone carry the same CD4/CD8 label in blood, tumour and normal tissue? | The `.h5ad` plus the Cell Ranger VDJ files and a manifest (or a column with an already defined clone, e.g. from scirpy) and a reference compartment |
| Module C (exploratory) | Does a non-linear model classify better than logistic regression, evaluated per patient? If so, which genes, gene pairs and pathways does it use? | The same `.h5ad` as Module A, at least 8 patients with at least 200 cells each, the optional dependencies `lightgbm` and `shap` |

Everything runs on the user's computer: no data leave the machine (section 8).

## 2. Installation

Instructions are in the [README](../README.en.md): with `uv`, `uv sync` and then
`uv run audit-sc demo`. To try it without your own data: `audit-sc demo`, which writes
`results/demo_report.html`.

In this guide commands are written as `audit-sc ...`. If the tool is installed with `uv`, write
`uv run audit-sc ...`.

## 3. Inputs

### 3.1 Design audit: the sample sheet

A CSV or TSV table with **one row per sample or per library** (not per cell). The columns are the
design factors; their names are free, because the command is told which column has which role.

| patient | tissue | library | batch | protocol | response |
|---|---|---|---|---|---|
| P01 | Tumor | L01_T | run1 | scRNA | R |
| P01 | Normal | L01_N | run1 | scRNA | R |
| P02 | Tumor | L02_T | run2 | scRNA | NR |

Possible roles: patient (required), tissue or condition, technical factors (`library`, `batch`,
`chemistry`, `protocol`, `date`) and patient-level outcomes (e.g. response to therapy). Empty cells
become an explicit `NA` level, declared in the report. If a column identifies the sample or the
library (often called `sample`, `Sample` or `library`), always declare it with
`--technical library=<column>`: the tool then reports whether each library coincides with a
patient-tissue pair, a common limitation that otherwise stays hidden.

If the table has many repeated rows with the same values, the tool stops: this is the sign of a
per-cell table, or of replicated libraries without the library column. In that case, name the
library column, or use `--h5ad`, which reduces the cells to the distinct combinations by itself
(and warns that, without a library column, replicated libraries collapse).

```bash
audit-sc design --meta samples.csv --patient-col patient --tissue-col tissue \
    --technical library=library --technical batch=batch --technical protocol=protocol \
    --outcome-col response \
    --compare tissue:Tumor:Normal --compare response:R:NR \
    --out results/design.html
```

`--compare column:level_a:level_b` asks for a comparison to be evaluated; the column must be one of
the declared ones. A misspelled level (e.g. `Tumour` instead of `Tumor`) does not stop the run: the
comparison is shown as "not evaluated" in grey, with the list of the levels present.

### 3.2 Module A: matrix with raw counts

An AnnData file (`.h5ad`) with:
- in `X` the **raw counts** (integers, not normalised, not log-transformed): the tool normalises
  inside each fold by itself and stops if it finds non-integer or negative values;
- in `obs` one column with the patient and one with the label to classify (e.g. the cell type).

Alternatively, a 10x folder (`matrix.mtx`, `barcodes.tsv`, `features.tsv`, also `.gz`) plus a
per-cell table with the barcode column (web app only).

```bash
audit-sc leakage --h5ad data.h5ad --target-col celltype --patient-col patient \
    --out results/moduleA.html
```

With at least 8 patients the tool also runs a comparison of three models leaving one patient out
at a time; it takes longer (section 9). `--rapido` ("quick") skips it.

Each class must appear in at least 2 patients, otherwise the tool stops ("the training set contains
a single class"). To drop or merge rare classes, create a new column, for example in Python:

```python
import anndata as ad
a = ad.read_h5ad("study.h5ad")
patients = a.obs.groupby("celltype", observed=True)["patient"].nunique()
rare = patients[patients < 2].index
a.obs["celltype_reduced"] = a.obs["celltype"].astype(str).where(~a.obs["celltype"].isin(rare), "other")
a.write_h5ad("study_reduced.h5ad")   # a copy: the original file is unchanged
# then: --h5ad study_reduced.h5ad --target-col celltype_reduced
```

With coarse cell types (epithelial, T, B, myeloid) the macro-F1 is often close to 1 in both schemes
and the gap is zero: the check is more informative with finer labels (subtypes) or with condition
labels.

### 3.3 Module B: matrix, VDJ files, manifest and reference

You need:
1. the `.h5ad` with raw counts (needed for the marker genes) and, in `obs`, the patient, compartment
   (e.g. `PBMC`, `Tumor`, `Normal`), cell type and barcode columns;
2. the Cell Ranger VDJ `filtered_contig_annotations.csv` files, one per library;
3. a **manifest**, i.e. a table that says which patient and compartment each VDJ file belongs to
   (Cell Ranger files do not contain this);
4. the reference compartment, from which the clone identity is estimated: usually blood;
5. a marker map in JSON, for example `{"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}`: the keys must be
   exactly the labels used in the cell-type column.

Example manifest (`vdj_manifest.csv`; relative paths are read relative to the manifest's folder):

```
path,patient,compartment
vdj/P01_PBMC_filtered_contig_annotations.csv,P01,PBMC
vdj/P01_Tumor_filtered_contig_annotations.csv,P01,Tumor
```

The `patient` and `compartment` values must match those in the `.h5ad`. If the same patient and
compartment have **several libraries**, add a `library` column to the manifest and name the
library column of the `.h5ad` with `--library-col`: without it the tool stops, because the same
barcode could be in two libraries. The `-1` suffix of Cell Ranger barcodes is removed automatically
when needed, and the report declares it.

```bash
audit-sc tcr --h5ad data.h5ad --vdj-manifest vdj_manifest.csv \
    --patient-col patient --compartment-col compartment --celltype-col celltype \
    --barcode-col barcode --marker-map markers.json --reference-compartment PBMC \
    --out results/moduleB.html
```

Useful options:
- `--export-flags` writes a copy of the `.h5ad` with two per-cell flag columns, a CSV of the flags
  and `<name>_audit_clones.csv`. That file lists the clone-compartment units with reference
  identity, majority label and error; the flagged clones are the rows with `error` = 1.
- `--compartment-order Tumor,Normal` sets the direction of the differences between compartments.
- `--convention cell|clone|both` chooses the definition of the error rate (default: both). In the
  per-clone convention, units whose majority label is tied are excluded and counted separately (the
  report says how many). `--tie-rule error` or `--tie-rule correct` counts them as errors or as
  correct; it is worth running both sensitivities when there are more than a few tied units.

**Clone already defined (for example with scirpy).** If clones have already been computed, the
manifest and VDJ files can be replaced by the `obs` column that holds them. The clone is always
understood within patient, and cells without a value are excluded:

```python
import scirpy as ir                      # after reading the VDJ files with scirpy and merging the TCR into the AnnData
ir.pp.ir_dist(adata, metric="identity", sequence="nt")
ir.tl.define_clonotypes(adata, receptor_arms="VDJ", dual_ir="primary_only")  # = the tool's TRB clone
adata.write_h5ad("study_with_clones.h5ad")
```

```bash
audit-sc tcr --h5ad study_with_clones.h5ad --clone-col clone_id \
    --patient-col patient --compartment-col compartment --celltype-col celltype \
    --marker-map markers.json --reference-compartment PBMC --out results/moduleB.html
```

With scirpy's default settings (all chains) the clones differ slightly from the tool's TRB clones
(adjusted Rand index 0.88-0.89 on two real datasets): the report says which column was used.

### 3.4 Module C (exploratory): non-linear interactions and pathways

Module C needs the same `.h5ad` as Module A (raw counts, patient, label to classify). The data must
have at least 8 patients with at least 200 cells each, and each class in at least 2 patients.
Patients with fewer than 200 cells are excluded and the report lists them: with few cells per
patient the gate opened by chance up to 30% of the time (METHODS §8.1). `--min-cells-per-patient`
changes the minimum, and the report declares the value used. The extra dependencies are installed
with `uv sync --extra pathway` (or `pip install -e ".[pathway]"`).

```bash
audit-sc pathways --h5ad data.h5ad --target-col tissue --patient-col patient \
    --export-tables --out results/moduleC.html
```

What it does, in order:
1. **Gate.** Leaving one patient out at a time, it compares Module A's logistic regression with
   LightGBM on the same 2,000 most variable genes. LightGBM must beat the logistic regression by at
   least 0.03 macro-F1, and in more patients than those where it does worse. Otherwise the module
   stops here: a "closed gate" is a result, not an error.
2. **Stable genes.** Permutation importance on patients never seen in training. A gene is stable if
   it is among the top 100 in at least 4 folds out of 5.
3. **Gene pairs.** SHAP interactions of a model on the 50 most important genes, computed on 1,000
   cells; the report says how much time and memory were needed.
4. **Control.** It adds the products of the top 10 pairs to the logistic regression and measures
   how much of the gap closes. If the share is small, LightGBM's advantage probably comes from
   non-linear thresholds on single genes, not from interactions.
5. **Pathways.** Enrichment of the stable genes in Hallmark, Reactome and GO (local files, no
   connection), with FDR per collection. `--gene-sets file1.gmt file2.gmt.gz` uses your own gene
   sets.

`--forza-spiegazione` ("force explanation") computes steps 2-5 even with a closed gate. It is meant
for a **positive control**: a classification whose pathways are known, for example CD4 vs CD8 vs NK,
where cytotoxicity must emerge. The report states it prominently. `--export-tables` writes
importance, stable genes, pairs and enrichment as CSV.

How to read the result: an enriched gene set says that the genes the model relies on belong to that
process. It does not say that the process is activated, nor in which direction: the "higher in"
column only gives the class with the highest mean expression. Nor does it say that the interaction
exists in the cell. With 8-20 patients it is a hypothesis to check in another cohort.

## 4. From Seurat (`.rds`) to `.h5ad`

Many groups work in R. The recommended route is **zellkonverter** (Bioconductor), which lets you
choose which matrix goes into `X`:

```r
library(Seurat)
library(zellkonverter)              # BiocManager::install("zellkonverter")
obj <- readRDS("study.rds")
obj <- JoinLayers(obj)              # Seurat v5 only, if the counts are split into several layers
obj$barcode <- sub(".*_", "", colnames(obj))   # plain 10x barcode, if names carry a prefix
sce <- as.SingleCellExperiment(obj, assay = "RNA")
writeH5AD(sce, "study.h5ad", X_name = "counts")   # RAW counts in X
```

With **SeuratDisk** (`SaveH5Seurat` and then `Convert(..., dest = "h5ad")`) the counts do not end up
in `X`. Depending on the object, `X` contains `data` (normalised) or `scale.data`, and `raw` contains
`counts` or `data`. The tool then stops with "non-integer values". If `raw` contains the counts,
they can be put back into `X` in Python; check afterwards that they are integers (checks below):

```python
import anndata as ad
a = ad.read_h5ad("study.h5ad")
c = a.raw.to_adata()        # only if raw contains the raw counts
c.obs = a.obs
c.write_h5ad("study_counts.h5ad")
```

### From a text count matrix (e.g. GEO supplementary files)

Many public datasets provide raw counts as a text table, one row per gene and one column per cell,
plus a per-cell annotation table. Read the matrix in chunks: loaded all at once in dense form it can
take tens of GB.

```python
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp

parts, genes = [], []
for chunk in pd.read_csv("counts.txt.gz", sep="\t", index_col=0, chunksize=2000):  # 2000 genes at a time
    parts.append(sp.csr_matrix(chunk.to_numpy(dtype=np.float32)))
    genes.extend(chunk.index.astype(str))
cells = chunk.columns.astype(str)
X = sp.vstack(parts).T.tocsr()                                  # cells x genes
obs = pd.read_csv("annotation.txt.gz", sep="\t", index_col=0, dtype=str)
obs = obs.loc[cells]                                            # same cells, same order
a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
a.var_names_make_unique()
a.write_h5ad("study.h5ad")
```

`obs.loc[cells]` stops with an error if a cell of the matrix has no annotation: this is intended.
If column names (separator, index column) differ, adapt the `read_csv` arguments.

After the conversion, check:
- that `X` contains integers: `python -c "import anndata as ad, numpy as np; a=ad.read_h5ad('study.h5ad'); x=a.X[:1000]; x=x.toarray() if hasattr(x,'toarray') else x; print(np.allclose(x, np.round(x)), x.min())"`
  must print `True` and a minimum `>= 0`;
- the `obs` column names (`print(list(a.obs.columns))`): patient, compartment, cell type and barcode
  must be there, with the same values as the VDJ manifest;
- that the barcodes in `obs` are the 10x sequence (with or without `-1`), without the sample prefix;
- that the cell-type labels match the keys of the marker map (e.g. `CD4T`, not `CD4+ T cells`).

## 5. How to read the "Summary of checks"

Each report starts with a table with one row per check. Each row has one of four states. There is no
overall colour: the tool does not grade the study.

| State | Text | Example | What to do |
|---|---|---|---|
| green | no limitation detected by the rules | "Comparison tissue: Tumor vs PBMC — estimable with 10 independent units" | Still read the number and its definition |
| yellow | estimate with limitations | "Comparison tissue: Tumor vs Normal — estimable with low power: 5 independent units" | The estimate exists, but must be reported together with the limitation written in the row |
| red | estimate not possible with these data | "Comparison protocol: scRNA vs snRNA — not estimable: no patient has both levels" | Draw no conclusion on that comparison from these data |
| grey | check not run or not evaluable | "Comparison tissue: Tumor vs Tumour — not evaluated, input error" | Fix the input, or read why the check was not possible |

**What green does NOT mean.** Green only means that none of the rules written in the report flagged
a limitation. It does not say that the estimate is correct, that the labels are right or that the
study is well designed. The rules do not see, for example, the biological assumptions of Module B
(section 6), the quality of the starting annotation or a laboratory error. In particular:
- a discordance excess in green ("no excess detected") does not prove that the labels are correct:
  with few patients a moderate error may go undetected;
- an error rate in green means that the interval was produced, not that the rate is low: read the
  number;
- Module A's model comparison, when run, is yellow by construction, because it is descriptive only.
  The same holds for all Module C checks, which is exploratory.

The exact rules are printed in the report, below the table.

## 6. Limitations, in brief

- **Module B, biological assumption.** Cells of the same T-cell clone are assumed to share the
  CD4/CD8 lineage. Known exceptions: CD4 cells with CD8αα, MAIT, NKT and γδ cells, T-NK doublets,
  ambient RNA. Cytotoxic CD4 cells are not an exception: they remain CD4 lineage, and a CD8 label on
  them is a lineage error. The method only makes sense with lineage labels (CD4/CD8), not with state
  labels (effector, exhausted).
- **Module B, evidence on real data.**
  - GSE278694, the dataset it was built on, verified the fidelity of the port.
  - GSE200996 (another laboratory) was an external technical validation. It verified that the module
    runs, that its computations match an independent implementation, and that it flags no excess
    where the clone-compartment link is broken. It also verified that the module is stable to the
    declared choices. It could not verify that the module detects injected errors, nor that the
    flagged labels are truly wrong, because there is no protein reference
    (`validation_esterna_B/GSE200996/REPORT.md`).
  - GSE139555 was not eligible as a blood reference (blood for only 4 patients).
  - In GSE253723 (CITE-seq and TCR in blood, TCR in colon, 13 patients), the 45 flagged colon cells
    were all in clones whose CD4/CD8 identity measured by protein in blood confirmed the flag. They
    came from only 7 clones, and there was no protein in the colon (METHODS §4).
- **Module C.** It is exploratory. The gate can open also because of non-linear thresholds on a
  single gene. The minimum of 200 cells per patient is calibrated on synthetic data with balanced
  classes. Genes, pairs and pathways describe the model, not a mechanism, and with 8-20 patients
  they must be confirmed in another cohort.
- **"Per clone" convention.** By default it counts as an error every label outside the marker map,
  including myeloid or B; `--clone-error-labels` restricts the allowed labels.
- **Few patients.** Below 5 patients there is no interval; with 5-10 patients the intervals are wide,
  and that is the main information they give.
- **Module A.** The gap between random split and per-patient split includes everything that
  distinguishes patients, including platform or batch when they coincide with the patient. The
  standard deviation across 5 folds is not a valid measure of uncertainty.
- **Design audit.** The structural facts (nestings, coincidences) are deterministic checks on the
  table, useful as a checklist; the only statistical element is Cramér's V, which with few rows is
  often not evaluable.
- **CD8 fraction.** It is experimental and only available from the command line
  (`--sperimentale-cd8`): on the real data tried it is not usable.

## 7. Web app

`audit-sc serve` opens the interface at `http://localhost:8501`. The "Carica studio" ("load study")
mode accepts the same files as the command line. The app is meant for a workstation with **a single
user**: "localhost" does not protect against other users of the same machine or of a shared server.

## 8. Where the data go

- The input data are never modified.
- The command line writes only where you tell it: the report (`--out`) and, with `--export-flags`,
  an `.h5ad` copy and a CSV in the same folder as the report. Deleting that folder removes
  everything.
- The demo writes to `results/` and `data/synthetic/` (synthetic data).
- The web app reads uploaded files in memory, without writing copies to disk; reports are downloaded
  from the browser, into the folder chosen by the user.
- No data and no usage statistics leave the machine: no accounts, no external services, Streamlit
  telemetry disabled.

## 9. Time and memory

Orders of magnitude measured on a 12-core workstation:
- converting a text matrix of 27,000 cells and 34,000 genes takes a few minutes and about 2.5 GB;
- Module A on 10,000 cells with the model comparison takes about 7 minutes;
- Module B on 200,000 cells takes about 2 minutes and 6 GB (the `.h5ad` file is loaded fully into
  memory).

## 10. Frequent error messages

| Message (start) | Cause | What to do |
|---|---|---|
| matrix without integer counts / non-integer values | `X` is normalised | Put the raw counts back into `X` (section 4) |
| only ...% of the VDJ barcodes were found | patient, compartment or barcode differ between manifest and `.h5ad` | Compare the examples printed in the message |
| two VDJ files ... for patient ... | several libraries for the same pair | `library` column in the manifest and `--library-col` |
| rows ... repeat the same combination | per-cell sheet or libraries without a column | Use `--h5ad` or declare the library column |
| column '...' is not declared | `--compare` on a column without a role | Add `--tissue-col`, `--technical` or `--outcome-col` |
| in fold ... the training set contains a single class | a class appears in a single patient | Drop or merge that class |
