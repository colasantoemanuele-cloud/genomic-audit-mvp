"""Fase A, audit del disegno: strumento contro i controlli manuali e uno strumento di potenza.

Per ogni dataset e confronto:
- strumento: core.design_audit.run_design_audit (classe, unità indipendenti, fatti strutturali);
- manuale 1 (pandas.crosstab): pazienti con entrambi i livelli;
- manuale 2 (limma::nonEstimable, R): il coefficiente del confronto è stimabile nel modello
  ~ paziente + fattori tecnici + fattore (entro paziente) e nel modello ~ fattori tecnici + fattore
  (fra pazienti)? Righe ristrette ai due livelli.
- scPower 1.0.4 (R): potenza di espressione differenziale (pseudobulk) dichiarando nSamples = numero
  di campioni dei due livelli, nCells = mediana delle cellule per campione (se nota, altrimenti
  5.000), readDepth = 50.000, ct.freq = 0,2, riferimento DE di Blueprint come nel vignette. Serve a
  mostrare che uno strumento di potenza dà un numero anche dove il confronto non è stimabile.
Output: risultati/A/disegno_confronto.json
"""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from core.design_audit import run_design_audit

REPO = Path(_REPO)
VE = REPO / "validation_esterna/results"
CFG = {
    "GSE132465": dict(sheet=VE / "GSE132465_samples.csv", patient="patient_id", tissue="tissue type",
                      technical={"library": "gsm", "batch": "platform"}, outcomes=["tumor stage", "region"],
                      comparisons=[("tissue type", "Colorectal cancer", "Normal mucosa"), ("tumor stage", "2", "3")]),
    "GSE131907": dict(sheet=VE / "GSE131907_samples.csv", patient="patient id", tissue="tissue origin abbrevation",
                      technical={"library": "gsm", "batch": "platform"}, outcomes=["tumor stage"],
                      comparisons=[("tissue origin abbrevation", "tLung", "nLung"),
                                   ("tissue origin abbrevation", "mLN", "nLN"),
                                   ("tissue origin abbrevation", "tLung", "mBrain"), ("tumor stage", "I", "IV")]),
    "GSE125449": dict(sheet=VE / "GSE125449_samples.csv", patient="patient_from_title", tissue=None,
                      technical={"library": "gsm", "batch": "platform"}, outcomes=["cancer type"],
                      comparisons=[("cancer type", "Hepatocellular carcinoma", "Intrahepatic cholangiocarcinoma"),
                                   ("platform", "GPL18573", "GPL20301")]),
    "GSE278694": dict(sheet=REPO / "validation/results/gse278694_real_sheet.csv", patient="patients", tissue="tissue",
                      technical={"library": "library", "protocol": "protocol"}, outcomes=[],
                      comparisons=[("tissue", "Tumor", "Adjacent_normal"), ("protocol", "scRNA", "snRNA")]),
}
R_SCRIPT = r"""
suppressMessages({library(limma); library(scPower)})
args <- commandArgs(TRUE)
d <- read.csv(args[1], check.names=FALSE, colClasses="character")
fac <- args[2]; a <- args[3]; b <- args[4]; pat <- args[5]
tech <- if (nchar(args[6])) strsplit(args[6], ",")[[1]] else character(0)
d <- d[d[[fac]] %in% c(a, b), , drop=FALSE]
d$.y <- as.numeric(d[[fac]] == a)
ok <- function(cols) {
  terms <- c(cols, ".y")
  f <- as.formula(paste("~", paste(sprintf("`%s`", terms), collapse=" + ")))
  for (c in cols) d[[c]] <- factor(d[[c]])
  mm <- model.matrix(f, d)
  ne <- nonEstimable(mm)
  !(".y" %in% ne)
}
# fattori tecnici utili: quelli con più di un livello nelle righe ristrette e diversi dal fattore
tech <- tech[sapply(tech, function(c) length(unique(d[[c]])) > 1 && c != fac)]
# la libreria (un livello per riga) non entra nel modello: renderebbe tutto non stimabile
within <- ok(c(pat, tech))
between <- ok(tech)
n1 <- sum(d$.y == 1); n0 <- sum(d$.y == 0)
pw <- tryCatch({
  p <- power.general.restrictedDoublets(nSamples=n1 + n0, nCells=as.numeric(args[7]), readDepth=50000,
         ct.freq=0.2, type="de", ref.study=scPower::de.ref.study,
         ref.study.name="Blueprint (CLL) iCLL-mCLL", cellsPerLane=20000,
         read.umi.fit=scPower::read.umi.fit[scPower::read.umi.fit$type=="10X_PBMC_1",],
         gamma.mixed.fits=scPower::gamma.mixed.fits, ct="CD4 T cells",
         disp.fun.param=scPower::disp.fun.param, mappingEfficiency=0.8, min.UMI.counts=3,
         perc.indiv.expr=0.5, sign.threshold=0.05, MTmethod="FDR", ssize.ratio.de=n1/max(n0,1))
  p$powerDetect
}, error=function(e) NA)
cat(sprintf('{"limma_within_estimable": %s, "limma_between_estimable": %s, "n_level_a": %d, "n_level_b": %d, "scpower_power": %s}\n',
    tolower(within), tolower(between), n1, n0, ifelse(is.na(pw), "null", format(pw, digits=4))))
"""


def main():
    out = {}
    with tempfile.TemporaryDirectory() as td:
        rs = Path(td) / "chk.R"
        rs.write_text(R_SCRIPT)
        for gse, c in CFG.items():
            sheet = pd.read_csv(c["sheet"], dtype=str)
            r = run_design_audit(sheet, patient_col=c["patient"], tissue_col=c["tissue"],
                                 technical_cols=c["technical"], outcome_cols=c["outcomes"],
                                 comparisons=c["comparisons"])
            ncells = 5000
            if "cell number" in sheet.columns:
                ncells = int(pd.to_numeric(sheet["cell number"]).median())
            rows = []
            tech = [v for k, v in c["technical"].items() if k != "library"]
            for comp, (fac, a, b) in zip(r.comparisons, c["comparisons"]):
                ct = pd.crosstab(sheet[c["patient"]], sheet[fac])
                both = int(((ct.get(a, 0) > 0) & (ct.get(b, 0) > 0)).sum()) if a in ct and b in ct else 0
                cmd = ["Rscript", str(rs), str(c["sheet"]), fac, a, b, c["patient"], ",".join(tech), str(ncells)]
                rj = json.loads(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip().splitlines()[-1])
                rows.append({"confronto": f"{fac}: {a} vs {b}", "strumento_classe": comp.classification,
                             "strumento_unita": comp.n_units, "strumento_disegno": comp.design, "strumento_pmin": comp.min_pvalue,
                             "crosstab_pazienti_entrambi": both, **rj})
                print(gse, rows[-1], flush=True)
            out[gse] = {"n_righe": len(sheet), "fatti_strutturali": [str(f.kind) if hasattr(f, "kind") else str(f) for f in r.findings]
                        , "confronti": rows, "ncells_scpower": ncells}
    Path("risultati/A/disegno_confronto.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
