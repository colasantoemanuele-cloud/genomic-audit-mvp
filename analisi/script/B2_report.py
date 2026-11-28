"""B2: report HTML dello strumento per ogni analisi del Modulo C (dai result.pkl) e tabella riassuntiva."""
import json
import pickle
from pathlib import Path

from core.report import save_report

OUT = Path("risultati/B2")
rows = []
for pk in sorted(OUT.rglob("result.pkl")):
    r = pickle.load(open(pk, "rb"))
    name = str(pk.parent.relative_to(OUT))
    save_report(pk.parent / "report.html", pathway_result=r, dataset_name=name)
    s = json.loads((pk.parent / "sintesi.json").read_text())
    rows.append({"analisi": name, "pazienti": r.n_patients, "cellule": r.n_cells,
                 "delta": s.get("gate", {}).get("delta"), "porta": s.get("gate", {}).get("open"),
                 "geni_stabili": s.get("n_stable"), "set_fdr05": s.get("n_sets_fdr05"),
                 "chiusura": (s.get("closure") or {}).get("closure"), "secondi": s.get("elapsed_s")})
    print(rows[-1])
(OUT / "tabella_B2.json").write_text(json.dumps(rows, indent=1, default=float))
