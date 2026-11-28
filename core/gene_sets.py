"""Gene set locali per il Modulo C: lettura di file GMT (anche .gmt.gz) senza rete.

Con lo strumento sono distribuiti tre file di MSigDB v2025.1.Hs (simboli umani), in
``core/data/gene_sets/``: Hallmark (``h.all``), Reactome (``c2.cp.reactome``) e GO Biological
Process (``c5.go.bp``). Fonte: https://www.gsea-msigdb.org (Liberzon et al. 2015, Cell Systems
1:417; Subramanian et al. 2005, PNAS 102:15545); le tre collezioni sono distribuite con licenza
CC BY 4.0 (Reactome: Milacic et al. 2024, NAR 52:D672; Gene Ontology: Gene Ontology Consortium
2023, Genetics 224:iyad031). L'utente può passare i propri file GMT.
"""

from __future__ import annotations

import gzip
from pathlib import Path

BUNDLED_DIR = Path(__file__).resolve().parent / "data" / "gene_sets"
BUNDLED = {
    "Hallmark": "h.all.v2025.1.Hs.symbols.gmt.gz",
    "Reactome": "c2.cp.reactome.v2025.1.Hs.symbols.gmt.gz",
    "GO_BP": "c5.go.bp.v2025.1.Hs.symbols.gmt.gz",
}
BUNDLED_VERSION = "MSigDB v2025.1.Hs (simboli umani)"


def read_gmt(path: str | Path) -> dict[str, frozenset[str]]:
    """Legge un file GMT (nome, descrizione, geni separati da tabulazione). Errore se il file è
    vuoto o se una riga ha meno di tre campi."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    out: dict[str, frozenset[str]] = {}
    with opener(path, "rt", encoding="utf-8") as f:
        for i, line in enumerate(f, 1):
            parts = line.rstrip("\n").split("\t")
            if not line.strip():
                continue
            if len(parts) < 3:
                raise ValueError(f"{path}, riga {i}: un gene set GMT ha almeno nome, descrizione e un gene")
            out[parts[0]] = frozenset(g for g in parts[2:] if g)
    if not out:
        raise ValueError(f"{path}: nessun gene set")
    return out


def load_gene_sets(paths: list[str | Path] | None = None) -> dict[str, dict[str, frozenset[str]]]:
    """Collezione -> {nome del set -> geni}. Senza ``paths``: le tre collezioni distribuite con lo
    strumento. Con ``paths``: una collezione per file, chiamata come il file (senza estensioni)."""
    if not paths:
        return {name: read_gmt(BUNDLED_DIR / fn) for name, fn in BUNDLED.items()}
    out = {}
    for p in paths:
        p = Path(p)
        name = p.name.split(".gmt")[0]
        if name in out:
            raise ValueError(f"due file di gene set con lo stesso nome di collezione: '{name}'")
        out[name] = read_gmt(p)
    return out
