"""Identità del codice usato per un risultato: hash SHA-256 dei file di core/ e di cli.py, hash combinato
dei file congelati (Moduli A, B e audit del disegno), versione installata e commit del repository."""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import hashlib
import subprocess
from importlib.metadata import version
from pathlib import Path

REPO = Path(_REPO)

FROZEN = ("core/__init__.py", "core/stats.py", "core/io.py", "core/leakage_audit.py", "core/tcr_validation.py",
          "core/design_audit.py")


def codice():
    """Hash SHA-256 dei file di core/ (e cli.py), hash combinato dei file congelati di A, B e disegno,
    versione installata e commit del repository. Salvato in ogni risultato di C2."""
    files = sorted(str(p.relative_to(REPO)) for p in (REPO / "core").glob("*.py")) + ["cli.py"]
    h = {f: hashlib.sha256((REPO / f).read_bytes()).hexdigest() for f in files}
    comb = hashlib.sha256("".join(h[f] for f in FROZEN).encode()).hexdigest()
    head = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "core", "cli.py"],
                                capture_output=True, text=True).stdout.strip())
    return {"genomic_audit": version("genomic-audit"), "commit": head, "copia_di_lavoro_modificata": dirty,
            "hash_congelato_A_B_disegno": comb, "file_congelati": list(FROZEN), "sha256": h}
