#!/usr/bin/env python3
"""Esecuzione da riga di comando del motore analitico (core/). `serve` avvia la web app locale.

Strumento per la ricerca. Non è un dispositivo medico e non va usato per decisioni cliniche
su singoli pazienti.

Esempi:
    audit-sc demo --out results/demo_report.html
    audit-sc design --meta campioni.csv --patient-col patient --tissue-col tissue \
        --technical batch=run --technical protocol=protocol \
        --compare tissue:Tumor:Adjacent_normal --out results/design_report.html
    audit-sc leakage --h5ad dati.h5ad --target-col tissue --patient-col patient_id \
        --out results/leakage_report.html
    audit-sc tcr --h5ad dati.h5ad --vdj-manifest vdj_manifest.csv \
        --patient-col patient_id --compartment-col tissue --celltype-col celltype \
        --barcode-col barcode --out results/tcr_report.html
    audit-sc pathways --h5ad dati.h5ad --target-col tissue --patient-col patient_id \
        --out results/pathway_report.html      # Modulo C, esplorativo (richiede l'extra [pathway])

``vdj_manifest.csv`` ha le colonne path,patient,compartment (e, se ci sono più librerie per la
stessa coppia paziente-compartimento, library): una riga per ogni CSV Cell Ranger da includere.
I percorsi relativi sono letti rispetto alla cartella del manifest.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad

from core.cd8_propagation import cd8_fraction_intervals, format_cd8_text
from core.design_audit import (
    TECHNICAL_ROLES,
    library_collapse_note,
    run_design_audit,
    sample_sheet_from_obs,
)
from core.i18n import set_language
from core.i18n import tr as _t
from core.io import read_table, read_vdj_manifest
from core.leakage_audit import run_leakage_audit
from core.report import save_report
from core.synthetic import (
    DEMO_LEAKAGE_NOTE,
    DEMO_LEAKAGE_NOTE_EN,
    make_gse278694_like_sheet,
    make_leakage_dataset,
    make_tcr_validation_dataset,
    write_vdj_csvs,
)
from core.tcr_validation import (
    export_audited,
    export_clone_units,
    parse_vdj_contigs,
    run_tcr_validation,
    validate_marker_map,
)
from core.verdict import use_warning

_DOC_EN = """Command-line runner of the analysis engine (core/). `serve` starts the local web app.

Research tool. It is not a medical device and must not be used for clinical decisions about
individual patients.

Examples:
    audit-sc --lang en demo --out results/demo_report.html
    audit-sc --lang en design --meta samples.csv --patient-col patient --tissue-col tissue \\
        --technical batch=run --technical protocol=protocol \\
        --compare tissue:Tumor:Adjacent_normal --out results/design_report.html
    audit-sc --lang en leakage --h5ad data.h5ad --target-col tissue --patient-col patient_id \\
        --out results/leakage_report.html
    audit-sc --lang en tcr --h5ad data.h5ad --vdj-manifest vdj_manifest.csv \\
        --patient-col patient_id --compartment-col tissue --celltype-col celltype \\
        --barcode-col barcode --out results/tcr_report.html
    audit-sc --lang en pathways --h5ad data.h5ad --target-col tissue --patient-col patient_id \\
        --out results/pathway_report.html      # Module C, exploratory (needs the [pathway] extra)

``vdj_manifest.csv`` has the columns path,patient,compartment (and library, if there are several
libraries for the same patient-compartment pair): one row for each Cell Ranger CSV to include.
Relative paths are read relative to the manifest's folder.
"""


class InputError(ValueError):
    """Errore nei parametri o nei file forniti dall'utente: messaggio senza traceback."""


def _parse_technical(items: list[str]) -> dict[str, str]:
    """Converte le voci --technical ``ruolo=colonna`` in ruolo -> colonna. Errore se il formato non è valido,
    il ruolo non è ammesso o è ripetuto."""
    out = {}
    for item in items:
        if "=" not in item:
            raise InputError(_t(f"--technical vuole ruolo=colonna, ricevuto '{item}'",
                                f"--technical expects role=column, got '{item}'"))
        role, col = item.split("=", 1)
        if role not in TECHNICAL_ROLES:
            raise InputError(_t(f"ruolo tecnico '{role}' non riconosciuto; ammessi: {', '.join(TECHNICAL_ROLES)}",
                                f"technical role '{role}' not recognised; allowed: {', '.join(TECHNICAL_ROLES)}"))
        if role in out:
            raise InputError(_t(f"il ruolo '{role}' è indicato due volte (--technical {role}={out[role]} e "
                                f"--technical {item}): un ruolo, una colonna",
                                f"role '{role}' is given twice (--technical {role}={out[role]} and "
                                f"--technical {item}): one role, one column"))
        out[role] = col
    return out


def _parse_comparisons(items: list[str], declared: list[str], patient_col: str) -> list[tuple[str, str, str]]:
    """Converte le voci --compare ``colonna:livello_a:livello_b`` in tuple. Errore se il formato non è valido
    o se la colonna è quella del paziente o non è dichiarata."""
    out = []
    for item in items:
        parts = item.split(":")
        if len(parts) != 3 or not all(parts):
            raise InputError(_t(f"--compare vuole colonna:livello_a:livello_b, ricevuto '{item}'",
                                f"--compare expects column:level_a:level_b, got '{item}'"))
        if parts[0] == patient_col:
            raise InputError(_t(f"--compare '{item}': il confronto non può essere sulla colonna paziente",
                                f"--compare '{item}': the comparison cannot be on the patient column"))
        if parts[0] not in declared:
            raise InputError(_t(f"--compare '{item}': la colonna '{parts[0]}' non è dichiarata. Indicala con "
                                f"--tissue-col, --technical ruolo=colonna oppure --outcome-col. Colonne "
                                f"dichiarate: {', '.join(declared)}",
                                f"--compare '{item}': column '{parts[0]}' is not declared. Declare it with "
                                f"--tissue-col, --technical role=column or --outcome-col. Declared "
                                f"columns: {', '.join(declared)}"))
        out.append((parts[0], parts[1], parts[2]))
    return out


def _print_design(result) -> None:
    """Stampa la narrativa dell'audit del disegno, una riga per coppia di fattori e le note."""
    print(result.narrative)
    for pr in result.pairs:
        print(" -", pr.sentence)
    for note in result.notes:
        print(" *", note)


def _cmd_design(args: argparse.Namespace) -> None:
    """Comando ``design``: audit del disegno dai metadati (CSV/TSV o adata.obs), stampa e report HTML."""
    technical = _parse_technical(args.technical)
    cols = list(dict.fromkeys([args.patient_col] + ([args.tissue_col] if args.tissue_col else [])
                              + list(technical.values()) + list(args.outcome_col)))
    comparisons = _parse_comparisons(args.compare, cols, args.patient_col)
    notes = []
    if args.meta:
        sheet = read_table(args.meta)
        name = Path(args.meta).stem
    else:
        adata = ad.read_h5ad(args.h5ad, backed="r")
        missing = [c for c in cols if c not in adata.obs.columns]
        if missing:
            raise InputError(_t(f"colonne non trovate in adata.obs: {missing}",
                                f"columns not found in adata.obs: {missing}"))
        sheet = sample_sheet_from_obs(adata.obs, cols)
        name = Path(args.h5ad).stem
        if "library" not in technical:
            notes.append(library_collapse_note())
    result = run_design_audit(
        sheet, patient_col=args.patient_col, tissue_col=args.tissue_col,
        technical_cols=technical, outcome_cols=list(args.outcome_col), comparisons=comparisons,
        min_units=args.min_units, extra_notes=notes,
    )
    _print_design(result)
    out = save_report(args.out, design_result=result, dataset_name=name)
    print(_t(f"[ok] report scritto in {out}", f"[ok] report written to {out}"))


class _ProgressLine:
    """Avanzamento su una sola riga aggiornata (su terminale) o una riga per passo (su file)."""

    def __init__(self) -> None:
        """Annota se stderr è un terminale."""
        self.tty = sys.stderr.isatty()

    def __call__(self, msg: str) -> None:
        """Scrive un messaggio su stderr: su terminale i passi «[i/n]» sovrascrivono la riga corrente."""
        if self.tty and msg.startswith("["):
            sys.stderr.write("\r\033[K" + msg)
        else:
            sys.stderr.write(("\n" if self.tty else "") + msg + "\n")
        sys.stderr.flush()

    def close(self) -> None:
        """Chiude la riga di avanzamento sul terminale."""
        if self.tty:
            sys.stderr.write("\n")


def _cmd_leakage(args: argparse.Namespace) -> None:
    """Comando ``leakage``: Modulo A con avanzamento su stderr, stampa della narrativa e report HTML."""
    adata = ad.read_h5ad(args.h5ad)
    progress = _ProgressLine()
    result = run_leakage_audit(
        adata, target_col=args.target_col, patient_col=args.patient_col,
        n_folds=args.n_folds, min_patients_for_model_comparison=args.min_patients_for_model_comparison,
        seed=args.seed, benchmark=not args.rapido,
        max_train_cells=args.max_train_cells or None, progress=progress,
    )
    progress.close()
    print(result.narrative)
    print(_t(f"Tempo di esecuzione: {result.elapsed_seconds:.0f} s.", f"Run time: {result.elapsed_seconds:.0f} s."))
    out = save_report(args.out, leakage_result=result, dataset_name=Path(args.h5ad).stem)
    print(_t(f"[ok] report scritto in {out}", f"[ok] report written to {out}"))


def _cmd_pathways(args: argparse.Namespace) -> None:
    from core.gene_sets import load_gene_sets
    from core.pathway_audit import MIN_CELLS_PER_PATIENT, run_pathway_audit
    if args.min_cells_per_patient is None:
        args.min_cells_per_patient = MIN_CELLS_PER_PATIENT
    adata = ad.read_h5ad(args.h5ad)
    gene_sets = load_gene_sets(args.gene_sets) if args.gene_sets else None
    source = ", ".join(str(p) for p in args.gene_sets) if args.gene_sets else ""
    progress = _ProgressLine()
    result = run_pathway_audit(
        adata, target_col=args.target_col, patient_col=args.patient_col, gene_sets=gene_sets,
        gene_set_source=source, force_explain=args.forza_spiegazione, seed=args.seed,
        max_train_cells=args.max_train_cells or None, min_cells_per_patient=args.min_cells_per_patient,
        progress=progress)
    progress.close()
    print(result.narrative)
    print(_t(f"Tempo di esecuzione: {result.elapsed_seconds:.0f} s.", f"Run time: {result.elapsed_seconds:.0f} s."))
    if args.export_tables and result.explain is not None:
        prefix = Path(args.out).parent / Path(args.h5ad).stem
        ex = result.explain
        ex.importance.to_csv(f"{prefix}_moduloC_importanza.csv")
        ex.stable_genes.to_csv(f"{prefix}_moduloC_geni_stabili.csv", index=False)
        ex.enrichment.to_csv(f"{prefix}_moduloC_arricchimento.csv", index=False)
        if ex.interactions is not None:
            ex.interactions.pairs.to_csv(f"{prefix}_moduloC_coppie.csv", index=False)
        print(_t(f"[ok] tabelle del Modulo C scritte con prefisso {prefix}_moduloC_",
                 f"[ok] Module C tables written with prefix {prefix}_moduloC_"))
    out = save_report(args.out, pathway_result=result, dataset_name=Path(args.h5ad).stem)
    print(_t(f"[ok] report scritto in {out}", f"[ok] report written to {out}"))


def _cmd_serve(args: argparse.Namespace) -> None:
    """Avvia Streamlit legato a localhost, con la telemetria disattivata: nessun dato (né
    statistica d'uso) lascia la macchina."""
    import subprocess
    import threading
    import webbrowser
    app = Path(__file__).resolve().parent / "app.py"
    url = f"http://localhost:{args.port}"
    # headless: niente richiesta interattiva di email al primo avvio; il browser lo apre questo comando
    cmd = [sys.executable, "-m", "streamlit", "run", str(app),
           "--server.address", "localhost", "--server.port", str(args.port),
           "--browser.gatherUsageStats", "false", "--server.headless", "true"]
    print(_t(f"Web app su {url} (Ctrl+C per fermare). {use_warning()}",
             f"Web app at {url} (Ctrl+C to stop). {use_warning()}"), flush=True)
    if not args.no_browser:
        threading.Timer(3.0, lambda: webbrowser.open(url)).start()
    raise SystemExit(subprocess.call(cmd, cwd=str(app.parent)))


def _csv_list(value: str | None) -> list[str] | None:
    """Valori separati da virgola, senza spazi né voci vuote; None se ``value`` è None."""
    return None if value is None else [x.strip() for x in value.split(",") if x.strip()]


def _read_marker_map(path: Path | None) -> dict[str, list[str]] | None:
    """Legge e valida la mappa dei marcatori JSON; None se ``path`` è None. Errore d'input se il file è
    illeggibile o la mappa non è valida."""
    if path is None:
        return None
    try:
        mm = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as e:
        raise InputError(_t(f"mappa dei marcatori '{path}' illeggibile: {e}",
                            f"marker map '{path}' unreadable: {e}")) from e
    try:
        return validate_marker_map(mm)
    except ValueError as e:
        raise InputError(str(e)) from e


def _cmd_tcr(args: argparse.Namespace) -> None:
    """Comando ``tcr``: Modulo B, stampa e report HTML; se richiesti, esporta i flag per cellula e stampa la
    frazione di CD8 sperimentale."""
    if args.sperimentale_cd8 and not (args.marker_map and args.reference_compartment):
        raise InputError(_t("--sperimentale-cd8 richiede --marker-map e --reference-compartment",
                            "--sperimentale-cd8 requires --marker-map and --reference-compartment"))
    if args.export_flags and not (args.marker_map and args.reference_compartment):
        raise InputError(_t("--export-flags richiede --marker-map e --reference-compartment",
                            "--export-flags requires --marker-map and --reference-compartment"))
    if bool(args.vdj_manifest) == bool(args.clone_col):
        raise InputError(_t("indica --vdj-manifest (con --barcode-col) oppure --clone-col, non entrambi",
                            "give --vdj-manifest (with --barcode-col) or --clone-col, not both"))
    if args.vdj_manifest and not args.barcode_col:
        raise InputError(_t("--vdj-manifest richiede --barcode-col", "--vdj-manifest requires --barcode-col"))
    if args.clone_col and (args.barcode_col or args.library_col):
        raise InputError(_t("con --clone-col i barcode e le librerie non servono: togli --barcode-col e --library-col",
                            "with --clone-col barcodes and libraries are not needed: remove --barcode-col and "
                            "--library-col"))
    adata = ad.read_h5ad(args.h5ad)
    contigs = parse_vdj_contigs(read_vdj_manifest(args.vdj_manifest)) if args.vdj_manifest else None
    marker_map = _read_marker_map(args.marker_map)

    result = run_tcr_validation(
        adata, contigs, patient_col=args.patient_col, compartment_col=args.compartment_col,
        celltype_col=args.celltype_col, barcode_col=args.barcode_col, marker_map=marker_map,
        reference_compartment=args.reference_compartment, gene_col=args.gene_col, convention=args.convention,
        clone_error_labels=_csv_list(args.clone_error_labels),
        clone_marker_priority=_csv_list(args.clone_marker_priority),
        library_col=args.library_col, compartment_order=_csv_list(args.compartment_order),
        tie_rule=args.tie_rule, clone_col=args.clone_col,
    )
    if result.barcode_match is not None:
        print(result.barcode_match.sentence)
    else:
        print(_t(f"Cloni letti dalla colonna '{args.clone_col}' di adata.obs: {result.n_cells_with_tcr:,} cellule "
                 f"con un clone.",
                 f"Clones read from column '{args.clone_col}' of adata.obs: {result.n_cells_with_tcr:,} cells "
                 f"with a clone."))
    print(result.narrative)
    if result.flag_coverage is not None:
        print(_t(f"Flag per cellula valutabili (audit_label_vs_reference non NA): "
                 f"{result.flag_coverage:.1%} delle cellule.",
                 f"Evaluable per-cell flags (audit_label_vs_reference not NA): "
                 f"{result.flag_coverage:.1%} of cells."))
    if args.export_flags:
        prefix = Path(args.out).parent / Path(args.h5ad).stem
        h5ad_path, csv_path = export_audited(adata, result, prefix)
        print(_t(f"[ok] copia con i flag scritta in {h5ad_path} (il file originale non è toccato)",
                 f"[ok] copy with flags written to {h5ad_path} (the original file is untouched)"))
        print(_t(f"[ok] flag per cellula scritti in {csv_path}", f"[ok] per-cell flags written to {csv_path}"))
        if result.clone_units is not None:
            units = export_clone_units(result, prefix)
            print(_t(f"[ok] unità per clone (cloni segnalati) scritte in {units}",
                     f"[ok] per-clone units (flagged clones) written to {units}"))
    if args.sperimentale_cd8:
        # flag assegnati per posizione di riga: corretto anche con obs_names ripetuti
        obs = adata.obs.copy()
        for c in result.cell_flags.columns:
            obs[c] = result.cell_flags[c].values
        cd8 = cd8_fraction_intervals(
            obs, patient_col=args.patient_col, compartment_col=args.compartment_col,
            celltype_col=args.celltype_col, reference_col="audit_reference_label",
            target_compartment=args.sperimentale_cd8, cd4_label=args.cd4_label,
            cd8_label=args.cd8_label, n_boot=args.n_boot, seed=args.seed)
        print("\n" + format_cd8_text(cd8))
        print(_t("[nota] la frazione di CD8 è sperimentale: è stampata qui e non entra nel report né "
                 "nella sintesi dei controlli.",
                 "[note] the CD8 fraction is experimental: it is printed here and is not part of the report "
                 "or of the summary of checks (its text is in Italian only)."))
    out = save_report(args.out, tcr_result=result, dataset_name=Path(args.h5ad).stem)
    print(_t(f"[ok] report scritto in {out}", f"[ok] report written to {out}"))


def _cmd_demo(args: argparse.Namespace) -> None:
    """Comando ``demo``: genera i dati sintetici, esegue disegno, Modulo A e Modulo B e scrive il report HTML
    e i file VDJ di esempio."""
    out_dir = Path(args.data_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(use_warning() + "\n")

    design_sheet = make_gse278694_like_sheet()
    design_result = run_design_audit(
        design_sheet, patient_col="patient", tissue_col="tissue",
        technical_cols={"protocol": "protocol", "library": "library"},
        comparisons=[("tissue", "Tumor", "Adjacent_normal"), ("protocol", "scRNA", "snRNA")],
    )
    print(_t("=== Audit del disegno (struttura sintetica modellata su GSE278694) ===",
             "=== Design audit (synthetic structure modelled on GSE278694) ==="))
    _print_design(design_result)
    print()

    leakage_adata = make_leakage_dataset(seed=args.seed)
    leakage_result = run_leakage_audit(
        leakage_adata, target_col="label", patient_col="patient_id", seed=args.seed,
    )
    print(_t("=== Modulo A (dataset sintetico) ===", "=== Module A (synthetic dataset) ==="))
    print(_t(DEMO_LEAKAGE_NOTE, DEMO_LEAKAGE_NOTE_EN))
    print(leakage_result.narrative)

    tcr_adata, contigs = make_tcr_validation_dataset(seed=args.seed)
    write_vdj_csvs(contigs, out_dir / "vdj")
    marker_map = {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}
    tcr_result = run_tcr_validation(
        tcr_adata, contigs, patient_col="patient_id", compartment_col="tissue",
        celltype_col="celltype", barcode_col="barcode",
        marker_map=marker_map, reference_compartment="PBMC",
    )
    print(_t("\n=== Modulo B (dataset sintetico) ===", "\n=== Module B (synthetic dataset) ==="))
    print(tcr_result.narrative)

    out = save_report(args.out, leakage_result=leakage_result, tcr_result=tcr_result,
                      dataset_name=_t("demo sintetico", "synthetic demo"), design_result=design_result)
    print(_t(f"\n[ok] report scritto in {out}", f"\n[ok] report written to {out}"))
    print(_t(f"[ok] file VDJ di esempio scritti in {out_dir / 'vdj'}",
             f"[ok] example VDJ files written to {out_dir / 'vdj'}"))


def _language_from_argv(argv: list[str]) -> str | None:
    """Legge --lang prima di costruire il parser, perché anche gli aiuti cambiano lingua."""
    for k, a in enumerate(argv):
        if a == "--lang" and k + 1 < len(argv):
            return argv[k + 1]
        if a.startswith("--lang="):
            return a.split("=", 1)[1]
    return None


def main(argv: list[str] | None = None) -> None:
    """Punto d'ingresso del comando ``audit-sc``."""
    argv = sys.argv[1:] if argv is None else list(argv)
    lang = _language_from_argv(argv)
    if lang is not None:
        try:
            set_language(lang)
        except ValueError as e:
            sys.exit(f"errore / error: {e}")
    ap = argparse.ArgumentParser(description=__doc__ if _t("it", "en") == "it" else _DOC_EN,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lang", choices=["it", "en"], default=None,
                    help=_t("lingua dei messaggi e del report (default: it, oppure GENOMIC_AUDIT_LANG)",
                            "language of messages and report (default: it, or GENOMIC_AUDIT_LANG)"))
    sub = ap.add_subparsers(dest="command", required=True)

    p_demo = sub.add_parser("demo", help=_t("genera dati sintetici ed esegue disegno, Modulo A e Modulo B",
                                            "generate synthetic data and run design audit, Module A and Module B"))
    p_demo.add_argument("--out", default="results/demo_report.html", type=Path)
    p_demo.add_argument("--data-dir", default="data/synthetic", type=Path)
    p_demo.add_argument("--seed", type=int, default=0)
    p_demo.set_defaults(func=_cmd_demo)

    p_des = sub.add_parser("design", help=_t("audit del disegno e del confondimento (solo metadati)",
                                             "audit of design and confounding (metadata only)"))
    src = p_des.add_mutually_exclusive_group(required=True)
    src.add_argument("--meta", type=Path, help=_t("CSV/TSV dei metadati, una riga per campione/libreria",
                                                  "metadata CSV/TSV, one row per sample/library"))
    src.add_argument("--h5ad", type=Path, help=_t("AnnData: si usa solo adata.obs, ridotto ai campioni",
                                                  "AnnData: only adata.obs is used, reduced to samples"))
    p_des.add_argument("--patient-col", required=True)
    p_des.add_argument("--tissue-col", default=None)
    p_des.add_argument("--technical", action="append", default=[],
                       help=_t(f"ruolo=colonna, ruoli: {', '.join(TECHNICAL_ROLES)} (ripetibile, un ruolo una volta)",
                               f"role=column, roles: {', '.join(TECHNICAL_ROLES)} (repeatable, each role once)"))
    p_des.add_argument("--outcome-col", action="append", default=[],
                       help=_t("colonna di esito (ripetibile)", "outcome column (repeatable)"))
    p_des.add_argument("--compare", action="append", default=[],
                       help=_t("colonna:livello_a:livello_b (ripetibile; la colonna va dichiarata)",
                               "column:level_a:level_b (repeatable; the column must be declared)"))
    p_des.add_argument("--min-units", type=int, default=5)
    p_des.add_argument("--out", default="results/design_report.html", type=Path)
    p_des.set_defaults(func=_cmd_design)

    p_leak = sub.add_parser("leakage", help=_t("Modulo A: audit del leakage per paziente",
                                               "Module A: patient-level leakage audit"))
    p_leak.add_argument("--h5ad", required=True, type=Path)
    p_leak.add_argument("--target-col", required=True)
    p_leak.add_argument("--patient-col", required=True)
    p_leak.add_argument("--n-folds", type=int, default=5)
    p_leak.add_argument("--min-patients-for-model-comparison", type=int, default=8)
    p_leak.add_argument("--seed", type=int, default=0)
    p_leak.add_argument("--rapido", "--no-benchmark", dest="rapido", action="store_true",
                        help=_t("salta il confronto fra modelli: solo il classificatore di riferimento",
                                "skip the model comparison: reference classifier only"))
    p_leak.add_argument("--max-train-cells", type=int, default=20_000,
                        help=_t("limite di cellule nel training di ogni fold, con sottocampionamento "
                                "stratificato per paziente (0 = nessun limite)",
                                "limit of cells in the training set of each fold, with subsampling "
                                "stratified by patient (0 = no limit)"))
    p_leak.add_argument("--out", default="results/leakage_report.html", type=Path)
    p_leak.set_defaults(func=_cmd_leakage)

    p_path = sub.add_parser("pathways", help=_t("Modulo C (esplorativo): interazioni non lineari e pathway",
                                                "Module C (exploratory): non-linear interactions and pathways"))
    p_path.add_argument("--h5ad", required=True, type=Path)
    p_path.add_argument("--target-col", required=True)
    p_path.add_argument("--patient-col", required=True)
    p_path.add_argument("--gene-sets", nargs="+", type=Path, default=None,
                        help=_t("file GMT (anche .gz), una collezione per file (default: Hallmark, Reactome e "
                                "GO BP di MSigDB distribuiti con lo strumento)",
                                "GMT files (also .gz), one collection per file (default: MSigDB Hallmark, "
                                "Reactome and GO BP shipped with the tool)"))
    p_path.add_argument("--forza-spiegazione", "--force-explain", dest="forza_spiegazione", action="store_true",
                        help=_t("calcola geni, interazioni e pathway anche con la porta chiusa (per un controllo "
                                "positivo); il report lo dichiara",
                                "compute genes, interactions and pathways even with a closed gate (for a "
                                "positive control); the report declares it"))
    p_path.add_argument("--seed", type=int, default=0)
    p_path.add_argument("--max-train-cells", type=int, default=20_000,
                        help=_t("limite di cellule nel training di ogni fold (0 = nessun limite)",
                                "limit of cells in the training set of each fold (0 = no limit)"))
    p_path.add_argument("--min-cells-per-patient", type=int, default=None,
                        help=_t("pazienti con meno cellule sono esclusi prima del confronto (default: il minimo "
                                "ricavato dallo studio di calibrazione, vedi METODI); il report lo dichiara",
                                "patients with fewer cells are excluded before the comparison (default: the "
                                "minimum derived from the calibration study, see METHODS); the report declares it"))
    p_path.add_argument("--export-tables", action="store_true",
                        help=_t("scrive le tabelle (importanza, geni stabili, coppie, arricchimento) in CSV "
                                "nella cartella di --out",
                                "write the tables (importance, stable genes, pairs, enrichment) as CSV in the "
                                "folder of --out"))
    p_path.add_argument("--out", default="results/pathway_report.html", type=Path)
    p_path.set_defaults(func=_cmd_pathways)

    p_serve = sub.add_parser("serve", help=_t("avvia la web app locale (solo su questa macchina)",
                                              "start the local web app (this machine only)"))
    p_serve.add_argument("--port", type=int, default=8501)
    p_serve.add_argument("--no-browser", action="store_true",
                         help=_t("non aprire il browser", "do not open the browser"))
    p_serve.set_defaults(func=_cmd_serve)

    p_tcr = sub.add_parser("tcr", help=_t("Modulo B: verifica dell'annotazione via TCR",
                                          "Module B: annotation check via TCR"))
    p_tcr.add_argument("--h5ad", required=True, type=Path)
    p_tcr.add_argument("--vdj-manifest", default=None, type=Path,
                       help=_t("CSV con colonne path,patient,compartment[,library]; percorsi relativi al manifest",
                               "CSV with columns path,patient,compartment[,library]; paths relative to the manifest"))
    p_tcr.add_argument("--clone-col", default=None,
                       help=_t("in alternativa a --vdj-manifest: colonna di adata.obs con il clone già definito "
                               "(es. clone_id di scirpy); un clone è inteso entro paziente",
                               "alternative to --vdj-manifest: adata.obs column with an already defined clone "
                               "(e.g. scirpy's clone_id); a clone is understood within patient"))
    p_tcr.add_argument("--patient-col", required=True)
    p_tcr.add_argument("--compartment-col", required=True)
    p_tcr.add_argument("--celltype-col", required=True)
    p_tcr.add_argument("--barcode-col", default=None,
                       help=_t("colonna dei barcode (richiesta con --vdj-manifest)",
                               "barcode column (required with --vdj-manifest)"))
    p_tcr.add_argument("--library-col", default=None,
                       help=_t("colonna libreria di adata.obs, obbligatoria se il manifest ha la colonna library",
                               "library column of adata.obs, required if the manifest has a library column"))
    p_tcr.add_argument("--marker-map", type=Path, default=None,
                       help=_t("JSON {\"etichetta\": [\"gene1\", \"gene2\"]}, opzionale",
                               "JSON {\"label\": [\"gene1\", \"gene2\"]}, optional"))
    p_tcr.add_argument("--gene-col", default=None,
                       help=_t("colonna di adata.var con i nomi dei geni della mappa dei marcatori "
                               "(default: adata.var_names)",
                               "adata.var column with the gene names of the marker map (default: adata.var_names)"))
    p_tcr.add_argument("--reference-compartment", default=None,
                       help=_t("richiesto insieme a --marker-map per il tasso d'errore per compartimento",
                               "required with --marker-map for the error rate per compartment"))
    p_tcr.add_argument("--convention", choices=["both", "cell", "clone"], default="both",
                       help=_t("definizione del tasso d'errore: 'cell' (per cellula, etichette fuori "
                               "mappa escluse), 'clone' (per clone-compartimento, etichette fuori mappa "
                               "contate come errore) o 'both' (default: entrambe affiancate)",
                               "definition of the error rate: 'cell' (per cell, labels outside the map "
                               "excluded), 'clone' (per clone-compartment, labels outside the map counted as "
                               "errors) or 'both' (default: both side by side)"))
    p_tcr.add_argument("--clone-error-labels", default=None,
                       help=_t("convenzione 'clone': etichette fuori mappa ammesse e contate come errore, "
                               "separate da virgola (default: tutte, anche mieloidi e B; la tesi usa NK)",
                               "'clone' convention: allowed labels outside the map, counted as errors, "
                               "comma-separated (default: all, including myeloid and B; the thesis uses NK)"))
    p_tcr.add_argument("--clone-marker-priority", default=None,
                       help=_t("convenzione 'clone': ordine di positività esclusiva, es. CD8T,CD4T "
                               "(default: positività non esclusiva)",
                               "'clone' convention: order of exclusive positivity, e.g. CD8T,CD4T "
                               "(default: non-exclusive positivity)"))
    p_tcr.add_argument("--tie-rule", choices=["exclude", "error", "correct"], default="exclude",
                       help=_t("convenzione 'clone': unità con l'etichetta di maggioranza in pareggio "
                               "escluse (default, come la tesi) oppure, come sensibilità, contate come "
                               "errore o come corrette",
                               "'clone' convention: units with a tied majority label are excluded (default, as "
                               "in the thesis) or, as sensitivity, counted as errors or as correct"))
    p_tcr.add_argument("--compartment-order", default=None,
                       help=_t("ordine dei compartimenti nelle differenze appaiate A - B, es. "
                               "Tumor,Adjacent_normal (default: alfabetico)",
                               "order of compartments in the paired differences A - B, e.g. "
                               "Tumor,Adjacent_normal (default: alphabetical)"))
    p_tcr.add_argument("--export-flags", action="store_true",
                       help=_t("scrive <nome>_audited.h5ad (copia con i flag), <nome>_audit_flags.csv e "
                               "<nome>_audit_clones.csv (unità per clone) nella cartella di --out; richiede "
                               "--marker-map",
                               "write <name>_audited.h5ad (copy with flags), <name>_audit_flags.csv and "
                               "<name>_audit_clones.csv (per-clone units) in the folder of --out; requires "
                               "--marker-map"))
    p_tcr.add_argument("--sperimentale-cd8", default=None, metavar=_t("COMPARTIMENTO", "COMPARTMENT"),
                       help=_t("SPERIMENTALE: intervalli della frazione di CD8 per paziente nel compartimento "
                               "indicato, solo stampati qui (non nel report); richiede --marker-map",
                               "EXPERIMENTAL: intervals of the CD8 fraction per patient in the given compartment, "
                               "only printed here (not in the report); requires --marker-map"))
    p_tcr.add_argument("--cd4-label", default="CD4T",
                       help=_t("etichetta CD4 per --sperimentale-cd8", "CD4 label for --sperimentale-cd8"))
    p_tcr.add_argument("--cd8-label", default="CD8T",
                       help=_t("etichetta CD8 per --sperimentale-cd8", "CD8 label for --sperimentale-cd8"))
    p_tcr.add_argument("--n-boot", type=int, default=2000,
                       help=_t("repliche bootstrap di --sperimentale-cd8", "bootstrap replicates of --sperimentale-cd8"))
    p_tcr.add_argument("--seed", type=int, default=0,
                       help=_t("seme di --sperimentale-cd8", "seed of --sperimentale-cd8"))
    p_tcr.add_argument("--out", default="results/tcr_report.html", type=Path)
    p_tcr.set_defaults(func=_cmd_tcr)

    args = ap.parse_args(argv)
    try:
        args.func(args)
    except (InputError, ValueError, FileNotFoundError, KeyError, ImportError) as e:
        msg = e.args[0] if isinstance(e, KeyError) and e.args else e
        sys.exit(_t(f"errore: {msg}", f"error: {msg}"))


if __name__ == "__main__":
    main()
