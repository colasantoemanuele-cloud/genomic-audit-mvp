"""Figure dell'articolo, tutte dai file di risultati (nessun numero scritto a mano).

Fig. 1  calibrazione dei Moduli A, B, C (risultati/C1/*.csv)          → figure/fig1_calibrazione.png
Fig. 2  divario del Modulo A sui dataset pubblici (risultati/C2/tabella.csv) → figure/fig2_divario_C2.png
Fig. 3  Modulo B contro le proteine (risultati/B1/proteine.json)       → figure/fig3_B1_proteine.png
Fig. 4  Modulo C: porta per tipo cellulare e controllo positivo (risultati/B2) → figure/fig4_moduloC.png
"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R = Path("risultati")
F = Path("figure")
F.mkdir(exist_ok=True)


def fig1():
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    spec = {"A": ("eff", "Modulo A: divario > 0,05", {0.0: "nessuna impronta", 1.0: "impronta 1,0", 2.5: "impronta 2,5"}),
            "B": ("eff", "Modulo B: IC dell'eccesso > 0", {0.0: "nessun errore iniettato", 0.1: "eccesso 0,10", 0.35: "eccesso 0,35"}),
            "C": ("eff", "Modulo C: porta aperta", None)}
    for ax, (mod, (col, title, labels)) in zip(axes, spec.items()):
        f = R / "C1" / f"{mod}.csv"
        if not f.exists():
            ax.set_title(title + " (mancante)")
            continue
        d = pd.read_csv(f)
        d = d[d.ok.astype(bool)]
        if mod == "C":
            d["serie"] = d["mode"] + " " + d["eff"].astype(str)
            # conferma del minimo di cellule (C1b, semi nuovi, 50 repliche): solo il nullo
            for g in sorted((R / "C1").glob("C1b_conferma_*.csv")):
                e = pd.read_csv(g)
                e = e[e.ok.astype(bool) & (e.eff == 0)]
                e["serie"] = "nullo, conferma C1b"
                d = pd.concat([d, e])
        else:
            d["serie"] = d[col].map(labels)
        t = d.groupby(["serie", "cells", "n"])["flag"].mean().reset_index()
        for (s, c), sub in t.groupby(["serie", "cells"]):
            dens = ("3-10 cell./clone" if c == 50 else "3-30 cell./clone") if mod == "B" else f"{c} cell./paz."
            ax.plot(sub.n, sub.flag, marker="o", ls="-" if c == 200 else "--", label=f"{s}, {dens}")
        ax.axhline(0.10 if mod == "C" else 0.05, color="grey", ls=":", lw=0.8)
        ax.set(title=title, xlabel="pazienti", ylabel="frequenza", ylim=(-0.02, 1.02), xticks=[3, 5, 8, 12, 20])
        ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(F / "fig1_calibrazione.png", dpi=200, bbox_inches="tight")


def fig2():
    f = R / "C2" / "tabella.csv"
    if not f.exists():
        return
    t = pd.read_csv(f)
    t = t[t.A_divario.notna()].sort_values("A_divario")
    fig, ax = plt.subplots(figsize=(7, 0.28 * len(t) + 1.2))
    lab = [(x if isinstance(x, str) and x else d)[:55] for x, d in zip(t.titolo.fillna(""), t.dataset)]
    ax.barh(range(len(t)), t.A_divario, color=np.where(t.A_divario > 0.05, "#d95f02", "#7570b3"))
    ax.set_yticks(range(len(t)), lab, fontsize=6)
    ax.axvline(0.05, color="grey", ls=":")
    ax.set_xlabel("divario macro-F1 (split casuale − split per paziente)")
    ax.set_title(f"Modulo A su {len(t)} dataset: mediana {t.A_divario.median():+.3f}")
    fig.tight_layout()
    fig.savefig(F / "fig2_divario_C2.png", dpi=200)


def fig3():
    f = R / "B1" / "proteine.json"
    if not f.exists():
        return
    j = json.loads(f.read_text())
    p1, p1b = j["P1"], j["P1b"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    axes[0].bar(["segnalate,\nconfermate", "segnalate,\nnon conf.", "non segnalate,\ncoerenti"],
                [p1["segnalate_confermate_dalla_proteina"],
                 p1["segnalate_con_identita_proteica_del_clone"] - p1["segnalate_confermate_dalla_proteina"],
                 round(p1["non_segnalate_con_identita_proteica"] * (p1["non_segnalate_etichetta_uguale_proteina_del_clone"] or 0))],
                color=["#1b9e77", "#d95f02", "#7570b3"])
    for b in axes[0].patches:
        axes[0].text(b.get_x() + b.get_width() / 2, b.get_height(), int(b.get_height()), ha="center", va="bottom")
    axes[0].set_title(f"Colon (riferimento: sangue): {p1['cellule_colon_giudicate']} cellule giudicate,\n"
                      f"{p1['cloni_segnalati_valutabili']} cloni segnalati", fontsize=9)
    tab = pd.DataFrame(p1b["tabella"]).fillna(0)
    axes[1].imshow(tab.values, cmap="Greens")
    for (i, k), v in np.ndenumerate(tab.values):
        axes[1].text(k, i, int(v), ha="center", va="center", color="white" if v > tab.values.max() / 2 else "black")
    axes[1].set_xticks(range(tab.shape[1]), [f"proteina {c}" for c in tab.columns])
    axes[1].set_yticks(range(tab.shape[0]), [f"trascritti {c}" for c in tab.index])
    axes[1].set_title(f"Identità del clone nel sangue: accordo {p1b['accordo']:.0%} su {p1b['cloni_con_entrambe']} cloni",
                      fontsize=9)
    fig.tight_layout()
    fig.savefig(F / "fig3_B1_proteine.png", dpi=200)


def fig4():
    rows = []
    for s in sorted((R / "B2").rglob("sintesi.json")):
        if "forzata" in str(s):  # stessa porta dell'analisi non forzata
            continue
        j = json.loads(s.read_text())
        if "gate" in j:
            rows.append({"analisi": str(s.parent.relative_to(R / "B2")), "lr": j["gate"]["lr_mean"],
                         "nl": j["gate"]["nl_mean"], "open": j["gate"]["open"], "n": j["n_patients"]})
    if not rows:
        return
    t = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(8, 0.45 * len(t) + 1.5))
    y = np.arange(len(t))
    ax.scatter(t.lr, y, label="regressione logistica", color="#7570b3")
    ax.scatter(t.nl, y, label="LightGBM", color="#d95f02", marker="s")
    for i, r in t.iterrows():
        ax.plot([r.lr, r.nl], [i, i], color="#bbb", zorder=0)
        ax.text(1.005, i, "porta aperta" if r.open else "porta chiusa", fontsize=7, va="center",
                transform=ax.get_yaxis_transform())
    ax.set_yticks(y, [f"{a} ({n} paz.)" for a, n in zip(t.analisi, t.n)], fontsize=7)
    ax.set_xlabel("macro-F1 media, un paziente fuori alla volta")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(F / "fig4_moduloC.png", dpi=200)


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4):
        f()
    print(sorted(p.name for p in F.glob("*.png")))
