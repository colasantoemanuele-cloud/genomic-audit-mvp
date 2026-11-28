# Mappe etichette → CD4T/CD8T per i dataset C2 con TCR (scritte 2026-11-16 20:24:16, prima di eseguire il Modulo B; solo dai nomi)

Regola (criteri/C2b_dataset_TCR_GEO.md): MAIT, γδ, NKT, ciclanti/proliferanti, misti, non assegnati → esclusi.

GSE139555 (colonna ident, tcell_metadata): 4.1-Trm, 4.2-RPL32, 4.3-TCF7, 4.4-FOS, 4.5-IL6ST, 4.6a-Treg,
4.6b-Treg → CD4T; 8.1-Teff, 8.2-Tem, 8.3a-Trm, 8.3b-Trm, 8.3c-Trm, 8.4-Chrom, 8.6-KLRB1 → CD8T;
8.5-Mitosis (ciclanti), 3.1-MT (nessuna linea nel nome), NA → esclusi. Riferimento NAT, giudicato Tumor.

GSE176021 (CellType, CD3_annotations): CD4-Th(1), CD4-Th(2), CD4-Th(3), CD4-Tfh(1), CD4-Tfh(2),
CD4-Treg → CD4T; CD8-Effector(1), CD8-Effector(2), CD8-Effector(3), CD8-TRM(1), CD8-TRM(2), CD8-MHCII
→ CD8T; CD8-Proliferating (ciclanti), MAIT, Stem-like memory (linea non nel nome) → esclusi.
Riferimento normal, giudicato tumor (mettumor escluso: metastasi, compartimento diverso).

ca140407 (CELLxGENE, cell_type): CD4-positive, alpha-beta memory T cell; naive thymus-derived
CD4-positive, alpha-beta T cell; CD4-positive, CD25-positive, alpha-beta regulatory T cell;
CD4-positive, alpha-beta T cell → CD4T; CD8-positive, alpha-beta T cell; naive thymus-derived
CD8-positive, alpha-beta T cell → CD8T; effector T cell, mucosal-associated invariant T cell, unknown
→ esclusi. Clone: clone_id di scirpy già in obs (--clone-col). Riferimento blood; giudicati stomach e
lymph node.
