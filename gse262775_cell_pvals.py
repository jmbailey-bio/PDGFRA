import os, gzip, math
from pathlib import Path
from scipy.stats import mannwhitneyu

scratch = str(Path(__file__).resolve().parent / ".cache" / "gse262775")

samples = [
    ("Vehicle",     "GSM8178740_JE_014_Vehicle"),
    ("Vehicle",     "GSM8178733_JE_003_Vehicle"),
    ("Avapritinib", "GSM8178743_JE_017_Avapritinib"),
    ("Avapritinib", "GSM8178753_JE_028_Avapritinib"),
    ("Trametinib",  "GSM8178739_JE_013_Trametinib"),
    ("Dinaciclib",  "GSM8178735_JE_008_Dinaciclib"),
    ("Dinaciclib",  "GSM8178751_JE_026_Dinaciclib"),
    ("Venetoclax",  "GSM8178750_JE_025_Venetoclax"),
    ("Venetoclax",  "GSM8178752_JE_027_Venetoclax"),
]

sym_to_idx = {}
with gzip.open(os.path.join(scratch, "GSM8178743_JE_017_Avapritinib_features.tsv.gz"), "rt") as f:
    for i, line in enumerate(f, start=1):
        parts = line.rstrip("\n").split("\t")
        sym_to_idx[parts[1] if len(parts) > 1 else parts[0]] = i

genes = ["PDGFRA","KIT","EGFR","MCL1","BCL2L1","ETV1","STAT3","CA12","SHMT2","PMAIP1","BBC3","GSDME","MKI67","AURKA"]
idx_to_g = {sym_to_idx[g]: g for g in genes}
pdg_row = sym_to_idx["PDGFRA"]

arm_cells = {a: {g: [] for g in genes} for a in ("Vehicle","Avapritinib","Trametinib","Dinaciclib","Venetoclax")}

for arm, prefix in samples:
    mp = os.path.join(scratch, f"{prefix}_matrix.mtx.gz")
    cell_umi = {}
    pos_cells = set()
    g_counts = {}
    with gzip.open(mp, "rt") as f:
        for line in f:
            if line.startswith("%"): continue
            break
        for line in f:
            r, c, v = line.split()
            ri, ci, vi = int(r), int(c), int(v)
            cell_umi[ci] = cell_umi.get(ci, 0) + vi
            if ri == pdg_row and vi > 0:
                pos_cells.add(ci)
            if ri in idx_to_g:
                g = idx_to_g[ri]
                g_counts[(g, ci)] = vi
    valid_pos = [c for c in pos_cells if cell_umi.get(c, 0) >= 500]
    for g in genes:
        arm_cells[arm][g].extend(math.log1p(g_counts.get((g, c), 0) * 1e4 / cell_umi[c]) for c in valid_pos)

print("PDGFRA+ cell counts per arm:", {a: len(arm_cells[a]["PDGFRA"]) for a in arm_cells})
def bh(pvals):
    m = len(pvals)
    idx = sorted(range(m), key=lambda i: pvals[i])
    q = [1.0]*m; prev = 1.0
    for rev, i in enumerate(reversed(idx)):
        val = min(prev, pvals[i]*m/(m-rev))
        q[i] = val; prev = val
    return q

print("\n=== GSE262775 PDGFRA+ SINGLE-CELL WILCOXON BH-FDR q-VALUES vs VEHICLE ===")
for arm in ("Avapritinib","Trametinib","Dinaciclib","Venetoclax"):
    ps = [mannwhitneyu(arm_cells[arm][g], arm_cells["Vehicle"][g], alternative="two-sided").pvalue for g in genes]
    qs = bh(ps)
    hits = [f"{g}(q={qs[i]:.2g})" for i, g in enumerate(genes) if qs[i] < 0.05]
    print(f"  {arm:11s}: " + ", ".join(hits))
