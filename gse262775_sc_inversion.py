import os, gzip, math, csv, urllib.request
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
scratch = str(BASE_DIR / ".cache" / "gse262775")
os.makedirs(scratch, exist_ok=True)

# Strictly matched JE batch samples across Vehicle, Avapritinib, Trametinib (MEKi), Dinaciclib (CDKi), Napabucasin (STAT3i), Venetoclax (BCL2i)
samples = [
    ("Veh_JE014", "Vehicle",     "GSM8178740", "GSM8178740_JE_014_Vehicle"),
    ("Veh_JE003", "Vehicle",     "GSM8178733", "GSM8178733_JE_003_Vehicle"),
    ("Ava_JE017", "Avapritinib", "GSM8178743", "GSM8178743_JE_017_Avapritinib"),
    ("Ava_JE028", "Avapritinib", "GSM8178753", "GSM8178753_JE_028_Avapritinib"),
    ("Tra_JE013", "Trametinib",  "GSM8178739", "GSM8178739_JE_013_Trametinib"),
    ("Din_JE008", "Dinaciclib",  "GSM8178735", "GSM8178735_JE_008_Dinaciclib"),
    ("Din_JE026", "Dinaciclib",  "GSM8178751", "GSM8178751_JE_026_Dinaciclib"),
    ("Nap_JE015", "Napabucasin", "GSM8178741", "GSM8178741_JE_015_Napabucasin"),
    ("Ven_JE025", "Venetoclax",  "GSM8178750", "GSM8178750_JE_025_Venetoclax"),
    ("Ven_JE027", "Venetoclax",  "GSM8178752", "GSM8178752_JE_027_Venetoclax"),
]

def fetch(gsm, fname):
    p = os.path.join(scratch, fname)
    if not os.path.exists(p):
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8178nnn/{gsm}/suppl/{fname}"
        urllib.request.urlretrieve(url, p)
    return p

feat_path = fetch("GSM8178743", "GSM8178743_JE_017_Avapritinib_features.tsv.gz")
idx_to_sym = {}
sym_to_idx = {}
with gzip.open(feat_path, "rt") as f:
    for i, line in enumerate(f, start=1):
        parts = line.rstrip("\n").split("\t")
        sym = parts[1] if len(parts) > 1 else parts[0]
        idx_to_sym[i] = sym
        sym_to_idx[sym] = i

panel = [
    "PDGFRA","KIT","EGFR","MET","ARAF","MAPK1","MAPK3","RGL2","SPRY2",
    "CA12","VEGFA","NDRG1","BCL2L1","MCL1","BCL2","PMAIP1","BAX","BAK1","BBC3","GSDME","GSDMD",
    "MED8","CDK7","ETV1","PIK3CA","STAT3","AURKA","MKI67","SHMT2"
]
panel_idx = {sym_to_idx[g]: g for g in panel if g in sym_to_idx}
pdgfra_row = sym_to_idx["PDGFRA"]

# Pass 1 per sample: compute cell total UMIs, PDGFRA+ cells, and panel counts per cell -> split into ALL vs PDGFRA+ subpopulation!
arm_all = {}
arm_pos = {}
sample_stats = []

for sname, arm, gsm, prefix in samples:
    mp = fetch(gsm, f"{prefix}_matrix.mtx.gz")
    cell_umi = {}
    pdg_pos_cells = set()
    # Store panel entries temporarily: list of (gene_sym, cell_id, val)
    panel_entries = []
    with gzip.open(mp, "rt") as f:
        for line in f:
            if line.startswith("%"):
                continue
            dims = line.split()
            n_cells = int(dims[1])
            break
        for line in f:
            r, c, v = line.split()
            ri, ci, vi = int(r), int(c), int(v)
            cell_umi[ci] = cell_umi.get(ci, 0) + vi
            if ri == pdgfra_row and vi > 0:
                pdg_pos_cells.add(ci)
            if ri in panel_idx:
                panel_entries.append((panel_idx[ri], ci, vi))
    # Filter real cells (>=500 UMIs)
    valid_cells = {c for c, u in cell_umi.items() if u >= 500}
    pos_cells = pdg_pos_cells & valid_cells
    tot_all = sum(cell_umi[c] for c in valid_cells)
    tot_pos = sum(cell_umi[c] for c in pos_cells)
    s_all, s_pos = {}, {}
    for sym, ci, vi in panel_entries:
        if ci in valid_cells:
            s_all[sym] = s_all.get(sym, 0) + vi
            if ci in pos_cells:
                s_pos[sym] = s_pos.get(sym, 0) + vi
    cpm_all = {g: (s_all.get(g,0)*1e6/tot_all if tot_all else 0.0) for g in panel}
    cpm_pos = {g: (s_pos.get(g,0)*1e6/tot_pos if tot_pos else 0.0) for g in panel}
    arm_all.setdefault(arm, []).append(cpm_all)
    arm_pos.setdefault(arm, []).append(cpm_pos)
    frac = 100.0 * len(pos_cells) / len(valid_cells) if valid_cells else 0.0
    sample_stats.append((sname, arm, len(valid_cells), len(pos_cells), frac, cpm_all["PDGFRA"], cpm_pos["CA12"], cpm_pos["BCL2L1"]))
    print(f"  {sname:10s} ({arm:11s}) | valid={len(valid_cells):5d} | PDGFRA+={len(pos_cells):4d} ({frac:4.1f}%) | PDGFRA_all={cpm_all['PDGFRA']:5.1f} | CA12_pos={cpm_pos['CA12']:5.1f}")

def mean_arm(d, arm, g):
    vals = [x[g] for x in d[arm]]
    return sum(vals) / len(vals)

arms_order = ["Avapritinib", "Trametinib", "Dinaciclib", "Napabucasin", "Venetoclax"]
print("\n=== MATCHED JE-BATCH SINGLE-CELL PDGFRA+ SUBPOPULATION LOG2FC vs VEHICLE ===")
hdr = f"{'Gene':9s} | {'Veh_CPM':7s} | " + " | ".join(f"{a[:7]:>7s}" for a in arms_order)
print(hdr)
print("-" * len(hdr))
rows = []
ava_vec = {}
arm_vecs = {a: {} for a in arms_order}
for g in panel:
    v = mean_arm(arm_pos, "Vehicle", g)
    fcs = {}
    for a in arms_order:
        m = mean_arm(arm_pos, a, g)
        fcs[a] = math.log2((m + 1.0) / (v + 1.0))
        arm_vecs[a][g] = fcs[a]
    ava_vec[g] = fcs["Avapritinib"]
    print(f"{g:9s} | {v:7.1f} | " + " | ".join(f"{fcs[a]:+7.2f}" for a in arms_order))
    row = {"gene": g, "veh_pdgfra_pos_cpm": round(v, 2)}
    for a in arms_order:
        row[f"{a.lower()}_l2fc"] = round(fcs[a], 3)
    rows.append(row)

# Compute Avapritinib-Escape Inversion Score across the 11 Avapritinib escape/block genes
escape_genes = ["CA12","KIT","EGFR","MET","ARAF","MAPK1","MAPK3","RGL2","SPRY2","PMAIP1","BAX"]
print("\n=== AVAPRITINIB ESCAPE-PROGRAM INVERSION SCORE (PDGFRA+ CELLS, 11 ESCAPE GENES) ===")
def pearson(xs, ys):
    mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
    num = sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    den = math.sqrt(sum((x-mx)**2 for x in xs)*sum((y-my)**2 for y in ys))
    return num/den if den else 0.0

ava_es = [ava_vec[g] for g in escape_genes]
for a in arms_order[1:]:
    vec = [arm_vecs[a][g] for g in escape_genes]
    r = pearson(ava_es, vec)
    # Count genes moved in OPPOSITE direction to Avapritinib (|Ava L2FC| > 0.25)
    inv_cnt = sum(1 for g in escape_genes if abs(ava_vec[g]) > 0.2 and (ava_vec[g] * arm_vecs[a][g] < 0))
    tot_sig = sum(1 for g in escape_genes if abs(ava_vec[g]) > 0.2)
    print(f"  {a:12s} | r_vs_Avapritinib_escape = {r:+.3f} (negative = INVERTS escape!) | opposite_dir = {inv_cnt}/{tot_sig}")

out_csv = str(BASE_DIR / "gse262775_inversion_results.csv")
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("\nSaved:", out_csv)
