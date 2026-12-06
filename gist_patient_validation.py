import os, gzip, urllib.request, statistics, re
from pathlib import Path

scratch = str(Path(__file__).resolve().parent / ".cache" / "gist")
os.makedirs(scratch, exist_ok=True)

mat_path = os.path.join(scratch, "GSE136755_series_matrix.txt.gz")
if not os.path.exists(mat_path):
    urllib.request.urlretrieve("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136755/matrix/GSE136755_series_matrix.txt.gz", mat_path)

# Parse sample metadata and platform ID
gpl_id = None
sample_ids = []
char_rows = []
expr_header = None
probe_vals = {}

with gzip.open(mat_path, "rt", errors="ignore") as f:
    in_table = False
    for line in f:
        if line.startswith("!Series_platform_id"):
            gpl_id = line.split("\t")[1].strip().strip('"')
        elif line.startswith("!Sample_geo_accession"):
            sample_ids = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1") or line.startswith("!Sample_title"):
            char_rows.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            in_table = True
            expr_header = [x.strip().strip('"') for x in next(f).rstrip("\n").split("\t")]
            continue
        elif line.startswith("!series_matrix_table_end"):
            break
        elif in_table:
            parts = line.rstrip("\n").split("\t")
            pid = parts[0].strip('"')
            vals = []
            for v in parts[1:]:
                try:
                    vals.append(float(v))
                except:
                    vals.append(float("nan"))
            probe_vals[pid] = vals

print(f"GSE136755: Platform={gpl_id} | Samples={len(sample_ids)} | Probes={len(probe_vals)}")
for i, row in enumerate(char_rows):
    uniq = sorted(set(row))
    print(f"  Meta row {i}: sample values = {uniq[:8]}")

# Classify samples by genotype (PDGFRA vs KIT vs WT)
pdgfra_idx, kit_idx, wt_idx = [], [], []
for j in range(len(sample_ids)):
    mtype = char_rows[8][j].split(":", 1)[1].strip().upper()
    msite = char_rows[9][j].split(":", 1)[1].strip()
    if mtype == "PDGFRA":
        pdgfra_idx.append(j)
    elif mtype == "KIT":
        kit_idx.append(j)
    else:
        wt_idx.append(j)
print(f"Genotype counts: PDGFRA={len(pdgfra_idx)}, KIT={len(kit_idx)}, Other/WT={len(wt_idx)}")

# Download GPL annotation to map probe IDs -> gene symbols
gpl_path = os.path.join(scratch, f"{gpl_id}.annot.txt")
if not os.path.exists(gpl_path):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=data"
    urllib.request.urlretrieve(url, gpl_path)

target_genes = ["PDGFRA","KIT","ETV1","BCL2L1","MCL1","BCL2","MED8","CDK7","AURKA","PIK3CA","ARAF","CA12","SHMT2","SPRY2","MAPK1","MAPK3","EGFR","MET"]
target_set = set(target_genes)
gene_to_probes = {}
with open(gpl_path, errors="ignore") as f:
    in_tbl = False
    sym_col = None
    for line in f:
        if line.startswith("!platform_table_begin"):
            in_tbl = True
            hdr = line_hdr = next(f).rstrip("\n").split("\t")
            for idx_c, cname in enumerate(hdr):
                if cname.upper() in ("GENE_SYMBOL", "SYMBOL", "GENE SYMBOL"):
                    sym_col = idx_c
                    break
            print("GPL columns:", hdr[:12], "| sym_col:", sym_col)
            continue
        elif line.startswith("!platform_table_end"):
            break
        elif in_tbl and sym_col is not None:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > sym_col:
                sym = parts[sym_col].strip()
                if sym in target_set:
                    gene_to_probes.setdefault(sym, []).append(parts[0].strip())

# Compute expression percentiles (rank across all expressed probes in PDGFRA-mutant GIST) and medians!
all_pdg_medians = []
for pid, vals in probe_vals.items():
    sub = [vals[j] for j in pdgfra_idx if j < len(vals) and vals[j] == vals[j]]
    if sub:
        all_pdg_medians.append(statistics.median(sub))
all_pdg_medians.sort()

def pct_rank(val):
    import bisect
    pos = bisect.bisect_left(all_pdg_medians, val)
    return 100.0 * pos / len(all_pdg_medians) if all_pdg_medians else 0.0

print(f"\n=== HUMAN PRIMARY GIST PATIENT TUMORS (GSE136755, N={len(sample_ids)}: PDGFRA={len(pdgfra_idx)}, KIT={len(kit_idx)}) ===")
print(f"{'Gene':8s} | {'Probes':6s} | {'PDGFRA-mut Med':14s} | {'PctRank(PDGFRA)':15s} | {'KIT-mut Med':11s} | {'Diff(P-K)':9s}")
for g in target_genes:
    probes = [p for p in gene_to_probes.get(g, []) if p in probe_vals]
    if not probes:
        print(f"{g:8s} | 0      | n/a")
        continue
    # Pick highest-expressed probe (standard microarray practice)
    best_p = max(probes, key=lambda p: statistics.median([probe_vals[p][j] for j in (pdgfra_idx or list(range(len(sample_ids)))) if probe_vals[p][j]==probe_vals[p][j]]))
    vals = probe_vals[best_p]
    p_vals = [vals[j] for j in pdgfra_idx if vals[j] == vals[j]]
    k_vals = [vals[j] for j in kit_idx if vals[j] == vals[j]]
    pm = statistics.median(p_vals) if p_vals else float("nan")
    km = statistics.median(k_vals) if k_vals else float("nan")
    pr = pct_rank(pm) if p_vals else float("nan")
    print(f"{g:8s} | {len(probes):6d} | {pm:14.2f} | {pr:14.1f}% | {km:11.2f} | {pm-km:+9.2f}")
