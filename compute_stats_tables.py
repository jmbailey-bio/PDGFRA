import os, csv, gzip, tarfile, math, statistics
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent

# 1. Print exact GIST/AML FAERS 95% CIs & IC025 from faers_stratified_results.csv
print("=== EXACT GIST & AML FAERS 95% CIs & IC025 ===")
with open(BASE_DIR / "faers_stratified_results.csv") as f:
    for r in csv.DictReader(f):
        if r["cohort"] in ("GIST", "AML"):
            print(f"  {r['cohort']:4s} | {r['drug']:12s} | {r['ae']:16s} | a={r['a']:4s}/{r['n_drug']:5s} ({r['pct']:5s}%) | ROR={r['ror']} ({r['ci_lo']}-{r['ci_hi']}) | IC025={r['ic025']}")

# 2. Exact Mann-Whitney U + Benjamini-Hochberg FDR on GSE156680 (n=12 vs n=12 human GIST 24h RNA-seq!)
scratch = str(BASE_DIR / ".cache" / "gist")
tar_p = os.path.join(scratch, "GSE156680_RAW.tar")
mat_p = os.path.join(scratch, "GSE156680_series_matrix.txt.gz")

gsms, titles = [], []
with gzip.open(mat_p, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
gsm_to_title = dict(zip(gsms, titles))

ensg_map = {
    "ENSG00000134853":"PDGFRA","ENSG00000157404":"KIT","ENSG00000006468":"ETV1",
    "ENSG00000171552":"BCL2L1","ENSG00000143384":"MCL1","ENSG00000171791":"BCL2",
    "ENSG00000141682":"PMAIP1","ENSG00000105327":"BBC3","ENSG00000087088":"BAX",
    "ENSG00000030110":"BAK1","ENSG00000105928":"GSDME","ENSG00000104518":"GSDMD",
    "ENSG00000159479":"MED8","ENSG00000134058":"CDK7","ENSG00000087586":"AURKA",
    "ENSG00000148773":"MKI67","ENSG00000136158":"SPRY2","ENSG00000139318":"DUSP6",
    "ENSG00000074410":"CA12","ENSG00000182199":"SHMT2","ENSG00000146648":"EGFR",
    "ENSG00000105976":"MET","ENSG00000078061":"ARAF","ENSG00000121879":"PIK3CA",
    "ENSG00000168610":"STAT3"
}
order = ["PDGFRA","KIT","ETV1","BCL2L1","MCL1","BCL2","PMAIP1","BBC3","BAX","BAK1","GSDME","GSDMD","MED8","CDK7","AURKA","MKI67","SPRY2","DUSP6","CA12","SHMT2","EGFR","MET","ARAF","PIK3CA","STAT3"]

arm_cpms = {"DMSO": [], "Tram": [], "Combo": []}
with tarfile.open(tar_p, "r") as tf:
    for m in tf.getmembers():
        if not m.name.endswith(".gz"): continue
        tl = gsm_to_title.get(m.name.split("_")[0], "").lower()
        if "24h" not in tl: continue
        if "dmso" in tl: arm = "DMSO"
        elif "gsk" in tl: arm = "Tram"
        elif "combo" in tl: arm = "Combo"
        else: continue
        counts, tot = {}, 0.0
        with gzip.open(tf.extractfile(m), "rt", errors="ignore") as gz:
            for line in gz:
                parts = line.strip().split()
                if len(parts) < 2: continue
                gid = parts[0].strip('"').split(",")[0].split(".")[0]
                try: c = float(parts[-1])
                except: continue
                tot += c
                if gid in ensg_map:
                    counts[ensg_map[gid]] = counts.get(ensg_map[gid], 0.0) + c
        arm_cpms[arm].append({g: counts.get(g, 0.0)*1e6/tot for g in order})

def mwu_p(x, y):
    n1, n2 = len(x), len(y)
    comb = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    # tie-adjusted ranks
    ranks = [0.0]*len(comb)
    i = 0
    while i < len(comb):
        j = i
        while j+1 < len(comb) and comb[j+1][0] == comb[i][0]:
            j += 1
        avg_r = 0.5*(i + j) + 1.0
        for k in range(i, j+1): ranks[k] = avg_r
        i = j + 1
    r1 = sum(ranks[k] for k in range(len(comb)) if comb[k][1] == 0)
    u1 = r1 - n1*(n1+1)/2.0
    mu = n1*n2/2.0
    sd = math.sqrt(n1*n2*(n1+n2+1)/12.0)
    z = max(0.0, abs(u1 - mu) - 0.5) / sd if sd else 0.0
    return math.erfc(z / math.sqrt(2.0))

def bh_fdr(pvals):
    m = len(pvals)
    idx = sorted(range(m), key=lambda i: pvals[i])
    q = [1.0]*m
    prev = 1.0
    for rank_rev, i in enumerate(reversed(idx)):
        rank = m - rank_rev
        val = min(prev, pvals[i] * m / rank)
        q[i] = val
        prev = val
    return q

print("\n=== GSE156680 HUMAN GIST CELL LINES (n=12 vs n=12) EXACT MWU p & BH-FDR q ===")
p_tram = [mwu_p([x[g] for x in arm_cpms["Tram"]], [x[g] for x in arm_cpms["DMSO"]]) for g in order]
q_tram = bh_fdr(p_tram)
p_cmb  = [mwu_p([x[g] for x in arm_cpms["Combo"]], [x[g] for x in arm_cpms["DMSO"]]) for g in order]
q_cmb  = bh_fdr(p_cmb)
for i, g in enumerate(order):
    dm = statistics.mean([x[g] for x in arm_cpms["DMSO"]])
    tm = statistics.mean([x[g] for x in arm_cpms["Tram"]])
    cm = statistics.mean([x[g] for x in arm_cpms["Combo"]])
    tfc = math.log2((tm+1)/(dm+1))
    cfc = math.log2((cm+1)/(dm+1))
    if g in ("PDGFRA","KIT","ETV1","BCL2L1","MCL1","BCL2","PMAIP1","BBC3","GSDME","GSDMD","MED8","CDK7","SPRY2","DUSP6","CA12","SHMT2","EGFR","MET"):
        print(f"  {g:7s} | Tram={tfc:+5.2f} (p={p_tram[i]:.3g}, q={q_tram[i]:.3g}) | Combo={cfc:+5.2f} (p={p_cmb[i]:.3g}, q={q_cmb[i]:.3g})")
