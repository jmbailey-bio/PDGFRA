import os, gzip, tarfile, urllib.request, math, statistics
from pathlib import Path

scratch = str(Path(__file__).resolve().parent / ".cache" / "gist")
os.makedirs(scratch, exist_ok=True)
tar_p = os.path.join(scratch, "GSE156680_RAW.tar")
mat_p = os.path.join(scratch, "GSE156680_series_matrix.txt.gz")
if not os.path.exists(mat_p):
    urllib.request.urlretrieve("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156680/matrix/GSE156680_series_matrix.txt.gz", mat_p)
if not os.path.exists(tar_p):
    urllib.request.urlretrieve("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156680/suppl/GSE156680_RAW.tar", tar_p)

# Map GSM -> title from series matrix
gsms, titles = [], []
with gzip.open(mat_p, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
gsm_to_title = dict(zip(gsms, titles))

target = {
    "PDGFRA","KIT","ETV1","BCL2L1","MCL1","BCL2","PMAIP1","BBC3","BAX","BAK1",
    "GSDME","GSDMD","MED8","CDK7","AURKA","MKI67","SPRY2","DUSP6","CA12","SHMT2","EGFR","MET","ARAF","PIK3CA","STAT3"
}
# Ensembl fallback map if file uses ENSG IDs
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

arm_cpms = {"DMSO_24h": [], "Trametinib_24h": [], "PI3Ki_24h": [], "Combo_24h": []}
checked_hdr = False

with tarfile.open(tar_p, "r") as tf:
    for m in tf.getmembers():
        if not m.name.endswith(".gz"): continue
        gsm = m.name.split("_")[0]
        title = gsm_to_title.get(gsm, "")
        tl = title.lower()
        if "24h" not in tl: continue
        if "dmso" in tl: arm = "DMSO_24h"
        elif "gsk" in tl: arm = "Trametinib_24h"
        elif "gdc" in tl: arm = "PI3Ki_24h"
        elif "combo" in tl: arm = "Combo_24h"
        else: continue

        fobj = tf.extractfile(m)
        counts = {}
        tot = 0
        with gzip.open(fobj, "rt", errors="ignore") as gz:
            for idx_l, line in enumerate(gz):
                parts = line.strip().split()
                if not checked_hdr and idx_l < 3:
                    print("  Sample file line:", parts[:5])
                if len(parts) < 2: continue
                gid = parts[0].strip('"').split(",")[0].split(".")[0]
                try:
                    c = float(parts[-1])
                except:
                    continue
                if gid.startswith("__"): continue
                tot += c
                sym = None
                if gid in ensg_map: sym = ensg_map[gid]
                elif gid in target: sym = gid
                elif len(parts) > 2 and parts[1] in target: sym = parts[1]
                if sym:
                    counts[sym] = counts.get(sym, 0.0) + c
        checked_hdr = True
        if tot > 0:
            arm_cpms[arm].append({g: counts.get(g, 0.0) * 1e6 / tot for g in target})

print("\nMatched 24h human GIST RNA-seq replicates:", {k: len(v) for k, v in arm_cpms.items()})
order = ["PDGFRA","KIT","ETV1","BCL2L1","MCL1","BCL2","PMAIP1","BBC3","BAX","BAK1","GSDME","GSDMD","MED8","CDK7","AURKA","MKI67","SPRY2","DUSP6","CA12","SHMT2","EGFR","MET","ARAF","PIK3CA","STAT3"]
print(f"\n=== HUMAN GIST CELL LINES (GSE156680, 24h) — MEAN CPM & LOG2FC vs DMSO ===")
print(f"{'Gene':8s} | {'DMSO_CPM':8s} | {'Tram_L2FC':9s} | {'PI3Ki_L2FC':10s} | {'Combo_L2FC':10s}")
for g in order:
    d_m = statistics.mean([x[g] for x in arm_cpms["DMSO_24h"]])
    t_m = statistics.mean([x[g] for x in arm_cpms["Trametinib_24h"]])
    p_m = statistics.mean([x[g] for x in arm_cpms["PI3Ki_24h"]])
    c_m = statistics.mean([x[g] for x in arm_cpms["Combo_24h"]])
    t_fc = math.log2((t_m + 1) / (d_m + 1))
    p_fc = math.log2((p_m + 1) / (d_m + 1))
    c_fc = math.log2((c_m + 1) / (d_m + 1))
    print(f"{g:8s} | {d_m:8.1f} | {t_fc:+9.2f} | {p_fc:+10.2f} | {c_fc:+10.2f}")
