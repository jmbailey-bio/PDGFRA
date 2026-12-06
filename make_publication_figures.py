import os, csv, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

WS = str(Path(__file__).resolve().parent)
FIG_DIR = os.path.join(WS, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# =====================================================================
# FIGURE 1: DepMap CRISPR Essentiality + In Vivo/GIST Orthogonal Synergy
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8), gridspec_kw={"width_ratios": [1.0, 1.35]})

# Panel A: DepMap % dependent in PDGFRA-dependent lines (N=75)
dep_genes = ["CDK7", "AURKA", "MED8", "BCL2L1", "MCL1", "PIK3CA", "SHMT2", "BCL2", "ARAF", "CA12"]
dep_pcts  = [100.0, 100.0, 100.0, 86.7, 78.7, 38.7, 2.7, 1.3, 0.0, 0.0]
dep_meds  = [-1.77, -1.31, -1.27, -0.96, -0.72, -0.43, -0.07, -0.01, +0.09, -0.03]
colors_a  = ["#1d4ed8" if p >= 95 else ("#d97706" if p >= 35 else "#94a3b8") for p in dep_pcts]

y = np.arange(len(dep_genes))[::-1]
bars = ax1.barh(y, dep_pcts, color=colors_a, height=0.68, edgecolor="none")
ax1.set_yticks(y)
ax1.set_yticklabels(dep_genes, fontweight="bold")
ax1.set_xlim(0, 125)
ax1.set_xlabel("% Dependent in PDGFRA-Addicted Lines (geneEffect < -0.5)")
ax1.set_title("A. DepMap Essentiality (N = 75 PDGFRA-Dep)")
for yi, pct, med in zip(y, dep_pcts, dep_meds):
    ax1.text(pct + 2.0, yi, f"{pct:.1f}% ({med:+.2f})", va="center", fontsize=7.8, color="#1e293b")

# Panel B: Heatmap of GSE262775 PDGFRA+ & GSE156680 Human GIST Log2FC
hm_genes = ["CA12", "KIT", "EGFR", "MCL1", "BCL2L1", "ETV1", "SHMT2", "PMAIP1", "BBC3", "GSDME", "MKI67"]
hm_cols  = ["DMG\nAva", "DMG\nTram", "DMG\nDina", "DMG\nVen", "GIST\nTram", "GIST\nTram+PI3Ki"]
hm_data  = np.array([
    [+0.46, +0.29, -0.37, -0.83, +1.94, +2.37], # CA12
    [+0.85, +1.28, +0.10, +0.64, -0.66, -0.22], # KIT
    [+0.34, -0.64, +0.64, +0.11, +0.41, +0.36], # EGFR
    [-0.24, -1.31, +0.43, +0.39, -0.28, -0.09], # MCL1
    [+0.11, +0.15, +0.17, +0.08, -0.19, -0.40], # BCL2L1
    [+0.04, -0.50, +1.10, +1.12, +0.24, +1.11], # ETV1
    [-0.02, -0.06, +0.37, -0.30, -0.67, -0.97], # SHMT2
    [-0.30, +0.38, -0.16, +0.40, -1.62, -1.91], # PMAIP1
    [+0.01, -0.76, +0.57, +0.49, +1.09, +1.17], # BBC3
    [+0.44, +0.37, +0.48, +0.64, +0.24, +0.46], # GSDME
    [-0.55, -0.98, -0.06, -0.25, +0.18, -0.19], # MKI67
])
im = ax2.imshow(hm_data, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
ax2.set_xticks(range(len(hm_cols)))
ax2.set_xticklabels(hm_cols, fontsize=8.2, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold")
ax2.set_title("B. Empirical Perturbation Log2FC (GSE262775 PDGFRA+ & GSE156680 GIST)")
for i in range(hm_data.shape[0]):
    for j in range(hm_data.shape[1]):
        v = hm_data[i, j]
        tc = "white" if abs(v) > 0.95 else "#0f172a"
        ax2.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if abs(v)>=0.5 else "normal")
ax2.axvline(3.5, color="#0f172a", lw=1.6, ls="--")
cbar = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.02)
cbar.set_label("Log2 Fold-Change vs. Control", fontsize=8)

plt.tight_layout()
fig1_p = os.path.join(FIG_DIR, "Figure1_Empirical_Audit_and_Synergy.png")
plt.savefig(fig1_p)
plt.close()

# =====================================================================
# FIGURE 2: Global vs. GIST-Stratified FAERS Disproportionality Forest Plot
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

# Panel A: Global FAERS Forest Plot (Thrombocytopenia & ICH)
items_g = [
    ("Navitoclax — Plt",  18.53, 12.45, 27.58, "#dc2626"),
    ("Venetoclax — Plt",   8.81,  8.56,  9.07, "#dc2626"),
    ("Avapritinib — Plt",  4.23,  3.88,  4.61, "#dc2626"),
    ("Imatinib — Plt",     3.04,  2.88,  3.21, "#ea580c"),
    ("Ripretinib — Plt",   0.39,  0.25,  0.60, "#64748b"),
    ("Navitoclax — ICH",   3.28,  0.81, 13.20, "#d97706"),
    ("Venetoclax — ICH*",  2.12,  1.94,  2.33, "#dc2626"),
    ("Imatinib — ICH",     1.84,  1.63,  2.06, "#d97706"),
    ("Avapritinib — ICH",  1.34,  1.04,  1.74, "#d97706"),
    ("Ripretinib — ICH",   0.06,  0.01,  0.39, "#64748b"),
]
yg = np.arange(len(items_g))[::-1]
ax1.axvline(1.0, color="#475569", ls="--", lw=1.0)
ax1.axhline(4.5, color="#cbd5e1", ls=":", lw=1.0)
for yi, (lbl, ror, lo, hi, col) in zip(yg, items_g):
    ax1.plot([lo, hi], [yi, yi], color=col, lw=2.0)
    ax1.scatter([ror], [yi], color=col, s=42, zorder=3)
    ax1.text(32, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=7.6)
ax1.set_xscale("log")
ax1.set_xlim(0.008, 220)
ax1.set_yticks(yg)
ax1.set_yticklabels([x[0] for x in items_g], fontsize=8.2)
ax1.set_xlabel("Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title("A. Global FAERS (N = 21.05M; *AML-confounded)")

# Panel B: Indication-Stratified GIST-Only Cognitive & ICH ROR (N = 20,613)
items_s = [
    ("Avapritinib — Cog (GIST)", 11.30,  9.46, 13.50, "#dc2626"),
    ("Ripretinib — Cog (GIST)",   0.56,  0.43,  0.72, "#16a34a"),
    ("Regorafenib — Cog (GIST)",  0.42,  0.21,  0.84, "#64748b"),
    ("Sunitinib — Cog (GIST)",    0.40,  0.29,  0.54, "#64748b"),
    ("Imatinib — Cog (GIST)",     0.27,  0.20,  0.36, "#64748b"),
    ("Avapritinib — ICH (GIST)",  1.77,  1.04,  3.01, "#dc2626"),
    ("Sunitinib — ICH (GIST)",    1.33,  0.75,  2.37, "#d97706"),
    ("Imatinib — ICH (GIST)",     1.24,  0.73,  2.10, "#d97706"),
    ("Ripretinib — ICH (GIST)",   0.06,  0.01,  0.44, "#16a34a"),
    ("Venetoclax — ICH (AML)",    0.60,  0.52,  0.69, "#2563eb"),
]
ys = np.arange(len(items_s))[::-1]
ax2.axvline(1.0, color="#475569", ls="--", lw=1.0)
ax2.axhline(4.5, color="#cbd5e1", ls=":", lw=1.0)
for yi, (lbl, ror, lo, hi, col) in zip(ys, items_s):
    ax2.plot([lo, hi], [yi, yi], color=col, lw=2.0)
    ax2.scatter([ror], [yi], color=col, s=42, zorder=3)
    ax2.text(20, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=7.6)
ax2.set_xscale("log")
ax2.set_xlim(0.008, 160)
ax2.set_yticks(ys)
ax2.set_yticklabels([x[0] for x in items_s], fontsize=8.2)
ax2.set_xlabel("Indication-Stratified ROR (95% CI, log scale)")
ax2.set_title("B. Indication-Stratified FAERS (GIST N=20,613; AML N=62,344)")

plt.tight_layout()
fig2_p = os.path.join(FIG_DIR, "Figure2_Stratified_FAERS_Forest_Plot.png")
plt.savefig(fig2_p)
plt.close()

# =====================================================================
# FIGURE 3: 3D PDB 9TFB/8PQH Lysine SASA & RDKit PROTAC CNS-MPO Map
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.7), gridspec_kw={"width_ratios": [1.0, 1.15]})

# Panel A: Surface Lysine Reach vs Shrake-Rupley Side-Chain SASA (160-pt Fibonacci sphere)
# Exact coordinates from pdb_structure_sasa_analysis.py:
#   - 9TFB (PDGFRA-G680R + Cpd 44) C7-(2-methoxyethoxy) terminal C39 (SASA 30.19 A^2)
#   - 9TFB (PDGFRA-G680R + Cpd 44) C6-(2-methoxyethoxy) backup C33 (SASA 26.42 A^2)
#   - 8PQH (PDGFRA-T674I + Avapritinib) 1-methylpyrazole N-Me C (SASA 53.59 A^2)
lys_9tfb_c7 = [("K623", 10.1, 80.6), ("K606", 17.2, 67.7), ("K630", 18.5, 53.6), ("K638", 29.2, 93.8), ("K812", 30.6, 69.6), ("K917", 31.9, 69.5)]
lys_9tfb_c6 = [("K630", 12.7, 53.6), ("K606", 13.0, 67.7), ("K623", 13.4, 80.6), ("K638", 24.0, 93.8)]
lys_8pqh_c  = [("K623", 13.3, 77.8), ("K606", 16.1, 53.4), ("K630", 16.2, 56.0), ("K812", 29.8, 72.2), ("K917", 30.4, 70.9)]

ax1.axvspan(8, 22, color="#dcfce7", alpha=0.48, label="Optimal PROTAC Linker Reach (8–22 Å)")
ax1.scatter([x[1] for x in lys_9tfb_c7], [x[2] for x in lys_9tfb_c7], s=72, color="#1d4ed8", marker="o", label="PDB 9TFB (G680R Cpd 44 C7-ether C39)", zorder=4)
ax1.scatter([x[1] for x in lys_9tfb_c6], [x[2] for x in lys_9tfb_c6], s=62, color="#0f766e", marker="s", label="PDB 9TFB (G680R Cpd 44 C6-ether C33)", zorder=3)
ax1.scatter([x[1] for x in lys_8pqh_c],  [x[2] for x in lys_8pqh_c],  s=64, color="#ea580c", marker="^", label="PDB 8PQH (T674I Avapritinib pyrazole C)", zorder=3)

off_c7 = {"K623": (-18, 6), "K606": (5, 5), "K630": (5, 4), "K638": (-18, 6), "K812": (-10, -14), "K917": (5, -2)}
for lbl, dx, sa in lys_9tfb_c7:
    ox, oy = off_c7[lbl]
    ax1.annotate(lbl, (dx, sa), xytext=(ox, oy), textcoords="offset points", fontsize=7.5, color="#1e3a8a", fontweight="bold")
off_c6 = {"K630": (-24, -10), "K606": (-26, 4), "K623": (5, 5), "K638": (-16, 6)}
for lbl, dx, sa in lys_9tfb_c6:
    ox, oy = off_c6[lbl]
    ax1.annotate(lbl, (dx, sa), xytext=(ox, oy), textcoords="offset points", fontsize=7.2, color="#0f766e")
off_8p = {"K623": (-4, -12), "K606": (4, -11), "K630": (4, 4), "K812": (-28, 6), "K917": (-30, -6)}
for lbl, dx, sa in lys_8pqh_c:
    ox, oy = off_8p[lbl]
    ax1.annotate(lbl, (dx, sa), xytext=(ox, oy), textcoords="offset points", fontsize=7.2, color="#9a3412")

ax1.set_xlim(6, 35.5)
ax1.set_ylim(42, 122)
ax1.set_xlabel("Distance from Solvent-Front Exit Atom to Lysine NZ (Å)")
ax1.set_ylabel("Lysine Side-Chain Shrake–Rupley SASA (Å²)")
ax1.set_title("A. PDGFRA Surface Lysine Ubiquitination Reach (9TFB & 8PQH)")
ax1.legend(loc="upper left", fontsize=6.9, frameon=True)

# Panel B: RDKit Exact TPSA vs CNS-MPO for Reference TKIs & 6 Candidate PROTACs
cands = [
    ("Avapritinib\n(Ref, Cog ROR 11.3)", 106.3, 3.80, "#dc2626", "D"),
    ("Ripretinib\n(Ref, Cog ROR 0.56)",  88.0, 2.17, "#16a34a", "D"),
    ("PROTAC-1\n(Q67-C7-CRBN)",         184.7, 2.96, "#1d4ed8", "o"),
    ("PROTAC-2\n(Q67-C7-Rigid)",        175.5, 2.49, "#1d4ed8", "o"),
    ("PROTAC-3\n(Q67-C7-VHL)",          220.6, 1.07, "#0f766e", "s"),
    ("PROTAC-4\n(Ava-PyrN-CRBN)",       179.2, 3.00, "#7c3aed", "o"),
    ("PROTAC-5\n(Ava-PyrN-VHL)",        227.1, 1.48, "#0f766e", "s"),
    ("PROTAC-6\n(Q67-C7-Nb)",           131.6, 2.49, "#d97706", "^"),
]
ax2.axvspan(140, 255, color="#dcfce7", alpha=0.45, label="Passive BBB-Excluded Zone (TPSA > 140 Å²)")
ax2.axhline(3.5, color="#dc2626", ls="--", lw=1.0, label="CNS-Active Exposure Risk (MPO ≥ 3.5 & TPSA < 120)")
offsets = [(7, -8), (7, -14), (7, -14), (-64, -14), (-64, -10), (-74, 6), (-64, 7), (-34, 8)]
for (lbl, tpsa, mpo, col, mk), (ox, oy) in zip(cands, offsets):
    ax2.scatter([tpsa], [mpo], s=75, color=col, marker=mk, zorder=4, edgecolor="white", lw=0.6)
    ax2.annotate(lbl, (tpsa, mpo), xytext=(ox, oy), textcoords="offset points", fontsize=7.2, fontweight="bold", color=col)
ax2.set_xlim(70, 255)
ax2.set_ylim(0.5, 4.45)
ax2.set_xlabel("RDKit Exact Topological Polar Surface Area — TPSA (Å²)")
ax2.set_ylabel("Pfizer CNS-MPO Score (0–6)")
ax2.set_title("B. RDKit Physicochemical BBB-Exclusion Map of PROTAC Leads")
ax2.legend(loc="upper right", fontsize=7.2, frameon=True)

plt.tight_layout()
fig3_p = os.path.join(FIG_DIR, "Figure3_PDGFRA_PROTAC_Geometry_and_MPO.png")
plt.savefig(fig3_p)
plt.close()

print("Generated 300-DPI figures:")
for fp in (fig1_p, fig2_p, fig3_p):
    print(" ", fp, f"({os.path.getsize(fp)//1024} KB)")
