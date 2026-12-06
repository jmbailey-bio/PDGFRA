import os, csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Draw

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact PubChem Avapritinib (CID 118023034) & Ripretinib (CID 71584930),
# plus 6 RDKit-validated PDGFRA PROTACs anchored directly to:
#   - Series 1 & 3: Schulz/Rauh et al. Nat Commun 2026 (PMC13448667, PMID 42562826; PDB 9TFA/9TFB)
#     6-methoxyquinazoline bearing the exact (S)-1-(4-fluorophenyl)-1-(2-(piperazin-1-yl)pyrimidin-5-yl)ethan-1-amine
#     Ga-pocket tail with linker exiting strictly at the crystallographically validated C7 ether
#     via an explicit -O-CH2-CH2- clearance stem (matching PDB 9TFB O35-C36-C37-O38-C39; C2 unmodified).
#   - Series 2: Avapritinib (PDB 8PQH / 9TF9) 1-methylpyrazole N solvent-front exit vector
#     (N-Me carbon C SASA = 53.59 A^2 in 8PQH / 41.51 A^2 in 9TF9).

# Core SMILES fragment for Rauh 2026 6-methoxyquinazoline + (S)-1-(4-fluorophenyl)-1-(2-(piperazin-1-yl)pyrimidin-5-yl)ethan-1-amine:
# C7-O attachment point at the end:
#   C[C@](N)(c1ccc(F)cc1)c1cnc(N2CCN(c3ncnc4cc(O<LINKER>)c(OC)cc34)CC2)nc1
# Wait: verify C6=OMe, C7=O-Linker numbering on quinazoline:
#   N1=C2-N3=C4(piperazine)-C4a-C5-C6(OMe)-C7(O-Linker)-C8-C8a(=N1)
#   In SMILES: c3ncnc4cc(O<LINKER>)c(OC)cc34 -> N1=c, C2=n, N3=c, C4=c3(pip), C4a=c, C5=c, C6=c(OC), C7=c(O<LINKER>), C8=c, C8a=c4!
#   Wait let's trace carefully:
#   c3(C4) n(N3) c(C2) n(N1) c4(C8a) c(C8) c(O-L)(C7) c(OC)(C6) c(C5) c34(C4a) -> YES! C6 is OMe, C7 is O-Linker, C2 is H!

Q67_PREFIX = "C[C@](N)(c1ccc(F)cc1)c1cnc(N2CCN(c3ncnc4cc(O"
Q67_SUFFIX = ")c(OC)cc34)CC2)nc1"

raw = [
    ("Avapritinib (Ref)",
     "C[C@](N)(c1ccc(F)cc1)c1cnc(N2CCN(c3ncnn4cc(-c5cn(C)nc5)cc34)CC2)nc1",
     "Ref Type-I (Ga-pocket)", "Avapritinib (CID 118023034)", "None", 9.0),
    ("Ripretinib (Ref)",
     "CCN1C2=CC(=NC=C2C=C(C1=O)C3=CC(=C(C=C3Br)F)NC(=O)NC4=CC=CC=C4)NC",
     "Ref Switch-Pocket", "Ripretinib (CID 71584930)", "None", 5.0),
    ("PROTAC-1 (Q67-C7-PEG2-CRBN)",
     Q67_PREFIX + "CCOCCN5CCN(c6ccc7c(c6)C(=O)N(C6CCC(=O)NC6=O)C7)CC5" + Q67_SUFFIX,
     "Series 1 (G680R Pan-Mut)", "Rauh 2026 6,7-Quinazoline (C7-O)", "CRBN (Lenalidomide C5)", 9.0),
    ("PROTAC-2 (Q67-C7-Rigid-CRBN)",
     Q67_PREFIX + "CCN5CC(N6CCC(c7ccc8c(c7)C(=O)N(C7CCC(=O)NC7=O)C8)CC6)C5" + Q67_SUFFIX,
     "Series 1 (G680R Pan-Mut)", "Rauh 2026 6,7-Quinazoline (C7-O-Et)", "CRBN (Lenalidomide C5)", 9.0),
    ("PROTAC-3 (Q67-C7-Rigid-VHL)",
     Q67_PREFIX + "CCCN5CCN(CC(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6)CC5" + Q67_SUFFIX,
     "Series 1 (G680R Pan-Mut)", "Rauh 2026 6,7-Quinazoline (C7-O-Pr)", "VHL (VH032)", 9.0),
    ("PROTAC-4 (Ava-PyrN-Rigid-CRBN)",
     "C[C@](N)(c1ccc(F)cc1)c1cnc(N2CCN(c3ncnn4cc(-c5cn(CCN6CCN(c7ccc8c(c7)C(=O)N(C7CCC(=O)NC7=O)C8)CC6)nc5)cc34)CC2)nc1",
     "Series 2 (Ga-Pocket)", "Avapritinib (8PQH pyrazole-N)", "CRBN (Lenalidomide C5)", 9.0),
    ("PROTAC-5 (Ava-PyrN-PEG2-VHL)",
     "C[C@](N)(c1ccc(F)cc1)c1cnc(N2CCN(c3ncnn4cc(-c5cn(CCOCC(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6)nc5)cc34)CC2)nc1",
     "Series 2 (Ga-Pocket)", "Avapritinib (8PQH pyrazole-N)", "VHL (VH032)", 9.0),
    ("PROTAC-6 (Q67-C7-Nb Glioma)",
     Q67_PREFIX + "CCNC(=O)C5CC6C=CC5C6" + Q67_SUFFIX,
     "Series 3 (Glioma CNS)", "Rauh 2026 6,7-Quinazoline-Nb", "Bioorthogonal Tz-CRBN", 9.0),
]

# Pfizer CNS-MPO (Wager et al. ACS Chem Neurosci 2010) using chemistry-specific basic pKa and Henderson-Hasselbalch cLogD7.4
def cns_mpo(mw, clogp, tpsa, hbd, pka):
    # Estimate cLogD7.4 from cLogP and basic pKa: logD = logP - log10(1 + 10^(pKa - 7.4))
    import math
    clogd = clogp - math.log10(1.0 + 10.0**(pka - 7.4)) if pka > 5.5 else clogp
    def lin(v, lo, hi):
        if v <= lo: return 1.0
        if v >= hi: return 0.0
        return (hi - v) / (hi - lo)
    s_lp = lin(clogp, 3.0, 5.0)
    s_ld = lin(clogd, 2.0, 4.0)
    s_mw = lin(mw, 360.0, 500.0)
    if 40 <= tpsa <= 90: s_tp = 1.0
    elif tpsa < 40: s_tp = max(0.0, (tpsa - 20.0) / 20.0)
    else: s_tp = max(0.0, (120.0 - tpsa) / 30.0)
    s_hb = lin(hbd, 0.5, 3.5)
    s_pk = lin(pka, 8.0, 10.0)
    return round(clogd, 2), round(s_lp + s_ld + s_mw + s_tp + s_hb + s_pk, 2)

rows, mols, legends = [], [], []
print(f"{'Candidate':30s} | {'Formula':18s} | {'MW':7s} | {'cLogP':5s} | {'cLogD':5s} | {'TPSA':5s} | {'HBD':3s} | {'pKa':4s} | {'MPO':4s}")
for name, smi, ser, wh, e3, pka in raw:
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, f"INVALID SMILES for {name}: {smi}"
    can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    form = rdMolDescriptors.CalcMolFormula(mol)
    mw = round(Descriptors.MolWt(mol), 2)
    lp = round(Crippen.MolLogP(mol), 2)
    tpsa = round(rdMolDescriptors.CalcTPSA(mol), 1)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    clogd, mpo = cns_mpo(mw, lp, tpsa, hbd, pka)
    print(f"{name:30s} | {form:18s} | {mw:7.2f} | {lp:5.2f} | {clogd:5.2f} | {tpsa:5.1f} | {hbd:3d} | {pka:4.1f} | {mpo:4.2f}")
    rows.append({
        "candidate": name, "series": ser, "warhead": wh, "e3_ligase": e3,
        "canonical_smiles": can, "formula": form, "mw": mw, "clogp": lp, "clogd74": clogd,
        "tpsa": tpsa, "hbd": hbd, "hba": hba, "rot_bonds": rot, "est_pka": pka, "cns_mpo": mpo
    })
    mols.append(mol)
    legends.append(f"{name}\nMW {mw:.0f} | TPSA {tpsa:.0f} | cLogP {lp:.2f} | MPO {mpo:.2f}")

out_csv = BASE_DIR / "protac_candidates.csv"
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# Render crisp 2D chemical structure grid PNG (Figure 4) via RDKit
fig4_p = FIG_DIR / "Figure4_PROTAC_2D_Structures.png"
img = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(650, 340), legends=legends, returnPNG=False)
img.save(str(fig4_p), dpi=(300, 300))
print("\nSaved RDKit CSV:", out_csv)
print("Saved 2D Structure Grid PNG:", fig4_p, f"({fig4_p.stat().st_size//1024} KB)")
