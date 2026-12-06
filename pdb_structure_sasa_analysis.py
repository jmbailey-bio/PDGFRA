import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40
WATER_IONS = {
    "HOH", "SO4", "PO4", "EDO", "GOL", "DMS", "CL", "NA", "MG", "ZN",
    "CA", "ACT", "PEG", "BME", "MPD", "PGE", "1PE", "TRS", "FMT",
}


def fib_sphere(n=160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid):
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.cif", p)
    return p


def parse_cif_chain_a(path):
    cols, rows = [], []
    in_atom = False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if rows:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) >= len(cols):
                    rows.append(dict(zip(cols, parts)))

    het_counts = defaultdict(int)
    for r in rows:
        if r["group_PDB"] == "HETATM" and r["label_comp_id"] not in WATER_IONS and r["type_symbol"].upper() != "H":
            het_counts[(r["label_comp_id"], r["auth_asym_id"])] += 1

    a_keys = [k for k in het_counts if k[1] == "A"]
    lig_comp, chain = max(a_keys if a_keys else list(het_counts.keys()), key=lambda k: het_counts[k])

    prot, lig = [], []
    for r in rows:
        if r["auth_asym_id"] != chain:
            continue
        if r.get("label_alt_id", ".") not in (".", "?", "A"):
            continue
        el = r["type_symbol"].upper()
        if el == "H":
            continue
        xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
        if r["group_PDB"] == "ATOM":
            prot.append((r["label_comp_id"], int(r["auth_seq_id"]), r["label_atom_id"], el, xyz))
        elif r["group_PDB"] == "HETATM" and r["label_comp_id"] == lig_comp:
            lig.append((r["label_atom_id"], el, xyz))
    return lig_comp, chain, prot, lig


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el, pool, skip_idx=None):
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for idx, (nxyz, nr) in enumerate(pool):
        if idx == skip_idx:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            dx, dy, dz = px - nx, py - ny, pz - nz
            if dx * dx + dy * dy + dz * dz < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


STRUCTURES = [
    ("8PQH", "PDGFRA-T674I + Avapritinib (9JI)", [("C", "Pyrazole N-Me carbon C")]),
    ("6JOJ", "PDGFRA + Crenolanib (6T2; Thr674 coordinates)", [("C27", "Solvent-front C27")]),
    ("9TF9", "PDGFRA-G680R + Avapritinib (9JI)", [("C", "Pyrazole N-Me carbon C (G680R)")]),
    ("9TFA", "PDGFRA-G680R + Compound 43 (6,7-dimethoxyquinazoline)", [("C35", "C7-OMe carbon C35"), ("C32", "C6-OMe carbon C32")]),
    ("9TFB", "PDGFRA-G680R + Compound 44 (6,7-bis-2-methoxyethoxy-quinazoline)", [("C39", "C7-(2-methoxyethoxy) terminal C39"), ("C33", "C6-(2-methoxyethoxy) terminal C33")]),
]


def main():
    for pid, desc, exit_specs in STRUCTURES:
        p = download_cif(pid)
        comp, ch, prot, lig = parse_cif_chain_a(p)
        print("=" * 84)
        print(f"{pid}: {desc} | Ligand={comp} (Chain {ch}, {len(lig)} heavy atoms)")

        # 1. Exact minimum heavy-atom distances to resistance and hinge/DFG residues
        print("  Key residue contacts (min heavy-atom distance):")
        for rnum in (597, 658, 659, 674, 676, 677, 680, 836, 842):
            ra = [a for a in prot if a[1] == rnum]
            if not ra:
                print(f"    Res {rnum:4d}: unresolved")
                continue
            best = min(((dist(la[2], r[4]), la[0], r[2]) for la in lig for r in ra), key=lambda t: t[0])
            print(f"    {ra[0][0]}{rnum:4d}: {best[0]:5.2f} A  (lig {best[1]} <-> res {best[2]})")

        # 2. Ligand atom Shrake-Rupley SASA in complex vs free
        comp_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_prot = len(prot)
        atom_sasa = {}
        ranked = []
        for i, (nm, el, xyz) in enumerate(lig):
            sc = sasa_atom(xyz, el, comp_pool, skip_idx=n_prot + i)
            sf = sasa_atom(xyz, el, lig_pool, skip_idx=i)
            atom_sasa[nm] = (sc, sf)
            ranked.append((sc, sf, nm, el))
        ranked.sort(reverse=True)
        print("  Top 5 solvent-exposed ligand atoms (Shrake-Rupley SASA, 160-pt Fibonacci sphere):")
        for sc, sf, nm, el in ranked[:5]:
            frac = 100.0 * sc / sf if sf > 0 else 0.0
            print(f"    {nm:<5} ({el}): complex={sc:5.2f} A^2 | free={sf:5.2f} A^2 ({frac:5.1f}% exposed)")

        # 3. Surface lysines (SC SASA >= 40 A^2) reachable from verified exit vectors
        lys_by_res = defaultdict(list)
        for idx, a in enumerate(prot):
            if a[0] == "LYS":
                lys_by_res[a[1]].append((idx, a))

        r680 = [a for a in prot if a[1] == 680]
        for ex_atom_name, ex_label in exit_specs:
            ex_atom = [a for a in lig if a[0] == ex_atom_name][0]
            sc, sf = atom_sasa[ex_atom_name]
            d680 = min(dist(ex_atom[2], r[4]) for r in r680) if r680 else float("nan")
            hits = []
            for rnum, items in lys_by_res.items():
                nz_list = [a for _, a in items if a[2] == "NZ"]
                if not nz_list:
                    continue
                dex = dist(ex_atom[2], nz_list[0][4])
                if dex > 32.0:
                    continue
                sc_sasa = nz_sasa = 0.0
                for idx, a in items:
                    if a[2] in ("N", "CA", "C", "O"):
                        continue
                    area = sasa_atom(a[4], a[3], comp_pool, skip_idx=idx)
                    sc_sasa += area
                    if a[2] == "NZ":
                        nz_sasa = area
                if sc_sasa >= 40.0:
                    hits.append((dex, rnum, round(sc_sasa, 1), round(nz_sasa, 1)))
            hits.sort()
            print(
                f"  Exit {ex_atom_name} [{ex_label}]: SASA={sc:.2f}/{sf:.2f} A^2 "
                f"({100.0*sc/sf if sf else 0:.1f}%) | min dist to res680={d680:.2f} A"
            )
            for dex, rnum, lsc, lnz in hits:
                print(f"    LYS{rnum:4d} | dist={dex:5.1f} A | SC_SASA={lsc:5.1f} A^2 | NZ_SASA={lnz:4.1f} A^2")


if __name__ == "__main__":
    main()
