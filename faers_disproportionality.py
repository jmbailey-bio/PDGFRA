import json, math, time, csv, urllib.request, urllib.parse, urllib.error

BASE = "https://api.fda.gov/drug/event.json"

def faers_total(search_expr=None):
    params = {"limit": 1}
    if search_expr:
        params["search"] = search_expr
    url = BASE + "?" + urllib.parse.urlencode(params)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                d = json.loads(r.read().decode())
                return int(d["meta"]["results"]["total"])
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 0
            if e.code == 429:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    return 0

def drug_q(name):
    # Primary suspect (drugcharacterization:1) matching FDA pharmacovigilance standard
    return (
        f'(patient.drug.openfda.generic_name:"{name}" '
        f'OR patient.drug.openfda.brand_name:"{name}" '
        f'OR patient.drug.medicinalproduct:"{name}") '
        f'AND patient.drug.drugcharacterization:1'
    )

def ae_q(pts):
    return "(" + " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts) + ")"

drugs = [
    ("avapritinib", "avapritinib"),
    ("ripretinib",  "ripretinib"),
    ("imatinib",    "imatinib"),
    ("venetoclax",  "venetoclax"),
    ("navitoclax",  "navitoclax"),
]

ae_groups = [
    ("ICH_cluster", [
        "HAEMORRHAGE INTRACRANIAL",
        "CEREBRAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "SUBARACHNOID HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
    ]),
    ("Thrombocytopenia_cluster", [
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
    ]),
    ("Neutropenia_cluster", [
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
    ]),
    ("Cognitive_cluster", [
        "MEMORY IMPAIRMENT",
        "COGNITIVE DISORDER",
        "CONFUSIONAL STATE",
    ]),
    ("GI_Hemorrhage", [
        "GASTROINTESTINAL HAEMORRHAGE",
    ]),
]

# 1. Total FAERS reports (N)
N_total = faers_total(None)
print(f"Total FAERS reports (N): {N_total:,}")

# 2. Marginal AE totals (a + c)
ae_totals = {}
for ae_name, pts in ae_groups:
    ae_totals[ae_name] = faers_total(ae_q(pts))
    print(f"AE total | {ae_name:26s} = {ae_totals[ae_name]:,}")
    time.sleep(0.25)

# 3. Marginal Drug totals (a + b)
drug_totals = {}
for label, dname in drugs:
    drug_totals[label] = faers_total(drug_q(dname))
    print(f"Drug PS total | {label:14s} = {drug_totals[label]:,}")
    time.sleep(0.25)

# 4. Joint counts (a) and exact disproportionality metrics
rows = []
print("\n" + "="*122)
print(f"{'Drug':12s} | {'AE Cluster':24s} | {'a':6s} | {'N_drug':7s} | {'%':6s} | {'ROR (95% CI)':22s} | {'PRR':6s} | {'IC025':6s} | {'Signal'}")
print("="*122)

for label, dname in drugs:
    n_drug = drug_totals[label]
    for ae_name, pts in ae_groups:
        a = faers_total(f"({drug_q(dname)}) AND ({ae_q(pts)})")
        time.sleep(0.25)
        n_ae = ae_totals[ae_name]
        b = max(n_drug - a, 0)
        c = max(n_ae - a, 0)
        d = max(N_total - a - b - c, 0)

        pct = (100.0 * a / n_drug) if n_drug else 0.0
        if a > 0 and b > 0 and c > 0 and d > 0:
            ror = (a * d) / (b * c)
            se_ln_ror = math.sqrt(1/a + 1/b + 1/c + 1/d)
            ror_lo = math.exp(math.log(ror) - 1.96 * se_ln_ror)
            ror_hi = math.exp(math.log(ror) + 1.96 * se_ln_ror)
            prr = (a / (a + b)) / (c / (c + d))
            # Yates chi-square
            num = N_total * (max(abs(a * d - b * c) - N_total / 2.0, 0.0) ** 2)
            den = (a + b) * (c + d) * (a + c) * (b + d)
            chi2 = num / den if den else 0.0
            # Bayesian Information Component (BCPNN / WHO UMC shrinkage formula)
            E = ((a + b) * (a + c)) / N_total
            ic = math.log2((a + 0.5) / (E + 0.5))
            ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
        else:
            ror = ror_lo = ror_hi = prr = chi2 = ic = ic025 = float("nan")

        sig = "STRONG" if (a >= 3 and ror_lo > 1.0 and ic025 > 0 and prr >= 2.0) else ("MOD" if (a >= 3 and ror_lo > 1.0 and ic025 > 0) else "NONE")
        ror_str = f"{ror:.2f} ({ror_lo:.2f}-{ror_hi:.2f})" if a > 0 else "0 (n/a)"
        prr_str = f"{prr:.2f}" if a > 0 else "n/a"
        ic_str  = f"{ic025:+.2f}" if a > 0 else "n/a"
        print(f"{label:12s} | {ae_name:24s} | {a:6d} | {n_drug:7d} | {pct:5.2f}% | {ror_str:22s} | {prr_str:6s} | {ic_str:6s} | {sig}")
        rows.append({
            "drug": label, "ae_cluster": ae_name, "a": a, "b": b, "c": c, "d": d,
            "n_drug": n_drug, "n_ae": n_ae, "n_total": N_total, "share_pct": round(pct, 3),
            "ror": round(ror, 3) if a > 0 else "", "ror_ci95_low": round(ror_lo, 3) if a > 0 else "",
            "ror_ci95_high": round(ror_hi, 3) if a > 0 else "", "prr": round(prr, 3) if a > 0 else "",
            "chi2_yates": round(chi2, 2) if a > 0 else "", "ic": round(ic, 3) if a > 0 else "",
            "ic025": round(ic025, 3) if a > 0 else "", "signal": sig
        })

from pathlib import Path
out_csv = Path(__file__).resolve().parent / "faers_disproportionality_results.csv"
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("\nSaved CSV:", out_csv)
