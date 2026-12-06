import json, math, time, csv, urllib.request, urllib.parse, urllib.error

BASE = "https://api.fda.gov/drug/event.json"

def faers_total(search_expr):
    params = {"limit": 1, "search": search_expr}
    url = BASE + "?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                return int(json.loads(r.read().decode())["meta"]["results"]["total"])
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 0
            if e.code == 429:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    return 0

def drug_ps(name):
    return (
        f'(patient.drug.openfda.generic_name:"{name}" '
        f'OR patient.drug.openfda.brand_name:"{name}" '
        f'OR patient.drug.medicinalproduct:"{name}") '
        f'AND patient.drug.drugcharacterization:1'
    )

def drug_any(name):
    return (
        f'(patient.drug.openfda.generic_name:"{name}" '
        f'OR patient.drug.openfda.brand_name:"{name}" '
        f'OR patient.drug.medicinalproduct:"{name}")'
    )

def ae_q(pts):
    return "(" + " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts) + ")"

AE = {
    "ICH": ["HAEMORRHAGE INTRACRANIAL", "CEREBRAL HAEMORRHAGE", "SUBDURAL HAEMATOMA", "SUBARACHNOID HAEMORRHAGE"],
    "Thrombocytopenia": ["THROMBOCYTOPENIA", "PLATELET COUNT DECREASED"],
    "Cognitive": ["MEMORY IMPAIRMENT", "COGNITIVE DISORDER", "CONFUSIONAL STATE"],
    "Neutropenia": ["NEUTROPENIA", "FEBRILE NEUTROPENIA"],
}

def calc_stats(a, n_drug, n_ae_bg, n_bg):
    b = max(n_drug - a, 0)
    c = max(n_ae_bg - a, 0)
    d = max(n_bg - a - b - c, 0)
    pct = (100.0 * a / n_drug) if n_drug else 0.0
    if a > 0 and b > 0 and c > 0 and d > 0:
        ror = (a * d) / (b * c)
        se = math.sqrt(1/a + 1/b + 1/c + 1/d)
        lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
        E = ((a + b) * (a + c)) / n_bg
        ic = math.log2((a + 0.5) / (E + 0.5))
        ic025 = ic - 3.3*((a+0.5)**-0.5) - 2.0*((a+0.5)**-1.5)
        return pct, ror, lo, hi, ic025
    return pct, float("nan"), float("nan"), float("nan"), float("nan")

out_rows = []

# ==========================================================
# COHORT 1: STRICTLY GIST-INDICATION REPORTS
# ==========================================================
GIST_IND = '(patient.drug.drugindication:"GASTROINTESTINAL STROMAL TUMOUR" OR patient.drug.drugindication:"GASTROINTESTINAL STROMAL TUMOR")'
n_gist = faers_total(GIST_IND)
print(f"=== COHORT 1: GIST-ONLY FAERS (N = {n_gist:,}) ===")
gist_ae_bg = {}
for k, pts in AE.items():
    gist_ae_bg[k] = faers_total(f"({GIST_IND}) AND ({ae_q(pts)})")
    time.sleep(0.2)
print("GIST AE totals:", gist_ae_bg)

gist_drugs = ["avapritinib", "ripretinib", "imatinib", "sunitinib", "regorafenib"]
print(f"\n{'Drug':12s} | {'N_GIST':6s} | {'ICH a (%) ROR':24s} | {'Plt a (%) ROR':24s} | {'Cog a (%) ROR':24s} | {'Death% (ICH)'}")
for d in gist_drugs:
    nd = faers_total(f"({GIST_IND}) AND ({drug_ps(d)})")
    time.sleep(0.2)
    summary = []
    for k in ["ICH", "Thrombocytopenia", "Cognitive"]:
        a = faers_total(f"({GIST_IND}) AND ({drug_ps(d)}) AND ({ae_q(AE[k])})")
        time.sleep(0.2)
        pct, ror, lo, hi, ic025 = calc_stats(a, nd, gist_ae_bg[k], n_gist)
        s = f"{a:3d} ({pct:4.1f}%) {ror:4.2f}" if a > 0 and not math.isnan(ror) else f"{a:3d} ({pct:4.1f}%)  n/a"
        summary.append(s)
        out_rows.append({"cohort": "GIST", "drug": d, "ae": k, "a": a, "n_drug": nd, "n_cohort": n_gist, "pct": round(pct,2), "ror": round(ror,2) if not math.isnan(ror) else "", "ci_lo": round(lo,2) if not math.isnan(lo) else "", "ci_hi": round(hi,2) if not math.isnan(hi) else "", "ic025": round(ic025,2) if not math.isnan(ic025) else ""})
    # Fatal ICH count
    ich_fatal = faers_total(f"({GIST_IND}) AND ({drug_ps(d)}) AND ({ae_q(AE['ICH'])}) AND seriousnessdeath:1")
    time.sleep(0.2)
    print(f"{d:12s} | {nd:6d} | {summary[0]:24s} | {summary[1]:24s} | {summary[2]:24s} | fatal_ICH={ich_fatal}")

# ==========================================================
# COHORT 2: STRICTLY AML / MYELOID-INDICATION REPORTS
# ==========================================================
AML_IND = '(patient.drug.drugindication:"ACUTE MYELOID LEUKAEMIA" OR patient.drug.drugindication:"ACUTE MYELOID LEUKEMIA")'
n_aml = faers_total(AML_IND)
print(f"\n=== COHORT 2: AML-ONLY FAERS (N = {n_aml:,}) ===")
aml_ae_bg = {}
for k, pts in AE.items():
    aml_ae_bg[k] = faers_total(f"({AML_IND}) AND ({ae_q(pts)})")
    time.sleep(0.2)
print("AML AE totals:", aml_ae_bg)

aml_drugs = ["venetoclax", "midostaurin", "gilteritinib", "azacitidine", "avapritinib"]
print(f"\n{'Drug':12s} | {'N_AML':6s} | {'ICH a (%) ROR':24s} | {'Plt a (%) ROR':24s} | {'Neut a (%) ROR':24s}")
for d in aml_drugs:
    nd = faers_total(f"({AML_IND}) AND ({drug_ps(d)})")
    time.sleep(0.2)
    summary = []
    for k in ["ICH", "Thrombocytopenia", "Neutropenia"]:
        a = faers_total(f"({AML_IND}) AND ({drug_ps(d)}) AND ({ae_q(AE[k])})")
        time.sleep(0.2)
        pct, ror, lo, hi, ic025 = calc_stats(a, nd, aml_ae_bg[k], n_aml)
        s = f"{a:4d} ({pct:4.1f}%) {ror:4.2f}" if a > 0 and not math.isnan(ror) else f"{a:4d} ({pct:4.1f}%)  n/a"
        summary.append(s)
        out_rows.append({"cohort": "AML", "drug": d, "ae": k, "a": a, "n_drug": nd, "n_cohort": n_aml, "pct": round(pct,2), "ror": round(ror,2) if not math.isnan(ror) else "", "ci_lo": round(lo,2) if not math.isnan(lo) else "", "ci_hi": round(hi,2) if not math.isnan(hi) else "", "ic025": round(ic025,2) if not math.isnan(ic025) else ""})
    print(f"{d:12s} | {nd:6d} | {summary[0]:24s} | {summary[1]:24s} | {summary[2]:24s}")

# ==========================================================
# COHORT 3: REAL-WORLD CO-ADMINISTRATION & DDI SIGNALS WITH AVAPRITINIB
# ==========================================================
print("\n=== COHORT 3: REAL-WORLD CO-REPORTED INTERACTIONS WITH AVAPRITINIB ===")
ava_all = faers_total(drug_any("avapritinib"))
ava_ich = faers_total(f"({drug_any('avapritinib')}) AND ({ae_q(AE['ICH'])})")
ava_ich_death = faers_total(f"({drug_any('avapritinib')}) AND ({ae_q(AE['ICH'])}) AND seriousnessdeath:1")
ava_ich_hosp = faers_total(f"({drug_any('avapritinib')}) AND ({ae_q(AE['ICH'])}) AND seriousnesshospitalization:1")
print(f"Avapritinib (any role) total={ava_all:,} | ICH={ava_ich} (death={ava_ich_death}, hosp={ava_ich_hosp})")

combos = [
    ("Avapritinib + Venetoclax", drug_any("venetoclax")),
    ("Avapritinib + Anticoagulants (warfarin/apixaban/rivaroxaban/enoxaparin)",
     '(' + ' OR '.join(drug_any(x) for x in ["warfarin","apixaban","rivaroxaban","enoxaparin","heparin"]) + ')'),
    ("Avapritinib + Azoles/CYP3A4i (fluconazole/voriconazole/posaconazole/clarithromycin/itraconazole)",
     '(' + ' OR '.join(drug_any(x) for x in ["fluconazole","voriconazole","posaconazole","clarithromycin","itraconazole"]) + ')'),
    ("Avapritinib + Antiplatelets (aspirin/clopidogrel)",
     '(' + ' OR '.join(drug_any(x) for x in ["aspirin","clopidogrel"]) + ')'),
]
for cname, cq in combos:
    n_c = faers_total(f"({drug_any('avapritinib')}) AND ({cq})")
    time.sleep(0.2)
    ich_c = faers_total(f"({drug_any('avapritinib')}) AND ({cq}) AND ({ae_q(AE['ICH'])})")
    time.sleep(0.2)
    plt_c = faers_total(f"({drug_any('avapritinib')}) AND ({cq}) AND ({ae_q(AE['Thrombocytopenia'])})")
    time.sleep(0.2)
    cog_c = faers_total(f"({drug_any('avapritinib')}) AND ({cq}) AND ({ae_q(AE['Cognitive'])})")
    time.sleep(0.2)
    print(f"  {cname}: total={n_c} | ICH={ich_c} ({100*ich_c/n_c if n_c else 0:.2f}%) | Plt={plt_c} ({100*plt_c/n_c if n_c else 0:.1f}%) | Cog={cog_c} ({100*cog_c/n_c if n_c else 0:.1f}%)")
    out_rows.append({"cohort": "CO_ADMIN", "drug": cname, "ae": "ICH/Plt/Cog", "a": ich_c, "n_drug": n_c, "n_cohort": ava_all, "pct": round(100*ich_c/n_c,2) if n_c else 0, "ror": "", "ci_lo": "", "ci_hi": "", "ic025": ""})

from pathlib import Path
csv_p = Path(__file__).resolve().parent / "faers_stratified_results.csv"
with open(csv_p, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
    w.writeheader()
    w.writerows(out_rows)
print("\nSaved:", csv_p)
