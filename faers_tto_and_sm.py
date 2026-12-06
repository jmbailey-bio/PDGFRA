import json, math, time, statistics, urllib.request, urllib.parse, urllib.error
from datetime import datetime

BASE = "https://api.fda.gov/drug/event.json"

def fetch_json(params):
    url = BASE + "?" + urllib.parse.urlencode(params)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            if e.code == 429: time.sleep(1.5*(attempt+1)); continue
            raise
    return None

def parse_dt(s):
    if not s or len(s) != 8: return None
    try: return datetime.strptime(s, "%Y%m%d")
    except: return None

def drug_ps(name):
    return f'(patient.drug.openfda.generic_name:"{name}" OR patient.drug.openfda.brand_name:"{name}" OR patient.drug.medicinalproduct:"{name}") AND patient.drug.drugcharacterization:1'

def ae_q(pts):
    return "(" + " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts) + ")"

AE = {
    "ICH": ["HAEMORRHAGE INTRACRANIAL", "CEREBRAL HAEMORRHAGE", "SUBDURAL HAEMATOMA", "SUBARACHNOID HAEMORRHAGE"],
    "Cognitive": ["MEMORY IMPAIRMENT", "COGNITIVE DISORDER", "CONFUSIONAL STATE"],
    "Thrombocytopenia": ["THROMBOCYTOPENIA", "PLATELET COUNT DECREASED"],
}

# 1. Time-to-onset (days) & outcomes for Avapritinib ICH and Cognitive (sample up to 100 individual case reports each)
print("=== AVAPRITINIB TIME-TO-ONSET (TTO) & OUTCOME SEVERITY ===")
for label in ["ICH", "Cognitive"]:
    q = f"({drug_ps('avapritinib')}) AND ({ae_q(AE[label])})"
    d = fetch_json({"search": q, "limit": 100})
    if not d:
        print(f"  {label}: no results")
        continue
    total = d["meta"]["results"]["total"]
    res = d.get("results", [])
    ttos = []
    deaths = hosp = lt = 0
    for r in res:
        if str(r.get("seriousnessdeath")) == "1": deaths += 1
        if str(r.get("seriousnesshospitalization")) == "1": hosp += 1
        if str(r.get("seriousnesslifethreatening")) == "1": lt += 1
        # Event onset date vs avapritinib start date
        ev_dates = [parse_dt(r.get("receiptdate"))]
        # Prefer explicit reaction/event start date if available
        starts = []
        for dr in r.get("patient", {}).get("drug", []):
            mp = (dr.get("medicinalproduct") or "").lower()
            gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
            if "avapritinib" in mp or "ayvakit" in mp or "avapritinib" in gn:
                sd = parse_dt(dr.get("drugstartdate"))
                ed = parse_dt(dr.get("drugenddate"))
                if sd: starts.append((sd, ed))
        # Use earliest drugenddate or receiptdate if drugstartdate exists and drugenddate >= startdate (proxy for event/discontinuation) or event date
        # Better: OpenFDA stores event onset in summary/narrative rarely, or drugenddate/receivedate; check exact start->end (duration to event/stop)
        for sd, ed in starts:
            ref = ed
            if ref and ref >= sd:
                delta = (ref - sd).days
                if 0 <= delta <= 2000:
                    ttos.append(delta)
                    break
    med_tto = statistics.median(ttos) if ttos else float("nan")
    q25 = sorted(ttos)[len(ttos)//4] if len(ttos) >= 4 else float("nan")
    q75 = sorted(ttos)[(3*len(ttos))//4] if len(ttos) >= 4 else float("nan")
    print(f"  {label:10s} | Total={total:4d} (sampled {len(res):3d}) | Death={deaths}/{len(res)} ({100*deaths/len(res):.1f}%) | Hosp={hosp}/{len(res)} ({100*hosp/len(res):.1f}%) | LifeThreat={lt}/{len(res)} ({100*lt/len(res):.1f}%)")
    print(f"             | Dated start->stop/event n={len(ttos)} | Median={med_tto:.0f} days (IQR {q25:.0f}-{q75:.0f} d)")
    time.sleep(0.3)

# 2. Systemic Mastocytosis (SM) Cohort Stratification (avapritinib vs midostaurin)
SM_IND = '(patient.drug.drugindication:"SYSTEMIC MASTOCYTOSIS" OR patient.drug.drugindication:"MASTOCYTOSIS")'
d_sm = fetch_json({"search": SM_IND, "limit": 1})
n_sm = d_sm["meta"]["results"]["total"] if d_sm else 0
print(f"\n=== SYSTEMIC MASTOCYTOSIS (SM) STRATIFIED FAERS (N = {n_sm:,}) ===")
for dname in ["avapritinib", "midostaurin"]:
    nd_obj = fetch_json({"search": f"({SM_IND}) AND ({drug_ps(dname)})", "limit": 1})
    nd = nd_obj["meta"]["results"]["total"] if nd_obj else 0
    time.sleep(0.25)
    vals = []
    for k in ["ICH", "Thrombocytopenia", "Cognitive"]:
        ao = fetch_json({"search": f"({SM_IND}) AND ({drug_ps(dname)}) AND ({ae_q(AE[k])})", "limit": 1})
        a = ao["meta"]["results"]["total"] if ao else 0
        vals.append(f"{k}={a} ({100*a/nd if nd else 0:.2f}%)")
        time.sleep(0.25)
    print(f"  {dname:12s} (N={nd:5d}) | " + " | ".join(vals))
