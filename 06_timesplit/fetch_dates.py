"""Earliest Phase 3 breast cancer trial start date per drug, from ClinicalTrials.gov API v2."""
import pandas as pd, requests, re, time, json
d = pd.read_csv("../05_comagnet/benchmark/open_targets_breast_cancer_drug_targets.csv")
p = d[d.stage_breast_cancer.isin(["PHASE_3", "APPROVAL", "PHASE_2_3"])]
SALTS = r"\b(HYDROCHLORIDE|DIHYDROCHLORIDE|MESYLATE|DIMESYLATE|SODIUM|POTASSIUM|CALCIUM|MAGNESIUM|ACETATE|CITRATE|TARTRATE|BITARTRATE|MALEATE|FUMARATE|SUCCINATE|SULFATE|PHOSPHATE|TOSYLATE|DITOSYLATE|BESYLATE|HYDROBROMIDE|LACTATE|MALATE|MONOHYDRATE|HYDRATE|TRIHYDRATE|ANHYDROUS|DIPROPIONATE|PROPIONATE|HEMIFUMARATE|BROMIDE|CHLORIDE|DISODIUM|ESYLATE|EDISYLATE|PAMOATE|XINAFOATE)\b"
out = []
for did, name in p[["drug_id", "drug"]].drop_duplicates().itertuples(index=False):
    q = re.sub(SALTS, "", name).strip()
    dates, ncts, url, token = [], [], "https://clinicaltrials.gov/api/v2/studies", None
    for _ in range(10):
        params = {"query.cond": "breast cancer", "query.intr": q, "filter.advanced": "AREA[Phase]PHASE3",
                  "fields": "NCTId,StartDate", "pageSize": 1000}
        if token: params["pageToken"] = token
        r = requests.get(url, params=params, timeout=60); r.raise_for_status(); js = r.json()
        for s in js.get("studies", []):
            ps = s["protocolSection"]; dt = ps.get("statusModule", {}).get("startDateStruct", {}).get("date")
            if dt: dates.append(dt); ncts.append(ps["identificationModule"]["nctId"])
        token = js.get("nextPageToken")
        if not token: break
        time.sleep(0.2)
    first = min(dates) if dates else None
    out.append({"drug_id": did, "drug": name, "query": q, "n_phase3_trials": len(dates),
                "first_phase3_start": first, "first_nct": ncts[dates.index(first)] if first else None})
    time.sleep(0.2)
pd.DataFrame(out).to_csv("drug_first_phase3_breast.csv", index=False)
print(len(out), sum(o["first_phase3_start"] is None for o in out))
