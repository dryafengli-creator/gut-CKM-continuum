#!/usr/bin/env python3
"""Part 2: enrich SRA BioProjects with real titles; harvest GEO host transcriptomes,
MetaboLights + Metabolomics Workbench metabolomics, and NGDC GSA (China)."""
import time, json, re, csv, html
import requests
import xml.etree.ElementTree as ET

S = requests.Session(); S.headers.update({"User-Agent": "dataset-discovery/1.0"})
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
OUT = "/home/ubuntu/work/out"

def get(url, params=None, timeout=60, tries=3, **kw):
    for _ in range(tries):
        try:
            r = S.get(url, params=params, timeout=timeout, **kw)
            if r.status_code == 200: return r
            time.sleep(1.2)
        except Exception: time.sleep(2)
    return None

REL_KW = re.compile(r"kidney|renal|nephro|CKD|ESRD|ESKD|dialysis|haemodial|hemodial|uremi|uraemi|"
                    r"glomerul|IgA|nephropathy|cardiovascular|coronary|atheroscler|carotid|"
                    r"stroke|heart failure|myocard|TMAO|trimethylamine|indoxyl|p-cresyl|cresol|"
                    r"uremic toxin|microbiome|microbiota|gut|fecal|faecal|stool|metabolome", re.I)
HUMAN = re.compile(r"homo sapiens|human", re.I)

# ---------- 1. enrich SRA bioprojects ----------
def enrich_sra():
    import pandas as pd
    df = pd.read_csv(f"{OUT}/discovery_sra.csv")
    df = df[df.n_downloadable > 0].copy()
    accs = [a for a in df.accession.tolist() if str(a).startswith("PRJ")]
    # map PRJ -> bioproject UID
    rows = []
    for acc in accs:
        r = get(f"{EUTILS}/esearch.fcgi", {"db": "bioproject", "term": f"{acc}[bioproject]",
                                           "retmode": "json"})
        uid = None
        if r:
            ids = r.json().get("esearchresult", {}).get("idlist", [])
            uid = ids[0] if ids else None
        title = desc = org = ""
        if uid:
            r2 = get(f"{EUTILS}/esummary.fcgi", {"db": "bioproject", "id": uid, "retmode": "json"})
            if r2:
                try:
                    d = r2.json()["result"][uid]
                    title = d.get("project_title", "") or d.get("project_name", "")
                    desc = d.get("project_description", "")
                    org = d.get("organism_name", "")
                except Exception: pass
        meta = df[df.accession == acc].iloc[0]
        blob = f"{title} {desc}"
        rows.append({"source": "SRA/ENA", "accession": acc, "title": title[:140],
                     "organism": org or meta.organism, "data_type": meta.data_type,
                     "n_runs": meta.n_downloadable, "status": "Released/Public",
                     "human": bool(HUMAN.search(f"{org} {blob} {meta.organism}")),
                     "relevant": bool(REL_KW.search(blob)) ,
                     "download": f"https://www.ebi.ac.uk/ena/browser/view/{acc}"})
        time.sleep(0.34)
    return rows

# ---------- 2. GEO host transcriptomes ----------
def geo_search(term, retmax=40):
    r = get(f"{EUTILS}/esearch.fcgi", {"db": "gds", "term": term, "retmax": retmax, "retmode": "json"})
    if not r: return []
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    if not ids: return []
    r2 = get(f"{EUTILS}/esummary.fcgi", {"db": "gds", "id": ",".join(ids), "retmode": "json"})
    out = []
    if not r2: return out
    res = r2.json().get("result", {})
    for uid in res.get("uids", []):
        d = res[uid]
        out.append({"source": "GEO", "accession": d.get("accession", ""),
                    "title": d.get("title", "")[:140], "organism": d.get("taxon", ""),
                    "data_type": d.get("gdsType", ""), "n_runs": d.get("n_samples", ""),
                    "status": "Released/Public",
                    "human": bool(HUMAN.search(d.get("taxon", ""))),
                    "relevant": bool(REL_KW.search(d.get("title", "") + d.get("summary", ""))),
                    "download": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={d.get('accession','')}"})
    return out

GEO_QUERIES = [
    '(IgA nephropathy) AND (expression OR transcriptome OR RNA-seq) AND Homo sapiens[Organism]',
    '(chronic kidney disease OR CKD OR renal fibrosis) AND (expression profiling) AND Homo sapiens[Organism]',
    '(diabetic nephropathy OR diabetic kidney) AND (expression) AND Homo sapiens[Organism]',
    '(kidney) AND ("single cell" OR scRNA) AND Homo sapiens[Organism]',
    '(coronary artery disease OR atherosclerosis OR carotid plaque) AND expression AND Homo sapiens[Organism]',
    '(heart failure OR myocardial) AND expression AND Homo sapiens[Organism]',
    '(gut microbiome OR gut microbiota) AND (chronic kidney disease OR dialysis OR uremic)',
]

# ---------- 3. MetaboLights (EBI search) ----------
def metabolights(query, size=25):
    r = get("https://www.ebi.ac.uk/ebisearch/ws/rest/metabolights",
            {"query": query, "format": "json", "size": size, "fields": "id,name,description"})
    out = []
    if not r: return out
    for e in r.json().get("entries", []):
        f = e.get("fields", {})
        name = (f.get("name") or [""])[0]
        out.append({"source": "MetaboLights", "accession": e.get("id", ""),
                    "title": name[:140], "organism": "", "data_type": "Metabolomics",
                    "n_runs": "", "status": "Released/Public",
                    "human": True, "relevant": True,
                    "download": f"https://www.ebi.ac.uk/metabolights/{e.get('id','')}"})
    return out

# ---------- 4. Metabolomics Workbench ----------
def mwb(term):
    r = get(f"https://www.metabolomicsworkbench.org/rest/study/study_title/{term}/summary")
    out = []
    if not r: return out
    try: data = r.json()
    except Exception: return out
    items = data.values() if isinstance(data, dict) else data
    for d in items:
        if not isinstance(d, dict): continue
        out.append({"source": "MetabolomicsWB", "accession": d.get("study_id", ""),
                    "title": d.get("study_title", "")[:140], "organism": d.get("species", ""),
                    "data_type": "Metabolomics(" + str(d.get("analysis_type", "")) + ")",
                    "n_runs": d.get("number_of_samples", ""),
                    "status": "Released/Public" if d.get("release_date") else "Pending",
                    "human": bool(HUMAN.search(d.get("species", ""))),
                    "relevant": True,
                    "download": f"https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID={d.get('study_id','')}"})
    return out

# ---------- 5. NGDC GSA (China) ----------
def ngdc_gsa(term):
    out = []
    # try the GSA search results HTML page, parse CRA accessions
    for base in [f"https://ngdc.cncb.ac.cn/gsa/search?searchTerm={term}",
                 f"https://ngdc.cncb.ac.cn/gsa/?q={term}"]:
        r = get(base, timeout=40)
        if r and "CRA" in r.text:
            cras = sorted(set(re.findall(r"CRA\d{6,}", r.text)))
            for cra in cras[:20]:
                out.append({"source": "NGDC-GSA", "accession": cra, "title": "(check page)",
                            "organism": "", "data_type": "", "n_runs": "",
                            "status": "check Released", "human": True, "relevant": True,
                            "download": f"https://ngdc.cncb.ac.cn/gsa/browse/{cra}"})
            if out: break
    return out

if __name__ == "__main__":
    allrows = []
    print("[1/5] enriching SRA bioprojects ...", flush=True)
    sra = enrich_sra(); allrows += sra; print(f"   SRA enriched: {len(sra)}", flush=True)

    print("[2/5] GEO ...", flush=True)
    geo = []
    for q in GEO_QUERIES:
        g = geo_search(q); geo += g; print(f"   GEO {q[:45]!r}: {len(g)}", flush=True); time.sleep(0.5)
    allrows += geo

    print("[3/5] MetaboLights ...", flush=True)
    ml = []
    for q in ["chronic kidney disease", "hemodialysis uremic", "indoxyl sulfate p-cresyl",
              "trimethylamine TMAO kidney", "gut microbiome kidney", "fecal metabolome kidney"]:
        m = metabolights(q); ml += m; time.sleep(0.4)
    # dedup metabolights
    seen=set(); ml=[x for x in ml if not (x["accession"] in seen or seen.add(x["accession"]))]
    allrows += ml; print(f"   MetaboLights: {len(ml)}", flush=True)

    print("[4/5] Metabolomics Workbench ...", flush=True)
    mw = []
    for t in ["kidney", "renal", "uremic", "dialysis", "chronic kidney"]:
        mw += mwb(t); time.sleep(0.4)
    seen=set(); mw=[x for x in mw if not (x["accession"] in seen or seen.add(x["accession"]))]
    allrows += mw; print(f"   MetabolomicsWB: {len(mw)}", flush=True)

    print("[5/5] NGDC GSA ...", flush=True)
    gsa = []
    for t in ["chronic+kidney+disease+microbiome", "IgA+nephropathy", "hemodialysis+gut", "uremic+microbiota"]:
        gsa += ngdc_gsa(t); time.sleep(0.6)
    seen=set(); gsa=[x for x in gsa if not (x["accession"] in seen or seen.add(x["accession"]))]
    allrows += gsa; print(f"   NGDC-GSA: {len(gsa)}", flush=True)

    cols = ["source","accession","title","organism","data_type","n_runs","status","human","relevant","download"]
    with open(f"{OUT}/discovery_all.csv","w",newline="") as f:
        w=csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in allrows: w.writerow({k:r.get(k,"") for k in cols})
    print(f"\nTOTAL rows: {len(allrows)}; saved out/discovery_all.csv")
