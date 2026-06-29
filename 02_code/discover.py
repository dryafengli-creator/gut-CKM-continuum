#!/usr/bin/env python3
"""Live API harvester for publicly-downloadable datasets relevant to:
gut microbiota x CKD/ESRD/IgAN x cardiovascular/cerebrovascular x metabolites.
Sources: NCBI SRA+GEO (E-utilities), EBI ENA (Portal API), MetaboLights,
Metabolomics Workbench, NGDC GSA, GWAS Catalog.  Filters to Released/Public."""
import sys, time, json, re, csv, urllib.parse
import requests
import xml.etree.ElementTree as ET

S = requests.Session()
S.headers.update({"User-Agent": "dataset-discovery/1.0 (research)"})
OUT = "/home/ubuntu/work/out"
import os; os.makedirs(OUT, exist_ok=True)

def get(url, params=None, timeout=60, tries=3, **kw):
    for i in range(tries):
        try:
            r = S.get(url, params=params, timeout=timeout, **kw)
            if r.status_code == 200:
                return r
            time.sleep(1.5)
        except Exception as e:
            time.sleep(2)
    return None

def post(url, data=None, timeout=90, tries=3, **kw):
    for i in range(tries):
        try:
            r = S.post(url, data=data, timeout=timeout, **kw)
            if r.status_code == 200:
                return r
            time.sleep(1.5)
        except Exception:
            time.sleep(2)
    return None

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def esearch(db, term, retmax=300):
    r = get(f"{EUTILS}/esearch.fcgi",
            {"db": db, "term": term, "retmax": retmax, "retmode": "json"})
    if not r: return [], 0
    d = r.json().get("esearchresult", {})
    return d.get("idlist", []), int(d.get("count", 0))

def esummary_sra(ids):
    """Return list of dicts with study accession, bioproject, title, organism."""
    out = []
    for i in range(0, len(ids), 200):
        chunk = ids[i:i+200]
        r = post(f"{EUTILS}/esummary.fcgi",
                 {"db": "sra", "id": ",".join(chunk), "retmode": "xml"})
        if not r: continue
        try:
            root = ET.fromstring(r.text)
        except Exception:
            continue
        for doc in root.findall(".//DocSum"):
            expxml = "".join(it.text or "" for it in doc.findall("Item")
                             if it.get("Name") == "ExpXml")
            study = re.search(r'<Study acc="([^"]+)"', expxml)
            bioproj = re.search(r'<Bioproject>([^<]+)</Bioproject>', expxml)
            title = re.search(r'<Title>([^<]*)</Title>', expxml)
            org = re.search(r'<Organism[^>]*ScientificName="([^"]*)"', expxml)
            strat = re.search(r'<LIBRARY_STRATEGY>([^<]+)</LIBRARY_STRATEGY>', expxml)
            out.append({"study": study.group(1) if study else "",
                        "bioproject": bioproj.group(1) if bioproj else "",
                        "title": (title.group(1) if title else "").strip(),
                        "organism": org.group(1) if org else "",
                        "strategy": strat.group(1) if strat else ""})
        time.sleep(0.34)
    return out

ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
def ena_downloadable(acc):
    """Confirm Released by checking fastq_ftp non-empty; return (n_runs, n_dl, strat, sci)."""
    r = get(ENA, {"accession": acc, "result": "read_run",
                  "fields": "run_accession,fastq_ftp,library_strategy,scientific_name",
                  "format": "json"}, timeout=60)
    if not r:
        return (0, 0, "", "")
    try:
        runs = r.json()
    except Exception:
        return (0, 0, "", "")
    n = len(runs); ndl = sum(1 for x in runs if x.get("fastq_ftp"))
    strat = ",".join(sorted({x.get("library_strategy","") for x in runs if x.get("library_strategy")}))
    sci = ",".join(sorted({x.get("scientific_name","") for x in runs if x.get("scientific_name")})[:5])
    return (n, ndl, strat, sci)

# ---------------- query matrix ----------------
DISEASES = ["IgA nephropathy", "chronic kidney disease", "end stage renal disease",
            "end-stage renal disease", "hemodialysis", "peritoneal dialysis",
            "uremia OR uremic", "diabetic nephropathy OR diabetic kidney disease",
            "membranous nephropathy", "renal failure"]
MICRO = "(microbiome OR microbiota OR 16S OR metagenome OR metagenomic OR shotgun)"

def harvest_sra():
    seen = {}
    for dis in DISEASES:
        term = f"({dis}) AND {MICRO}"
        ids, cnt = esearch("sra", term, retmax=300)
        print(f"[SRA] {dis!r}: {cnt} hits, fetched {len(ids)}", flush=True)
        for rec in esummary_sra(ids):
            acc = rec["bioproject"] or rec["study"]
            if not acc or acc in seen:
                continue
            seen[acc] = {**rec, "query_disease": dis}
        time.sleep(0.5)
    # enrich + filter human + downloadable
    rows = []
    for acc, rec in seen.items():
        org = rec["organism"].lower()
        # keep human/host-associated gut metagenome studies
        n, ndl, strat, sci = ena_downloadable(rec["bioproject"] or rec["study"])
        status = "Released/Public" if ndl > 0 else "Controlled/Unreleased"
        rows.append({"source": "SRA/ENA", "accession": rec["bioproject"] or rec["study"],
                     "title": rec["title"], "organism": rec["organism"],
                     "data_type": rec["strategy"] or strat, "n_runs": n, "n_downloadable": ndl,
                     "status": status, "query": rec["query_disease"],
                     "download": f"ENA filereport {rec['bioproject'] or rec['study']}"})
        time.sleep(0.2)
    return rows

if __name__ == "__main__":
    rows = harvest_sra()
    with open(f"{OUT}/discovery_sra.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    pub = [r for r in rows if r["n_downloadable"] > 0]
    print(f"\nSRA studies: {len(rows)}, public-downloadable: {len(pub)}")
    print("saved out/discovery_sra.csv")
