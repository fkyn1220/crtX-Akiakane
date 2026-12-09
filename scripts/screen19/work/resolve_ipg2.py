#!/usr/bin/env python3
"""Second-pass resolution for the 14 IPG failures.
Priority: (1) IPG row whose nucleotide accession == F2 nuc_acc (exact source contig);
(2) organism name == species or species+strain suffix; (3) WGS-master elink.
For UPI targets, use the RefSeq WP_ accession identified by screen14.
"""
import json, time, urllib.request, urllib.parse

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
H = {"User-Agent": "screen19-ipg2/1.0"}
WP_MAP = {"UPI001CA4026B": "WP_222888763.1", "UPI002553C297": "WP_285349854.1",
          "UPI0004BA3714": "WP_036986710.1"}

targets = json.load(open("targets.json"))
todo = [r for r in targets if not r["gcf"]]
print(f"{len(todo)} targets in second pass", flush=True)

def fetch_ipg(protein):
    url = f"{BASE}efetch.fcgi?db=protein&id={urllib.parse.quote(protein)}&rettype=ipg&retmode=text"
    req = urllib.request.Request(url, headers=H)
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read().decode("utf-8", "replace")

def norm_nuc(a):
    a = a.replace("NZ_", "")
    return a.split(".")[0]

def get_json(url):
    req = urllib.request.Request(url, headers=H)
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)

log = {}
for r in todo:
    protein = WP_MAP.get(r["accession"]) or r.get("mapped_protein") or r["accession"]
    entry = {"protein": protein, "method": None, "rows": []}
    chosen = None
    try:
        txt = fetch_ipg(protein)
        rows = []
        for ln in txt.splitlines()[1:]:
            p = ln.split("\t")
            if len(p) >= 11:
                rows.append({"nuc": p[2], "organism": p[8], "strain": p[9], "assembly": p[10]})
        entry["rows"] = rows
        asm_rows = [c for c in rows if c["assembly"]]
        # (1) nuc exact match
        if r["nuc_acc"]:
            m = [c for c in asm_rows if norm_nuc(c["nuc"]) == norm_nuc(r["nuc_acc"])]
            if m:
                m.sort(key=lambda c: 0 if c["assembly"].startswith("GCF") else 1)
                chosen, entry["method"] = m[0], "ipg_nuc_match"
        # (2) organism match
        if not chosen:
            m = [c for c in asm_rows if c["organism"] == r["species"]]
            if not m:
                m = [c for c in asm_rows if c["organism"].startswith(r["species"] + " ")]
            if m:
                m.sort(key=lambda c: 0 if c["assembly"].startswith("GCF") else 1)
                chosen, entry["method"] = m[0], "ipg_organism_match"
    except Exception as e:
        entry["error"] = str(e)
    time.sleep(0.4)
    # (3) WGS master elink
    if not chosen and r["nuc_acc"]:
        base = r["nuc_acc"].split(".")[0]
        # WGS contig pattern: 4 letters + 2 digits (version) + 6 digits (contig no.)
        if len(base) >= 12 and base[:4].isalpha() and base[4:6].isdigit():
            master = base[:6] + "0000000"[:13 - len(base)] + base[6:8]
            master = base[:4] + base[4:6] + "000000" + ".1"
            try:
                s = get_json(f"{BASE}esearch.fcgi?db=nuccore&term={master}[Accession]&retmode=json")
                ids = s["esearchresult"]["idlist"]
                if ids:
                    l = get_json(f"{BASE}elink.fcgi?dbfrom=nuccore&db=assembly&id={ids[0]}&retmode=json")
                    for ls in l.get("linksets", []):
                        for d in ls.get("linksetdbs", []):
                            if d["dbto"] == "assembly" and d["links"]:
                                au = str(d["links"][0])
                                summ = get_json(f"{BASE}esummary.fcgi?db=assembly&id={au}&retmode=json")
                                doc = summ["result"][au]
                                chosen = {"assembly": doc.get("assemblyaccession"),
                                          "organism": doc.get("organism"), "strain": "",
                                          "nuc": master}
                                entry["method"] = "wgs_master_elink"
                time.sleep(0.4)
            except Exception as e:
                entry["wgs_error"] = str(e)
    entry["chosen"] = chosen
    log[r["accession"]] = entry
    if chosen:
        r["gcf"] = chosen["assembly"]
        r["gcf_source"] = entry["method"]
        print("RESOLVED", r["accession"], r["species"], "->", chosen["assembly"], entry["method"], flush=True)
    else:
        print("STILL", r["accession"], r["species"], "| rows:", len(entry["rows"]), flush=True)

json.dump(log, open("ipg2_resolution.json", "w"), indent=1, ensure_ascii=False)
json.dump(targets, open("targets.json", "w"), indent=1, ensure_ascii=False)
print("with gcf now:", sum(1 for r in targets if r["gcf"]), "/", len(targets))
