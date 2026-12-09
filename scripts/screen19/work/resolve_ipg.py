#!/usr/bin/env python3
"""Resolve remaining targets via NCBI IPG report of their crtX protein.
Rule (same as screen14): organism name must exactly match the ledger species;
prefer the row whose nucleotide accession equals the F2 nuc_acc; prefer GCF.
"""
import json, time, urllib.request, urllib.parse

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
H = {"User-Agent": "screen19-ipg/1.0"}

targets = json.load(open("targets.json"))
res = json.load(open("nuc_resolution.json"))
for r in targets:
    if not r["gcf"] and r["nuc_acc"] in res and res[r["nuc_acc"]].get("gcf"):
        r["gcf"] = res[r["nuc_acc"]]["gcf"]
        r["gcf_source"] = "elink_nuccore_assembly"

todo = [r for r in targets if not r["gcf"]]
print(f"{len(todo)} targets unresolved", flush=True)

def fetch_ipg(protein):
    url = (f"{BASE}efetch.fcgi?db=protein&id={urllib.parse.quote(protein)}"
           f"&rettype=ipg&retmode=text")
    req = urllib.request.Request(url, headers=H)
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read().decode("utf-8", "replace")

results = {}
for r in todo:
    protein = r.get("mapped_protein") or r["accession"]
    entry = {"protein": protein, "chosen": None, "n_rows": 0, "error": None}
    try:
        txt = fetch_ipg(protein)
        lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("Id\t")]
        entry["n_rows"] = len(lines)
        cands = []
        for ln in lines:
            p = ln.split("\t")
            # IPG columns: Id Source NucleotideAccession Start Stop Strand Protein ProteinName Organism Strain Assembly
            if len(p) < 11:
                continue
            # columns: 0 Id, 1 Source, 2 NucAcc, 3 Start, 4 Stop, 5 Strand,
            # 6 Protein, 7 ProteinName, 8 Organism, 9 Strain, 10 Assembly
            nuc, org, strain, asm = p[2], p[8], p[9], p[10]
            cands.append({"nuc": nuc, "organism": org, "strain": strain, "assembly": asm})
        match = [c for c in cands if c["organism"] == r["species"] and c["assembly"]]
        if match:
            def rank(c):
                return (0 if r["nuc_acc"] and c["nuc"] == r["nuc_acc"] else 1,
                        0 if c["assembly"].startswith("GCF") else 1)
            match.sort(key=rank)
            entry["chosen"] = match[0]
            entry["n_match"] = len(match)
    except Exception as e:
        entry["error"] = str(e)
    results[r["accession"]] = entry
    time.sleep(0.4)

json.dump(results, open("ipg_resolution.json", "w"), indent=1, ensure_ascii=False)
ok = 0
for r in todo:
    e = results[r["accession"]]
    if e["chosen"]:
        r["gcf"] = e["chosen"]["assembly"]
        r["gcf_source"] = "ipg"
        r["ipg_strain"] = e["chosen"]["strain"]
        r["ipg_nuc"] = e["chosen"]["nuc"]
        ok += 1
json.dump(targets, open("targets.json", "w"), indent=1, ensure_ascii=False)
print(f"IPG resolved {ok}/{len(todo)}")
for r in todo:
    if not r["gcf"]:
        e = results[r["accession"]]
        print("STILL UNRESOLVED:", r["accession"], "|", r["species"], "| rows:", e["n_rows"],
              "| err:", e["error"])
