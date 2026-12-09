#!/usr/bin/env python3
"""Classify alpha hits with screen1's classify() verbatim (in_clade=None),
dedup to species level using ref_28211.json organism names."""
import json, os, re, sys
sys.path.insert(0, "/home/hatch/workspace/crtx-bacteria/screen3/work")
from classify_screen3 import classify, species_key

WORK = os.path.dirname(os.path.abspath(__file__))
ginfo = {g["accession"]: g for g in json.load(open(os.path.join(WORK, "ref_28211.json")))}
ev = json.load(open(os.path.join(WORK, "alpha_hits_eval.json")))
cands = []
for e in ev:
    genome, prot = e["accession"].split("|")
    org = ginfo.get(genome, {}).get("organism_name", "")
    idmax = max(e["id_aki"] or 0, e["id_pan"] or 0)
    v = classify(prot, e["hmm_bits"], idmax, e["length"], e["motifs"], None)
    cands.append({"source": "proteome-HMM(alpha)", "accession": prot, "genome": genome,
                  "organism": org, "species": species_key(org)[0], "unit_level": species_key(org)[1],
                  "length": e["length"], "hmm_bits": e["hmm_bits"], "id_aki": e["id_aki"],
                  "id_pan": e["id_pan"], "idmax": idmax, "motifs": e["motifs"], "verdict": v,
                  "seq": e["seq"]})
rank = {"確実": 0, "候補": 1, "要検討": 2, "偽陽性の疑い": 3}
bysp = {}
for c in cands:
    if c["species"] is None or c["unit_level"] == "genus-only": continue
    cur = bysp.get(c["species"])
    if cur is None or (rank[c["verdict"]], -(c["hmm_bits"] or 0)) < (rank[cur["verdict"]], -(cur["hmm_bits"] or 0)):
        bysp[c["species"]] = c
from collections import Counter
print("hits evaluated:", len(cands))
print("species-level:", len(bysp), Counter(c["verdict"] for c in bysp.values()))
json.dump({"candidates": cands, "species": sorted(bysp.values(), key=lambda c: c["species"])},
          open(os.path.join(WORK, "alpha_classified.json"), "w"), ensure_ascii=False, indent=1)
for c in sorted(bysp.values(), key=lambda c: -(c["hmm_bits"] or 0)):
    print(c["verdict"], c["species"], c["accession"], c["genome"], round(c["hmm_bits"], 1), round(c["idmax"], 1), c["length"])
