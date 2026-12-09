#!/usr/bin/env python3
"""Resolve UniParc UPI accessions (screen3's 123 new species) to source protein
accessions (prefer active RefSeq WP, else EMBL/EMBLWGS) via UniParc REST API."""
import json, time, urllib.request
ups = json.load(open("uniparc123.json"))
out = {}
for i, c in enumerate(ups):
    upi = c["accession"]
    url = f"https://rest.uniprot.org/uniparc/{upi}?format=json"
    got = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen4/1.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                d = json.load(r)
            break
        except Exception as e:
            got = str(e); time.sleep(3)
    else:
        out[upi] = {"species": c["species"], "error": got}; continue
    refs = d.get("uniParcCrossReferences", [])
    def pick(db, active_only=True):
        for x in refs:
            if x.get("database") == db and (x.get("active") or not active_only):
                return x.get("id")
        return None
    prot = pick("RefSeq") or pick("RefSeq", False) or pick("EMBL") or pick("EMBLWGS") or pick("EMBLWGS", False)
    out[upi] = {"species": c["species"], "protein": prot,
                "n_xrefs": len(refs)}
    if (i + 1) % 25 == 0: print(f"{i+1}/{len(ups)}", flush=True)
    time.sleep(0.15)
json.dump(out, open("uniparc123_resolved.json", "w"), ensure_ascii=False, indent=1)
ok = sum(1 for v in out.values() if v.get("protein"))
print(f"resolved: {ok}/{len(out)}")
