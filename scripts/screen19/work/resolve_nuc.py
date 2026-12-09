#!/usr/bin/env python3
"""Resolve nuc_acc -> assembly (GCF) in batch via eutils esummary + elink."""
import json, time, urllib.request, urllib.parse, sys

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "screen19-resolve/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)

def post(db, ids, retmode="json"):
    data = urllib.parse.urlencode({"db": db, "id": ",".join(ids), "retmode": retmode}).encode()
    req = urllib.request.Request(BASE + "esummary.fcgi", data=data,
                                 headers={"User-Agent": "screen19-resolve/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)

targets = json.load(open("targets.json"))
todo = [r for r in targets if not r["gcf"] and r["nuc_acc"]]
accs = sorted(set(r["nuc_acc"] for r in todo))
print(f"{len(accs)} unique nuc_acc to resolve", flush=True)

acc2uid = {}
for i in range(0, len(accs), 100):
    batch = accs[i:i + 100]
    s = post("nuccore", batch)
    res = s.get("result", {})
    for uid in res.get("uids", []):
        av = res[uid].get("accessionversion") or res[uid].get("caption")
        if av:
            acc2uid[av] = uid
    # accessions without version in map: also map base accession
    print(f"esummary batch {i}: mapped {len(acc2uid)}", flush=True)
    time.sleep(0.4)

def uid_for(acc):
    if acc in acc2uid:
        return acc2uid[acc]
    base = acc.split(".")[0]
    for av, uid in acc2uid.items():
        if av.split(".")[0] == base:
            return uid
    return None

uid2acc = {}
for a in accs:
    u = uid_for(a)
    if u:
        uid2acc[u] = a
print(f"uids resolved: {len(uid2acc)} / {len(accs)}", flush=True)

uid2asm = {}
uids = list(uid2acc)
for i in range(0, len(uids), 100):
    batch = uids[i:i + 100]
    data = urllib.parse.urlencode({"dbfrom": "nuccore", "db": "assembly",
                                   "id": ",".join(batch), "retmode": "json"}).encode()
    req = urllib.request.Request(BASE + "elink.fcgi", data=data,
                                 headers={"User-Agent": "screen19-resolve/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        l = json.load(r)
    for ls in l.get("linksets", []):
        src = str(ls.get("ids", ["?"])[0])
        for d in ls.get("linksetdbs", []):
            if d["dbto"] == "assembly" and d["links"]:
                uid2asm[src] = str(d["links"][0])
    print(f"elink batch {i}: {len(uid2asm)} assemblies linked", flush=True)
    time.sleep(0.4)

asm_uids = sorted(set(uid2asm.values()))
asm_info = {}
for i in range(0, len(asm_uids), 100):
    batch = asm_uids[i:i + 100]
    s = post("assembly", batch)
    res = s.get("result", {})
    for uid in res.get("uids", []):
        d = res[uid]
        asm_info[uid] = {"gcf": d.get("assemblyaccession"), "name": d.get("assemblyname"),
                         "organism": d.get("organism"), "level": d.get("assemblylevel"),
                         "contig_count": d.get("contig_count"),
                         "total_length": d.get("total_length"),
                         "n50": d.get("contig_n50"),
                         "refseq_category": d.get("refseq_category")}
    print(f"assembly esummary batch {i}: {len(asm_info)}", flush=True)
    time.sleep(0.4)

out = {}
for a in accs:
    u = uid_for(a)
    au = uid2asm.get(u) if u else None
    out[a] = {"uid": u, "asm_uid": au, **(asm_info.get(au, {}) if au else {})}
json.dump(out, open("nuc_resolution.json", "w"), indent=1, ensure_ascii=False)
ok = sum(1 for v in out.values() if v.get("gcf"))
print(f"DONE: {ok}/{len(accs)} resolved to GCF")
for a, v in out.items():
    if not v.get("gcf"):
        print("UNRESOLVED:", a, v)
