#!/usr/bin/env python3
"""Per-id elink nuccore->assembly (batch elink pools links; per-id is unambiguous)."""
import json, time, urllib.request, urllib.parse

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
H = {"User-Agent": "screen19-resolve/1.0"}

def get_json(url):
    req = urllib.request.Request(url, headers=H)
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)

def post_esummary(db, ids):
    data = urllib.parse.urlencode({"db": db, "id": ",".join(ids), "retmode": "json"}).encode()
    req = urllib.request.Request(BASE + "esummary.fcgi", data=data, headers=H)
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)

targets = json.load(open("targets.json"))
todo = [r for r in targets if not r["gcf"] and r["nuc_acc"]]
accs = sorted(set(r["nuc_acc"] for r in todo))

# step 1: accession -> uid via esummary batches (worked before; redo and cache)
acc2uid = {}
for i in range(0, len(accs), 100):
    s = post_esummary("nuccore", accs[i:i + 100])
    res = s.get("result", {})
    for uid in res.get("uids", []):
        av = res[uid].get("accessionversion")
        if av:
            acc2uid[av] = uid
    time.sleep(0.4)
def uid_for(acc):
    if acc in acc2uid:
        return acc2uid[acc]
    base = acc.split(".")[0]
    for av, uid in acc2uid.items():
        if av.split(".")[0] == base:
            return uid
    return None

# step 2: per-id elink
acc2asm = {}
for n, a in enumerate(accs):
    u = uid_for(a)
    if not u:
        acc2asm[a] = {"uid": None, "asm_uid": None}
        continue
    try:
        l = get_json(f"{BASE}elink.fcgi?dbfrom=nuccore&db=assembly&id={u}&retmode=json")
        asm = None
        for ls in l.get("linksets", []):
            for d in ls.get("linksetdbs", []):
                if d["dbto"] == "assembly" and d["links"]:
                    asm = str(d["links"][0])
        acc2asm[a] = {"uid": u, "asm_uid": asm}
    except Exception as e:
        acc2asm[a] = {"uid": u, "asm_uid": None, "error": str(e)}
    if n % 50 == 0:
        print(f"elink {n}/{len(accs)}", flush=True)
    time.sleep(0.34)

# step 3: assembly esummary
asm_uids = sorted(set(v["asm_uid"] for v in acc2asm.values() if v.get("asm_uid")))
asm_info = {}
for i in range(0, len(asm_uids), 100):
    s = post_esummary("assembly", asm_uids[i:i + 100])
    res = s.get("result", {})
    for uid in res.get("uids", []):
        d = res[uid]
        asm_info[uid] = {"gcf": d.get("assemblyaccession"), "name": d.get("assemblyname"),
                         "organism": d.get("organism"), "level": d.get("assemblylevel"),
                         "contig_count": d.get("contig_count"),
                         "total_length": d.get("total_length"),
                         "n50": d.get("contig_n50"),
                         "refseq_category": d.get("refseq_category")}
    time.sleep(0.4)

out = {}
for a, v in acc2asm.items():
    out[a] = {**v, **asm_info.get(v.get("asm_uid") or "", {})}
json.dump(out, open("nuc_resolution.json", "w"), indent=1, ensure_ascii=False)
ok = sum(1 for v in out.values() if v.get("gcf"))
print(f"DONE: {ok}/{len(accs)} resolved to GCF")
for a, v in out.items():
    if not v.get("gcf"):
        print("UNRESOLVED:", a, v)
