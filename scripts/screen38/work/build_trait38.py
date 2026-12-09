#!/usr/bin/env python3
"""screen38: screen35 座標ベース再分類を受けた形質表の波及処理。

- screen38/work/trait_matrix38.tsv（build_tree_matrix_figure38.py が生成）を
  screen25/work/trait_matrix.tsv に書き戻す（下流スクリプトの参照先を新値に統一。
  screen29 版は screen38/work/trait_matrix29_backup.tsv に保全済み）。
- 属レベル集計 genus_trait_summary38.tsv を build_trait29 と同じ論理で作成する
  （型・crtZ 配置は screen35 の値）。
"""
import csv
from collections import Counter, defaultdict

BASE = "/home/hatch/workspace/crtx-bacteria"

rows = []
with open(f"{BASE}/screen38/work/trait_matrix38.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        rows.append(r)
assert len(rows) == 399, len(rows)
print("cluster_type:", Counter(r["cluster_type"] for r in rows))
print("crtZ_position:", Counter(r["crtZ_position"] for r in rows))

cols = ["accession", "species", "family", "cluster_type", "crtE", "crtB", "crtI", "crtY",
        "crtZ_position", "crtW", "cco", "complete_genome", "replicon"]
with open(f"{BASE}/screen25/work/trait_matrix.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in rows:
        w.writerow({c: r[c] for c in cols})
print("wrote screen25/work/trait_matrix.tsv (screen35 values)")

# ---- genus-level summary (build_trait29 logic, screen35 traits) ----
gm = {}
with open(f"{BASE}/screen19/work/gene_matrix.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main":
            gm[r["accession"]] = r
tm = {r["accession"]: r for r in rows}
reps = []
with open(f"{BASE}/screen23/work/representatives.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        reps.append(r)
genus_members = defaultdict(list)
for a in tm:
    g = gm[a]["genus"]
    if g != "未分類":
        genus_members[g].append(a)

CTYPE_ORDER = ["完全", "ほぼ完全", "単独型", "部分", "不明"]
def cgroup(ct):
    return ct if ct in CTYPE_ORDER else "不明"

out = []
for r in reps:
    acc = r["accession"]
    if r["genus"] != "未分類":
        mem = genus_members[r["genus"]]
        label, n = r["genus"], int(r["genus_n"])
    else:
        mem, label, n = [acc], gm[acc]["species"], 1
    tc = Counter(cgroup(tm[m]["cluster_type"]) for m in mem)
    zc = Counter()
    for m in mem:
        z = tm[m]["crtZ_position"]
        zc[z if z in ("クラスター内", "別座位") else "不明・未検証"] += 1
    row = {"unit": label, "rep_accession": acc, "n": n,
           "rep_type": tm[acc]["cluster_type"]}
    for k in CTYPE_ORDER:
        row[f"type_{k}"] = tc.get(k, 0)
    for k in ("クラスター内", "別座位", "不明・未検証"):
        row[f"z_{k}"] = zc.get(k, 0)
    out.append(row)

cols2 = list(out[0].keys())
with open(f"{BASE}/screen38/work/genus_trait_summary38.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols2, delimiter="\t")
    w.writeheader()
    for r in out:
        w.writerow(r)
print("wrote genus_trait_summary38.tsv:", len(out), "units")
for r in out:
    if r["unit"] in ("Pantoea", "Pseudomonas", "Cronobacter", "Leclercia"):
        print(r)
