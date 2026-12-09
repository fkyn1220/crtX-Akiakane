# -*- coding: utf-8 -*-
"""
screen23: 感度分析パッケージ
A. 属レベルデレプリケーション（各属1代表種＝CrtX medoid）での型比率・crtZ位置・科構成の再計算
B. 完全ゲノムサブセット（screen19で1コンティグと記録された52件）での再現率
入力は既存成果物のみ（台帳・主リストは読み取り専用）。
"""
import csv, json, re
from collections import Counter, defaultdict

BASE = "/home/hatch/workspace/crtx-bacteria"
OUT = f"{BASE}/screen23/work"

# ---------- 主集合399件と型解決（層別図スクリプトと同一手順） ----------
assign = {}
with open(f"{BASE}/screen6/work/subfamily_assignment.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        assign[r["accession"]] = r
main = [r for r in assign.values() if r["verdict"] == "確実"]
assert len(main) == 399, len(main)

md_cluster = {}
with open(f"{BASE}/crtXリスト_ガンマプロテオバクテリア.md") as fh:
    for line in fh:
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) >= 8 and cells[2] and not cells[2].startswith("アクセッション"):
                md_cluster[cells[2]] = cells[7]

def cluster_of(acc):
    ct = md_cluster.get(acc) or assign[acc]["cluster_type_screen2"]
    return ct

for r in main:
    r["type_final"] = cluster_of(r["accession"])

type_full = Counter(r["type_final"] for r in main)
print("全件 型内訳:", dict(type_full))

# ---------- CrtX アラインメントから属内 medoid を選ぶ ----------
seqs = {}
name = None
with open(f"{BASE}/screen6/work/main_set_aln.faa") as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
assert len(seqs) == 399
L = len(next(iter(seqs.values())))
assert all(len(s) == L for s in seqs.values())

def pid(a, b):
    sa, sb = seqs[a], seqs[b]
    comp = ident = 0
    for x, y in zip(sa, sb):
        if x != "-" and y != "-":
            comp += 1
            if x == y:
                ident += 1
    return ident / comp if comp else 0.0

by_genus = defaultdict(list)
for r in main:
    by_genus[r["genus"]].append(r)

reps = []          # 代表レコード
rep_detail = []    # 選定の詳細
for genus, members in sorted(by_genus.items()):
    if genus == "未分類":
        # 属が付いていない環境・共生株は互いに別系統とみなし全件を代表単位とする
        for r in members:
            reps.append(r)
            rep_detail.append({"genus": genus, "accession": r["accession"],
                               "species": r["species"], "family": r["family"],
                               "type_final": r["type_final"], "genus_n": len(members),
                               "mean_pid_within_genus": None,
                               "rule": "属未分類のため個別に代表単位"})
        continue
    if len(members) == 1:
        r = members[0]
        reps.append(r)
        rep_detail.append({"genus": genus, "accession": r["accession"],
                           "species": r["species"], "family": r["family"],
                           "type_final": r["type_final"], "genus_n": 1,
                           "mean_pid_within_genus": None, "rule": "単一種の属"})
        continue
    scored = []
    for r in members:
        others = [m["accession"] for m in members if m["accession"] != r["accession"]]
        mp = sum(pid(r["accession"], o) for o in others) / len(others)
        scored.append((mp, len(seqs[r["accession"]].replace("-", "")), r))
    # medoid: 属内平均同一性が最大。同点は配列長→アクセッション順
    scored.sort(key=lambda t: (-t[0], -t[1], t[2]["accession"]))
    mp, _, r = scored[0]
    reps.append(r)
    rep_detail.append({"genus": genus, "accession": r["accession"],
                       "species": r["species"], "family": r["family"],
                       "type_final": r["type_final"], "genus_n": len(members),
                       "mean_pid_within_genus": round(mp, 4),
                       "rule": "属内medoid（CrtX平均同一性最大）"})

print(f"代表数: {len(reps)}（属数 {len(by_genus)}、うち未分類 {len(by_genus['未分類'])} 件は個別単位）")
type_derep = Counter(r["type_final"] for r in reps)
print("間引き後 型内訳:", dict(type_derep))
fam_full = Counter(r["family"] for r in main)
fam_derep = Counter(r["family"] for r in reps)
print("科 全件:", dict(fam_full))
print("科 間引き後:", dict(fam_derep))

# ---------- crtZ 位置（screen17） ----------
pos = {}
with open(f"{BASE}/screen17/work/position_analysis.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        pos[r["accession"]] = r
linked_types = ("完全クラスター型", "ほぼ完全クラスター型")
full_linked = [r for r in main if r["type_final"] in linked_types]
print("全件 連結型:", len(full_linked), "screen17に位置あり:",
      sum(1 for r in full_linked if r["accession"] in pos))
def edge_stats(records):
    sub = [r for r in records if r["type_final"] in linked_types and r["accession"] in pos]
    cats = Counter(pos[r["accession"]]["crtZ_cat"] for r in sub)
    return len(sub), cats
n_fl, c_fl = edge_stats(main)
n_dl, c_dl = edge_stats(reps)
print("crtZ位置 全件連結型:", n_fl, dict(c_fl))
print("crtZ位置 間引き後連結型:", n_dl, dict(c_dl))

# ---------- B. 完全ゲノム52件 ----------
gm = list(csv.DictReader(open(f"{BASE}/screen19/work/gene_matrix.tsv"), delimiter="\t"))
complete = [r for r in gm if r["contigs"] == "1"]
assert len(complete) == 52, len(complete)
comp_main = [r for r in complete if r["set"] == "main"]
comp_beta = [r for r in complete if r["set"] == "beta"]
pathway_ok = Counter(r["class"] for r in complete)
crtz_status = Counter(r["crtZ_status"] for r in complete)
crte_status = Counter(r["crtE_status"] for r in complete)
print("完全ゲノム52: 経路区分", dict(pathway_ok), "/ crtZ status", dict(crtz_status))

acc2row = {r["accession"]: r for r in main}
comp_types = Counter()
comp_linked_pos = []
for r in comp_main:
    m = acc2row.get(r["accession"])
    if m is None:
        comp_types["主集合に一致なし"] += 1
        continue
    comp_types[m["type_final"]] += 1
    if m["type_final"] in linked_types and r["accession"] in pos:
        comp_linked_pos.append(pos[r["accession"]]["crtZ_cat"])
print("完全ゲノム（主集合46件）型内訳:", dict(comp_types))
print("完全ゲノム 連結型の crtZ 位置:", Counter(comp_linked_pos), "n=", len(comp_linked_pos))

# ---------- 出力 ----------
with open(f"{OUT}/representatives.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["genus", "accession", "species", "family",
                                       "type_final", "genus_n",
                                       "mean_pid_within_genus", "rule"], delimiter="\t")
    w.writeheader(); w.writerows(rep_detail)
with open(f"{OUT}/complete_genomes52.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["accession", "species", "set", "family", "genus", "class",
                "crtZ_status", "cluster_type", "crtZ_cat_screen17"])
    for r in complete:
        m = acc2row.get(r["accession"]) if r["set"] == "main" else None
        w.writerow([r["accession"], r["species"], r["set"], r["family"], r["genus"],
                    r["class"], r["crtZ_status"],
                    m["type_final"] if m else "（β：主集合の型分類の枠外）",
                    pos[r["accession"]]["crtZ_cat"] if r["accession"] in pos else ""])

summary = {
    "type_full": dict(type_full), "type_derep": dict(type_derep),
    "n_reps": len(reps), "n_genera": len(by_genus),
    "fam_full": dict(fam_full), "fam_derep": dict(fam_derep),
    "edge_full": {"n": n_fl, "cats": dict(c_fl)},
    "edge_derep": {"n": n_dl, "cats": dict(c_dl)},
    "complete52": {"n": len(complete), "main": len(comp_main), "beta": len(comp_beta),
                   "pathway": dict(pathway_ok), "crtZ_status": dict(crtz_status),
                   "types_main": dict(comp_types),
                   "linked_crtZ_cat": dict(Counter(comp_linked_pos))},
}
with open(f"{OUT}/summary.json", "w") as fh:
    json.dump(summary, fh, ensure_ascii=False, indent=1)
print(json.dumps(summary, ensure_ascii=False, indent=1))
