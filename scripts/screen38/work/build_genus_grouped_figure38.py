# -*- coding: utf-8 -*-
"""
細菌 crtX 論文 図（本文用・属グルーピング版）: 系統樹＋属レベル形質要約
- 左: screen6 CrtX 主系統樹を screen23 の属代表50件に剪定した矩形系統図（枝長あり）
- 行: 属代表50行（41命名属 + 属未分類9件を個別単位）。ラベルは「属名 (n=属内の確実件数)」
- 列:
    1. 科（Family）の色帯
    2. クラスター型の属内構成（積み上げ横バー, 割合）。代表種自身の型はバー右脇のドットで表示
    3. crtZ 配置の属内内訳（クラスター内/別座位 の積み上げバー, 不明・未検証はグレー）
    4. crtW: 属内の確定保有種数（0は –, 判定保留のみは U）
    5. SF 所属: 代表種が SF1 か未割当（Cronobacter）か
    6. プラスミド: 属内のプラスミド確認件数（screen20 の208件判定の範囲）
    7. 完全ゲノム: ●=代表種が完全ゲノム / ○=属内に完全ゲノムあり / –=なし
- 落とした列: crtX（全件保有）, CCO候補（4件のみ。399件版=補足図に残置）,
  crtE/B/I/Y 個別列（検証済み391種で全件完備のため図注で一文処理）
データ出典: screen38/work/trait_matrix38.tsv（399件の統合表、型は screen35 座標ベース再分類）, screen19 gene_matrix.tsv（属）,
  screen23/work/representatives.tsv（代表選定）, screen6/work/subfamily_assignment.tsv（SF）
出力: figures/系統樹_属グルーピング図.{png,pdf,svg}, screen38/work/genus_trait_summary38.tsv
"""
import csv
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
import matplotlib.font_manager as fm

BASE = "/home/hatch/workspace/crtx-bacteria"

for f in fm.findSystemFonts():
    if "NotoSansCJK" in f and ("Regular" in f or "Bold" in f):
        fm.fontManager.addfont(f)
plt.rcParams["font.family"] = "Noto Sans CJK JP"

# ---------------- 樹の読み込みと剪定 ----------------
tree_str = open(f"{BASE}/screen6/work/crtx_main_tree.treefile").read()

class Node:
    __slots__ = ("name", "length", "children", "parent")
    def __init__(self, name="", length=0.0):
        self.name, self.length, self.children, self.parent = name, length, [], None

def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0
    def parse():
        nonlocal pos
        node = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                child = parse(); child.parent = node; node.children.append(child)
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        start = pos
        while pos < len(s) and s[pos] not in ":,()": pos += 1
        node.name = s[start:pos]
        if pos < len(s) and s[pos] == ":":
            pos += 1; start = pos
            while pos < len(s) and s[pos] not in ",()": pos += 1
            node.length = float(s[start:pos])
        return node
    return parse()

root = parse_newick(tree_str)

# ---------------- データ読み込み ----------------
gm = {}
with open(f"{BASE}/screen19/work/gene_matrix.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main": gm[r["accession"]] = r

tm = {}
with open(f"{BASE}/screen38/work/trait_matrix38.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        tm[r["accession"]] = r
assert len(tm) == 399

sf = {}
with open(f"{BASE}/screen6/work/subfamily_assignment.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        sf[r["accession"]] = r["subfamily"]

reps = []
with open(f"{BASE}/screen23/work/representatives.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        reps.append(r)
assert len(reps) == 50

def norm_type(t):
    return (t.replace("クラスター型", "").replace("（crtZ分離）", "")
             .replace("crtX単独型", "単独型"))

# 属ごとの種 accession リスト（命名属）
genus_members = defaultdict(list)
for a, r in tm.items():
    g = gm[a]["genus"]
    if g != "未分類":
        genus_members[g].append(a)

# 表示単位の構築: 命名属は属単位、未分類は代表 accession の単独単位
units = []  # dict: key, label, rep_acc, members(list of accession), family, genus_n
SHORT_UNCL = {
    "Enterobacteriaceae bacterium DC260": "Enterobacteriaceae bacterium DC260",
    "Enterobacteriaceae bacterium DC413": "Enterobacteriaceae bacterium DC413",
    "Enterobacteriaceae bacterium DC416": "Enterobacteriaceae bacterium DC416",
    "bacteria symbiont BFo2 of Frankliniella occidentalis": "bacteria symbiont BFo2",
    "Pseudomonadaceae bacterium SI-3": "Pseudomonadaceae bacterium SI-3",
    "Pseudomonadales bacterium RIFCSPHIGHO2_01_FULL_64_12": "Pseudomonadales bacterium RIFCSPHIGHO2",
    "Lysobacteraceae bacterium NML93-0399": "Lysobacteraceae bacterium NML93-0399",
    "Type-D symbiont": "Type-D symbiont",
    "gamma proteobacterium": "gamma proteobacterium",
}
for r in reps:
    acc = r["accession"]
    if r["genus"] != "未分類":
        members = genus_members[r["genus"]]
        assert len(members) == int(r["genus_n"]), (r["genus"], len(members), r["genus_n"])
        label = f"{r['genus']} (n={r['genus_n']})"
        if r["genus"] == "Pseudomonas":
            label = "★ " + label
        units.append(dict(key=r["genus"], label=label, rep_acc=acc,
                          members=members, family=r["family"], genus_n=int(r["genus_n"])))
    else:
        sp = r["species"]
        label = SHORT_UNCL.get(sp, sp)
        units.append(dict(key=acc, label=label, rep_acc=acc,
                          members=[acc], family=tm[acc]["family"], genus_n=1))
total = sum(u["genus_n"] for u in units)
assert total == 399, total
by_rep = {u["rep_acc"]: u for u in units}
keep = set(by_rep)

# ---------------- 剪定 ----------------
def prune(node):
    if not node.children:
        return node if node.name in keep else None
    kept = []
    for c in node.children:
        pc = prune(c)
        if pc is not None: kept.append(pc)
    if not kept: return None
    if len(kept) == 1:
        child = kept[0]
        child.length += node.length
        child.parent = node.parent
        return child
    node.children = kept
    for c in kept: c.parent = node
    return node

new_root = prune(root)
assert new_root is not None

def leaves(node):
    if not node.children: return [node]
    out = []
    for c in node.children: out.extend(leaves(c))
    return out

tips = [l.name for l in leaves(new_root)]
assert len(tips) == 50, len(tips)
tip_y = {a: i for i, a in enumerate(tips)}

node_x = {}
def set_x(node, x=0.0):
    node_x[node] = x
    for c in node.children: set_x(c, x + c.length)
set_x(new_root)
max_x = max(node_x[l] + 0 for l in leaves(new_root))

def node_y(node):
    if not node.children: return tip_y[node.name]
    return sum(node_y(c) for c in node.children) / len(node.children)

# ---------------- 属レベル集計 ----------------
CTYPE_ORDER = ["完全", "ほぼ完全", "単独型", "部分", "不明"]
def ctype_group(ct):
    return ct if ct in CTYPE_ORDER else "不明"  # 判定不能・未判定を「不明」に統合

summary_rows = []
for a in tips:
    u = by_rep[a]
    mem = u["members"]
    tc = Counter(ctype_group(tm[m]["cluster_type"]) for m in mem)
    zc = Counter()
    for m in mem:
        z = tm[m]["crtZ_position"]
        zc[z if z in ("クラスター内", "別座位") else "不明・未検証"] += 1
    crtw_pos = sum(1 for m in mem if tm[m]["crtW"] == "保有")
    crtw_u = sum(1 for m in mem if tm[m]["crtW"] == "U")
    plas = sum(1 for m in mem if tm[m]["replicon"] == "プラスミド")
    judged = sum(1 for m in mem if tm[m]["replicon"] in ("プラスミド", "染色体"))
    comp = sum(1 for m in mem if tm[m]["complete_genome"] == "完全")
    rep_comp = tm[a]["complete_genome"] == "完全"
    rep_type_tm = tm[a]["cluster_type"]
    u.update(dict(type_counts=tc, z_counts=zc, crtw_pos=crtw_pos, crtw_u=crtw_u,
                  plasmid=plas, judged=judged, complete_n=comp, rep_complete=rep_comp,
                  rep_type=rep_type_tm, sf=sf.get(a, "")))
    summary_rows.append([
        u["key"], u["label"], a, tm[a]["species"], u["family"], u["genus_n"],
        *[tc.get(k, 0) for k in CTYPE_ORDER], rep_type_tm,
        zc.get("クラスター内", 0), zc.get("別座位", 0), zc.get("不明・未検証", 0),
        crtw_pos, crtw_u, plas, judged, comp, "yes" if rep_comp else "no", u["sf"],
    ])

with open(f"{BASE}/screen38/work/genus_trait_summary38.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["unit", "label", "rep_accession", "rep_species", "family", "genus_n",
                *[f"type_{k}" for k in CTYPE_ORDER], "rep_type",
                "crtZ_in", "crtZ_sep", "crtZ_unknown", "crtW_pos", "crtW_U",
                "plasmid_confirmed", "replicon_judged", "complete_in_genus",
                "rep_complete", "rep_SF"])
    w.writerows(summary_rows)

print("SF of reps:", Counter(u["sf"] for u in by_rep.values()))
print("plasmid:", {u["key"]: u["plasmid"] for u in by_rep.values() if u["plasmid"]})
print("crtW pos:", {u["key"]: u["crtw_pos"] for u in by_rep.values() if u["crtw_pos"]},
      "U:", {u["key"]: u["crtw_u"] for u in by_rep.values() if u["crtw_u"]})

# ---------------- 色定義（screen25 と統一） ----------------
FAM_COLORS = {
    "Erwiniaceae": "#4e79a7", "Pseudomonadaceae": "#f28e2b", "Enterobacteriaceae": "#e15759",
    "Halomonadaceae": "#76b7b2", "Lysobacteraceae": "#59a14f", "Yersiniaceae": "#edc948",
    "Pleomorphomonadaceae": "#b07aa1", "Alteromonadaceae": "#ff9da7", "未分類": "#bab0ac",
}
CTYPE_COLORS = {
    "完全": "#1b7837", "ほぼ完全": "#7fbc41",
    "単独型": "#8073ac", "部分": "#c51b8a", "不明": "#bdbdbd",
}
CRTZ_COLORS = {"クラスター内": "#1b7837", "別座位": "#e08214", "不明・未検証": "#d9d9d9"}
SF_COLORS = {"SF1": "#c6dbef", "SF_unassigned": "#e15759"}

# ---------------- 描画 ----------------
N = len(tips)
figW, figH = 11.69, 8.27  # A4横
fig = plt.figure(figsize=(figW, figH))
PANEL_BOT, PANEL_H = 0.190, 0.650  # 樹・行列の描画域（figure座標: 下端, 高さ）→ 上端 0.840

ax_tree = fig.add_axes([0.012, PANEL_BOT, 0.205, PANEL_H])
ax_lab  = fig.add_axes([0.220, PANEL_BOT, 0.205, PANEL_H])
ax_fam  = fig.add_axes([0.427, PANEL_BOT, 0.014, PANEL_H])
ax_bar1 = fig.add_axes([0.452, PANEL_BOT, 0.155, PANEL_H])
ax_bar2 = fig.add_axes([0.632, PANEL_BOT, 0.105, PANEL_H])
ax_w    = fig.add_axes([0.752, PANEL_BOT, 0.036, PANEL_H])
ax_sf   = fig.add_axes([0.793, PANEL_BOT, 0.040, PANEL_H])
ax_pl   = fig.add_axes([0.838, PANEL_BOT, 0.052, PANEL_H])
ax_cg   = fig.add_axes([0.895, PANEL_BOT, 0.040, PANEL_H])
for ax in (ax_tree, ax_lab, ax_fam, ax_bar1, ax_bar2, ax_w, ax_sf, ax_pl, ax_cg):
    ax.set_ylim(N - 0.5, -0.5)
    ax.axis("off")
ax_tree.set_xlim(0, max_x * 1.02)
ax_lab.set_xlim(0, 1)
ax_fam.set_xlim(0, 1)
ax_bar1.set_xlim(0, 1.14)
ax_bar2.set_xlim(0, 1.0)
for ax in (ax_w, ax_sf, ax_pl, ax_cg):
    ax.set_xlim(0, 1)

# 樹
def draw_tree(node):
    y = node_y(node)
    for c in node.children:
        cy = node_y(c)
        ax_tree.plot([node_x[node], node_x[c]], [y, y], color="#555555", lw=0.6)
        ax_tree.plot([node_x[c], node_x[c]], [y, cy], color="#555555", lw=0.6)
        draw_tree(c)
draw_tree(new_root)
# スケールバー（樹パネル内・左下に配置）
import matplotlib.transforms as mtr
bar_len = 0.5 if max_x > 1.2 else 0.1
blend = mtr.blended_transform_factory(ax_tree.transData, ax_tree.transAxes)
ax_tree.plot([0, bar_len], [0.015, 0.015], transform=blend, color="#333333", lw=1.2, clip_on=False)
ax_tree.text(bar_len / 2, -0.012, f"{bar_len} 置換/座位", transform=blend,
             fontsize=6.5, ha="center", va="top", color="#333333")

# ラベル・科帯・各列
for a in tips:
    u = by_rep[a]
    y = tip_y[a]
    ax_lab.text(0.01, y, u["label"], fontsize=7.6, va="center", ha="left")
    ax_fam.add_patch(Rectangle((0, y - 0.5), 1, 1.0,
                               facecolor=FAM_COLORS.get(u["family"], "#bab0ac"), edgecolor="none"))
    # クラスター型 積み上げバー + 代表種ドット
    x = 0.0
    for k in CTYPE_ORDER:
        frac = u["type_counts"].get(k, 0) / u["genus_n"]
        if frac <= 0: continue
        ax_bar1.add_patch(Rectangle((x, y - 0.38), frac, 0.76,
                                    facecolor=CTYPE_COLORS[k], edgecolor="white", linewidth=0.4))
        if frac >= 0.22:
            tc_col = "white" if k in ("完全", "部分") else "#222222"
            ax_bar1.text(x + frac / 2, y, f"{frac*100:.0f}", fontsize=6.2,
                         ha="center", va="center", color=tc_col)
        x += frac
    ax_bar1.plot([1.07], [y], marker="o", ms=5.5, color=CTYPE_COLORS.get(u["rep_type"], "#bdbdbd"),
                 mec="#333333", mew=0.5, clip_on=False)
    # crtZ 配置 積み上げバー
    x = 0.0
    for k in ("クラスター内", "別座位", "不明・未検証"):
        frac = u["z_counts"].get(k, 0) / u["genus_n"]
        if frac <= 0: continue
        ax_bar2.add_patch(Rectangle((x, y - 0.38), frac, 0.76,
                                    facecolor=CRTZ_COLORS[k], edgecolor="white", linewidth=0.4))
        if frac >= 0.24 and k != "不明・未検証":
            ax_bar2.text(x + frac / 2, y, f"{frac*100:.0f}", fontsize=6.2,
                         ha="center", va="center", color="white" if k == "クラスター内" else "#222222")
        x += frac
    # crtW
    if u["crtw_pos"] > 0:
        txt = str(u["crtw_pos"])
    elif u["crtw_u"] > 0:
        txt = "U"
    else:
        txt = "–"
    ax_w.text(0.5, y, txt, fontsize=7.6, ha="center", va="center",
              color="#762a83" if u["crtw_pos"] > 0 else "#555555",
              fontweight="bold" if u["crtw_pos"] > 0 else "normal")
    # SF
    ax_sf.add_patch(Rectangle((0.08, y - 0.38), 0.84, 0.76,
                              facecolor=SF_COLORS.get(u["sf"], "#d9d9d9"),
                              edgecolor="#9e9e9e", linewidth=0.3))
    ax_sf.text(0.5, y, "SF1" if u["sf"] == "SF1" else "未割当", fontsize=6.4,
               ha="center", va="center", color="#222222" if u["sf"] == "SF1" else "white")
    # プラスミド
    if u["plasmid"] > 0:
        ax_pl.add_patch(Rectangle((0.04, y - 0.38), 0.92, 0.76,
                                  facecolor="#762a83", edgecolor="none"))
        ax_pl.text(0.5, y, str(u["plasmid"]), fontsize=7.4, ha="center", va="center", color="white")
    else:
        ax_pl.text(0.5, y, "–", fontsize=7.6, ha="center", va="center", color="#888888")
    # 完全ゲノム
    if u["rep_complete"]:
        sym, sc = "●", "#252525"
    elif u["complete_n"] > 0:
        sym, sc = "○", "#252525"
    else:
        sym, sc = "–", "#888888"
    ax_cg.text(0.5, y, sym, fontsize=8.2, ha="center", va="center", color=sc)

# 列見出し
HEAD_Y = 0.853
def header(x, text, ha="left"):
    fig.text(x, HEAD_Y, text, fontsize=7.8, ha=ha, va="bottom", fontweight="bold")
header(0.427, "科", ha="center")
header(0.452, "クラスター型の属内構成（%）")
header(0.695, "crtZ 配置（%）", ha="center")
header(0.770, "crtW", ha="center")
header(0.813, "SF", ha="center")
header(0.864, "プラスミド", ha="center")
header(0.915, "完全ゲノム", ha="center")

# タイトル
fig.text(0.012, 0.965, "CrtX 系統樹（属代表 50 件）と属レベルの形質要約",
         fontsize=12.5, fontweight="bold", va="top")
fig.text(0.012, 0.928,
         "主系統樹（確実399件）を属の medoid 代表に剪定。バーは属内の割合を示し、属内のばらつきを隠さない。★ = Akiakane 株の属（Pseudomonas）",
         fontsize=7.6, va="top", color="#333333")

# 凡例
lx = 0.012
ly = 0.128
fig.text(lx, ly + 0.022, "科:", fontsize=7.2, va="center")
handles = [Patch(facecolor=c, label=k) for k, c in FAM_COLORS.items()]
leg1 = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.045, 0.156),
                  ncol=9, fontsize=6.8, frameon=False, handlelength=1.1, columnspacing=0.9)
fig.add_artist(leg1)
handles2 = [Patch(facecolor=CTYPE_COLORS[k], label=k) for k in CTYPE_ORDER]
handles2 += [Patch(facecolor=CRTZ_COLORS["クラスター内"], label="crtZ クラスター内"),
             Patch(facecolor=CRTZ_COLORS["別座位"], label="crtZ 別座位"),
             Patch(facecolor=CRTZ_COLORS["不明・未検証"], label="crtZ 不明・未検証")]
leg2 = fig.legend(handles=handles2, loc="upper left", bbox_to_anchor=(0.005, 0.104),
                  ncol=9, fontsize=6.8, frameon=False, handlelength=1.1, columnspacing=0.9)
fig.add_artist(leg2)
handles3 = [
    Patch(facecolor=SF_COLORS["SF1"], label="SF1"),
    Patch(facecolor=SF_COLORS["SF_unassigned"], label="SF 未割当"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#e08214", markeredgecolor="#333333",
           markersize=6, label="ドット = 代表種自身の型（バー右脇）"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#762a83", markersize=7,
           label="プラスミド確認（数字=属内の確認種数）"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#252525", markersize=6,
           label="● 代表種が完全ゲノム / ○ 属内に完全ゲノムあり"),
]
fig.legend(handles=handles3, loc="upper left", bbox_to_anchor=(0.005, 0.058),
           ncol=5, fontsize=6.8, frameon=False, handlelength=1.1, columnspacing=0.9)

# 図注
fig.text(0.012, 0.024,
         "注: crtE/B/I/Y/Z の経路遺伝子は検証済み391種すべてで完備（screen19）のため個別列は省略した。CCO/CCD 候補列は該当4件のみのため本図から落とし、399件版（補足図）に残した。\n"
         "プラスミド帰属は screen20 で判定できた208件の範囲（確認は Pantoea の15件のみ）。crtW の U は判定保留。属未分類の9件は個別単位として表示（n=1）。",
         fontsize=6.6, va="top", color="#444444")

for ext in ("png", "pdf", "svg"):
    kw = dict(dpi=300) if ext == "png" else {}
    fig.savefig(f"{BASE}/figures/系統樹_属グルーピング図.{ext}", facecolor="white", **kw)
print("saved. max_x =", round(max_x, 3), "bar_len =", bar_len)
