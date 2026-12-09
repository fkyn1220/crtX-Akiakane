# -*- coding: utf-8 -*-
"""
screen27 A案: 属グルーピング図の系統樹クリーニング版
screen26 からの変更点 (樹の処理のみ, 形質マトリクスと列構成は同一):
  1. 再根付け: SF1 クレード (支持100/100) の茎枝に根を置く
     → Cronobacter 代表が基部に分岐し, SF1 が冠クレードになる
  2. 低支持枝の解消: UFBoot < 80 の内部枝を多分岐 (ポリトミー) に潰す
     (閾値の根拠は screen27/結果.md。潰した本数を図注に明記)
  3. ラダー化: 子クレードをチップ数昇順に並べ替える
  4. 強い支持 (UFBoot>=95 かつ SH-aLRT>=80) の内部節にドットを付す
出力: figures/系統樹_属グルーピング図_改訂版.{png,pdf,svg}
      screen27/work/cleaned_tree.nwk
"""
import csv, json
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
import matplotlib.font_manager as fm

BASE = "/home/hatch/workspace/crtx-bacteria"
UF_THRESHOLD = 80.0

for f in fm.findSystemFonts():
    if "NotoSansCJK" in f and ("Regular" in f or "Bold" in f):
        fm.fontManager.addfont(f)
plt.rcParams["font.family"] = "Noto Sans CJK JP"

# ---------------- 樹の読み込み (支持ラベル保持) ----------------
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

def leaves(node):
    if not node.children: return [node]
    out = []
    for c in node.children: out.extend(leaves(c))
    return out
def tips_of(n): return frozenset(l.name for l in leaves(n))
def all_nodes(n):
    yield n
    for c in n.children: yield from all_nodes(c)
def parse_support(label):
    if not label or "/" not in label: return None
    a, b = label.split("/", 1)
    try: return float(a), float(b)
    except ValueError: return None

root = parse_newick(tree_str)

# ---------------- データ読み込み (screen26 と同一) ----------------
gm = {}
with open(f"{BASE}/screen19/work/gene_matrix.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main": gm[r["accession"]] = r
tm = {}
with open(f"{BASE}/screen38/work/trait_matrix38.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        tm[r["accession"]] = r
sf = {}
with open(f"{BASE}/screen6/work/subfamily_assignment.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        sf[r["accession"]] = r["subfamily"]
reps = []
with open(f"{BASE}/screen23/work/representatives.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        reps.append(r)
keep = set(r["accession"] for r in reps)

genus_members = defaultdict(list)
for a, r in tm.items():
    g = gm[a]["genus"]
    if g != "未分類": genus_members[g].append(a)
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
units = []
for r in reps:
    acc = r["accession"]
    if r["genus"] != "未分類":
        members = genus_members[r["genus"]]
        label = f"{r['genus']} (n={r['genus_n']})"
        if r["genus"] == "Pseudomonas": label = "★ " + label
        units.append(dict(key=r["genus"], label=label, rep_acc=acc,
                          members=members, family=r["family"], genus_n=int(r["genus_n"])))
    else:
        sp = r["species"]
        units.append(dict(key=acc, label=SHORT_UNCL.get(sp, sp), rep_acc=acc,
                          members=[acc], family=tm[acc]["family"], genus_n=1))
by_rep = {u["rep_acc"]: u for u in units}

# ---------------- 剪定 (screen26 と同一アルゴリズム) ----------------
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
assert len(leaves(new_root)) == 50

# ---------------- 1. 再根付け: SF1 茎枝 ----------------
sf1_reps = frozenset(a for a in keep if sf[a] == "SF1")
assert len(sf1_reps) == 49
T = next(n for n in all_nodes(new_root) if n.children and tips_of(n) == sf1_reps)
P = T.parent
assert P is new_root, "想定外: SF1冠ノードの親が剪定樹の根でない"
L = T.length
R = Node("", 0.0)
rest = P
rest.children = [c for c in P.children if c is not T]
rest.length = L / 2.0
rest.parent = R
T.length = L / 2.0
T.parent = R
R.children = [rest, T]
new_root = R
print(f"再根付け完了: 根の子 = {[(len(tips_of(c)), c.name) for c in R.children]}")

# ---------------- 2. UFBoot < 80 の内部枝を潰す ----------------
def depth(n):
    d = 0
    while n.parent is not None: d += 1; n = n.parent
    return d

collapsed = []       # 多分岐化した枝 (子が2つ以上)
collapsed_chain = [] # 再根付けで生じた1子ノードの吸収
changed = True
while changed:
    changed = False
    cands = [n for n in all_nodes(new_root)
             if n.children and n is not new_root and parse_support(n.name)
             and parse_support(n.name)[1] < UF_THRESHOLD]
    cands.sort(key=depth, reverse=True)
    for n in cands:
        if n.parent is None: continue
        par = n.parent
        idx = par.children.index(n)
        for c in n.children:
            c.length += n.length
            c.parent = par
        par.children[idx:idx + 1] = n.children
        (collapsed if len(n.children) >= 2 else collapsed_chain).append((n.name, len(tips_of(n))))
        n.parent = None; n.children = []
        changed = True
print(f"潰した内部枝: {len(collapsed)} 本 -> {collapsed}")
remaining = [parse_support(n.name) for n in all_nodes(new_root) if n.children and n is not new_root]
strong = sum(1 for s in remaining if s and s[1] >= 95 and s[0] >= 80)
print(f"残った内部枝: {len(remaining)} 本, うち強支持 (UF>=95 & SH>=80): {strong}")
print(f"根の子クレード数 (基部ポリトミーの大きさ): {len(new_root.children)}")

# ---------------- 3. ラダー化 (子クレードをチップ数昇順に) ----------------
def ladderize(n):
    for c in n.children: ladderize(c)
    n.children.sort(key=lambda c: len(tips_of(c)))
ladderize(new_root)

# cleaned tree を Newick で保存
def to_newick(n):
    if not n.children: return f"{n.name}:{n.length:.6f}"
    inner = ",".join(to_newick(c) for c in n.children)
    return f"({inner}){n.name}:{n.length:.6f}"
with open(f"{BASE}/screen27/work/cleaned_tree.nwk", "w") as fh:
    fh.write(to_newick(new_root).rstrip(":0.000000") + ";\n")
json.dump(dict(collapsed=collapsed, n_collapsed=len(collapsed),
               collapsed_chain=collapsed_chain,
               remaining_internal=len(remaining), strong=strong,
               root_children=len(new_root.children), threshold=UF_THRESHOLD),
          open(f"{BASE}/screen27/work/clean_summary.json", "w"), ensure_ascii=False, indent=1)

# ---------------- 座標計算 ----------------
tips = [l.name for l in leaves(new_root)]
tip_y = {a: i for i, a in enumerate(tips)}
node_x = {}
def set_x(node, x=0.0):
    node_x[node] = x
    for c in node.children: set_x(c, x + c.length)
set_x(new_root)
max_x = max(node_x[l] for l in leaves(new_root))
def node_y(node):
    if not node.children: return tip_y[node.name]
    return sum(node_y(c) for c in node.children) / len(node.children)

# ---------------- 属レベル集計 (screen26 と同一) ----------------
CTYPE_ORDER = ["完全", "ほぼ完全", "単独型", "部分", "不明"]
def ctype_group(ct): return ct if ct in CTYPE_ORDER else "不明"
for a in tips:
    u = by_rep[a]; mem = u["members"]
    tc = Counter(ctype_group(tm[m]["cluster_type"]) for m in mem)
    zc = Counter()
    for m in mem:
        z = tm[m]["crtZ_position"]
        zc[z if z in ("クラスター内", "別座位") else "不明・未検証"] += 1
    u.update(dict(type_counts=tc, z_counts=zc,
                  crtw_pos=sum(1 for m in mem if tm[m]["crtW"] == "保有"),
                  crtw_u=sum(1 for m in mem if tm[m]["crtW"] == "U"),
                  plasmid=sum(1 for m in mem if tm[m]["replicon"] == "プラスミド"),
                  complete_n=sum(1 for m in mem if tm[m]["complete_genome"] == "完全"),
                  rep_complete=(tm[a]["complete_genome"] == "完全"),
                  rep_type=tm[a]["cluster_type"], sf=sf.get(a, "")))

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
fig = plt.figure(figsize=(11.69, 8.27))
PANEL_BOT, PANEL_H = 0.190, 0.650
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
    ax.set_ylim(N - 0.5, -0.5); ax.axis("off")
ax_tree.set_xlim(0, max_x * 1.02)
ax_lab.set_xlim(0, 1); ax_fam.set_xlim(0, 1)
ax_bar1.set_xlim(0, 1.14); ax_bar2.set_xlim(0, 1.0)
for ax in (ax_w, ax_sf, ax_pl, ax_cg): ax.set_xlim(0, 1)

def draw_tree(node):
    y = node_y(node)
    for c in node.children:
        cy = node_y(c)
        ax_tree.plot([node_x[node], node_x[c]], [y, y], color="#555555", lw=0.6)
        ax_tree.plot([node_x[c], node_x[c]], [y, cy], color="#555555", lw=0.6)
        draw_tree(c)
    if node is not new_root and node.children:
        s = parse_support(node.name)
        if s and s[1] >= 95 and s[0] >= 80:
            ax_tree.plot([node_x[node]], [y], marker="o", ms=3.2,
                         color="#252525", clip_on=False, zorder=5)
draw_tree(new_root)
import matplotlib.transforms as mtr
bar_len = 0.5 if max_x > 1.2 else 0.1
blend = mtr.blended_transform_factory(ax_tree.transData, ax_tree.transAxes)
ax_tree.plot([0, bar_len], [0.015, 0.015], transform=blend, color="#333333", lw=1.2, clip_on=False)
ax_tree.text(bar_len / 2, -0.012, f"{bar_len} 置換/座位", transform=blend,
             fontsize=6.5, ha="center", va="top", color="#333333")

for a in tips:
    u = by_rep[a]; y = tip_y[a]
    ax_lab.text(0.01, y, u["label"], fontsize=7.6, va="center", ha="left")
    ax_fam.add_patch(Rectangle((0, y - 0.5), 1, 1.0,
                               facecolor=FAM_COLORS.get(u["family"], "#bab0ac"), edgecolor="none"))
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
    if u["crtw_pos"] > 0: txt = str(u["crtw_pos"])
    elif u["crtw_u"] > 0: txt = "U"
    else: txt = "–"
    ax_w.text(0.5, y, txt, fontsize=7.6, ha="center", va="center",
              color="#762a83" if u["crtw_pos"] > 0 else "#555555",
              fontweight="bold" if u["crtw_pos"] > 0 else "normal")
    ax_sf.add_patch(Rectangle((0.08, y - 0.38), 0.84, 0.76,
                              facecolor=SF_COLORS.get(u["sf"], "#d9d9d9"),
                              edgecolor="#9e9e9e", linewidth=0.3))
    ax_sf.text(0.5, y, "SF1" if u["sf"] == "SF1" else "未割当", fontsize=6.4,
               ha="center", va="center", color="#222222" if u["sf"] == "SF1" else "white")
    if u["plasmid"] > 0:
        ax_pl.add_patch(Rectangle((0.04, y - 0.38), 0.92, 0.76, facecolor="#762a83", edgecolor="none"))
        ax_pl.text(0.5, y, str(u["plasmid"]), fontsize=7.4, ha="center", va="center", color="white")
    else:
        ax_pl.text(0.5, y, "–", fontsize=7.6, ha="center", va="center", color="#888888")
    if u["rep_complete"]: sym, sc = "●", "#252525"
    elif u["complete_n"] > 0: sym, sc = "○", "#252525"
    else: sym, sc = "–", "#888888"
    ax_cg.text(0.5, y, sym, fontsize=8.2, ha="center", va="center", color=sc)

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

fig.text(0.012, 0.965, "CrtX 系統樹（属代表 50 件）と属レベルの形質要約［改訂版：低支持枝を解消］",
         fontsize=12.5, fontweight="bold", va="top")
fig.text(0.012, 0.928,
         "根は SF1 クレード（支持 100/100）の茎枝に置いた。UFBoot < 80 の内部枝は多分岐に潰し、残った枝のうち強支持（UFBoot ≥ 95 かつ SH-aLRT ≥ 80）の節に ● を付した。★ = Akiakane 株の属",
         fontsize=7.6, va="top", color="#333333")

lx = 0.012; ly = 0.128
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

fig.text(0.012, 0.024,
         f"注: 樹は主系統樹（確実399件）を属の medoid 代表に剪定し、SF1 の茎枝に再根付けしたもの。UFBoot < 80 の内部枝 {len(collapsed)} 本は多分岐に潰した（潰した枝の子は枝長を合算して接続）。\n"
         "クラスター型と crtZ 配置は screen35 の座標ベース再分類による（参照ゲノム座標＋DNA レベル確認。連結型は解像可能な 390 件の 95.1% を占め、crtZ のみの分離型は検証可能な範囲で 0 件。非連結は crtX だけが離れた型が実態）。\n"
         "crtE/B/I/Y/Z の経路遺伝子は検証済み391種すべてで完備（screen19）のため個別列は省略した。CCO/CCD 候補列は該当4件のみのため本図から落とし、399件版（補足図）に残した。\n"
         "プラスミド帰属は screen20 で判定できた208件の範囲（確認は Pantoea の15件のみ）。crtW の U は判定保留。属未分類の9件は個別単位として表示（n=1）。",
         fontsize=6.6, va="top", color="#444444")

for ext in ("png", "pdf", "svg"):
    kw = dict(dpi=300) if ext == "png" else {}
    fig.savefig(f"{BASE}/figures/系統樹_属グルーピング図_改訂版.{ext}", facecolor="white", **kw)
print("saved revised figure. max_x =", round(max_x, 3))
