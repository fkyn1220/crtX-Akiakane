# -*- coding: utf-8 -*-
"""
細菌 crtX 主系統樹（399件）の層別可視化
- 主系統樹（screen6, LG+G4, UFBoot/SH-aLRT）を SF1 ステム枝中点で再根付けし円形表示
- リング層別: クラスター型（screen35 の座標ベース再分類、screen38 で差し替え）/ 科 / SF所属
- F3 代表（主集合内 7件）と Akiakane 株をラベル表示
出力: figures/主系統樹_クラスター層別図.{png,pdf,svg}
"""
import csv, math
from collections import Counter, OrderedDict, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Patch
from matplotlib.lines import Line2D
import matplotlib.font_manager as fm

BASE = "/home/hatch/workspace/crtx-bacteria"

# ---------- フォント ----------
for f in fm.findSystemFonts():
    if "NotoSansCJK" in f and ("Regular" in f or "Bold" in f):
        fm.fontManager.addfont(f)
plt.rcParams["font.family"] = "Noto Sans CJK JP"

# ---------- 注釈データ ----------
assign = {}
with open(f"{BASE}/screen6/work/subfamily_assignment.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        assign[r["accession"]] = r

# クラスター型 = screen35 の座標ベース再分類（screen38 で差し替え）
md_cluster = {}
with open(f"{BASE}/screen35/台帳_再判定_座標ベース.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main":
            md_cluster[r["accession"]] = r["screen35_type"]

def cluster_of(acc):
    ct = md_cluster.get(acc) or assign[acc]["cluster_type_screen2"]
    if ct in ("検証不能", "判定不能"):
        return "検証不能・判定不能"
    if ct.startswith("対象外") or ct.startswith("未判定") or ct.startswith("判定不能"):
        return "検証不能・判定不能"
    return ct

F3 = {}
with open(f"{BASE}/screen6/work/F3_representatives.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        F3[r["accession"]] = r

# ---------- Newick パース ----------
class Node:
    __slots__ = ("name", "length", "children", "parent")
    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None

def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0
    def parse():
        nonlocal pos
        node = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                child = parse()
                child.parent = node
                node.children.append(child)
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(s) and s[pos] not in ":,()":
            pos += 1
        node.name = s[start:pos]
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in ",()":
                pos += 1
            node.length = float(s[start:pos])
        return node
    return parse()

tree_str = open(f"{BASE}/screen6/work/crtx_main_tree.treefile").read()
root = parse_newick(tree_str)

def leaves(node):
    if not node.children:
        return [node]
    out = []
    for c in node.children:
        out.extend(leaves(c))
    return out

all_leaves = leaves(root)
tip_names = [l.name for l in all_leaves]
assert len(tip_names) == 399, len(tip_names)
name2node = {l.name: l for l in all_leaves}

sf1_tips = {a for a in tip_names if assign[a]["subfamily"] == "SF1"}
out_tips = {a for a in tip_names if assign[a]["subfamily"] == "SF_unassigned"}
assert len(sf1_tips) == 392 and len(out_tips) == 7

def path_to_root(node):
    p = []
    while node is not None:
        p.append(node)
        node = node.parent
    return p

paths = [path_to_root(name2node[a]) for a in sf1_tips]
common = set(paths[0])
for p in paths[1:]:
    common &= set(p)
mrca_node = next(n for n in paths[0] if n in common)
sf1_parent = mrca_node.parent
stem_len = mrca_node.length
assert sf1_parent is not None

# ---------- 無根グラフ化して再根付け ----------
adj = defaultdict(list)
all_nodes = []
def collect(n):
    all_nodes.append(n)
    for c in n.children:
        collect(c)
collect(root)
for n in all_nodes:
    for c in n.children:
        adj[n].append((c, c.length))
        adj[c].append((n, c.length))

NEWROOT = "NEWROOT"
adj[mrca_node] = [(x, l) for (x, l) in adj[mrca_node] if x is not sf1_parent]
adj[sf1_parent] = [(x, l) for (x, l) in adj[sf1_parent] if x is not mrca_node]
adj[NEWROOT] = [(mrca_node, stem_len / 2.0), (sf1_parent, stem_len / 2.0)]

parent = {NEWROOT: None}
dist = {NEWROOT: 0.0}
stack = [NEWROOT]
dfs_order = []
while stack:
    cur = stack.pop()
    dfs_order.append(cur)
    nbrs = [(nb, l) for (nb, l) in adj[cur] if nb is not parent.get(cur)]
    for nb, l in reversed(nbrs):
        parent[nb] = cur
        dist[nb] = dist[cur] + l
        stack.append(nb)

children = defaultdict(list)
for node, par in parent.items():
    if par is not None:
        children[par].append(node)
dfs_index = {n: i for i, n in enumerate(dfs_order)}
for par in children:
    children[par].sort(key=lambda n: dfs_index[n])

leaf_order = [n for n in dfs_order if not children.get(n)]
assert len(leaf_order) == 399
leaf_names_ordered = [n.name for n in leaf_order]
print("先頭7件のSF:", dict(Counter(assign[a]["subfamily"] for a in leaf_names_ordered[:7])))
print("末尾7件のSF:", dict(Counter(assign[a]["subfamily"] for a in leaf_names_ordered[-7:])))

N = len(leaf_order)
GAP_DEG = 10.0
step = (360.0 - GAP_DEG) / N
def leaf_angle(i):
    return math.radians(90.0 - GAP_DEG / 2.0 - (i + 0.5) * step)
leaf_idx = {n: i for i, n in enumerate(leaf_order)}
angle_of = {}
span_of = {}
def compute_spans(node):
    if not children.get(node):
        i = leaf_idx[node]
        angle_of[node] = leaf_angle(i)
        span_of[node] = (angle_of[node], angle_of[node])
        return span_of[node]
    spans = [compute_spans(c) for c in children[node]]
    lo = min(s[0] for s in spans)
    hi = max(s[1] for s in spans)
    span_of[node] = (lo, hi)
    angle_of[node] = (lo + hi) / 2.0
    return span_of[node]
compute_spans(NEWROOT)

Dmax = max(dist[n] for n in leaf_order)
print("Dmax (root-to-tip max):", round(Dmax, 4))

def pol2xy(theta, r):
    return (r * math.cos(theta), r * math.sin(theta))

def support_ufboot(node):
    if isinstance(node, Node) and node.name and "/" in node.name:
        try:
            return float(node.name.split("/")[1])
        except Exception:
            return None
    return None

# ---------- カテゴリと色 ----------
CLUSTER_COLORS = OrderedDict([
    ("完全クラスター型", "#009E73"),
    ("ほぼ完全クラスター型", "#0072B2"),
    ("crtX単独型", "#CC79A7"),
    ("部分クラスター型", "#D55E00"),
    ("登録配列上は分離・ゲノム位置未検証", "#E69F00"),
    ("検証不能・判定不能", "#D8D8D8"),
])
FAMILY_COLORS = OrderedDict([
    ("Erwiniaceae", "#4477AA"),
    ("Pseudomonadaceae", "#EE6677"),
    ("Enterobacteriaceae", "#228833"),
    ("Halomonadaceae", "#CCBB44"),
    ("Lysobacteraceae", "#66CCEE"),
    ("Yersiniaceae", "#AA3377"),
    ("その他・未分類", "#BBBBBB"),
])
def family_cat(fam):
    return fam if fam in FAMILY_COLORS else "その他・未分類"
SF_COLORS = OrderedDict([
    ("SF1", "#4C72B0"),
    ("SF未割当（Cronobacter系統）", "#C44E52"),
])
def sf_cat(acc):
    return "SF1" if assign[acc]["subfamily"] == "SF1" else "SF未割当（Cronobacter系統）"

cluster_counts = Counter(cluster_of(a) for a in tip_names)
family_counts = Counter(family_cat(assign[a]["family"]) for a in tip_names)
sf_counts = Counter(sf_cat(a) for a in tip_names)
print("クラスター型内訳:", dict(cluster_counts))
print("科内訳:", dict(family_counts))
print("SF内訳:", dict(sf_counts))
typed = sum(v for k, v in cluster_counts.items() if k != "検証不能・判定不能")
print(f"クラスター型 層別可能: {typed}/399, 検証不能・判定不能: {cluster_counts['検証不能・判定不能']}")

# ---------- 描画 ----------
fig = plt.figure(figsize=(19, 15.5))
ax = fig.add_axes([0.01, 0.15, 0.71, 0.755])
ax.set_aspect("equal")
ax.axis("off")

grid_step = 0.2
g = grid_step
while g < Dmax:
    ax.add_patch(Circle((0, 0), g, fill=False, color="#CCCCCC", lw=0.5, zorder=0))
    x, y = pol2xy(math.radians(135), g)
    ax.text(x, y, f"{g:.1f}", fontsize=7.5, color="#888888", ha="center", va="center", zorder=1)
    g += grid_step

def draw_branches(node):
    for c in children.get(node, []):
        x1, y1 = pol2xy(angle_of[c], dist[node])
        x2, y2 = pol2xy(angle_of[c], dist[c])
        ax.plot([x1, x2], [y1, y2], color="#4D4D4D", lw=0.5, zorder=2, solid_capstyle="butt")
        if children.get(c):
            lo, hi = span_of[c]
            thetas = [lo + (hi - lo) * t / 40 for t in range(41)]
            xs = [dist[c] * math.cos(t) for t in thetas]
            ys = [dist[c] * math.sin(t) for t in thetas]
            ax.plot(xs, ys, color="#4D4D4D", lw=0.5, zorder=2, solid_capstyle="butt")
        draw_branches(c)
draw_branches(NEWROOT)

ndots = 0
for n in all_nodes:
    if n is root:
        continue
    uf = support_ufboot(n)
    if uf is not None and uf >= 95 and n in dist:
        x, y = pol2xy(angle_of[n], dist[n])
        ax.plot([x], [y], marker="o", ms=2.6, color="#111111", zorder=6)
        ndots += 1
print("UFBoot>=95 ドット数:", ndots)

for n in leaf_order:
    x, y = pol2xy(angle_of[n], dist[n])
    ax.plot([x], [y], marker="o", ms=1.6, color="#333333", zorder=5)

R0 = Dmax * 1.03
ring_t = Dmax * 0.052
ring_gap = Dmax * 0.014
rings = [
    ("cluster", R0),
    ("family", R0 + ring_t + ring_gap),
    ("sf", R0 + 2 * (ring_t + ring_gap)),
]
R_out = R0 + 3 * ring_t + 2 * ring_gap
leaf_w_deg = step * 0.86
for i, n in enumerate(leaf_order):
    acc = n.name
    theta_deg = math.degrees(angle_of[n])
    vals = {
        "cluster": (cluster_of(acc), CLUSTER_COLORS),
        "family": (family_cat(assign[acc]["family"]), FAMILY_COLORS),
        "sf": (sf_cat(acc), SF_COLORS),
    }
    for key, r_bottom in rings:
        cat, cmap = vals[key]
        w = Wedge((0, 0), r_bottom + ring_t, theta_deg - leaf_w_deg / 2,
                  theta_deg + leaf_w_deg / 2, width=ring_t,
                  facecolor=cmap[cat], edgecolor="none", zorder=4)
        ax.add_patch(w)

R_arc = R_out + Dmax * 0.028
def block_span(pred):
    angs = [angle_of[n] for n in leaf_order if pred(n.name)]
    return min(angs), max(angs)
for pred, cat in [(lambda a: assign[a]["subfamily"] == "SF1", "SF1"),
                  (lambda a: assign[a]["subfamily"] == "SF_unassigned", "SF未割当（Cronobacter系統）")]:
    lo, hi = block_span(pred)
    thetas = [lo + (hi - lo) * t / 200 for t in range(201)]
    xs = [R_arc * math.cos(t) for t in thetas]
    ys = [R_arc * math.sin(t) for t in thetas]
    ax.plot(xs, ys, color=SF_COLORS[cat], lw=5, zorder=5, solid_capstyle="butt")

F3_LABELS = {
    "BBA66854.1": "★ Pseudomonas sp. Akiakane（クエリ株）",
    "A0ABS5JEK7": "Nissabacter archeti（SF1 medoid）",
    "AAA21261.1": "Pantoea agglomerans（機能報告あり）",
    "XIH30779.1": "Pantoea ananatis（機能報告あり）",
    "SPZ08513.1": "Pseudomonas luteola（C30再仲裁）",
    "STD15021.1": "Cronobacter universalis（C30再仲裁）",
    "WP_210272665.1": "Chthonobacter rhizosphaerae（α唯一の確実）",
}
R_lab = R_arc + Dmax * 0.055
for acc, label in F3_LABELS.items():
    n = name2node[acc]
    th = angle_of[n]
    x1, y1 = pol2xy(th, dist[n])
    x2, y2 = pol2xy(th, R_lab - Dmax * 0.012)
    ax.plot([x1, x2], [y1, y2], color="#B2182B", lw=0.8, zorder=6)
    ax.plot([x1], [y1], marker="*", ms=11 if acc == "BBA66854.1" else 8,
            color="#B2182B", zorder=7, markeredgecolor="white", markeredgewidth=0.4)
    xt, yt = pol2xy(th, R_lab)
    deg = math.degrees(th) % 360
    if 90 < deg < 270:
        rot = deg + 180
        ha = "right"
    else:
        rot = deg
        ha = "left"
    ax.text(xt, yt, " " + label + " ", fontsize=10, rotation=rot,
            rotation_mode="anchor", ha=ha, va="center", zorder=8,
            fontweight="bold" if acc == "BBA66854.1" else "normal",
            color="#B2182B")

lim = R_lab + Dmax * 0.48
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)

fig.text(0.5, 0.972, "細菌 CrtX 主系統樹（確実 399 件）とクラスター構造の層別表示",
         fontsize=19, ha="center", fontweight="bold")

lax = fig.add_axes([0.755, 0.30, 0.235, 0.62])
lax.axis("off")
handles = []
labels = []
handles.append(Patch(color="none")); labels.append("【リング1: クラスター型】")
for k, c in CLUSTER_COLORS.items():
    handles.append(Patch(facecolor=c, edgecolor="#888888", lw=0.4))
    labels.append(f"{k} (n={cluster_counts.get(k, 0)})")
handles.append(Patch(color="none")); labels.append("【リング2: 科】")
for k, c in FAMILY_COLORS.items():
    handles.append(Patch(facecolor=c, edgecolor="#888888", lw=0.4))
    labels.append(f"{k} (n={family_counts.get(k, 0)})")
handles.append(Patch(color="none")); labels.append("【リング3: サブファミリー】")
for k, c in SF_COLORS.items():
    handles.append(Patch(facecolor=c, edgecolor="#888888", lw=0.4))
    labels.append(f"{k} (n={sf_counts.get(k, 0)})")
handles.append(Line2D([], [], marker="o", color="none", markerfacecolor="#111111", markersize=5))
labels.append("UFBoot ≥ 95 のノード")
handles.append(Line2D([], [], marker="*", color="none", markerfacecolor="#B2182B",
                      markeredgecolor="#B2182B", markersize=13))
labels.append("F3 代表配列（主集合内 7 件）")
leg = lax.legend(handles, labels, loc="upper left", fontsize=10.5, frameon=False,
                 handlelength=1.4, handleheight=1.0, labelspacing=0.55, borderaxespad=0)
for txt in leg.get_texts():
    if txt.get_text().startswith("【"):
        txt.set_fontweight("bold")
        txt.set_fontsize(11.5)

caption = (
    "図. 細菌 CrtX（ゼアキサンチン配糖化酵素）主系統樹（確実 399 件、MAFFT アラインメント、IQ-TREE・LG+G4、UFBoot／SH-aLRT 各 1000 回）を、"
    "SF1 のステム枝中点で再根付けして円形に表示した。枝長はサイトあたり置換数（同心円の数値は根からの距離）。"
    "リングは内側から、リング1＝クラスター型（screen35 で参照ゲノム（RefSeq）座標とゲノム DNA レベルの確認のみで全件再分類したもの。提出者アノテーションの CDS セットには依存しない）、リング2＝科、リング3＝サブファミリー所属を示す。"
    f"クラスター型は 399 件中 {typed} 件を表示し、連結型（完全＋ほぼ完全）371 件が座標で解像可能な 390 件の 95.1% を占める。コアクラスターから crtZ だけが分離した型は検証可能な範囲で 0 件で、非連結の実態は crtX だけが離れた型（単独 16 件・部分 3 件）である。"
    "クエリ株 Akiakane の 1 件は、登録配列上は crtZ が別アクセッションだがゲノムアセンブリがなく位置が未検証のため専用区分（橙）とした。"
    f"残り {cluster_counts['検証不能・判定不能']} 件は検証不能（参照ゲノムなし 7 件）・判定不能（アセンブリ断片化で座位構造を解像できない 1 件）で灰色とした。"
    "SF1 は 392 件（支持 100／100）で、未割当の 7 件はすべて Cronobacter 属で SF1 の外側に分岐する。"
    "赤い星印とラベルは F3 代表配列のうち主集合に含まれる 7 件で、★ はクエリ株 Pseudomonas sp. Akiakane（BBA66854.1）。"
    "F3 の残り 2 件（Xanthobacter autotrophicus、Paracoccus haeundaensis）は主集合外のため本図には含まれない。"
)
fig.text(0.03, 0.028, caption, fontsize=10.5, ha="left", va="bottom", wrap=True,
         linespacing=1.5)

for ext in ["png", "pdf", "svg"]:
    kw = dict(dpi=300) if ext == "png" else {}
    fig.savefig(f"{BASE}/figures/主系統樹_クラスター層別図.{ext}", **kw)
    print("saved", ext)
plt.close(fig)
print("DONE")
