# -*- coding: utf-8 -*-
"""
細菌 crtX 論文 統合図（試作）: 系統樹＋形質マトリクス
- 左: screen6 CrtX 主系統樹（確実399件, LG+G4）の矩形系統図（枝長あり, 樹ファイルの順序そのまま）
- 中央: 種名ラベル + 科（Family）の色帯
- 右: 形質マトリクス
    1. クラスター型（screen35 座標ベース再分類）
    2. 遺伝子保有 crtE/crtB/crtI/crtY/crtX（screen19 gene_matrix.tsv, ゲノム全体の保有判定 P/PD/D）
    3. crtZ 配置（screen35 の型から導出: 連結型=クラスター内 / 単独・部分型=別座位 / 判定不能・検証不能・専用区分=不明）
    4. crtW 有無（screen19）
    5. CCO/CCD 候補（screen19）
    6. 完全ゲノムか否か（screen23 complete_genomes52 の主集合46件）
    7. プラスミド/染色体帰属（screen20, 208件分のみ）
- アセンブリなし8種は全遺伝子列を「未検証」グレーで表示（不在と区別する）
出力: figures/系統樹_形質マトリクス図.{png,pdf,svg}, screen38/work/trait_matrix38.tsv
"""
import csv, json, re
from collections import Counter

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

# ---------------- データ読み込み ----------------
# 樹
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

def leaves(node):
    if not node.children: return [node]
    out = []
    for c in node.children: out.extend(leaves(c))
    return out

all_leaves = leaves(root)
tips = [l.name for l in all_leaves]
assert len(tips) == 399, len(tips)
tip_y = {a: i for i, a in enumerate(tips)}  # 上から順

def set_x(node, x=0.0):
    node_x[node] = x
    for c in node.children: set_x(c, x + c.length)
node_x = {}
set_x(root)
def node_y(node):
    if not node.children: return tip_y[node.name]
    return sum(node_y(c) for c in node.children) / len(node.children)

# gene_matrix (screen19)
gm = {}
with open(f"{BASE}/screen19/work/gene_matrix.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main": gm[r["accession"]] = r
assert all(a in gm for a in tips)

# クラスター型と crtZ 所在: screen35 の座標ベース再分類（screen38 で差し替え）
t35 = {}
with open(f"{BASE}/screen35/台帳_再判定_座標ベース.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main":
            t35[r["accession"]] = r

SHORT35 = {"完全クラスター型": "完全", "ほぼ完全クラスター型": "ほぼ完全",
           "部分クラスター型": "部分", "crtX単独型": "単独型",
           "判定不能": "判定不能", "検証不能": "検証不能",
           "登録配列上は分離・ゲノム位置未検証": "Akiakane専用区分"}

def cluster_of(acc):
    return SHORT35[t35[acc]["screen35_type"]]

CTYPE_ORDER = ["完全", "ほぼ完全", "単独型", "部分", "Akiakane専用区分", "判定不能", "検証不能"]
ctype = {a: cluster_of(a) for a in tips}
print("cluster types:", Counter(ctype.values()))

# 完全ゲノム (screen23)
complete = set()
with open(f"{BASE}/screen23/work/complete_genomes52.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "main": complete.add(r["accession"])

# プラスミド帰属 (screen20)
rep = json.load(open(f"{BASE}/screen20/work/replicon_classification.json"))
def plasmid_of(acc):
    if acc not in rep: return "未判定"
    return {"plasmid": "プラスミド", "chr_confirmed": "染色体"}.get(rep[acc]["cat"], "未判定")

UNVERIFIED = {a for a in tips if gm[a]["class"].startswith("判定不能")}
print("unverified (no assembly):", len(UNVERIFIED))

def gene_state(acc, col):
    if acc in UNVERIFIED: return "未検証"
    v = gm[acc][col]
    if v == "P": return "P"
    if v == "PD": return "PD"
    if v in ("D", "Dfrag"): return "D"
    if v == "U": return "U"
    return "不在"

def crtz_state(acc):
    ty = t35[acc]["screen35_type"]
    if ty in ("完全クラスター型", "ほぼ完全クラスター型"): return "クラスター内"
    if ty in ("crtX単独型", "部分クラスター型"): return "別座位"
    return "不明"

def crtw_state(acc):
    if acc in UNVERIFIED: return "未検証"
    v = gm[acc]["crtW_status"]
    return {"P": "保有", "A": "不在", "U": "U"}.get(v, "未検証")

def cco_state(acc):
    if acc in UNVERIFIED: return "未検証"
    return {"candidate": "候補あり", "none": "なし"}.get(gm[acc]["cco_class"], "未検証")

# ---------------- 統合テーブルを保存 ----------------
with open(f"{BASE}/screen38/work/trait_matrix38.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["accession", "species", "family", "cluster_type", "crtE", "crtB", "crtI", "crtY",
                "crtZ_position", "crtW", "cco", "complete_genome", "replicon"])
    for a in tips:
        sp = gm[a]["species"]
        if a == "BBA66854.1": sp = "Pseudomonas sp. Akiakane"
        w.writerow([a, sp, gm[a]["family"], ctype[a],
                    gene_state(a, "crtE_status"), gene_state(a, "crtB_status"),
                    gene_state(a, "crtI_status"), gene_state(a, "crtY_status"),
                    crtz_state(a), crtw_state(a), cco_state(a),
                    "完全" if a in complete else "", plasmid_of(a)])

# ---------------- 色定義 ----------------
FAM_COLORS = {
    "Erwiniaceae": "#4e79a7", "Pseudomonadaceae": "#f28e2b", "Enterobacteriaceae": "#e15759",
    "Halomonadaceae": "#76b7b2", "Lysobacteraceae": "#59a14f", "Yersiniaceae": "#edc948",
    "Pleomorphomonadaceae": "#b07aa1", "Alteromonadaceae": "#ff9da7", "未分類": "#bab0ac",
}
CTYPE_COLORS = {
    "完全": "#1b7837", "ほぼ完全": "#7fbc41", "単独型": "#8073ac",
    "部分": "#c51b8a", "Akiakane専用区分": "#e08214", "判定不能": "#bdbdbd", "検証不能": "#d9d9d9",
}
GENE_COLORS = {"P": "#08519c", "PD": "#6baed6", "D": "#c6dbef", "不在": "#ffffff", "U": "#fee08b", "未検証": "#d9d9d9"}
CRTZ_COLORS = {"クラスター内": "#1b7837", "別座位": "#e08214", "不明": "#bdbdbd"}
CRTW_COLORS = {"保有": "#762a83", "不在": "#ffffff", "U": "#fee08b", "未検証": "#d9d9d9"}
CCO_COLORS = {"候補あり": "#762a83", "なし": "#ffffff", "未検証": "#d9d9d9"}
ASM_COLORS = {"完全": "#252525"}
REP_COLORS = {"プラスミド": "#762a83", "染色体": "#2166ac", "未判定": "#d9d9d9"}

# ---------------- 描画 ----------------
N = len(tips)
ROW = 1.0
figW, figH = 30, 44
fig = plt.figure(figsize=(figW, figH))

# レイアウト (figure 座標)
ax_tree = fig.add_axes([0.015, 0.035, 0.235, 0.915])
ax_lab  = fig.add_axes([0.252, 0.035, 0.115, 0.915])
ax_fam  = fig.add_axes([0.369, 0.035, 0.016, 0.915])
ax_mat  = fig.add_axes([0.395, 0.035, 0.375, 0.915])
ax_leg  = fig.add_axes([0.785, 0.035, 0.205, 0.915])
for ax in (ax_tree, ax_lab, ax_fam, ax_mat, ax_leg):
    ax.set_ylim(N - 0.5, -0.5)  # 上が treefile 先頭
    ax.axis("off")

# 樹
max_x = max(node_x[l] for l in all_leaves)
def draw_tree(node):
    y = node_y(node)
    for c in node.children:
        cy = node_y(c)
        ax_tree.plot([node_x[node], node_x[c]], [y, y], color="#555555", lw=0.4)
        ax_tree.plot([node_x[c], node_x[c]], [y, cy], color="#555555", lw=0.4)
        draw_tree(c)
draw_tree(root)
ax_tree.set_xlim(-0.02 * max_x, max_x * 1.01)
ax_tree.set_xlabel("置換数 / 座位", fontsize=11)

# 種名ラベル
for a in tips:
    sp = gm[a]["species"]
    label = "Pseudomonas sp. Akiakane ★" if a == "BBA66854.1" else sp
    ax_lab.text(0, tip_y[a], label, fontsize=5.2, va="center", ha="left", style="italic")
ax_lab.set_xlim(0, 1)

# 科の色帯
for a in tips:
    fam = gm[a]["family"]
    ax_fam.add_patch(Rectangle((0, tip_y[a] - 0.5), 1, ROW, facecolor=FAM_COLORS.get(fam, "#bab0ac"), edgecolor="none"))
ax_fam.set_xlim(0, 1)

# マトリクス列定義: (列名, 幅, 状態関数, 色辞書)
def asm_state(a): return "完全" if a in complete else "対象外"
COLUMNS = [
    ("クラスター型", 2.2, lambda a: ctype[a], CTYPE_COLORS),
    ("crtE", 1.0, lambda a: gene_state(a, "crtE_status"), GENE_COLORS),
    ("crtB", 1.0, lambda a: gene_state(a, "crtB_status"), GENE_COLORS),
    ("crtI", 1.0, lambda a: gene_state(a, "crtI_status"), GENE_COLORS),
    ("crtY", 1.0, lambda a: gene_state(a, "crtY_status"), GENE_COLORS),
    ("crtZ 配置", 1.4, crtz_state, CRTZ_COLORS),
    ("crtX", 1.0, lambda a: "未検証" if a in UNVERIFIED else "P", GENE_COLORS),
    ("crtW", 1.0, crtw_state, CRTW_COLORS),
    ("CCO候補", 1.0, cco_state, CCO_COLORS),
    ("完全ゲノム", 1.2, asm_state, {"完全": "#252525", "対象外": "#ffffff"}),
    ("帰属", 1.2, plasmid_of, REP_COLORS),
]
x = 0.0
col_x = []
for name, wdt, fn, colors in COLUMNS:
    col_x.append((x, wdt, name))
    for a in tips:
        st = fn(a)
        col = colors.get(st, "#d9d9d9")
        ax_mat.add_patch(Rectangle((x, tip_y[a] - 0.5), wdt, ROW, facecolor=col,
                                   edgecolor="#9e9e9e", linewidth=0.15))
    ax_mat.text(x + wdt / 2, -2.2, name, fontsize=11, rotation=38, ha="left", va="bottom", fontweight="bold")
    x += wdt + 0.25
ax_mat.set_xlim(-0.2, x)

# グループ見出し
ax_mat.text(col_x[1][0], -6.2, "遺伝子保有（ゲノム全体・HMM判定）", fontsize=11.5, fontweight="bold")

# スケールバー（樹）
ax_tree.plot([0, 0.1], [-7, -7], color="#333333", lw=1.2)
ax_tree.text(0.05, -8.6, "0.1 置換/座位", fontsize=9.5, ha="center", color="#333333")

# タイトル
fig.text(0.015, 0.978, "CrtX 主系統樹（確実399件, LG+G4）と形質マトリクス", fontsize=19, fontweight="bold")
fig.text(0.015, 0.966, "screen25 試作版（screen38 で型を差し替え） — 樹: screen6 / 型・crtZ配置: screen35（参照ゲノム座標ベース再分類） / 遺伝子: screen19 / 完全ゲノム: screen23 / 帰属: screen20（208件分のみ）",
         fontsize=11.5, color="#444444")

# 凡例
ax_leg.set_xlim(0, 10); ax_leg.set_ylim(64, 0)
ly = 0.0
def legend_block(title, items):
    global ly
    ax_leg.text(0, ly, title, fontsize=12.5, fontweight="bold", va="center"); ly += 1.35
    for label, col in items:
        ax_leg.add_patch(Rectangle((0, ly - 0.45), 0.95, 0.95, facecolor=col, edgecolor="#9e9e9e", linewidth=0.4))
        ax_leg.text(1.35, ly, label, fontsize=10.5, va="center")
        ly += 1.18
    ly += 0.7

legend_block("科（Family）", [(k, v) for k, v in FAM_COLORS.items()])
legend_block("クラスター型", [(k, CTYPE_COLORS[k]) for k in CTYPE_ORDER])
legend_block("遺伝子保有（crtE/B/I/Y/X）", [
    ("P（校正カットオフ以上）", GENE_COLORS["P"]), ("PD（座位支持つき発散型）", GENE_COLORS["PD"]),
    ("D（DNAレベルのみ確認）", GENE_COLORS["D"]), ("不在", GENE_COLORS["不在"]),
    ("未検証（アセンブリなし）", GENE_COLORS["未検証"])])
legend_block("crtZ 配置", [(k, CRTZ_COLORS[k]) for k in ["クラスター内", "別座位", "不明"]])
legend_block("crtW", [("保有", CRTW_COLORS["保有"]), ("不在", CRTW_COLORS["不在"]), ("未検証", CRTW_COLORS["未検証"])])
legend_block("CCO/CCD 候補", [("候補あり", CCO_COLORS["候補あり"]), ("なし", CCO_COLORS["なし"]), ("未検証", CCO_COLORS["未検証"])])
legend_block("アセンブリ", [("完全ゲノム（46件）", "#252525"), ("ドラフト等", "#ffffff")])
legend_block("帰属（screen20）", [("プラスミド", REP_COLORS["プラスミド"]), ("染色体", REP_COLORS["染色体"]), ("未判定・対象外", REP_COLORS["未判定"])])
ax_leg.text(0, ly + 0.5, "★ = クエリ株 Pseudomonas sp. Akiakane\n行の並びは樹（treefile）の順序そのまま。\ncrtX 列は主集合の定義上すべて保有。", fontsize=10.5, va="top", color="#333333")

for ext in ("png", "pdf", "svg"):
    kw = {"dpi": 200} if ext == "png" else {}
    fig.savefig(f"{BASE}/figures/系統樹_形質マトリクス図.{ext}", facecolor="white", **kw)
print("saved figures/系統樹_形質マトリクス図.{png,pdf,svg}")
