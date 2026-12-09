#!/usr/bin/env python3
"""クラスター型ごとの代表座位を矢印図で描く（細菌 crtX 論文用）.

データ: F2 共有データセット shared/neighbors.tsv（凍結データ）の実座位のみを使う。
遺伝子同定は screen2 の identify_crt と同一ロジック（逐語コピー）。
矢印長は遺伝子長 (bp) に比例。座位は crtX が右向きになるよう必要に応じて反転表示する。
"""
import csv, re
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch

BASE = "/home/hatch/workspace/crtx-bacteria"
plt.rcParams["font.family"] = "Noto Sans CJK JP"

# --- screen2/work/fetch_neighborhoods.py の identify_crt を逐語コピー ---
CRT_PRODUCTS = [
    ('crtE', ['geranylgeranyl pyrophosphate synthase', 'geranylgeranyl diphosphate synthase',
              'geranylgeranyl diphosphate synthase family', 'ggpp synthase']),
    ('crtB', ['phytoene synthase', 'phytoene/squalene synthase', 'squalene/phytoene synthase']),
    ('crtI', ['phytoene desaturase', 'phytoene dehydrogenase']),
    ('crtY', ['lycopene cyclase', 'lycopene beta-cyclase', 'lycopene beta cyclase']),
    ('crtZ', ['beta-carotene hydroxylase', 'carotene hydroxylase']),
    ('crtW', ['beta-carotene ketolase', 'carotene ketolase']),
    ('crtM', ['dehydrosqualene synthase', 'diapophytoene synthase']),
    ('crtN', ['dehydrosqualene desaturase', 'diapophytoene desaturase']),
    ('idi',  ['isopentenyl-diphosphate delta-isomerase', 'isopentenyl diphosphate isomerase',
              'isopentenyl pyrophosphate isomerase', 'isopentenyl-diphosphate isomerase']),
    ('fni',  ['type 2 isopentenyl-diphosphate delta-isomerase', 'isopentenyl-diphosphate delta isomerase 2']),
]
CRT_GENES = {'crte', 'crtb', 'crti', 'crty', 'crtz', 'crtw', 'crtm', 'crtn', 'crtx',
             'crtq', 'crto', 'crtp', 'crta', 'crtg', 'idi', 'fni', 'crtl'}

def identify_crt(cds):
    g = (cds.get('gene') or '').lower()
    g = re.sub(r'_\d+$', '', g)
    if g in CRT_GENES:
        return 'crty' if g == 'crtl' else g
    p = (cds.get('product') or '').lower()
    if 'type 2 isopentenyl' in p or 'type ii isopentenyl' in p:
        return 'fni(prod)'
    for sym, keys in CRT_PRODUCTS:
        for k in keys:
            if k in p:
                return sym + '(prod)'
    if 'carotenoid' in p:
        return 'crt-like'
    return None

CANON = {'crte': 'crtE', 'crtb': 'crtB', 'crti': 'crtI', 'crty': 'crtY', 'crtz': 'crtZ',
         'crtx': 'crtX', 'crtm': 'crtM', 'crtn': 'crtN', 'crtw': 'crtW', 'crtq': 'crtQ',
         'crto': 'crtO', 'crtp': 'crtP', 'crtg': 'crtG', 'idi': 'idi', 'fni': 'fni'}

def base_sym(crt):
    if crt is None:
        return None
    s = crt.replace('(prod)', '').lower()
    return CANON.get(s, s)

# --- neighbors 読み込み ---
nb = defaultdict(list)
with open(f"{BASE}/shared/neighbors.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        nb[r["accession"]].append(r)
for a in nb:
    nb[a].sort(key=lambda r: int(r["abs_start"]))

COLORS = {
    'crtE': '#4e79a7', 'idi': '#76b7b2', 'fni': '#76b7b2', 'crtX': '#e15759',
    'crtY': '#59a14f', 'crtI': '#f28e2b', 'crtB': '#b07aa1', 'crtZ': '#edc948',
}
OTHER_FC, OTHER_EC = '#d3d3d3', '#8a8a8a'
DARK_TEXT = {'crtZ'}

# --- 代表例の設定 ---
# (型見出し, 型の説明, [(accession, 種表示, rel範囲, 備考, 灰色遺伝子名ラベル有無)])
PANELS = [
    ("完全クラスター型（n=368）", "C40コア4遺伝子（crtE・crtB・crtI・crtY）＋ crtZ がクラスターに隣接（座標ベース）",
     [("XIH30779.1", "Pantoea ananatis", (-6, 3), "プラスミド CP027941.1 上。crtZ はクラスター端で逆鎖", False)]),
    ("登録配列上は分離・ゲノム位置未検証（n=1）", "クエリ株のみ。登録配列では crtZ が別アクセッションだが、ゲノムアセンブリがなく染色体上の位置は検証できない",
     [("BBA66854.1", "Pseudomonas sp. Akiakane株（クエリ株）", (-2, 3), "登録配列 LC317091.1 の全長（7,109 bp）", False)]),
    ("ほぼ完全クラスター型（n=3）", "C40コア3遺伝子 ＋ crtZ 連結（コア1遺伝子がクラスター外）",
     [("KIP87005.1", "Stenotrophomonas maltophilia", (-5, 2), "crtE のみがクラスター外にあり、crtZ がクラスター端にある", False)]),
    ("crtX単独型（n=16）", "crtX 座位に他の crt 遺伝子なし（経路クラスターは別座位に完備）",
     [("UPI002B2F9966", "Leclercia adecarboxylata", (-5, 5), "単独型が集中する Leclercia 属の命名種。周囲はハウスキーピング遺伝子", True)]),
    ("部分クラスター型（n=3）", "crtX 座位は C40コアの一部のみ（残りの遺伝子は別座位にクラスターを形成）",
     [("PQX74685.1", "Cronobacter sakazakii", (-8, 0), "crtX 座位は crtE のみを伴う。crtZ–crtB–crtI–crtY は別コンティグに完備", False)]),
]

def draw_arrow(ax, x0, x1, strand, sym, is_crtx=False, label=None, label_color=None):
    h = 0.52
    length = x1 - x0
    head = min(0.42 * length, 320)
    if strand == '+':
        pts = [(x0, -h/2), (x1 - head, -h/2), (x1, 0), (x1 - head, h/2), (x0, h/2)]
    else:
        pts = [(x1, -h/2), (x0 + head, -h/2), (x0, 0), (x0 + head, h/2), (x1, h/2)]
    if sym in COLORS:
        fc, ec = COLORS[sym], '#333333'
        lw = 1.5 if is_crtx else 0.8
    else:
        fc, ec, lw = OTHER_FC, OTHER_EC, 0.7
    ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3))
    if label:
        tc = label_color or ('black' if sym in DARK_TEXT else 'white')
        if sym not in COLORS:
            tc = '#555555'
        wt = 'bold' if sym in COLORS else 'normal'
        if length >= 620:
            ax.text((x0 + x1) / 2, 0, label, ha='center', va='center',
                    fontsize=8.5, color=tc, fontweight=wt, zorder=4)
        else:
            ax.text((x0 + x1) / 2, h/2 + 0.17, label, ha='center', va='bottom',
                    fontsize=7.5, color=tc, fontweight=wt, zorder=4)

def draw_locus(ax, acc, rel_lo, rel_hi, grey_labels=False):
    rows = [r for r in nb[acc] if rel_lo <= int(r["rel"]) <= rel_hi]
    crtx = [r for r in rows if r["is_crtx"] == "1"][0]
    flip = crtx["strand"] == '-'
    lo = min(int(r["abs_start"]) for r in rows)
    hi = max(int(r["abs_end"]) for r in rows)
    span = hi - lo
    ax.axhline(0, color='#999999', lw=0.8, zorder=1)
    for r in rows:
        s, e = int(r["abs_start"]) - lo, int(r["abs_end"]) - lo
        strand = r["strand"]
        if flip:
            s, e = span - e, span - s
            strand = '+' if strand == '-' else '-'
        if r["is_crtx"] == "1":
            draw_arrow(ax, s, e, strand, 'crtX', is_crtx=True, label='crtX')
            continue
        sym = base_sym(identify_crt({"gene": r["gene"], "product": r["product"]}))
        if sym and sym != 'crt-like' and sym in COLORS:
            draw_arrow(ax, s, e, strand, sym, label=sym)
        else:
            lab = r["gene"] if (grey_labels and r["gene"]) else None
            draw_arrow(ax, s, e, strand, None, label=lab)
    # スケールバー 1 kb
    yb = -0.78
    ax.plot([0, 1000], [yb, yb], color='black', lw=1.6, solid_capstyle='butt')
    ax.text(500, yb + 0.10, "1 kb", ha='center', va='bottom', fontsize=7.5)
    ax.set_xlim(-span * 0.01, span * 1.01)
    ax.set_ylim(-1.05, 1.0)
    ax.axis('off')
    return span

fig = plt.figure(figsize=(13.2, 10.6))
# 行構成: タイトル/凡例 + 型見出しと座位パネルを手動配置
import matplotlib.gridspec as gridspec
gs = gridspec.GridSpec(6, 4, figure=fig, height_ratios=[0.9, 1, 1, 1, 1, 1],
                       hspace=0.55, left=0.055, right=0.985, top=0.90, bottom=0.075)

fig.suptitle("細菌 crtX のクラスター型 — 型ごとの代表的な遺伝子配置", fontsize=15, fontweight='bold', y=0.975)

# 凡例
ax_leg = fig.add_subplot(gs[0, :]); ax_leg.axis('off')
handles = [Patch(facecolor=COLORS[g], edgecolor='#333333', label=g) for g in
           ['crtE', 'idi', 'fni', 'crtX', 'crtY', 'crtI', 'crtB', 'crtZ']]
handles.append(Patch(facecolor=OTHER_FC, edgecolor=OTHER_EC, label='その他の CDS'))
ax_leg.legend(handles=handles, loc='center', ncol=9, frameon=False, fontsize=9.5,
              handlelength=1.4, handleheight=1.4, columnspacing=1.1)

row = 1
for type_name, type_desc, reps in PANELS:
    for j, (acc, sp, (rlo, rhi), note, grey_lab) in enumerate(reps):
        if acc == "BBA66854.1":
            ax = fig.add_subplot(gs[row, 0:3])
            axz = fig.add_subplot(gs[row, 3])
            # crtZ 模式パネル（LC317092.1 は crtZ 単独の登録配列のため模式図とする）
            from matplotlib.patches import Rectangle
            axz.axis('off'); axz.set_xlim(0, 10); axz.set_ylim(-1.05, 1.30)
            axz.add_patch(Rectangle((0.25, -0.92), 9.5, 1.80, facecolor='none',
                                    edgecolor='#666666', linestyle=(0, (4, 3)), lw=1.0, zorder=1))
            draw_arrow(axz, 2.7, 7.3, '+', 'crtZ')
            axz.text(5.0, 0, "crtZ", ha='center', va='center', fontsize=8.5,
                     fontweight='bold', color='black', zorder=5)
            axz.text(5.0, 0.80, "crtZ 座位（LC317092.1）", ha='center',
                     va='top', fontsize=8.2, color='#333333')
            axz.text(5.0, -0.68, "模式図（別アクセッションに単独で存在）", ha='center', va='center',
                     fontsize=7.5, color='#666666')
        else:
            ax = fig.add_subplot(gs[row, :])
        if j == 0:
            ax.set_title(f"{type_name} — {type_desc}", loc='left', fontsize=11.5,
                         fontweight='bold', color='#1a1a1a', pad=16)
        sp_fs = 10
        ax.text(0, 1.06, f"{sp}（{acc}）", transform=ax.transAxes, fontsize=sp_fs,
                fontstyle='italic', va='bottom', ha='left', color='#222222')
        ax.text(1, 1.06, note, transform=ax.transAxes, fontsize=8, va='bottom', ha='right', color='#555555')
        draw_locus(ax, acc, rlo, rhi, grey_labels=grey_lab)
        row += 1

caption = (
    "各パネルは F2 共有データセット（shared/neighbors.tsv）の実座位データに基づく（Akiakane 株は登録配列 LC317091.1）。矢印の長さは遺伝子長（bp）に比例し、向きは転写方向を示す。"
    "座位は crtX が右向きになるよう必要に応じて反転して表示した。型の判定は screen35（参照ゲノム（RefSeq）座標＋ゲノム DNA レベルの確認による座標ベース再分類。提出者アノテーションの CDS セットには依存しない。C40コア = crtE/crtB/crtI/crtY）による。"
    "件数は主集合 399 件における screen35 の内訳（完全 368／ほぼ完全 3／単独 16／部分 3／判定不能 1／検証不能 7／登録配列上は分離・ゲノム位置未検証 1）。"
    "座標で検証可能な範囲では、コアクラスターから crtZ だけが分離した型は 0 件だった。"
    "ほぼ完全型の代表 Stenotrophomonas maltophilia は screen35 でもほぼ完全型であることを確認済み。"
    "Akiakane 株の crtZ は別アクセッション LC317092.1 に単独で存在するため、実座位ではなく模式的に併記した（ゲノム上の位置は未検証）。"
)
fig.text(0.055, 0.018, caption, fontsize=8, color='#444444', ha='left', va='bottom', wrap=True,
         linespacing=1.5, max_open_lines=None) if False else None
# textwrap で手動折返し
import textwrap
wrapped = "\n".join(textwrap.wrap(caption, width=118))
fig.text(0.055, 0.012, wrapped, fontsize=8, color='#444444', ha='left', va='bottom', linespacing=1.55)

fig.savefig(f"{BASE}/figures/クラスター型_矢印図.png", dpi=300)
fig.savefig(f"{BASE}/figures/クラスター型_矢印図.pdf")
fig.savefig(f"{BASE}/figures/クラスター型_矢印図.svg")
print("saved")
