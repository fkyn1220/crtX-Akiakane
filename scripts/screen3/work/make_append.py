#!/usr/bin/env python3
"""Generate the screen3 appendix for the crtX list and summary stats.
Reads screen3_classified.json (+ taxonomy, context), writes append_section.md."""
import json, os, re
from collections import Counter

WORK = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(WORK, "screen3_classified.json")))
new = d["new_species"]
taxid_by_species = json.load(open(os.path.join(WORK, "proteome_species_taxids.json")))
ptax = json.load(open(os.path.join(WORK, "proteome_taxonomy.json")))

# fill taxonomy for proteome-derived rows
for c in new:
    if c["source"] == "proteome-HMM":
        tid = taxid_by_species.get(c["species"])
        lin = ptax.get(str(tid), {}) if tid else {}
        c["order"] = lin.get("order")
        c["family"] = lin.get("family")
        c["genus"] = lin.get("genus")

# context summaries (screen1 classify.py logic)
ctx = {}
if os.path.exists(os.path.join(WORK, "context_results3.json")):
    ctx = json.load(open(os.path.join(WORK, "context_results3.json")))
CRT_PATHWAY = {"crte", "crtb", "crti", "crty", "crtz", "idi"}
CRT_C30 = {"crtm", "crtn", "crto", "crtp", "crtq"}

def context_str(acc):
    r = ctx.get(acc)
    if not r or "neighbors" not in r:
        return "未確認"
    genes = [g for g, p in r["neighbor_products"] if g]
    pathway = [g for g in genes if g.lower() in CRT_PATHWAY]
    c30 = [g for g in genes if g.lower() in CRT_C30]
    other = [g for g in genes if g.lower().startswith("crtx")]
    prods = " ".join((p or "") for g, p in r["neighbor_products"]).lower()
    carot = len(re.findall(r"caroten|zeaxanthin|lycopene|phytoene", prods))
    parts = []
    if c30:
        parts.append("C30型文脈（近傍: " + ", ".join(sorted(set(c30))) + "）")
    if pathway:
        parts.append("クラスター内（近傍: " + ", ".join(sorted(set(pathway))) + "）")
    elif carot:
        parts.append("近傍にカロテノイド関連遺伝子産物あり（遺伝子名なし）")
    elif not c30:
        parts.append("±6 CDS以内にcrt遺伝子なし")
    if other:
        parts.append("近傍に別のcrtX様CDSあり")
    return "／".join(parts)

for c in new:
    c["context"] = context_str(c["accession"]) if c["source"] == "proteome-HMM" else "未確認"

appendable = [c for c in new if c["verdict"] in ("確実", "候補", "要検討")]
appendable.sort(key=lambda c: (c["order"] or "―", c["family"] or "―", c["genus"] or "―", c["species"]))

def fmt_ev(x):
    if x is None:
        return "—"
    if x == 0:
        return "0.0"
    return f"{x:.0e}".replace("e-0", "e-").replace("e-", "e-")

def row(c):
    fam = c["family"] or "未分類"
    gen = c["genus"] or "未分類"
    ev = fmt_ev(c["ev_aki"])
    src = "proteome-HMM" if c["source"] == "proteome-HMM" else "UniParc"
    return (f"| {c['species']} | {fam}・{gen} | {c['accession']} | "
            f"{c['id_aki']:.1f}% / {ev} | {c['length']} | {c['context']} | {c['verdict']}（screen3・{src}） |")

lines = []
lines.append("")
lines.append("---")
lines.append("")
lines.append("## screen3 追記（2026-12-06）— 取りこぼし回収検索による新規追加")
lines.append("")
lines.append("- 出典: screen3（`~/workspace/crtx-bacteria/screen3/結果.md`）。検索経路は (1) NCBI BLAST RID: H9S7MBBW016 の回収、"
             "(2) screen1 の CrtX プロファイル HMM による参照ゲノム 3,747 件（13,901,907 タンパク質）の横断検索、"
             "(3) UniRef50 の UniParc のみ 509 件の配列評価。判定基準は screen1 と同一。")
lines.append("- 既存の行は変更していない。本節の行はすべて screen3 由来（判定欄に明記）。クラスター文脈は proteome-HMM 由来のもののみ確認し、UniParc 由来は「未確認」。")
lines.append("")
lines.append("| 生物名（種） | 分類（科・属） | アクセッション | 同一性 / E値 (vs Akiakane CrtX) | 配列長 (aa) | クラスター文脈 | 判定 |")
lines.append("|---|---|---|---|---|---|---|")
for c in appendable:
    lines.append(row(c))
lines.append("")
lines.append("### screen3 で追加された BLAST 由来の種（参照ゲノムには該当遺伝子なし＝株レベルの有無差）")
lines.append("")
lines.append("| 生物名（種） | 分類（科・属） | アクセッション | 同一性 / E値 (vs Akiakane CrtX) | 配列長 (aa) | クラスター文脈 | 判定 |")
lines.append("|---|---|---|---|---|---|---|")
lines.append("| Pseudomonas capeferrum | Pseudomonadaceae・Pseudomonas | WP_181131912.1 | 59.5% / 0.0 | 426 | 未確認（参照株 GCF_000731675.1 のゲノムには HMM ヒットなし） | 確実（screen3・BLAST） |")
lines.append("| Pseudomonas plecoglossicida | Pseudomonadaceae・Pseudomonas | WP_181107112.1 | 65.2% / 0.0 | 428 | 未確認（参照株 GCF_052907105.1 のゲノムには HMM ヒットなし） | 確実（screen3・BLAST） |")
lines.append("")
lines.append("### 既存種への追加証拠（screen3 で完全長配列が得られ、判定の更新が提案されるもの）")
lines.append("")
lines.append("- **Leclercia adecarboxylata**: screen1 では 133 aa の断片のみで「要検討」だったが、UniParc に完全長（UPI002B2F9966、HMM 586.1 bits）が存在し、基準上は「確実」相当。")
lines.append("- **Pseudomonas cannabina**: screen1 では 312 aa 断片で「要検討」だったが、参照ゲノムの横断検索で完全長ヒット（WP_007253232.1、HMM 695.8 bits）が得られ、「確実」相当。")
lines.append("- **Pseudomonas oryzihabitans**: screen1 では 379 aa で「要検討」だったが、完全長ヒット（WP_150338429.1、HMM 509.0 bits）が得られ、「確実」相当。")
lines.append("（既存行の判定は変更していない。次回のリスト改訂時に反映すること。）")
lines.append("")

open(os.path.join(WORK, "append_section.md"), "w").write("\n".join(lines))
print("appendable rows:", len(appendable), Counter(c["verdict"] for c in appendable))
print("by source:", Counter(c["source"] for c in appendable))
json.dump(new, open(os.path.join(WORK, "new_species_enriched.json"), "w"), ensure_ascii=False, indent=1)
