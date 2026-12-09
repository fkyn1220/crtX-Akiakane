#!/usr/bin/env python3
"""screen35 step 6: reflect coordinate-based types into the main list's
cluster-type column. Only the type cell (column 8) of table rows is
rewritten, plus the Chthonobacter in-cell note (whose screen28 token
swap never landed because the row branch consumed the line) and an
appended screen35 note section, following the file's own convention.
Everything else is verified unchanged by cell-wise diff vs the backup.
台帳 v1.0 and the crtX determination column are NOT touched.
"""
import json, os, shutil

ROOT = os.path.expanduser('~/workspace/crtx-bacteria')
W = os.path.join(ROOT, 'screen35', 'work')
MD = os.path.join(ROOT, 'crtXリスト_ガンマプロテオバクテリア.md')
BAK = MD + '.bak_2026-12-08_screen35'
shutil.copy2(MD, BAK)

types = json.load(open(os.path.join(W, 'new_types35.json')))
upd = {a: v['type'] for a, v in types.items() if v['set'] == 'main'}

NOTE = """
## screen35 訂正注記（2026-12-08）— クラスター型の座標ベース再々判定

- screen28 の再判定は F2 窓（提出者アノテーションの CDS セット）と座位座標の混成だったが、screen32 で、screen28 が「真の分離」とした 16 件のうち座標検証可能な 15 件は全て、参照ゲノム座標では crtZ がクラスターに隣接（標準配置）していたことが判明した。原因は提出者アノテーションの CDS セットに逆向き crtZ の ORF が含まれていなかったこと（注釈の罠の第 3 層）。著者の承認のもと screen35 で証拠基盤を参照ゲノム（RefSeq/GCF）座標＋ゲノム DNA レベル確認に統一して再々判定し、本リストのクラスター型列を差し替えた（バックアップ: `crtXリスト_ガンマプロテオバクテリア.md.bak_2026-12-08_screen35`、diff で型列以外の不変更を検証済み）。台帳 v1.0 本体と crtX 判定列は不変更。
- **現行の内訳（主集合 399 件）: 完全クラスター型 368／ほぼ完全クラスター型 3／部分クラスター型 3／crtX単独型 16／判定不能 1／検証不能 7／登録配列上は分離・ゲノム位置未検証 1（Akiakane クエリ株）。分離型（コアクラスターがあり crtZ のみが離れている型）は 0 件。** 連結型（完全＋ほぼ完全）は 371 件で、座標で解像できる 390 件の 95.1%。β追加コホート 16 件は全件が完全クラスター型。
- crtZ の末端配置は座標ベースの遺伝子並びで 385/387 件＝99.5%（例外 2 件は crtE–crtZ–crtB 型の変則配置: Chthonobacter rhizosphaerae、Vreelandella zhuhanensis）。
- ASR の回し直し（節約法、新形質、フレーム A＝390 件）: 総ステップ 5、根＝連結（分離のみ）5 対 根＝非連結（取り込みのみ）45、非対称比 9.0。最節約復元の獲得数は全て 0 で、非連結 19 件は 5 回の喪失イベントで説明できる。詳細は `screen35/結果.md` と `screen35/台帳_再判定_座標ベース.tsv`。
- 検証不能 7 件は参照ゲノム（GCF）がなく座標検証ができないもの（Enterobacteriaceae bacterium DC260・DC413・DC416、Pantoea sp. C1B1Y、Enterobacter sp. C2、Pseudomonas sp. ME-P-057、Pseudomonas sp. URMO17WK12:I4）。判定不能 1 件は Halomonas sp. 707D4（アセンブリ断片化: 764 コンティグ・N50 6,372 bp のため座位構造を解像不能）。
- なお Chthonobacter rhizosphaerae の行のセル内注記は screen14 追加判定の表記のまま残っていたため、本再判定に合わせて「screen35再判定: 完全クラスター型」に更新した（同種の crtZ は座標上クラスター内だが crtE と crtB の間の変則位置にある）。
"""

lines = open(MD).read().split('\n')
changed = []
for i, line in enumerate(lines):
    if line.startswith('|') and '---' not in line and '生物名' not in line:
        segs = line.split('|')
        if len(segs) >= 10:
            acc = segs[3].strip()
            if acc in upd and segs[8].strip() != upd[acc]:
                changed.append((acc, segs[8].strip(), upd[acc]))
                segs[8] = ' ' + upd[acc] + ' '
                lines[i] = '|'.join(segs)
        # Chthonobacter row (8-column layout; type lives in the context cell)
        if 'WP_210272665.1' in line and 'screen14追加判定: Akiakane型（crtZ分離）' in line:
            lines[i] = line.replace('screen14追加判定: Akiakane型（crtZ分離）',
                                    'screen35再判定: 完全クラスター型')
            changed.append(('WP_210272665.1 (in-cell)', 'screen14追加判定: Akiakane型（crtZ分離）',
                            'screen35再判定: 完全クラスター型'))

old_text = open(BAK).read()
new_text = '\n'.join(lines).rstrip('\n') + '\n' + NOTE
open(MD, 'w').write(new_text)
print('changed entries:', len(changed))
from collections import Counter
print(Counter((o, n) for _, o, n in changed))

# ---- verification ----
old_lines = old_text.split('\n')
new_lines = new_text.split('\n')
note_lines = NOTE.rstrip('\n').split('\n')
assert len(new_lines) == len(old_lines) + len(note_lines), (len(new_lines), len(old_lines), len(note_lines))
bad = 0; ndiff = 0
for i, (a, b) in enumerate(zip(old_lines, new_lines)):
    if a == b:
        continue
    ndiff += 1
    if a.startswith('|') and b.startswith('|'):
        ca, cb = a.split('|'), b.split('|')
        if len(ca) != len(cb):
            print('CELL COUNT CHANGED line', i + 1); bad += 1; continue
        diffs = [j for j in range(len(ca)) if ca[j] != cb[j]]
        tok = ('screen14追加判定: Akiakane型（crtZ分離）', 'screen35再判定: 完全クラスター型')
        if diffs != [8] and not (a.replace(tok[0], '@') == b.replace(tok[1], '@')):
            print('NON-TYPE CELL CHANGED line', i + 1, 'cells', diffs); bad += 1
    else:
        print('NON-TABLE LINE CHANGED line', i + 1); bad += 1
print('diff lines within original range:', ndiff, '| violations:', bad,
      '| appended note lines:', len(note_lines))
json.dump(changed, open(os.path.join(W, 'list_changes35.json'), 'w'), ensure_ascii=False, indent=1)
