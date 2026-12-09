# screen32 結果 — crtZ 分離型16件の再検証（第2回外部監査 P0 指摘への対応）

実施日: 2026-12-08
位置づけ: 第2回チャッピー監査が P0 とした「分離型 crtZ は祖先クラスターから移動したのではなく、別系統から獲得された可能性」への切り分け。あわせて主張3の例外3件の素性確認と、末端配置 99.2% の属・科レベル再集計を行った。台帳・主リスト・著者考察リストは編集していない。

**結論の要約（最重要）**: 「真の分離16件」のうち座標で検証できる15件はすべて、**crtZ がクラスターの crtB 末端に隣接（13件は重なり／接し、2件は約870 bp）し、クラスターと逆向きに存在**していた。これは連結型（完全クラスター型）の対照例でも全く同じ配置であり、ゲノム上は連結型と区別できない。F2 の窓判定がこれらを「分離」とした原因は、**提出者アノテーションの CDS セットに当該の逆向き crtZ ORF が含まれていなかった**ことにある（RefSeq アノテーションには存在する）。crtZ 系統樹でも15件は近縁の連結型クレード内に nested した。残る1件（クエリ株 Akiakane）は配列が大きく発散し nested せず、起源は判定不能のまま残る。すなわち監査の反証仮説（外部からの獲得・置換）は、検証可能な15件については**座位と配列の両面から棄却**され、クエリ株についてのみ排除できない。

---

## 1. crtZ 遺伝子樹と分離16件の系統的位置

### 方法
- 配列: 主集合399件のうち391件で crtZ タンパク質配列を確保した。内訳は、タンパク質レベル確認（P）386件＝screen19 の protein_matrix の crtZ 最良ヒットを代表ゲノムプロテオームから抽出、DNAレベルのみ確認（D）4件＝tblastn ヒット領域から最長 ORF を翻訳（Nissabacter archeti 178 aa、Pseudomonas sp. RIT-PI-a 189 aa、P. syringae KFE56476.1 186 aa、Stutzerimonas chloritidismutans）、クエリ株1件＝LC317092.1 の CDS 翻訳（156 aa）。残り8件はアセンブリなし7件と断片のみの Pantoea sp. R102（56 aa）で、樹には含めていない。分離16件は**全件カバー**した。
- アラインメント: MAFFT（--auto）391件×290カラム。樹: IQ-TREE 2.3.6、モデルは主系統樹と同一の LG+G4（ModelFinder の途中経過でも LG 系が最上位で、LG+I+G4 と BIC 近接）、SH-aLRT 1000回。最終 LogL −22053.60。
  - 計算資源の制約（同一 VM 上の並行ジョブとランタイム再起動）により、UFBoot は併用せず SH-aLRT のみとし、探索は初期樹からの制限付き探索（最大30イテレーション、チェックポイントから再開して完走）とした。クレード単位の判定には十分だが、細部の分岐順序と支持値は screen6 の主系統樹より精度が落ちる前提で読むこと。

### 判定（nested 15件／離れる・判定不能 1件）
判定基準: 最近傍（patristic 距離）が同属（同属の代表が乏しい場合は同科）の連結型 crtZ で占められ、その近傍クレード内に位置すること。

| 群 | 件数 | 根拠 |
|---|---|---|
| Cronobacter 3種（condimenti／dublinensis／turicensis） | nested | 最近傍は全て同属で、連結型の muytjensii（d=0.027–0.088）、malonaticus、universalis、sakazakii が最近傍。Cronobacter の crtZ 全体が樹の基部グレードをなす中での同属内配置 |
| Pantoea agglomerans | nested | 最近傍は同属の連結型5件で d=0.009（ほぼ同一）。親ノード SH-aLRT 82.1 |
| Nissabacter archeti | nested（科レベル、支持は弱い） | 最近傍は同科 Yersiniaceae の Chimaeribacter 3種（連結型、d=0.018–0.096）。Chimaeribacter 2種との姉妹関係の SH-aLRT は 46.3 と弱い |
| Pseudomonas 9件＋genomosp. 3（計10件） | nested | 全件で最近傍は同属。とくに **Leaf129 と RIT-PI-a の crtZ は連結型の P. coleopterorum・P. sp. PS01301 の crtZ と配列同一（d=0.000）**、**genomosp. 3 の crtZ は連結型 P. cannabina の crtZ と同一**（ペアの SH-aLRT 100）。putida（d=0.016）、rhizosphaerae（0.050）、graminis（0.102）も連結型が最近傍。alabamensis はこの群で最も発散（最近傍まで 0.568）だが、最小クレード13件は全て Pseudomonas で連結型を含む |
| クエリ株 Pseudomonas sp. Akiakane（BBA66854.1） | **離れる／判定不能** | 末端枝長 2.354 と極端に長く、最近傍（連結型 P. sp. KNUC1026）まで 2.683。親ノードの SH-aLRT は 0 で配置に支持がない。156 aa と短いこと、2018年の登録配列であることもあり、配列の質の影響は切り分けられない |

### 分離の起源についての結論
- 検証可能な15件では、crtZ は系統的にも座位的にも「その宿主の祖先クラスターの crtZ」であり、外部系統からの獲得・置換を示す信号はない。監査の反証仮説は15件については棄却される。
- さらに §2 のとおり、この15件はゲノム上そもそもクラスターから離れていない。したがって「祖先クラスターからの分離（移動）」という枠組み自体がこの15件には当たらず、実態は「逆向き ORF が提出者アノテーションに無いための見かけの分離」である。
- クエリ株だけは、別アクセッション登録という座位情報の性質上ゲノム距離が測れず、配列も発散しているため、獲得・置換の可能性を本解析では排除できない。主張2の例外として明示すべきはこの1件である。

## 2. 分離16件の詳細（座位の再検証）

方法: 参照ゲノム（GCF）座標で全 crt 遺伝子の座位を protein_matrix のターゲットから取り直し（D の3件は tblastn 座標）、crtZ とクラスター遺伝子の同一コンティグ性・最短距離・鎖方向を計算した。詳細表は `work/separated16_detail.tsv`（向き、両隣の遺伝子、最寄りクラスター遺伝子までの距離、コピー数を含む）、座位表は `work/separated16_locus.tsv`。

- **15/15件で crtZ はクラスターと同一コンティグ上にあり、最寄りのクラスター遺伝子は crtB（13件）または crtI（2件）**。距離は13件が **0 bp（重なり／隣接）**、2件（P. putida、P. reidholzensis）が約870 bp。
- 全15件で crtZ の鎖方向はクラスターブロックと**逆向き**。これは連結型の標準配置（crtZ は crtB の先で逆向き）そのものである。対照として完全クラスター型から抽出した9例（Cronobacter malonaticus／muytjensii／universalis、Erwinia aeris／plantamica／pyri、Pantoea brenneri、Azorhizophilus paspali、Halopseudomonas xinjiangensis）でも、全例が「crtB に gap 0・逆向き」で一致した。
- **見落としの機構**: 15件全件で、F2 の近傍 CDS セット（提出者アノテーション由来）には crtZ ORF に対応する CDS が存在しなかった。重なる位置にある F2 CDS は crtB（逆鎖）といくつかの無関係な hypothetical のみだった。対照的に、連結型の C. malonaticus では提出者が当該 ORF を "beta-carotene hydroxylase" として登録していたため F2 の HMM 割当で捕捉されていた。すなわち連結／分離の判定差は、**提出者アノテーションが当該 ORF を含むかどうか**で決まっていた。Nissabacter archeti は中間例で、F2 CDS に "sterol desaturase family protein" の CDS はあったがタンパク質配列が近傍ファイルに欠け、HMM 割当ができなかった。
- コピー数: screen21 の計数があるものでは単一コピーが主体（Cronobacter 3種・cedrina・rhizosphaerae・Leaf129 は1コピー）。alabamensis・graminis・putida・reidholzensis は screen21 で2ヒットとされたが、第2ヒットの座位検証は本 screen の範囲外（詳細表に原データを転記）。
- クエリ株: crtZ は LC317092.1、クラスターは LC317091.1 と別アクセッション。2つの登録だけではゲノム上の距離は測れない。

**著者判断が必要な含意**: screen28 の「真の分離16件（4.0%）」という数値は、F2 窓（提出者アノテーションの CDS セット）に基づく操作的定義としては再現可能だが、参照ゲノム座標で見る限り、うち15件は生物学的には連結型と同一の配置である。論文で「分離」を論じる場合は、(a) 操作的定義（窓＝提出者アノテーションの近傍 CDS）を明示したうえで16件とするか、(b) 参照ゲノム座標ベースに定義を変えて再分類するか、の判断が要る。本 screen では台帳・主リストは変更していない。なお screen29 の ASR（分離イベント15回）はこの16件の形質に依存するため、(b) を採る場合は再実行が要る。

## 3. 例外3件（crtE–crtZ–crtB–crtI–crtY–crtX 型）の素性

対象: Pantoea sp. BRR-3P、Vreelandella zhuhanensis、Chthonobacter rhizosphaerae（screen28 の新・連結型356件で crtZ が内部に来た3件）。

- **系統上の分布**: 3件は互いに近縁ではない。科は Erwiniaceae／Halomonadaceae／Pleomorphomonadaceae（α）と全て異なり、crtX 主系統樹での相互の patristic 距離は 1.71／2.37／1.82、3件の MRCA は 399件中312件を含む。共有された派生クレードではなく、**独立に3回生じた変異型**と見るのが妥当。
- **共通の構造**: 3件とも **crtZ は crtB に介在遺伝子なしで直接隣接し、crtB–crtI–crtY–crtX ブロックとは逆向き**。crtZ と crtB の間に介在する CDS は全件 **0**。
- **crtZ の外側にあるものが3件で異なる**:
  - Chthonobacter rhizosphaerae: crtE が crtZ に直接隣接（同鎖＋）。並びは crtE–crtZ–crtB–crtI–crtY–crtX で、crtE と crtZ が同方向、残り4遺伝子が逆方向。
  - Vreelandella zhuhanensis: crtE（＋）と crtZ（＋）の間に ABC トランスポーター遺伝子2つが介在。並びは crtE–[ABC×2]–crtZ–crtB–crtI–crtY–crtX。
  - Pantoea sp. BRR-3P: 座標順では crtZ がクラスターの最端にあり（crtZ–crtB–crtI–crtY–crtX–crtE）、crtE は反対側の端で crtX に隣接する。screen28 で「内部」とされたのは、F2 の rel インデックス方向で配列を組んだためであり、座標上は crtZ は端にある。
- **周辺シンテニー**: crt ブロック自体（crtB–crtI–crtY–crtX の並びと方向）は3件とも保存されている。ブロック外の隣接遺伝子は3件で共通性がない（Chthonobacter は上流に idi・DUF2585・センサーヒスチジンキナーゼ、Vreelandella は IS3／IS630 トランスポザーゼが近傍、BRR-3P は糖 ABC トランスポーター群など）。
- 解釈: 「crtZ が2番目」という screen28 の記述は、正確には「crtZ が crtB 末端で逆向きに隣接する配置のうち、crtE が crtZ の外側に来たもの（2件）」と「rel 方向の見かけ（1件）」の混在だった。3件とも crtZ はクラスター境界域にあり、ランダムな内部挿入ではない。

## 4. 末端配置の属・科レベル再集計

方法: screen28 と同一手順で新・連結型356件の遺伝子配列を再構築し（種レベルの再現確認: 353/356＝99.2%、screen28 と完全一致）、属・科で再集計した。個別データは `work/linked_arrays.tsv`、集計は `work/terminal_reagg.json`。

- **属代表レベル**: screen23 の属代表50件のうち、連結型で配列が組めた45件では **44/45＝97.8%** が末端。唯一の例外は Chthonobacter rhizosphaerae（αの単独代表）。
- **属ごとの集計**: 配列が組めた連結型を持つ属は40属。属内割合の単純平均は **97.3%**。連結型が2件以上ある23属のうち **21属では全件が末端**。例外は Pantoea（BRR-3P の1件が内部）と Vreelandella（zhuhanensis の1件が内部）の2属のみ。
- **科レベル**: Erwiniaceae 156/157＝99.4%、Pseudomonadaceae 112/112＝100%、Halomonadaceae 37/38＝97.4%、Enterobacteriaceae 30/30＝100%、Lysobacteraceae 10/10＝100%、Yersiniaceae 4/4＝100%、Alteromonadaceae 1/1、未分類 3/3。唯一の低値は Pleomorphomonadaceae 0/1（Chthonobacter の単一代表）。
- 結論: 99.2% という末端配置は、Pantoea・Pseudomonas など種数の多い属のサンプリングに引きずられた見かけではなく、属・科のどの単位で集計しても 97% 以上を維持する。例外は系統的に散らばった3件（§3）に限られる。

## 5. 成果物

- 本ファイル（`screen32/結果.md`）
- `work/crtz_seqs.faa` / `work/crtz_seq_metadata.tsv`: crtZ 配列391件と由来（P／D／クエリ株の内訳）
- `work/crtz_aln.faa`: MAFFT アラインメント（391件×290カラム）
- `work/crtz_tree.treefile` / `crtz_tree.iqtree` / `crtz_tree.log`: crtZ 系統樹（LG+G4、SH-aLRT、LogL −22053.60）
- `work/nestedness.json`: 分離16件の最近傍・クレード構成の全データ
- `work/separated16_locus.tsv`: 参照ゲノム座標での座位検証（最寄り遺伝子・距離・鎖方向）
- `work/separated16_detail.tsv`: 補足表形式の詳細表（向き・近傍遺伝子・距離・コピー数）
- `work/linked_arrays.tsv` / `work/terminal_reagg.json`: 連結型356件の遺伝子配列と属・科集計
- スクリプト: `work/extract_crtz.py`、`work/terminal_reagg.py`、`work/exceptions3.py`、`work/locus16.py`、`work/detail16b.py`、`work/nestedness.py`

## 6. 留保

- crtZ 樹は UFBoot なし・SH-aLRT のみで、探索も制限付き（§1）。nested 判定は最近傍の構成比に基づく定性的判定であり、個別クレードの支持値は本文に引用したもの（82.1／100／46.3／0）の範囲でのみ使うこと。
- D 4件の配列は tblastn 領域からの ORF 翻訳であり、アノテーション済みタンパク質ではない。RIT-PI-a は当初 265 aa の過長 ORF を拾ったため、長さ制約（140–215 aa）で取り直した（189 aa、His ボックスモチーフ確認済み）。
- クエリ株の crtZ（156 aa）は他の分離株（175–189 aa）より短く、長枝（2.354）の原因が真の発散か登録配列の部分性かは切り分けられていない。
- §2 の「著者判断が必要な含意」は本 screen の最も重要な派生事項であり、型の定義と screen29 ASR の扱いは著者の判断を仰ぐべきものとして残す。
