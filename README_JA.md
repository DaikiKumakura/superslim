# SuperSLIM

学習済みの細胞系で、**遺伝子をノックダウンしたときの平均的な転写応答**を予測する、小さなNumPyだけのパッケージです。モデルのファイルは約7.5 MB。12スレッドのWindows PCで、Python版は読み込み約0.6秒、1遺伝子の予測は（系ごとの初回の呼び出しの後）約0.1〜0.4ミリ秒、メモリは約160 MB、R版（基本のR）は読み込み約3秒、1遺伝子あたり約2.5〜6ミリ秒です（実測は[docs/BENCHMARKS.md](docs/BENCHMARKS.md)）。推論にGPU・PyTorch・scikit-learnは要りません。

[SLIM](https://github.com/RasmussenLab/SLIM)（Rasmussen Lab、MIT）から出発した軽量版です。SLIMの考え方（遺伝子の知識から応答への低ランクの写像）を保ちつつ、(1) STRINGに加えてカタログ特徴（STRING・ESM-2・Reactome・GO、open-v5 ではDepMapの依存性と制御ネットワークも）を使い、(2) **同じ遺伝子の他の系での応答を入力にし**、(3) 16〜48次元の潜在応答を、線形（ridge）と小さなINT8のMLPの混合で予測します。**SLIMの作者とは無関係の独立したプロジェクトです。**

## インストール

**Python**（3.9以上。依存はNumPyだけ）：

```bash
pip install git+https://github.com/DaikiKumakura/superslim.git
superslim download        # モデルのファイルを取得（SHA-256を検証）。~/.cache/superslim に保存
```

**R**（基本のRと、CRANパッケージ `archive` のみ。パッケージはこのリポジトリの [`r/`](r/) フォルダにあり、版番号はPython版と同じ）：

```r
# install.packages("pak")
pak::pak("DaikiKumakura/superslim/r")
```

## 使い方

**Python**

```python
from superslim import SuperSLIM, download_model

m = SuperSLIM.load(download_model("open-v5"))   # または SuperSLIM.load("path/to/model.npz")
m.info()                                         # 系・入力遺伝子数・系ごとの出力遺伝子数
res = m.predict(["TP53", "EGFR"], line="cd4_rest")
res.values.shape                                 # (2, 出力遺伝子の数)
res.top("EGFR", n=5, direction="down")           # 最も強く減る遺伝子
m.compare("TP53")                                # 同じ遺伝子を全系で予測（系ごとに出力遺伝子と単位が異なる）
m.screen("cd4_rest", n=10)                       # 全入力遺伝子について、強く減る上位10遺伝子
m.reverse(signature, "cd4_rest").top(10)         # シグネチャ {遺伝子: 変化} を打ち消すと予測されるノックダウン
```

**R**

```r
library(superslim)

m <- ss_load(ss_download("open-v5"))             # または ss_load("path/to/model.npz")
ss_info(m)                                       # 系・入力遺伝子数・系ごとの出力遺伝子数
p <- ss_predict(m, c("TP53", "EGFR"), line = "cd4_rest")
dim(p$values)                                    # 2 と出力遺伝子の数
ss_top(p, "EGFR", n = 5, direction = "down")     # 最も強く減る遺伝子
ss_compare(m, "TP53")                            # 同じ遺伝子を全系で予測
ss_screen(m, "cd4_rest", n = 10)                 # 全入力遺伝子について、強く減る上位10遺伝子
head(ss_reverse(m, signature, "cd4_rest"), 10)   # シグネチャ（名前つき数値ベクトル）を打ち消すと予測されるノックダウン
```

最初の呼び出しの `open-v5` での結果の要約（両言語で同じ。値は小数4桁に丸めた）：

```text
系              k562_gwps, hct116, hek293t, cd4_rest, cd4_stim8hr, cd4_stim48hr, kolf2_strong,
                rpe1_essential, jurkat_essential, hepg2_essential
入力遺伝子      21688
values の形     2 x 6089
EGFRで減る上位5 HSPD1 -0.2310, MYBL2 -0.2273, RRM2 -0.2253, TYMS -0.2236, CDK1 -0.2164
```

各値は、標的をノックダウンしたときの、その遺伝子の平均発現の変化の予測です（負は減少）。`res.values`／`p$values` の行は指定した遺伝子、列は選んだ系の出力遺伝子です。モデル（7.5 MB）は初回だけ取得し、以後はキャッシュを使います。同じファイルをPythonとRの両方で使え、両者の値は一致します（最大差1e-6未満）。

コマンドライン（Python版）：

```bash
superslim predict --model ~/.cache/superslim/superslim_open_v5.npz --line cd4_rest --gene TP53 --out out.csv
```

手順ごとの解説（PythonとRの両方、出力つき）は[チュートリアル](https://daikikumakura.github.io/superslim/articles/tutorial.html)（英語）にあります。

## モデルのファイル
モデルファイル `superslim_open_v5.npz`（リリースに添付。説明は [`models/`](https://github.com/DaikiKumakura/superslim/tree/main/models)、アーカイブは [DOI 10.5281/zenodo.24395561](https://doi.org/10.5281/zenodo.24395561)）：K562（ゲノム規模）、HCT116、HEK293T、初代CD4+ T細胞（安静・8時間・48時間刺激）、KOLF2.1J iPSC（強い応答の標的のみ）、RPE1・Jurkat・HepG2（必須遺伝子のみ）。利用条件を確認したデータだけで学習し、**CC BY-NC-SA 4.0（非商用）**で共有しています。**モデルのファイルにある系だけが予測でき、未知の細胞系・状態の予測はできません。** 保留した遺伝子での検証と限界はモデルカードにあります。

## 性能と根拠
[docs/BENCHMARKS.md](docs/BENCHMARKS.md)（保留した遺伝子での精度、アブレーション、学習曲線、被覆別の精度、SLIM型との同一分割での比較、実行時間、正しさの確認）。open-v5 は、事前に決めた基準で10系中6系を open-v4 より改善し（K562 0.168→0.190、RPE1 0.481→0.547 など）、残る4系は open-v4 の設定のままです。学習・評価のコードは [`training/`](training/) にあります。学習標的でない遺伝子の予測や、`screen`・`reverse` の順位は仮説として使ってください。`reverse` は配布モデルでは順位ごとの当たり率も返します。保留したノックダウンについて、別の細胞型で測った応答を署名にしたとき、本当の標的が21,688候補の上位100位に入った割合は、必須遺伝子の3系で10〜16%、K562・HCT116・HEK293T・KOLF2.1Jで2〜6%、CD4の3系で約1%でした（偶然は0.46%）。当たり率が実験的な系（HCT116・HEK293T・CD4 8時間）と、別の細胞型の署名がほぼ効かない系（CD4）では警告を出します。

## ライセンス

本プロジェクトはMITライセンスで配布します。条件は [LICENSE](LICENSE) を参照してください。別配布のモデルはCC BY-NC-SA 4.0です。

## 引用

Kumakura, D. (2026). *SuperSLIM: A compact NumPy-only predictor of transcriptome responses to gene perturbations* [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.24393778](https://doi.org/10.5281/zenodo.24393778)

引用は [CITATION.cff](CITATION.cff) を参照してください。SLIMの考え方を使う場合はSLIMも引用してください。
