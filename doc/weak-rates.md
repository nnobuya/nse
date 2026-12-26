# 拡張弱反応率

表モードの `n_in=1` と時間発展の `n_in=0` で、`in/nse.in` の末尾に使用するデータを指定する。相対パスは入力ディレクトリを基準にする。既存入力は従来の率表を使う。化学β平衡 `n_in=2` は反応率を使用しない。

```text
fermi_dirac
nuclear_data=dat/nuclear/frdm2012.n0
weak_data=dat/weak/frdm2012.n0.weak
```

同梱データはFRDM(2012)とBSkG4の `.n0`、`.n2`、`.n3` に対応する。指定した `.weak` と同じディレクトリに `weak_tables.dat` を置く。NSEは親核の並び、`(A,Z)`、質量超過を照合する。TALYS版の基底核種表には、質量・核種・順序が共通の `.n0.weak` を使用できる。

## 率の採用と電荷収支

- 各反応の親核と娘核を `(A,Z)` で対応づける。NuLibが参照するFRIB統合表と個別表は、カタログの優先順位に従う。温度と `rho*Ye` の対数格子で率の対数を補間する。使う格子点が同一の採用ソースに属する場合に適用する。欠損、フロア、FRIBの解析的補完を示すID 0、格子外では次の候補を試す。
- 娘核が組成に入っていない場合も、AME2020の評価質量と選択した理論質量表から探す。Q値から原子電子の静止質量差を引いて原子核のQ値に直す。原子電子の結合エネルギー差は省く。理論質量はFRDM(2012)とBSkG4で別々に評価する。
- 電子捕獲の表が使えない場合は質量数65以上にLanganke et al. (2003) の近似を使う。陽電子捕獲はFFN IVのレプトン位相空間と、同一方向のβ−半減期から求めた有効強度を用いる。β±は電子・陽電子の終状態占有を使って位相空間を積分する。陽電子捕獲とβ±の遷移モデルは、真空半減期を再現する有効許容遷移である。準位ごとの熱励起と禁制遷移のスペクトルは解いていない。
- β−の規格化データはNUBASE2020の測定枝、Marketin (2016)、Möller (2019) の順。使用できる場合はMarketinの平均反電子ニュートリノエネルギーを用いて有効端点を決める。β+にはNUBASE2020の明示的な陽電子放出枝を使う。自由核子にも収録表を優先し、補完には測定された中性子のβ−半減期で規格化した交差過程の位相空間を使用する。自由核子の補完では終状態核子の遮蔽や反跳を省く。
- ドリップ線外の感度計算用親核は、適用できる表がある場合に使用する。表の値がなければ補完対象外となる。未知の質量、遷移強度、近似の対象外などの成分は電荷収支から除き、その親核の質量分率を記録する。基底状態で閉じているβ±は補完モデルでゼロになる。電子・陽電子の化学ポテンシャルは相対論的理想気体EOSの電荷中性から求める。ニュートリノの終状態遮蔽は含まない。
- 電子分率の変化率は `sum(DeltaZ*X/A*rate)` で求める。照射を指定した時間発展では `neu=1` の従来の照射項を加える。

## 出力

- `weak_summary.csv` は電子化学ポテンシャル、各反応の符号付き寄与、自由核子の寄与、由来別の親核質量分率を出す。表モードは評価した全行、時間発展は `hydro.out` と同じ間隔で記録する。質量分率はチャネルごとに集計する。補完できない束縛核は `X_missing`、率表が使えないドリップ線外親核は `X_unbound` に入る。
- 表モードの `weak_rates.csv` は存在量が正の親核と4チャネルについて、出典、状態、率と符号付き寄与を出す。未評価の率は `NaN`、閉じたチャネルはゼロ。未評価の率は実行全体の `weak_status` と独立に診断する。
- `nse.tbl` の電荷変化・損失列は順に電子捕獲、β+、陽電子捕獲、β−を表す。拡張率の `<Q>` は、率と娘核質量を評価できた重い電子捕獲親核の数分率で重み付けした `-Q_nuc`。拡張率の入力は反応率を供給する。率表を使った反応や未評価成分のエネルギー損失は算出できないため、対応する損失列と `hydro.out` の全損失は `NaN` とする。

## 事前処理

Python 3.10以降とSciPyを使う。NSEの通常ビルドと実行にはPythonとSQLiteは不要。

```sh
python3 tools/build_weak_data.py \
  --catalog /path/to/weak_rates.sqlite \
  --sources /path/to/nuclear_sources \
  --winnet-data /path/to/winnet/data \
  --output /path/to/prepared \
  in/dat/nuclear/frdm2012.n0 in/dat/nuclear/bskg4.n0
```

`--catalog` は `rate_options` と `point` を含む弱反応カタログ。質量・NUBASEの元ファイルを `--sources` に置く。`--winnet-data` から `beta_decay_marketin.dat` と `beta_decay_moeller.dat` を読む。引数の核種表には生成時の同名CSV・JSONが必要。中性子数を3個延長した表を作るには、核種表の生成で `--beyond-neutrons 3` を指定する。元表の出典と取得時の照合値は [weak-sources.csv](weak-sources.csv) に記録した。元表を入手した場合は `python3 tools/build_weak_catalog.py --sources /path/to/archives --output /path/to/catalog` で中間SQLiteを生成できる。生成時の `.weak.csv` に娘核の収録状況、Q値、出典と近似の内訳を記録する。`.weak.json` に入力の照合値を記録する。

[Langanke et al. (2003)](https://arxiv.org/abs/astro-ph/0302459) · [FFN IV](https://ui.adsabs.harvard.edu/abs/1985ApJ...293....1F) · [Marketin et al. (2016)](https://doi.org/10.1103/PhysRevC.93.025805)
