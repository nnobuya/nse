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

## 共有Fortran API

外部の反応ネットワークは、`mod_set` の `set_nuclei` と
`mod_weak_extended` の `load_extended_weak`、`evaluate_weak_channels`
を使って、NSE本体と同じ率表の優先順位・補間・位相空間による補完を利用できます。
核種表と弱反応データは起動時に一度読み込み、同じ組のデータで各状態の率を評価します。

```fortran
use mod_set, only: set_nuclei, nel, na, nz
use mod_weak_extended, only: load_extended_weak, evaluate_weak_channels, weak_numeric_failed
implicit none

integer :: input, status
real(8), allocatable :: rates(:,:)

open(newunit=input, file='in/dat/nuclear/frdm2012.n0', status='old', action='read')
call set_nuclei(input)
open(newunit=input, file='in/dat/weak/frdm2012.n0.weak', status='old', action='read')
call load_extended_weak(input, 'in/dat/weak/frdm2012.n0.weak')

allocate(rates(4,nel))
call evaluate_weak_channels(9.d0, 2.09d12, 0.03d0, rates, status)
if (status == weak_numeric_failed) error stop '弱反応率の評価に失敗'
```

- `set_nuclei` と `load_extended_weak` は、受け取った入力ユニットを読み終えた時点で閉じます。後者は指定した `.weak` と同じディレクトリから `weak_tables.dat` を読みます。核種の順序と質量が一致するデータを使用します。
- `evaluate_weak_channels(T9, rho, Ye, rates, status)` には温度を GK、密度を g/cm³、電子分率を無次元量で渡します。戻り値は核種当たりの率（s⁻¹）です。`rates(:,i)` の順序は電子捕獲、β⁺崩壊、陽電子捕獲、β⁻崩壊で、親核は `(na(i), nz(i)) = (A,Z)` です。
- `status=0` は評価成功、`weak_numeric_failed=8` は入力または数値評価の失敗を示します。閉じたチャネルと未評価のチャネルはいずれも率がゼロで、このAPIの出力だけでは区別できません。出典と評価状況を確認する場合は、NSE表モードの `weak_rates.csv` を使います。
- 生成物への分岐、組成による重み付け、網外の娘核の処理は呼び出し側で行います。このAPIの呼び出しでNSEの診断CSVは生成されません。

## MCWinNetからの利用

MCWinNetの `codex/nse`（実装コミット `d4e7c21` 以降）を、共有APIを含む
NSE（`02d7971` 以降）のソースを指定してビルドします。
以下はGNU FortranとSuiteSparse UMFPACKを使う例です。

```sh
make -j4 pizbuin FC=gfortran SOLVER=umfpack NSE_SOURCE=/path/to/nse/src
```

MCWinNetの直接REACLIB入力 `network.nml` の `&network_input` に、通常の
`reaclib_file`、`nuclide_file`、`winvn_file`、`htpf_file` に加えて次を指定します。

```fortran
  nse_chart_file = '/path/to/nse/in/dat/nuclear/frdm2012.n0'
  nse_weak_file = '/path/to/nse/in/dat/weak/frdm2012.n0.weak'
  iwformat = 0
  nuflag = 0
```

同じ核種表と弱反応データで作ったNSE組成を `in/seed` に渡します。
9 GKで接続する場合は `in/control.in` を `n_mc=0`、`n_var=0`、
`nse_temp=9.000001` とします。共有率にはレプトンの占有効果が含まれるため、
従来の `PNS_BETA_MODE` と `PNS_DENSE_WEAK` は設定せず、ニュートリノ照射なしで実行します。

```sh
./montecarlo --network-config network.nml --integrator bdf
./montecarlo --network-config network.nml --integrator bdf --freeze-strong
```

結果を比較する場合は別の実行ディレクトリを使います。`--freeze-strong` は
強・電磁反応を止め、共有弱反応を残します。MCWinNetは親核を `(A,Z)` で対応づけ、
既存のβ遅発中性子枝が使える場合は相対分岐比を引き継ぎます。網外の娘核によって
反映できない弱反応の `dYe/dt` は実行ログで確認できます。完全な入力例、核種範囲や
中性子捕獲率の比較オプション、検証結果はMCWinNet側の `Doc/nse-handoff.md` にあります。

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
