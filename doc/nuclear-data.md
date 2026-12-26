# NSE用の核種表

`in/nse.in` の任意の最終行に、使用する核種表を指定する。相対パスは `nse.in` がある入力ディレクトリを基準にする。絶対パスも指定できる。指定を省いた既存入力は従来の4,421核種表を使用する。

```text
fermi_dirac
nuclear_data=dat/nuclear/frdm2012.n0
```

| ファイル | 理論質量 | ドリップ線外追加 |
|---|---|---:|
| `frdm2012.n0` | FRDM(2012) | 0 |
| `frdm2012.n2` | FRDM(2012) | 中性子数を各元素で最大 +2 |
| `bskg4.n0` | BSkG4 | 0 |
| `bskg4.n2` | BSkG4 | 中性子数を各元素で最大 +2 |
| `frdm2012.n3` | FRDM(2012) | 中性子数を各元素で最大 +3 |
| `bskg4.n3` | BSkG4 | 中性子数を各元素で最大 +3 |

各表の同名 `.csv` に、核種ごとの出典、基底状態スピン、中性子・陽子分離エネルギーと採用区分を記録する。`.json` は核種数、近似の内訳、入力ファイルのSHA-256を記録する。新しい表の核種数は入力から読み込み、組成ファイルにもその核種数と核種一覧を書き出す。

## 採用規約

- 質量はAME2020の非外挿値を優先する。未収録・外挿の箇所には選択した理論質量表の値を使う。現行の生成処方では、この二つの表の外に質量を外挿しない。
- 既定集合は、既知の $S_n,S_{2n},S_p,S_{2p}$ が正の核種と自由中性子・陽子。放出可能な核子の種類ごとに少なくとも一つのしきい値を求められる場合に分類する。これは1・2中性子および1・2陽子放出についての選別であり、その他の崩壊チャネルは評価していない。
- `.n2` は元素ごとの最も中性子過剰な束縛核から2中性子以内にあり、`Sn` または `S2n` が非正で、既知の陽子放出しきい値が正の核種を追加する。表に質量がある核種に限るため、追加数は元素・質量モデルによって異なる。`.n3` は同じ条件で幅を3中性子に広げた表。追加核種は基底状態のみで扱う感度計算用。共鳴幅、散乱連続状態の差し引き、媒質中でのクラスター自由エネルギーは評価していない。
- 基底状態スピンはNUBASE2020の単一かつ暫定印のない $J^\pi$ を優先し、次に分配関数表に付属の値を使う。どちらもない場合は偶数質量数で $J=0$、奇数質量数で $J=1/2$ と仮定する。NUBASEの元のスピン・パリティ欄をCSVに残す。
- 分配関数はRauscher、次に従来表を使用する。全温度格子で使える値が両方にない場合は基底状態のみ $G_{\rm norm}=1$ として記録する。スピンを置き換えるときは元の表の励起状態の重みを保って再規格化し、元の $G_{\rm norm}<1$ の高温補正は倍率として保つ。温度格子は従来と同じ0.1〜275 GK。
- 弱反応率は既定で従来のFFN/LMP表を使う。同じ核種表に対応する `.weak` を指定すると拡張弱反応率を使える。[拡張弱反応率](weak-rates.md)

## 生成と別の分配関数表の比較

以下の公開ファイルを同じ作業ディレクトリに置く。生成表に元ファイルの照合値が付く。

| ファイル | 公開元 |
|---|---|
| `mass_1.mas20.txt` | [AME2020](https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt) |
| `nubase_4.mas20.txt` | [NUBASE2020](https://www-nds.iaea.org/amdc/ame2020/nubase_4.mas20.txt) |
| `frdm2012.csv` | [FRDM(2012) のデータ配布](https://www.matthewmumpower.com/data/ref/frdm2012/) · [論文](https://arxiv.org/abs/1508.06294) |
| `2025-BSkG4.txt` | [nucleardatapyの固定リビジョン](https://raw.githubusercontent.com/jeromemargueron/nucleardatapy/997a5c74b8cef7229d5fe93e2e411aa00314b072/version-1.1/nucleardatapy/data/nuclei/masses/Theory/2025-BSkG4.txt) · [論文](https://arxiv.org/abs/2411.08007) |
| `partitionfunctiontable.asc` | [Rauscherの配布表](https://zenodo.org/records/15338118) |

Python 3.9以降で、リポジトリ直下から実行する。

```sh
python3 tools/build_nuclear_data.py --sources /path/to/sources \
  --legacy in/dat/part.ame.fz4421 --mass frdm2012 \
  --beyond-neutrons 2 --output in/dat/nuclear/frdm2012.n2
```

`--common-with bskg4` をFRDM側に、`--common-with frdm2012` をBSkG4側に付けると、両方で同じ採用区分になる核種に絞って質量モデルを比較できる。`--partition legacy` は従来の分配関数を優先する。別の分配関数表は従来と同じ温度格子・NSE形式にそろえ、`--alternate-partition PATH` で優先できる。その表の質量列は採用質量に影響しない。

## TALYS分配関数を使った比較用の表

`frdm2012.talys.n0` と `bskg4.talys.n0` は、それぞれ対応する `.n0` と同じ質量・スピン・核種集合で分配関数を比較するための表。TENDL-2021のTALYS 1.96の列 `95n3n12` を使用する。これは微視的なSkyrme準位密度とSkyrme-HFB質量を使う列であり、NSEで使う質量列は従来どおり各モデルから選ぶ。TENDLに値がある核種では規格化済みの分配関数を使い、基底状態縮退度は対応する `.n0` と同じ値を使う。未収録核種はRauscher、従来表、基底状態のみの順に補う。TENDLの温度範囲内の点に絞り、0.1〜115 GKで比較する。

- [安定核等の分配関数](https://tendl.imperial.ac.uk/tendl_2021/tar_files/astro/12.models/g_t/wtable/All.txt.gz) を `tendl-2021-wtable.gz` に保存。
- [評価質量がある核種群の分配関数](https://tendl.imperial.ac.uk/tendl_2021/tar_files/astro/12.models/g_t/audi/All.txt.gz) を `tendl-2021-audi.gz` に保存。
- [その他の核種群の分配関数](https://tendl.imperial.ac.uk/tendl_2021/tar_files/astro/12.models/g_t/not.audi.not.wtable/All.txt.gz) を `tendl-2021-other.gz` に保存。

```sh
python3 tools/build_nuclear_data.py --sources /path/to/sources \
  --legacy in/dat/part.ame.fz4421 --mass frdm2012 \
  --tendl /path/to/sources/tendl-2021-wtable.gz \
  --tendl /path/to/sources/tendl-2021-audi.gz \
  --tendl /path/to/sources/tendl-2021-other.gz \
  --output in/dat/nuclear/frdm2012.talys.n0
```
