# ana_scat — SCAT (Alpy 600) 分光データの解析パイプライン

SCAT（Shelyak Alpy 600 分光器）で撮った 1 夜分の fits を、一次処理 → 1 次元化 → 波長較正 → フラックス較正 → Hα の測定 まで一度に解析するスクリプトです。
**フレア中の Hα のドップラーシフトを、誤差を分けて評価しながら測る**ことを目標に、波長較正と処理速度を改善しました。

![処理の流れ](docs/figs/fig_pipeline_v8.png)

*図 1. `anascat_v8.py` の処理の流れ。赤い箱（Phase 7 の波長）が今回の改善の中心。[並列] の Phase はフレームごとに複数のプロセスで同時に処理する。*

## 今回の改善（3 点）

| 改善 | 前 → 後 | 図 |
|---|---|---|
| ① comp（Ne/Ar ランプ）での波長較正 | Hα でのずれ +1.76 Å → +0.44 Å（2023-07-23） | 図 2, 3 |
| ② 大気吸収線による天体フレームのずれの補正 | Hα で +0.99〜+2.58 Å のずれを補正し、残る不確かさ ±10〜15 km/s | 図 4〜7 |
| ③ 処理速度 | 1 夜 103 s → 33 s、途中のファイル 1.1 GB → 20 MB | 図 8, 9 |

### ① comp での波長較正

<img src="docs/figs/fig_summary_ha_offset.png" width="560">

*図 2. Hα での波長のずれ（夜ごとの中央値）。灰が修正前、赤が修正後。正しい波長には comp ランプに微量に含まれる水素の Hα 線（6562.79 Å, NIST）を使った（この線は較正には使っていないので、独立な答え合わせになる）。*

従来は comp の線を 1 本ずつガウシアンで当てていたため、近くの線や裾の弱い線に引っ張られていました。
新しい方式（`wavecal_atlas.py`）は、NIST の Ne I / Ar I の線の一覧を使って、**comp のスペクトル全体を「線の形 × 線の強さの和」のモデルで一度に当てはめ**ます。

<img src="docs/figs/fig_resid_before_after.png" width="640">

*図 3. comp の各線でのずれ（灰: 修正前、赤: 修正後）。修正後は、その線を抜いて決めた波長解で測っている。波長全体でずれがほぼ 0 にそろう。*

### ② 大気吸収線による天体フレームのずれの補正

comp は夜の始めにまとめて撮るので、天体を撮るときには**望遠鏡の姿勢によるたわみ**や**スリットの中での星の位置**のせいで、天体の光が comp と違う位置に落ちます。

| 望遠鏡の姿勢によるたわみ | スリットの中での星の位置 |
|---|---|
| <img src="docs/figs/fig_cause_flexure.png" width="420"> | <img src="docs/figs/fig_cause_slit.png" width="420"> |

*図 4. 天体フレームの波長がずれる 2 つの原因。左: 姿勢が変わると分光器の部品がわずかに動き、同じ波長の光が検出器の上で Δx ずれる。右: comp はスリット全体を照らすが、星がスリットの端に寄ると線の中心がずれる。*

そこで、星の光に写っている**大気の吸収線（O₂ B 帯 6890 Å・H₂O 帯 7250 Å・O₂ A 帯 7640 Å）**を目印にずれ δ を測り、波長を直します（`telluric_corr.py`）。
吸収線の波長は HITRAN2020（Gordon et al. 2022）から計算した透過率を使います。

<img src="docs/figs/fig_method_band_fit.png" width="560">

*図 5. O₂ B 帯での当てはめの例。灰色（ずれ 0 のモデル）は星のスペクトルとずれていて、δ だけずらした赤い線がよく合う。*

<img src="docs/figs/fig_delta_vs_wavelength.png" width="560">

*図 6. 帯ごとの δ（夜の全フレームの中央値）と、それを通る直線。白抜きの菱形が Hα へ外挿した値。この直線 δ(λ) = δ₀ + δ₁(λ − 6562.8 Å) を観測波長から引き、そのあと太陽系重心補正を掛ける。*

<img src="docs/figs/fig_summary_offset.png" width="520">

*図 7. Hα での波長のずれ（速度に換算）。濃い棒が補正する量、斜線の棒が補正後に残る不確かさ。*

δ₀ は Hα（6562.8 Å）でのずれ、δ₁ はずれの波長に対する傾きです。検証の詳細は [`analysis/telluric/LOGIC.md`](analysis/telluric/LOGIC.md) にあります。

**2026-12-05 から、既定の補正は `--telluric night_split`（Hα の精度を最優先）。**
- 赤い側（5850 Å より赤、Hα を含む）: 図 6 の直線 δ₀ + δ₁(λ − 6562.8 Å) をそのまま掛ける（`night` と同じ。Hα の補正は変わらない）。
  星の光球の吸収線（5930–7560 Å）で測った目盛りの傾きが、星ごとに O₂ B − O₂ A から出る傾きと一致したので、赤い側の傾きは星の光に実在する。
- 青い側（5650 Å より青、Hβ・Hγ・Hδ）: 直線の Hα での値 δ₀ を傾きなしで掛ける（5650–5850 Å でなめらかにつなぐ）。
  赤い側の傾きは青い側へは続かず、直線を外挿すると高温の標準星の Hβ〜Hδ の速度が Hα と 60〜470 km/s ずれた。δ₀ を一定で掛けると ±80 km/s 程度でそろう。
- 青い側の波長解も、comp の青い側の弱い Ar I / Ar II / Ne I 線で別に当てた解に替えた（`wavecal_atlas.fit_comp_joined`）。
  赤い側の解だけを外挿していたときは、Hδ で −54 Å、Hβ で −16 Å ずれていた。5850 Å より赤い側の波長は変わらない。
- 検証の記録は [`analysis/wavecal_blue/`](analysis/wavecal_blue/)（`rv_slope.py`, `blue_offset_eval.py`, `make_figs8.py` など）。
  `night`（全波長で直線）と `night_A`（O₂ A だけ・傾きなし。2026-12-04 に試して Hα では不適と分かった）も選べる。

**ver 8.4（2026-12-21）: `--telluric adaptive` を追加（既定は `night_split` のまま）。**
星の明るさと露光時間によって、1 枚の δ の精度は 10 倍以上違います。`adaptive` は天体ごとに、δ の測り方と均し方を自動で選びます。

<img src="docs/figs/fig_telluric_adaptive_flow.png" width="760">

*図 7′. `--telluric adaptive` の流れ（左）と、それぞれの処理・閾値を選んだ理由（右）。draw.io の元ファイルは [`analysis/telluric/flow/telluric_adaptive_flow.drawio`](analysis/telluric/flow/telluric_adaptive_flow.drawio)。*

- **暗い星は足してから測る**: 帯の中の画素の雑音（隣り合うフレームの差から実測）が 5 % を超えると、1 枚では当てはめが崩れる。雑音が 5 % 以下になる N =（雑音 / 5 %）² 枚ずつ足してから δ を測る。
- **1 枚ごとの本物の揺れは 1 枚ごとに引く**: 3 帯の δ が隣り合うフレームでそろって動く（相関 0.5 以上）ときは、スリットの中の星の位置の揺れなどの本物のずれ。露光 10 s の σ Gem で見られた。
- **それ以外は 30 分の窓で均す**: 短いと雑音が残り、長いと夜の中の変化を取りこぼす。窓の長さは Hα の時間分解能とは別なので、均しても時間分解能は落ちない。
- どの場合も、傾き δ₁ は夜で 1 つに固定し、Hα での値だけをフレームごとに決める（1 枚の直線で外挿すると誤差が 2.6 倍に広がるため）。青い側は `night_split` と同じく一定。
- 誤差は当てはめの誤差ではなく δ の実測のばらつきから出す（`telluric_frames.csv` の `adaptive_err_A`）。
- 検証の記録は [`analysis/telluric/`](analysis/telluric/)（`stack_test.py`, `stack_all_figs.py`, `tradeoff_figs.py`。4 夜・11 組）。

### ③ 処理速度

<img src="docs/figs/fig_speed_phase_bars.png" width="760">

*図 8. 1 夜（2022-09-03, fits 98 枚・スペクトル 21 本）の処理時間の内訳。改善前は 2 次元画像を CSV に書いては読み直す処理（Phase 2–6）が半分を占めていた。改善後は天体フレームを fits から 1 次元化までメモリ上で続けて処理し、フレームごとの処理を並列にした。出力は改善前と同じ（波長の差 0.002 Å 以下）。*

<img src="docs/figs/fig_speed_realtime_latency.png" width="640">

*図 9. 観測中に 1 フレーム（露光 120 s）が届いてから、波長較正と大気吸収線の補正まで終わる時間（1 プロセス）。最も遅いフレームでも 13 s で、リアルタイム解析は処理時間の面では可能。*

## 使い方

### 準備

```bash
git clone <このリポジトリの URL>
cd ana_scat
pip install -r requirements.txt
```

### データの置き方

夜ごとに 1 つのディレクトリを作り、その夜の fits をすべて入れます。ファイル名の最初の `_` までで種類を判断します。

```
<DB>/                     ← --db で指定する親ディレクトリ
└── 20220903/             ← 夜のディレクトリ（引数で渡す名前）
    ├── iipeg_120s_001.fit    天体（ファイル名の先頭 = 天体名）
    ├── 58aql_60s_001.fit     標準星（58Aql / 73Cet / 2Ori / Homam）
    ├── comp_3s_001.fit       comp（Ne/Ar ランプ）
    ├── flat_3s_001.fit       flat
    └── dark_507_120s.fit     dark（天体・標準星・comp・flat と同じ露光時間のもの）
```

### 実行

```bash
cd script
python anascat_v8.py 20220903 --db /path/to/DB
```

よく使う例:

```bash
# 全データを流し直すとき（8 並列、確認用の図なし）
python anascat_v8.py 20220903 --db /path/to/DB --jobs 8 --no-plots

# 1 次元化まで済んでいる夜を、波長較正（Phase 7）からやり直す
python anascat_v8.py 20220903 --db /path/to/DB --start 7

# 大気吸収線の補正を夜の中の時間変化も含めて掛ける
python anascat_v8.py 20220903 --db /path/to/DB --telluric trend

# 星の明るさと 1 枚ごとの揺れに合わせて、補正の測り方と均し方を天体ごとに選ぶ（ver 8.4）
python anascat_v8.py 20220903 --db /path/to/DB --start 7 --telluric adaptive
```

| オプション | 意味 | 既定 |
|---|---|---|
| `dir_date` | 夜のディレクトリ名 | （必須） |
| `--db` | 夜のディレクトリが並ぶ親ディレクトリ | 既知の観測マシンの場所を探す |
| `--jobs N` | 並列に処理するプロセスの数 | CPU 数 − 1（最大 8） |
| `--no-plots` | 確認用の図を作らない | 作る |
| `--telluric` | 大気吸収線による波長補正。`night_split`: 赤い側は 3 帯を通る直線、青い側（Hβ〜Hδ）は直線の Hα での値を一定で / `adaptive`（ver 8.4）: 天体ごとに、暗ければ（帯の画素の雑音 > 5 %）足してから測り、3 帯が 1 枚ごとにそろって揺れれば（相関 ≥ 0.5）1 枚ごとに、それ以外は ±15 分の窓で平均して引く。傾きは夜で 1 つ、青い側は `night_split` と同じ / `night`: 天体ごとに夜の平均で 3 帯を通る 1 本の直線を全波長に / `night_A`: O₂ A の夜の中央値だけを傾きなしで / `trend`: 時刻の 1 次式 / `frame`: フレームごと / `off`: 補正しない（測定だけ） | `night_split` |
| `--upto N` | Phase N まで実行 | 12（全部） |
| `--start 1\|6\|7` | 途中の Phase から実行 | 1 |
| `--save-2d` | v7 と同じく 2 次元 CSV も書く（確認用） | 書かない |

従来版の `anascat_v7.py` も同じ引数で動きます（並列化なし、`--jobs` `--no-plots` `--save-2d` `--start` は無し）。

### 主な出力（夜のディレクトリの中）

| ファイル | 中身 |
|---|---|
| `df_info.csv` | フレームの一覧（天体名・種類・露光時間・各段階のファイル名） |
| `*_1dim.csv`, `*_1dim_sky.csv`, `*_1dim_comp.csv` | 1 次元スペクトル（星・空・comp）。横軸は画素 |
| `*_wave.csv` | 波長較正後のスペクトル（太陽系重心補正・大気吸収線の補正済み, Å） |
| `*_spec.csv` | フラックス較正後のスペクトル |
| `df_anaew_*.csv` | Hα の等価幅・フラックス・連続光 |
| `wavecal_qc.csv` | フレームごとの comp の当てはめの品質（残差・Hα でのずれ） |
| `barycorr.csv` | フレームごとの太陽系重心補正の速度 |
| `telluric_frames.csv` | フレームごとの大気吸収帯ごとのずれ δ と、実際に掛けた補正（`applied`）。`adaptive` では選んだ方法 `adaptive_branch`（`window` / `frame` / `stack`）、誤差 `adaptive_err_A`、平均した単位の数 `adaptive_n_in_window` |
| `telluric_night.csv` | 天体ごとの帯ごとの δ の中央値と誤差（`O2_A_median_A` が `night_A` で掛ける量）。`adaptive` の判定（画素の雑音 `adaptive_noise_pct`、足した枚数 `adaptive_n_stack`、帯の揺れの相関 `adaptive_jitter_r`、1 単位の δ のばらつき `adaptive_sigma_unit_A`）。`telluric_frames.csv` の `delta_blue_applied_A` は青い側に掛けた一定値、δ₀, δ₁ と誤差（夜で共通 / フレームごと） |
| `anascat_time.csv` | Phase ごとの処理時間 |

## 処理の中身（Phase ごと）

| Phase | 処理 | モジュール |
|---|---|---|
| 1 | fits ヘッダとファイル名から観測の一覧 `df_info.csv` を作る | `df_info_v5.py` |
| 2–5 | dark（露光時間ごと）・flat・comp・標準星を、x 500–2749, y 800–1350 で切り出し、ピクセルごとの中央値を取る。dark を引き、flat を全体の平均で割る | `mkspec_v7.build_calibrations` |
| 6 | 天体フレームを fits から読み、同じ処理をしてから、スペクトルの軌跡に沿って星（軌跡 ± 5σ）・空（7–12σ）・comp（星と同じ開口）を足し合わせる | `mkspec_v7.reduce_frame`, `onedim` |
| 7 | comp のスペクトル全体を NIST の線の一覧のモデルで当てはめて画素 → 波長を決め、大気吸収線で天体フレームのずれを測って直し、太陽系重心補正（astropy, 露光中央）を掛ける | `mkspec_v7.wave`, `wavecal_atlas.py`, `telluric_corr.py`, `mkspec_v6.telluric_finalize` |
| 8–9 | 標準星とモデルスペクトルから感度関数を作り、フラックス密度にする | `func_standard_cal.py`, `modelfit_*.npy` |
| 10 | Hα の等価幅・フラックス・連続光を測る | `anaew_v6.py` |

## ディレクトリ構成

```
script/
  anascat_v8.py            速い版（推奨）
  anascat_v7.py            従来版（大気吸収線の補正は入っている）
  anapy_commands/
    df_info_v5.py          Phase 1
    mkspec_v7.py           Phase 2–7（速い版）
    mkspec_v6.py           Phase 2–7（従来版）。大気吸収線の補正の仕上げ telluric_finalize もここ
    wavecal_atlas.py       comp の波長較正（スペクトル全体の当てはめ）
    telluric_corr.py       大気吸収線によるずれの測定と補正
    func_standard_cal.py   Phase 8–9
    anaew_v6.py            Phase 10
    data/                  NIST の Ne/Ar 線の一覧、大気の透過率（HITRAN2020 から計算）
analysis/                  改善の検証と作図のスクリプト（図と数値の CSV も入れてある）
  confluence_wavecal/      ① comp での波長較正
  telluric/, confluence_object/, skyline/   ② 大気吸収線による補正（設計と検証の記録は telluric/LOGIC.md）
  speed/                   ③ 処理速度（make_figs.py, realtime_latency.py, compare_outputs.py）
docs/                      README の図
```

観測データ（fits）と解析の途中の出力は入れていません。

## 出典

- 比較光の線の波長: NIST Atomic Spectra Database（Kramida et al., NIST ASD）。Ne I / Ar I / H I
- 大気の吸収線: HITRAN2020（Gordon et al. 2022, JQSRT 277, 107949）から line-by-line で計算した O₂ / H₂O の透過率
- 光球線の確認に使った合成スペクトル: PHOENIX（Husser et al. 2013, A&A 553, A6）
- 太陽系重心補正: Astropy（Astropy Collaboration 2022）
