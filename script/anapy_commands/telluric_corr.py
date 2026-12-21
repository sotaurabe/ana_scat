"""大気吸収線（O2 B, H2O 7200, O2 A）で、天体フレームの波長のずれ δ を測って補正する。

背景（analysis/telluric/LOGIC.md）
  comp で較正した波長は、星の光に対して夜ごとに 1〜2.4 Å（Hα）ずれ、さらに波長に比例する目盛りの違い
  （約 −2 Å / 1000 Å）がある。大気の吸収線は地上で付くので、静止波長が分かっている「星の光の中の目盛り」になる。

定義
  δ(λ) = 較正後の波長 − 正しい波長（δ > 0 なら赤い側にずれている）
  3 帯の δ を帯の波長に対して直線で当て、Hα まで外挿する:
      δ(λ) = δ₀ + δ₁ (λ − 6562.8 Å)
  補正:  λ_corr = λ_comp − δ(λ_comp)（観測者の系で。そのあと太陽系重心補正を掛ける）

帯ごとのモデル（フレームごと）
  F(x) = C(x) · ∫ T_O2(λ)^a1 T_H2O(λ)^a2 P(x | λ + δ) dλ / ∫ P(x | λ + δ) dλ
    P(x|λ) は comp で決めた線の形（wavecal_atlas）、C は画素の 2 次式（線形に解く）。
    δ, a1, a2 は格子で探す。外れ値（宇宙線など）は 4σ で除く。δ の誤差は χ²(δ) の放物線から。
  透過率: HITRAN2020（Gordon et al. 2022）からの line-by-line 計算（SCAT の気圧）。
          data/telluric_lbl_scat.npz（analysis/telluric/model/make_lbl.py で作成）

補正のしかた（mode）
  'night' … 夜の全フレームの帯ごとの中央値で直線を引き、全フレームに同じ δ(λ) を当てる（2026-12-03 までの既定。全波長で直線）。
            フレームごとの δ のばらつきは雑音と同程度（LOGIC.md 10 章）なので、夜で平均した方が精度が良い
            （Hα で 1 枚 ±0.3 Å → 夜 ±0.03〜0.1 Å）。
  'frame' … フレームごとの 3 帯の直線で補正する（夜の中でずれが変わる疑いがあるとき用）。
  'trend' … 帯ごとの δ を夜の中の時刻の 1 次式で当て（外れ値は 4σ で除く）、各フレームの時刻での 3 帯の値から直線を引く。
            夜の中でずれがゆっくり変わる場合用（2023-07-23 では Hα で +0.27 ± 0.06 Å/h の変化が見えた）。
  'night_split' … 既定（2026-12-05〜）。Hα の精度を最優先にし、青い側の Balmer 線は Hα とは別に補正する。
            赤い側（≥ 5850 Å）: 'night' と同じ直線 δ₀ + δ₁(λ − Hα)（Hα の補正は 'night' と同じ）。
            青い側（≤ 5650 Å）: 直線の Hα での値 δ₀ を傾きなしで掛ける。その間はなめらかにつなぐ（delta_split）。
            理由（analysis/wavecal_blue/, 2026-12-05）:
              ・星の光球の吸収線（5930–7560 Å）で測った目盛りの傾きは、星ごとに O2 B − O2 A から出る傾きと一致した
                （例: σ Gem −2.09 / −2.04, VY Ari −2.97 / −2.96 Å/1000 Å。rv_slope.py）。赤い側の傾きは星の光に実在する。
              ・しかしその傾きは青い側へは続かない。高温の標準星の Balmer 線で、直線をそのまま外挿すると Hβ〜Hδ の速度が Hα と
                −60〜−320 km/s ずれ、δ₀ を一定で掛けると ±40〜75 km/s（3 夜の平均）でそろった（blue_offset_eval.py）。
  'night_A' … O2 A 帯の夜の中央値 δ_A だけを、傾きなしで全波長に掛ける: λ_corr = λ_comp − δ_A（2026-12-04 に試した版）。
            星ごとの夜の値で、帯ごとの測定と記録は 'night' と同じく 3 帯とも行う。
            2026-12-04 の判断（2026-12-05 に光球の吸収線の傾きと B−A の傾きが一致したので撤回。Hα では 'night' の方が正しい）:
            O2 B と O2 A の δ の差は、同じ星では数時間一定だが星ごと・夜ごとに
            −1.3〜+3.8 Å 違い、comp の解の誤差（O2 B 帯で 0.5 Å 以下）・星の K I 線（0.1 Å）・星の吸収線（注入試験で 0.15 Å 以下）・
            高度や星像の幅では説明できなかった。2 帯から傾きを決めると星ごとに数 Å/1000 Å の見かけの傾きを拾い、Hβ より青い側へ
            外挿すると数 Å の誤差になる。O2 A は帯が最も深く、近くの comp の解の残差も 0.1 Å 以下なので、O2 A だけを使う。
  'off'   … 補正しない（comp だけ）。測定と記録は行う。
  'adaptive' … ver 8.4（2026-12-21〜）。星の明るさと露光時間に合わせて、δ の測り方と均し方を天体ごとに自動で選ぶ（adaptive_solution）。
            検証は analysis/telluric/stack_test.py, stack_all_figs.py, tradeoff_figs.py（4 夜・11 組）。
            1. 帯の中の画素の雑音（隣り合うフレームの差から実測）が NOISE_MAX = 5 % を超える天体は、1 枚では当てはめが崩れる
               （5 % 以下の 8 組は 3 帯がそろわないフレームが 0〜7 %、15 % で 28 %、28 % で 48 %）。
               雑音が 5 % 以下になる枚数 N =（雑音 / 5 %）² ずつ、時間で隣り合うフレームを足してから δ を当てる。
            2. 3 帯の δ が 1 枚ごとにそろって動くか（隣り合うフレームの差の、帯どうしの相関の平均）を見る。
               JITTER_R = 0.5 以上なら、ずれは雑音ではなく本物（スリットの中の星の位置の揺れなど）なので、1 枚ごとの値を引く
               （露光 10 s の σ Gem で 0.74。ほかの 7 組は −0.06〜0.11）。
            3. それ以外は、時刻 ±WINDOW_MIN/2（既定 30 分）の窓で δ を平均して引く。窓が短いと雑音が残り、長いと夜の中の
               本物の変化を取りこぼす。一つ抜き予測の誤差はどの組も 20〜40 分で最小（2 時間の夜では 40 分より長いと悪化）。
            どの場合も、傾き δ₁ は夜で 1 つに固定し、フレーム（またはグループ）ごとには Hα での値 δ₀ のずれだけを 3 帯の重み付き平均で決める
            （1 枚の直線で Hα へ外挿すると誤差が 2.6 倍に広がるため）。青い側は 'night_split' と同じく Hα での値を一定で掛ける。
            誤差は当てはめの誤差ではなく、δ の実測のばらつき（隣り合う差）を窓の中の枚数で割ったもの（当てはめの誤差は積算しても
            残差の共通の形で下げ止まり、実際のばらつきの約 2 倍に出る）。

誤差の分け方（telluric_night.csv）
  ・夜で共通の誤差: err_night_stat_A（帯ごとの中央値の誤差を直線の外挿に伝えたもの）と
                    err_extrap_sys_A（3 帯を通る 2 次式と直線の Hα での差。外挿の形の不確かさの目安）
    → 同じ夜のフレームどうしの比較（静穏時との相対速度など）には効かない。
  ・フレームごとに変わる部分: sigma_frame_A（フレームの δ(Hα) の夜の値からのばらつき）と、その雑音からの期待値
    → 夜の中で本当にずれが動いているかの目安。
"""
import os
import numpy as np
import pandas as pd

from anapy_commands import wavecal_atlas as wa

HERE = os.path.dirname(os.path.abspath(__file__))
TRANS_FILE = os.path.join(HERE, 'data', 'telluric_lbl_scat.npz')
C_KMS = 299792.458
HA = 6562.8
BANDS = {'O2_B': (6820.0, 6960.0), 'H2O_7200': (7120.0, 7380.0), 'O2_A': (7540.0, 7740.0)}
LAM_C = {'O2_B': 6890.0, 'H2O_7200': 7250.0, 'O2_A': 7640.0}     # 帯の吸収の重心のおよその波長 [Å]
BIN_A = 0.05                                     # 透過率を a 乗したあとに平均する刻み [Å]
A_GRID = np.geomspace(0.3, 8.0, 14)              # 深さの倍率（エアマスと水蒸気量の違いを吸収する）
A_GRID_H2O_IN_O2 = np.geomspace(0.3, 8.0, 8)
D_COARSE = np.arange(-6.0, 6.01, 0.5)            # δ の粗い格子 [Å]
D_FINE_HALF, D_FINE_STEP = 0.8, 0.1              # 最小の周りの細かい格子
CLIP = 4.0
KERNEL_HALF_PIX, KERNEL_STEP_PIX = 20.0, 0.005   # 線の形の表の範囲と刻み [pix]

_TRANS = None


def _trans():
    global _TRANS
    if _TRANS is None:
        z = np.load(TRANS_FILE)
        _TRANS = {b: (z[b + '_lam'], np.log(z[b + '_tO2'].astype(float)), np.log(z[b + '_tH2O'].astype(float))) for b in BANDS}
    return _TRANS


def _band_setup(sol, x, band, lo, hi):
    lam_t, l1, l2 = _trans()[band]
    m = (lam_t > lo - 40) & (lam_t < hi + 40)
    lam_f, l1, l2 = lam_t[m], l1[m], l2[m]
    nb = max(int(round(BIN_A / np.median(np.diff(lam_f)))), 1)
    n = len(lam_f) // nb * nb
    lam_b = lam_f[:n].reshape(-1, nb).mean(1)
    l1, l2 = l1[:n], l2[:n]
    has1, has2 = (l1 < -1e-3).sum() > 1e-3 * n, (l2 < -1e-3).sum() > 1e-3 * n
    g1 = A_GRID if has1 else [1.0]
    g2 = (A_GRID_H2O_IN_O2 if has1 else A_GRID) if has2 else [1.0]
    combos = [(a1, a2) for a1 in g1 for a2 in g2]
    # (nbin, ncombo): O2^a1·H2O^a2 を BIN_A ごとに平均
    TB = np.stack([np.exp(a1 * l1 + a2 * l2).reshape(-1, nb).mean(1) for a1, a2 in combos], axis=1)
    W, sL, sR, f, sw = sol['basis']['shape'](0.5 * (lo + hi))
    # 線の形は（画素 − 中心）だけの関数なので、細かい表を 1 回作って引く（毎回 erf を計算するより 10 倍以上速い）
    uu = np.arange(-KERNEL_HALF_PIX, KERNEL_HALF_PIX + 1e-9, KERNEL_STEP_PIX)
    tab = wa.profile(uu, 0.0, W, sL, sR, f, sw)

    def kernel(delta):
        p = sol['lam2pix'](lam_b + delta)            # 正しい波長 λ の光が落ちる画素
        K = np.interp(x[:, None] - p[None, :], uu, tab, left=0.0, right=0.0)
        return K / K.sum(1, keepdims=True)
    return TB, combos, kernel


def _chi2_all(MM, y, U, ok):
    """MM: (nx, ncombo) の各列 M について、y ≈ M·(U c) を c について最小二乗で解いた χ² を一度に計算する。"""
    w = ok.astype(float)
    G = np.einsum('xc,xa,xb->cab', MM ** 2 * w[:, None], U, U)        # (nc, 3, 3)
    b = np.einsum('xc,xa->ca', MM * (w * y)[:, None], U)              # (nc, 3)
    c = np.linalg.solve(G, b[..., None])[..., 0]
    fit = MM * (U @ c.T)                                              # (nx, nc)
    return np.sum(((y[:, None] - fit) ** 2) * w[:, None], axis=0), fit


def fit_band(sol, x, y, band):
    """1 つの帯で δ [Å] を測る。x: 画素, y: カウント（スカイを引いた星の 1 次元スペクトル）。"""
    lo, hi = BANDS[band]
    lam = sol['pix2lam'](x)
    m = (lam > lo) & (lam < hi)
    x, y = x[m].astype(float), y[m].astype(float)
    if len(x) < 15 or np.median(y) <= 0:
        return None
    TB, combos, kernel = _band_setup(sol, x, band, lo, hi)
    u = (x - x.mean()) / (x.max() - x.min())
    U = np.vstack([np.ones_like(u), u, u ** 2]).T
    ok = np.ones(len(x), bool)
    cache = {}

    def profile_chi2(d, ok):
        key = round(d, 4)
        if key not in cache:
            cache[key] = kernel(d) @ TB
        c2, fit = _chi2_all(cache[key], y, U, ok)
        j = int(np.argmin(c2))
        return c2[j], j, fit[:, j]

    for it in range(4):
        c2c = [profile_chi2(d, ok)[0] for d in D_COARSE]
        d0 = D_COARSE[int(np.argmin(c2c))]
        grid = np.round(np.arange(d0 - D_FINE_HALF, d0 + D_FINE_HALF + 1e-9, D_FINE_STEP), 4)
        prof = [profile_chi2(d, ok) for d in grid]
        k = int(np.argmin([p[0] for p in prof]))
        r = y - prof[k][2]
        sig = 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok])))
        new_ok = np.abs(r) < CLIP * sig
        if (new_ok == ok).all():
            break
        ok = new_ok
    c2 = np.array([p[0] for p in prof])
    dof = max(ok.sum() - 6, 1); s2 = c2[k] / dof
    at_edge = not (0 < k < len(grid) - 1) or abs(grid[k]) >= 5.99
    if 0 < k < len(grid) - 1:
        h = D_FINE_STEP
        den = c2[k - 1] - 2 * c2[k] + c2[k + 1]
        d_best = grid[k] + 0.5 * h * (c2[k - 1] - c2[k + 1]) / den
        err = np.sqrt(2 * s2 / (den / h ** 2)) if den > 0 else np.nan
    else:
        d_best, err = grid[k], np.nan
    a1, a2 = combos[prof[k][1]]
    return dict(delta_A=float(d_best), delta_err_A=float(err), depth_o2=a1, depth_h2o=a2,
                rel_rms=float(np.sqrt(s2) / np.median(y)), n_clip=int((~ok).sum()), at_edge=bool(at_edge),
                lam=lam[m], y=y, fit=prof[k][2], used=ok)


def line_through(lams, ds, errs=None):
    """帯の δ を直線 δ₀ + δ₁(λ − Hα) で当てる。戻り値 (δ₀, δ₁ [Å/Å], 共分散)。"""
    lams, ds = np.asarray(lams, float), np.asarray(ds, float)
    w = None if errs is None else 1.0 / np.asarray(errs, float)
    if len(lams) < 2:
        return np.nan, np.nan, np.full((2, 2), np.nan)
    if len(lams) == 2:
        d1 = (ds[1] - ds[0]) / (lams[1] - lams[0]); d0 = ds[0] + d1 * (HA - lams[0])
        return d0, d1, np.full((2, 2), np.nan)
    c, cov = np.polyfit(lams - HA, ds, 1, w=w, cov='unscaled')
    return c[1], c[0], cov[::-1, ::-1]


def measure_frame(sol, sr_source):
    """1 フレームの 3 帯の δ と、その直線（Hα での値と傾き）。"""
    x = sr_source.index.values.astype(float); y = sr_source.values.astype(float)
    row = {}
    lams, ds, es = [], [], []
    for b in BANDS:
        try:
            r = fit_band(sol, x, y, b)
        except Exception:
            r = None
        if r is None:
            continue
        for k in ['delta_A', 'delta_err_A', 'depth_o2', 'depth_h2o', 'rel_rms', 'n_clip', 'at_edge']:
            row[f'{b}_{k}'] = r[k]
        if not r['at_edge'] and np.isfinite(r['delta_err_A']) and r['delta_err_A'] > 0:
            lams.append(LAM_C[b]); ds.append(r['delta_A']); es.append(r['delta_err_A'])
    d0, d1, cov = line_through(lams, ds, es if len(es) == len(ds) else None)
    row.update(n_band=len(lams), delta_ha_frame_A=d0, slope_frame_A_per_1000A=d1 * 1000,
               err_ha_frame_A=np.sqrt(cov[0, 0]) if np.isfinite(cov[0, 0]) else np.nan)
    return row


def night_solution(frames):
    """夜の全フレームの測定（measure_frame の行の DataFrame）から、夜で共通の δ(λ) と誤差を求める。"""
    lams, ds, es, ns, bs = [], [], [], [], []
    for b in BANDS:
        col = f'{b}_delta_A'
        if col not in frames:
            continue
        good = frames[col].notna() & ~frames.get(f'{b}_at_edge', pd.Series(False, index=frames.index)).fillna(True).astype(bool)
        d = frames.loc[good, col]
        if len(d) == 0:
            continue
        med = float(d.median())
        mad = 1.4826 * float(np.median(np.abs(d - med)))
        if len(d) < 3 or mad == 0:          # 枚数が少ないときはフレームの誤差から
            e = float(np.sqrt(np.nanmean(frames.loc[good, f'{b}_delta_err_A'] ** 2)) / np.sqrt(len(d)))
        else:
            e = 1.2533 * mad / np.sqrt(len(d))
        lams.append(LAM_C[b]); ds.append(med); es.append(e); ns.append(len(d)); bs.append(b)
    out = dict(n_frames=len(frames))
    for b, d, e in zip(bs, ds, es):
        out[f'{b}_median_A'] = d; out[f'{b}_median_err_A'] = e
    if len(lams) < 2:
        out.update(delta0_A=np.nan, delta1_A_per_1000A=np.nan, err_night_stat_A=np.nan, err_extrap_sys_A=np.nan)
        return out
    d0, d1, cov = line_through(lams, ds, es)
    stat = np.sqrt(cov[0, 0]) if np.isfinite(cov[0, 0]) else float(np.max(es))
    sys_ = np.nan
    if len(lams) >= 3:
        q = np.polyfit(np.array(lams) - HA, ds, 2)
        sys_ = abs(np.polyval(q, 0.0) - d0)
    fr = frames['delta_ha_frame_A'] - d0 if 'delta_ha_frame_A' in frames else pd.Series(dtype=float)
    fr = fr.dropna()
    out.update(delta0_A=d0, delta1_A_per_1000A=d1 * 1000, err_night_stat_A=stat, err_extrap_sys_A=sys_,
               v_at_ha_kms=C_KMS * d0 / HA,
               sigma_frame_A=float(1.4826 * np.median(np.abs(fr - fr.median()))) if len(fr) > 2 else np.nan,
               sigma_frame_expected_A=float(np.nanmedian(frames['err_ha_frame_A'])) if 'err_ha_frame_A' in frames else np.nan)
    return out


def trend_solution(frames, clip=4.0):
    """帯ごとの δ を時刻の 1 次式で当てて、各フレームの時刻での δ(Hα) と傾きを返す（mode 'trend'）。
    戻り値: DataFrame（frames と同じ行）: delta0_A, delta1_A_per_1000A, err_stat_A と、帯ごとの時間変化 [Å/h]"""
    t = pd.to_datetime(frames['t_mid_utc'])
    h = ((t - t.min()).dt.total_seconds() / 3600.0).values
    hc = h - h.mean()
    vals, info = {}, {}
    for b in BANDS:
        col = f'{b}_delta_A'
        if col not in frames:
            continue
        y = frames[col].values.astype(float); e = frames[f'{b}_delta_err_A'].values.astype(float)
        ok = np.isfinite(y) & np.isfinite(e) & (e > 0) & ~frames.get(f'{b}_at_edge', pd.Series(False, index=frames.index)).fillna(True).astype(bool).values
        if ok.sum() < 5:
            continue
        for it in range(5):
            p, cov = np.polyfit(hc[ok], y[ok], 1, w=1 / e[ok], cov='unscaled')
            r = (y - np.polyval(p, hc)) / e
            s2 = np.sum(r[ok] ** 2) / max(ok.sum() - 2, 1)            # 誤差が過小なら広げる
            new = ok & (np.abs(r) < clip * np.sqrt(max(s2, 1.0)))
            if (new == ok).all():
                break
            ok = new
        cov = cov * max(s2, 1.0)
        vals[b] = (np.polyval(p, hc), np.sqrt(cov[1, 1] + hc ** 2 * cov[0, 0]))
        info[f'{b}_slope_A_per_h'] = p[0]; info[f'{b}_slope_err_A_per_h'] = np.sqrt(cov[0, 0])
    rows = []
    for i in range(len(frames)):
        lams = [LAM_C[b] for b in vals]; ds = [vals[b][0][i] for b in vals]; es = [vals[b][1][i] for b in vals]
        d0, d1, cv = line_through(lams, ds, es)
        rows.append(dict(delta0_A=d0, delta1_A_per_1000A=d1 * 1000, err_stat_A=np.sqrt(cv[0, 0]) if np.isfinite(cv[0, 0]) else np.nan))
    out = pd.DataFrame(rows, index=frames.index)
    return out, info


JOIN_A = (5650.0, 5850.0)   # 青い側の補正 → 赤い側の直線へ移る範囲 [Å]（wavecal_atlas.JOIN_A と同じ）


def delta_split(lam_obs, d0, d1_per_A, d_blue):
    """'night_split' の δ(λ): 赤い側（≥ 5850 Å）は直線 δ₀ + δ₁(λ − Hα)、青い側（≤ 5650 Å）は一定値 d_blue、その間はなめらかにつなぐ。"""
    lam_obs = np.asarray(lam_obs, float)
    red = d0 + d1_per_A * (lam_obs - HA)
    u = np.clip((lam_obs - JOIN_A[0]) / (JOIN_A[1] - JOIN_A[0]), 0.0, 1.0); w = u * u * (3 - 2 * u)
    return (1 - w) * d_blue + w * red


def apply_split(lam_obs, d0, d1_per_A, d_blue):
    """λ_corr = λ − δ_split(λ)。5850 Å より赤い側は apply と同じ（Hα の補正は 'night' と同じ）。"""
    return np.asarray(lam_obs, float) - delta_split(lam_obs, d0, d1_per_A, d_blue)


def apply(lam_obs, d0, d1_per_A):
    """λ_corr = λ − δ(λ)。λ は観測者の系（太陽系重心補正の前）の波長。"""
    return lam_obs - (d0 + d1_per_A * (lam_obs - HA))



# ---------------------------------------------------------------- 'adaptive'（ver 8.4）
NOISE_MAX = 5.0       # [%] 1 回の当てはめに使うスペクトルの、帯の中の画素の雑音の上限
JITTER_R = 0.5        # 3 帯の δ の、隣り合うフレームの差の相関（3 組の平均）がこれ以上なら 1 枚ごとに引く
WINDOW_MIN = 30.0     # [分] δ を平均する窓の幅
JITTER_MIN_FRAMES = 10


def pixel_noise_pct(results):
    """帯の中の画素の雑音 [%]（1 枚）。隣り合うフレームの、連続光で割ったカウントの差 /√2 のロバストな標準偏差を、帯と組で中央値にする。
    フレームの順は時刻順にしておくこと。"""
    vals = []
    for b, (lo, hi) in BANDS.items():
        for r0, r1 in zip(results[:-1], results[1:]):
            m = (r0['lam_obs'] > lo) & (r0['lam_obs'] < hi)
            if m.sum() < 15 or len(r1['counts']) != len(r0['counts']):
                continue
            y0, y1 = r0['counts'][m].astype(float), r1['counts'][m].astype(float)
            if np.median(y0) <= 0 or np.median(y1) <= 0:
                vals.append(np.inf); continue
            d = (y1 / np.median(y1) - y0 / np.median(y0)) / np.sqrt(2)
            vals.append(1.4826 * np.median(np.abs(d - np.median(d))))
    return 100.0 * float(np.median(vals)) if vals else np.nan


def _pseudo_sol(r):
    """wave() の戻り値（画素 pix・波長 lam_obs・帯の中心での線の形 tell_shape）から、fit_band が使う sol の代わりを作る。
    lam_obs は赤い側（帯のある 6800 Å 以上）では comp の解そのもの。"""
    pix, lam = np.asarray(r['pix'], float), np.asarray(r['lam_obs'], float)
    o = np.argsort(lam)
    shapes = r['tell_shape']
    return {'pix2lam': lambda x: np.interp(x, pix, lam), 'lam2pix': lambda l: np.interp(l, lam[o], pix[o]),
            'basis': {'shape': lambda lc: shapes[min(shapes, key=lambda k: abs(float(k) - lc))]}}


def _offsets(rows, d0, d1):
    """帯の δ から、夜の直線 d0 + d1(λ − Hα) に対する Hα でのずれ o（3 帯の重み付き平均）とその誤差を返す。"""
    num, den = 0.0, 0.0
    for b in BANDS:
        d, e = rows.get(f'{b}_delta_A', np.nan), rows.get(f'{b}_delta_err_A', np.nan)
        if rows.get(f'{b}_at_edge', True) or not (np.isfinite(d) and np.isfinite(e) and e > 0):
            continue
        w = 1.0 / e ** 2
        num += w * (d - (d0 + d1 * (LAM_C[b] - HA))); den += w
    return (num / den, 1.0 / np.sqrt(den)) if den > 0 else (np.nan, np.nan)


def _jitter_r(rows):
    """3 帯の δ の、隣り合うフレームの差の相関（帯の組 3 つの平均）。"""
    D = pd.DataFrame({b: [r.get(f'{b}_delta_A', np.nan) for r in rows] for b in BANDS}).diff()
    rs = []
    for i, a in enumerate(BANDS):
        for b in list(BANDS)[i + 1:]:
            ok = D[a].notna() & D[b].notna()
            if ok.sum() >= JITTER_MIN_FRAMES:
                rs.append(np.corrcoef(D.loc[ok, a], D.loc[ok, b])[0, 1])
    return float(np.mean(rs)) if rs else np.nan


def adaptive_solution(results, window_min=WINDOW_MIN, noise_max=NOISE_MAX, jitter_r=JITTER_R):
    """1 天体の全フレームの wave() の戻り値（時刻順）から、フレームごとに掛ける δ₀, δ₁ を決める（mode 'adaptive'）。
    戻り値: (DataFrame（results と同じ順）, dict（天体の判定の記録）)"""
    t = pd.to_datetime([r['row']['t_mid_utc'] for r in results])
    tmin = np.asarray((t - t.min()).total_seconds() / 60.0)
    info = dict(adaptive_noise_pct=pixel_noise_pct(results) if len(results) >= 2 else np.nan)
    noise = info['adaptive_noise_pct']
    n_stack = 1 if not np.isfinite(noise) or noise <= noise_max else int(np.ceil((noise / noise_max) ** 2))
    n_stack = min(n_stack, len(results))
    info['adaptive_n_stack'] = n_stack
    # 1 回の当てはめの単位（1 枚、または時間で隣り合う n_stack 枚を足したもの）
    if n_stack == 1:
        units = [dict(idx=[i], row=r['row']) for i, r in enumerate(results)]
    else:
        units = []
        for g0 in range(0, len(results), n_stack):
            idx = list(range(g0, min(g0 + n_stack, len(results))))
            if len(idx) < max(2, n_stack // 2) and units:          # 端数が少なければ前のグループに足す
                units[-1]['idx'] += idx; idx = units[-1]['idx']; units.pop()
            ref = results[idx[len(idx) // 2]]
            if any(len(results[j]['counts']) != len(ref['counts']) for j in idx):
                continue
            tot = np.sum([results[j]['counts'] for j in idx], axis=0)
            try:
                row = measure_frame(_pseudo_sol(ref), pd.Series(tot, index=ref['pix']))
            except Exception:
                row = {}
            units.append(dict(idx=idx, row=row))
    rows = [u['row'] for u in units]
    tu = np.array([tmin[u['idx']].mean() for u in units])
    ns = night_solution(pd.DataFrame(rows)) if rows else {}
    d0n, d1n = ns.get('delta0_A', np.nan), ns.get('delta1_A_per_1000A', np.nan) / 1000.0
    info.update(adaptive_delta0_night_A=d0n, adaptive_delta1_A_per_1000A=d1n * 1000)
    out = pd.DataFrame(index=range(len(results)), columns=['adaptive_branch', 'delta0_A', 'delta1_A_per_1000A', 'err_A', 'n_in_window'], dtype=object)
    if not np.isfinite(d0n):
        out['adaptive_branch'] = 'none'; info['adaptive_branch'] = 'none'
        return out, info
    o = np.array([_offsets(r, d0n, d1n) for r in rows])           # (nunit, 2): ずれ と 当てはめの誤差
    ok = np.isfinite(o[:, 0])
    # δ の実測のばらつき（1 単位あたり）: 隣り合う差 /√2 のロバストな標準偏差（夜の中のゆっくりした変化はほぼ打ち消される）
    dd = np.diff(o[ok, 0]) / np.sqrt(2)
    s1 = 1.4826 * float(np.median(np.abs(dd - np.median(dd)))) if len(dd) >= 3 else float(np.nanmedian(o[:, 1]))
    info['adaptive_sigma_unit_A'] = s1
    jr = _jitter_r(rows) if n_stack == 1 and len(rows) >= JITTER_MIN_FRAMES + 1 else np.nan
    info['adaptive_jitter_r'] = jr
    branch = 'frame' if np.isfinite(jr) and jr >= jitter_r else ('stack' if n_stack > 1 else 'window')
    info['adaptive_branch'] = branch
    for k, u in enumerate(units):
        if branch == 'frame':
            if ok[k]:
                off, n, err = o[k, 0], 1, o[k, 1]
            else:                                                     # 測れなかったフレームは窓の平均で
                m = ok & (np.abs(tu - tu[k]) <= window_min / 2)
                off, n = (float(np.mean(o[m, 0])), int(m.sum())) if m.any() else (0.0, 0)
                err = s1 / np.sqrt(n) if n else np.nan
        else:
            m = ok & (np.abs(tu - tu[k]) <= window_min / 2)
            if m.sum() >= 3:                                          # 4σ を外れる単位は除いて平均
                v = o[m, 0]; med = np.median(v)
                keep = np.abs(v - med) <= 4 * max(s1, 1e-6)
                off, n = float(np.mean(v[keep])), int(keep.sum())
            elif m.any():
                off, n = float(np.mean(o[m, 0])), int(m.sum())
            else:
                off, n = 0.0, 0
            err = s1 / np.sqrt(n) if n else np.nan
        for i in u['idx']:
            out.loc[i] = [branch, d0n + off, d1n * 1000, err, n]
    return out, info
