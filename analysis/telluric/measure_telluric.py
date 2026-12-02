"""天体フレームの大気吸収帯で、波長のずれ δ（較正後の波長 − 正しい波長）を試しに測る。

    python measure_telluric.py [night]      （既定 20230723）

手順（フレームごと）
  1. そのフレームの comp（星と同じ行で切り出した 1 次元 comp）を wavecal_atlas で較正 → pix2lam, 線の形 shape(λ)
  2. 大気の透過率（O2 と H2O）をそれぞれ a1, a2 乗し、comp で得た線の形で画素に積分してモデルを作る
         F(x_j) = C(x_j) · ∫ T_O2(λ)^a1 T_H2O(λ)^a2 · P(x_j | λ + δ) dλ / ∫ P(x_j | λ + δ) dλ
     P(x | λ) は「波長 λ の線が画素 x に落とすカウント」（comp で決めた形そのもの）。
     δ > 0 なら、較正後の波長が正しい波長より赤い側にずれている。
  3. δ, a1, a2 は格子で探し、連続光 C（画素の 2 次式）は各点で線形に解く。外れ値（宇宙線など）は 4σ で除く。
     δ の誤差は χ²(δ) の放物線から（残差で規格化した Δχ² = 1）。
"""
import os, sys, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from anapy_commands import wavecal_atlas as wa

NIGHT = sys.argv[1] if len(sys.argv) > 1 else '20230723'
DATA = os.path.join(ROOT, 'sample_data', NIGHT)
OUT = os.path.join(HERE, 'out'); os.makedirs(OUT, exist_ok=True)
C_KMS = 299792.458

# 帯: (名前, フィット範囲 [Å])。範囲は帯の両側に連続光を含める
BANDS = {'O2_gamma': (6240.0, 6340.0), 'O2_B': (6820.0, 6960.0), 'H2O_7200': (7120.0, 7380.0), 'O2_A': (7540.0, 7740.0)}
BIN_A = 0.05      # 透過率を a 乗したあとに平均する刻み [Å]

# 透過率モデル: 環境変数 TELLURIC_MODEL で選ぶ
#   skycalc     : ESO SkyCalc（Paranal, O2+H2O をまとめた 1 本。深さの倍率は 1 つ）
#   lbl_scat    : HITRAN から SCAT の気圧で計算（model/make_lbl.py）。O2 と H2O の深さを別々に当てる
#   lbl_paranal : 同じ計算を Paranal の気圧で（SkyCalc との比較・気圧の影響の確認用）
MODEL = os.environ.get('TELLURIC_MODEL', 'skycalc')
if MODEL == 'skycalc':
    tr = pd.read_csv(os.path.join(HERE, 'model', 'skycalc_trans_air1.00_pwv10.0.csv'))
    TRANS = {b: (tr['lambda_air_A'].values, np.clip(tr['trans'].values, 1e-6, 1), np.ones(len(tr))) for b in BANDS}
else:
    tr = pd.read_csv(os.path.join(HERE, 'model', f'lbl_trans_{MODEL[4:]}.csv'))
    TRANS = {b: (g['lambda_air_A'].values, np.clip(g['t_O2'].values, 1e-6, 1), np.clip(g['t_H2O'].values, 1e-6, 1))
             for b, g in tr.groupby('band')}
A_GRID = np.geomspace(0.3, 8.0, 14)
SUFFIX = '' if MODEL == 'skycalc' else '_' + MODEL


def band_model_factory(sol, x, band, lo, hi, wscale=1.0):
    """画素 x（フィット範囲）でのモデル。tb(a1, a2) で O2^a1·H2O^a2 を粗い刻みに平均し、model(delta, tb) で画素に積分する。"""
    TL, T1, T2 = TRANS[band]
    m = (TL > lo - 40) & (TL < hi + 40)
    lam_f, t1, t2 = TL[m], T1[m], T2[m]
    nb = max(int(round(BIN_A / np.median(np.abs(np.diff(lam_f))))), 1)
    n = len(lam_f) // nb * nb
    lam_b = lam_f[:n].reshape(-1, nb).mean(1)
    W, sL, sR, f, sw = sol['basis']['shape'](0.5 * (lo + hi))
    W = W * wscale                                   # 星はスリットを一部しか照らさないので、comp より細い可能性がある
    pk = wa.peak_of(W, sL, sR, f, sw)
    l1, l2 = np.log(t1[:n]), np.log(t2[:n])
    has1, has2 = (1 - t1).sum() > 1e-3 * len(t1), (1 - t2).sum() > 1e-3 * len(t2)

    def tb(a1, a2):
        return np.exp(a1 * l1 + a2 * l2).reshape(-1, nb).mean(1)

    def kernel(delta):
        p = sol['lam2pix'](lam_b + delta)               # 正しい波長 λ の光が落ちる画素
        K = wa.profile(x[:, None], p[None, :], W, sL, sR, f, sw) / pk
        return K / K.sum(1, keepdims=True)
    return tb, kernel, has1, has2


def fit_band(sol, spec, band, lo, hi, wscale=1.0, d_grid=np.arange(-6.0, 6.01, 0.2), clip=4.0):
    """δ と深さの倍率 a1（O2）, a2（H2O）は格子で探し、連続光（画素の 2 次式）は各点で線形に解く。外れ値は clip σ で除く。"""
    lam = sol['pix2lam'](spec.index.values.astype(float))
    m = (lam > lo) & (lam < hi)
    x = spec.index.values[m].astype(float); y = spec.values[m].astype(float)
    if len(x) < 15 or np.median(y) <= 0:
        return None
    tbf, kernel, has1, has2 = band_model_factory(sol, x, band, lo, hi, wscale)
    g1 = A_GRID if has1 else [1.0]
    g2 = (A_GRID if has1 is False else np.geomspace(0.3, 8.0, 8)) if has2 else [1.0]
    combos = [(a1, a2) for a1 in g1 for a2 in g2]
    TB = np.array([tbf(a1, a2) for a1, a2 in combos]).T           # (nbin, ncombo)
    Ks = [kernel(d) for d in d_grid]
    u = (x - x.mean()) / (x.max() - x.min())
    ok = np.ones(len(x), bool)

    def solve(M, ok):
        A = np.vstack([M, M * u, M * u ** 2]).T
        c, *_ = np.linalg.lstsq(A[ok], y[ok], rcond=None)
        f = A @ c
        return np.sum((y - f)[ok] ** 2), f

    for it in range(4):
        prof = []
        for K in Ks:
            MM = K @ TB
            vals = [solve(MM[:, j], ok)[0] for j in range(MM.shape[1])]
            j = int(np.argmin(vals)); prof.append((vals[j], j))
        k = int(np.argmin([q[0] for q in prof])); j = prof[k][1]
        _, fit = solve((Ks[k] @ TB[:, j]), ok)
        r = y - fit
        sig = 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok])))
        new_ok = np.abs(r) < clip * sig
        if (new_ok == ok).all():
            break
        ok = new_ok
    c2 = np.array([q[0] for q in prof])
    k = int(np.argmin(c2)); dof = max(ok.sum() - 6, 1); s2 = c2[k] / dof
    if 0 < k < len(d_grid) - 1:
        h = d_grid[1] - d_grid[0]
        A2 = (c2[k - 1] - 2 * c2[k] + c2[k + 1]) / h ** 2
        d_best = d_grid[k] + 0.5 * h * (c2[k - 1] - c2[k + 1]) / (c2[k - 1] - 2 * c2[k] + c2[k + 1])
        err = np.sqrt(2 * s2 / A2) if A2 > 0 else np.nan
    else:
        d_best, err = d_grid[k], np.nan
    a1, a2 = combos[prof[k][1]]
    return dict(delta_A=d_best, delta_err_A=err, depth_a=a1, depth_h2o=a2,
                rel_rms=np.sqrt(s2) / np.median(y), n_clip=int((~ok).sum()),
                lam=lam[m], y=y, fit=fit, used=ok, at_edge=not (0 < k < len(d_grid) - 1))


def main():
    info = pd.read_csv(os.path.join(DATA, 'df_info.csv'), index_col=0)
    ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull() & info['Name_1dim_comp'].notnull()].copy()
    ob = ob[[os.path.exists(os.path.join(DATA, f)) for f in ob['Name_1dim']]]
    ob['t'] = pd.to_datetime(ob['OBS-START_UTtime']) + pd.to_timedelta(ob['EXP-Time(sec)'] / 2, unit='s')
    ob = ob.sort_values('t')
    rows, prev, examples = [], None, {}
    for i, o in enumerate(ob.itertuples()):
        comp = pd.read_csv(os.path.join(DATA, o.Name_1dim_comp), index_col=0).iloc[:, 0]
        spec = pd.read_csv(os.path.join(DATA, o.Name_1dim), index_col=0).iloc[:, 0]
        sol = wa.fit_comp(comp, prev=prev); prev = sol
        row = dict(frame=o.First_name, star=o.Star_name, t=o.t, fwhm_comp_A=sol['qc']['fwhm_A_ha'])
        for b, (lo, hi) in BANDS.items():
            r = fit_band(sol, spec, b, lo, hi)
            if r is None:
                continue
            for k in ['delta_A', 'delta_err_A', 'depth_a', 'depth_h2o', 'rel_rms', 'n_clip', 'at_edge']:
                row[f'{b}_{k}'] = r[k]
            if i == len(ob) // 2:
                examples[b] = pd.DataFrame({'lambda_A': r['lam'], 'counts': r['y'], 'model': r['fit'], 'used': r['used']})
        rows.append(row)
        print(i, o.First_name, {k: round(v, 3) for k, v in row.items() if k.endswith('delta_A')}, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, f'telluric_delta_{NIGHT}{SUFFIX}.csv'), index=False)
    for b, e in examples.items():
        e.to_csv(os.path.join(OUT, f'telluric_example_fit_{NIGHT}{SUFFIX}_{b}.csv'), index=False)
    cols = [c for c in df.columns if c.endswith('delta_A') or c.endswith('delta_err_A') or c.endswith('depth_a') or c.endswith('rel_rms')]
    print(df[cols].describe().round(3).to_string())


if __name__ == '__main__':
    main()
