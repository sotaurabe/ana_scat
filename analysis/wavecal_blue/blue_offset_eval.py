"""青い側（Hβ・Hγ・Hδ）に掛けるずれの補正 δ_青 の候補を、高温の標準星の Balmer 線で比べる。
    python blue_offset_eval.py  →  blue_offset_eval.csv（夜・線・候補ごとの速度の差）

考え方: 1 つの星の Balmer 線は同じ視線速度を持つ。Hα は旧方式（3 帯の直線 δ(λ) = δ₀ + δ₁(λ − Hα)）で補正した速度 v_Hα を基準にし、
青い線の補正後の速度 v_線 との差 Δv = v_線 − v_Hα が 0 に近い候補ほど良い。文献の視線速度は使わない。
波長解は wavecal_atlas.fit_comp_joined（青い側の comp の線を使った解）。太陽系重心補正は全線に同じ割合で効くので省く。
候補:
  none    … δ_青 = 0（comp だけ）
  O2A     … δ_青 = O2 A の夜の中央値（傾きなし）
  line_Ha … δ_青 = 旧方式の直線の Hα での値 δ₀（傾きなし）
  line    … δ_青 = 旧方式の直線をそのまま外挿 δ₀ + δ₁(λ − Hα)
"""
import sys, glob
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa, telluric_corr as tc
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
C = 299792.458
BAL = {'Hδ': 4101.73, 'Hγ': 4340.47, 'Hβ': 4861.33, 'Hα': 6562.80}   # 空気中の静止波長 [Å]
STD = {'20231028': ('standard_median_10s', '2 Ori'), '20231222': ('standard_median_10s', '2 Ori'), '20230903': ('standard_median_60s', '58 Aql')}
g = lambda x, a, m, s, c0, c1: c0 + c1 * (x - m) + a * np.exp(-0.5 * ((x - m) / s) ** 2)


def center(lam, y, w, half=45, scan=20):
    """吸収線の中心（ガウシアン + 1 次の連続光）。中心の初期値を ±scan Å で振り、いちばん深い当てはめを採る。"""
    best = None
    for c0 in np.arange(w - scan, w + scan + 0.1, 5):
        m = np.abs(lam - c0) < half
        try:
            q, cv = curve_fit(g, lam[m], y[m], p0=[-np.ptp(y[m]) * 0.3, c0, 8, np.median(y[m]), 0], maxfev=5000)
            if q[0] < 0 and 2 < q[2] < 30 and abs(q[1] - c0) < 15 and (best is None or q[0] < best[0][0]):
                best = (q, np.sqrt(cv[1, 1]))
        except Exception:
            pass
    return (best[0][1], best[1]) if best else (np.nan, np.nan)


rows = []
for n, (pre, star) in STD.items():
    base = f'{DB}/{n}/{pre}'
    sr = pd.read_csv(base + '_1dim_comp.csv', index_col=0).Counts
    sp = pd.read_csv(base + '_1dim.csv', index_col=0).iloc[:, 0]
    J = wa.fit_comp_joined(sr)
    lam = J['pix2lam'](sp.index.values.astype(float))
    T = pd.read_csv(f'{DB}/{n}/telluric_frames.csv'); t = T[T.Name_1dim == pre + '_1dim.csv']
    ns = tc.night_solution(t)
    d0, d1 = ns['delta0_A'], ns['delta1_A_per_1000A'] / 1000
    dA = ns.get('O2_A_median_A', np.nan)
    obs = {k: center(lam, sp.values, w) for k, w in BAL.items()}
    v_ha = C * (obs['Hα'][0] - (d0) - BAL['Hα']) / BAL['Hα']      # Hα は旧方式（直線の Hα での値）
    cand = {'none': lambda w: 0.0, 'O2A': lambda w: dA, 'line_Ha': lambda w: d0, 'line': lambda w: d0 + d1 * (w - tc.HA)}
    for k, w in BAL.items():
        if k == 'Hα':
            continue
        for cn, f in cand.items():
            v = C * (obs[k][0] - f(w) - w) / w
            rows.append(dict(night=n, star=star, line=k, cand=cn, dv_kms=v - v_ha, err_kms=C * obs[k][1] / w,
                             v_Ha_kms=v_ha, delta_blue_A=f(w), O2A_A=dA, delta0_A=d0, delta1_A_per_1000A=d1 * 1000, blue_ok=J['blue_ok']))
R = pd.DataFrame(rows); R.to_csv('blue_offset_eval.csv', index=False)
print(R.pivot_table(index=['night', 'line'], columns='cand', values='dv_kms').round(0).to_string())
print('候補ごとの |Δv| の中央値 [km/s]:'); print(R.groupby('cand').dv_kms.apply(lambda s: s.abs().median()).round(0).to_string())
print('夜ごとの Δv の平均 [km/s]:'); print(R.pivot_table(index='night', columns='cand', values='dv_kms').round(0).to_string())
