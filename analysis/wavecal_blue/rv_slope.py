"""星の光球吸収線で測った「波長の目盛りの傾き」が、大気吸収帯の O2 B − O2 A（B−A）と星ごとに連動するかを見る。
    python rv_slope.py [1 天体あたりの枚数] [並列数]  →  rv_slope_frames.csv, rv_slope_stars.csv

測り方は analysis/telluric/rv_check.py の region_rv（PHOENIX 4600 K の合成スペクトルとの比較）をそのまま使う。
領域 R1–R5（5930–7560 Å, 大気の強い吸収帯と Hα を避けた範囲）の速度 v_raw を、波長のずれ δ_ph = v_raw · λ_c / c に直し、
δ_ph を λ_c の 1 次式で当てた傾きを δ₁(光球) [Å/1000 Å] とする。
星の本当の速度 v_true も δ_ph に v_true λ/c として入るが、その傾きは v_true/c·1000 Å（v = 50 km/s で 0.17 Å/1000 Å）と小さい。
合成スペクトルと実際の星の違いによる領域ごとの偏りは、同じ K 型星どうしならほぼ共通なので、星どうしの差を見る。"""
import os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/telluric')
import rv_check as rc                                        # noqa: E402
from anapy_commands import wavecal_atlas as wa               # noqa: E402
NPER = int(sys.argv[1]) if len(sys.argv) > 1 else 20   # rv_check は import 時に sys.argv[1] を夜の名前として読むが、ここでは使わない
NJ = int(sys.argv[2]) if len(sys.argv) > 2 else 8
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
NIGHTS = ['20231028', '20231222', '20230903']
LC = {k: 0.5 * (lo + hi) for k, (lo, hi) in rc.REGIONS.items()}


def one(args):
    night, name, star = args
    base = os.path.join(DB, night, name.replace('_1dim.csv', ''))
    sol = wa.fit_comp(pd.read_csv(base + '_1dim_comp.csv', index_col=0).Counts)
    spec = pd.read_csv(base + '_1dim.csv', index_col=0).iloc[:, 0]
    r = dict(night=night, Name_1dim=name, Star_name=star)
    for k, (lo, hi) in rc.REGIONS.items():
        v, e = rc.region_rv(sol, spec, lo, hi)
        r[f'{k}_v'] = v; r[f'{k}_err'] = e
    return r


def slope(row):
    lam = np.array([LC[k] for k in rc.REGIONS]); v = np.array([row[f'{k}_v'] for k in rc.REGIONS])
    ok = np.isfinite(v)
    if ok.sum() < 4:
        return np.nan
    d = v[ok] * lam[ok] / rc.C_KMS
    return np.polyfit(lam[ok] - 6562.8, d, 1)[0] * 1000


if __name__ == '__main__':
    jobs = []
    for n in NIGHTS:
        T = pd.read_csv(f'{DB}/{n}/telluric_frames.csv')
        for s, g in T.groupby('Star_name'):
            g = g.iloc[np.linspace(0, len(g) - 1, min(NPER, len(g))).astype(int)]
            jobs += [(n, nm, s) for nm in g.Name_1dim]
    with Pool(NJ) as p:
        F = pd.DataFrame(p.map(one, jobs))
    F['slope_ph_A_per_1000A'] = F.apply(slope, axis=1)
    F.to_csv('rv_slope_frames.csv', index=False)
    rows = []
    for (n, s), g in F.groupby(['night', 'Star_name']):
        T = pd.read_csv(f'{DB}/{n}/telluric_frames.csv'); t = T[T.Star_name == s]
        sl = g.slope_ph_A_per_1000A.dropna()
        rows.append(dict(night=n, star=s, n=len(sl), slope_ph=sl.median(),
                         slope_ph_err=1.25 * sl.std() / np.sqrt(len(sl)) if len(sl) > 1 else np.nan,
                         BmA=(t.O2_B_delta_A - t.O2_A_delta_A).median(),
                         slope_tell=-(t.O2_B_delta_A - t.O2_A_delta_A).median() / (7640 - 6890) * 1000,
                         **{f'{k}_v': g[f'{k}_v'].median() for k in rc.REGIONS}))
    S = pd.DataFrame(rows); S.to_csv('rv_slope_stars.csv', index=False)
    print(S.round(2).to_string())
