"""今の波長解（5750–7800 Å の比較光の線で決め、青い側は外挿）の青い側の精度を調べる。  python sky_hg.py
(1) 外挿の安定性: 1 夜の中の比較光 8 枚でそれぞれ波長解を作り、同じピクセルが何 Å になるかのばらつき
(2) 絶対的なずれ: 夜の空（Sky_mean）を全フレームで積み重ね、Hg I 4358.328 / 5460.735 Å（街明かり）の位置をピクセルで測り、
    各波長解で波長にして静止波長との差 δ を出す
    静止波長（空気中）は NIST ASD の値として広く使われるもの（一次の表で再確認していない）
出力: stability.csv, sky_hg.csv"""
import glob, sys
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
HG = {'Hg 4358': 4358.328, 'Hg 5461': 5460.735}
REF = {'Hγ': 4340.47, 'Hβ': 4861.33, 'Hg 5461': 5460.735, 'Hα': 6562.80}
g = lambda x, a, m, s, c0, c1: a * np.exp(-0.5 * ((x - m) / s) ** 2) + c0 + c1 * (x - m)
PIX = np.arange(500, 2749, dtype=float)
st_rows, hg_rows = [], []
for night in ['20231028', '20231222']:
    comps = sorted(glob.glob(f'{DB}/{night}/*_1dim_comp.csv'))
    L = []
    for f in comps[:: max(1, len(comps) // 8)][:8]:
        L.append(wa.fit_comp(pd.read_csv(f, index_col=0).Counts)['pix2lam'](PIX))
    L = np.array(L); med = np.median(L, axis=0)
    for k, w in REF.items():
        p = np.interp(w, med, PIX)                       # 中央の解でその波長になるピクセル
        v = np.array([np.interp(p, PIX, l) for l in L]) - w
        st_rows.append(dict(night=night, line=k, lam=w, n=len(L), spread_std_A=v.std(ddof=1), spread_range_A=np.ptp(v)))
    # 空を積み重ねる（ピクセル空間）
    S = np.median([pd.read_csv(f, index_col='pix').Sky_mean.reindex(PIX.astype(int)).values
                   for f in glob.glob(f'{DB}/{night}/*_1dim_sky.csv')], axis=0)
    for k, w in HG.items():
        p0 = np.interp(w, med, PIX); m = np.abs(PIX - p0) < 12
        x, y = PIX[m], S[m]
        try:
            q, cv = curve_fit(g, x, y, p0=[y.max() - np.median(y), x[np.argmax(y)], 2, np.median(y), 0])
            d = np.array([np.interp(q[1], PIX, l) for l in L]) - w
            hg_rows.append(dict(night=night, line=k, lab_A=w, pix=q[1], pix_err=np.sqrt(cv[1, 1]), amp=q[0],
                                delta_med_A=np.median(d), delta_min_A=d.min(), delta_max_A=d.max(),
                                delta_kms=np.median(d) / w * 299792.458))
        except Exception as e:
            print(night, k, 'fit failed', e)
    print(night, 'done', flush=True)
pd.DataFrame(st_rows).to_csv('stability.csv', index=False)
pd.DataFrame(hg_rows).to_csv('sky_hg.csv', index=False)
print(pd.DataFrame(st_rows).round(2).to_string()); print(pd.DataFrame(hg_rows).round(2).to_string())
