"""夜で積み重ねた比較光の青い側（3850–5700 Å）の線を NIST の Ar I に対応づけ、今の解 λ0 への補正の当たりを付ける。  python identify.py
補正 Δλ(λ0) = b t + c t² + d t³（t = (λ0 − 5750)/1000。5750 Å で 0 = 赤い側の解につながる）を格子で探し、
NIST Ar I から作った合成スペクトル（FWHM 11 Å, 振幅 ∝ √強度）と観測（連続成分を引いたもの）の相関が最大のものを採る。
出力: identify_<夜>.csv（上位の補正と相関）"""
import sys
import numpy as np, pandas as pd
from scipy.ndimage import minimum_filter1d, uniform_filter1d
NL = pd.read_csv('/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/data/nist_ArI_ArII_NeI_HgI_3600_5800.csv')
NL['wl'] = NL.obs_wl_air_A.fillna(NL.ritz_wl_air_A)
FW = 11.0 / 2.3548
grid = np.arange(3500, 6000, 0.1); sg = np.zeros_like(grid)
t_ = NL[(NL.element == 'Ar I') & NL.rel_int.notna()]
for wl, a in zip(t_.wl, np.sqrt(t_.rel_int / t_.rel_int.max())):
    sg += a * np.exp(-0.5 * ((grid - wl) / FW) ** 2)
for night in sys.argv[1:] or ['20231028', '20231222']:
    pix, lam0, C, _ = np.load(f'stack_{night}.npy').T
    y = C - uniform_filter1d(minimum_filter1d(C, 25), 25)
    m = (lam0 > 3850) & (lam0 < 4700)                 # Ar I の強い線がある範囲
    yo = y[m] - y[m].mean(); yo /= np.linalg.norm(yo)
    t = (lam0[m] - 5750) / 1000
    out = []
    for d in np.arange(-40, 40.1, 4):
        for c in np.arange(-60, 60.1, 3):
            for b in np.arange(-80, 20.1, 1):
                s = np.interp(lam0[m] + b * t + c * t ** 2 + d * t ** 3, grid, sg); s -= s.mean()
                out.append((b, c, d, float(s @ yo / np.linalg.norm(s))))
    o = pd.DataFrame(out, columns=['b', 'c', 'd', 'r']).sort_values('r', ascending=False)
    o.to_csv(f'identify_{night}.csv', index=False)
    b, c, d = o.iloc[0][['b', 'c', 'd']]
    corr = lambda w: b * (w - 5750) / 1000 + c * ((w - 5750) / 1000) ** 2 + d * ((w - 5750) / 1000) ** 3
    print(night, 'r =', round(o.r.iloc[0], 3), ' 次点 r =', round(o.r.iloc[50], 3))
    print('   λ0 での補正: ' + ', '.join(f'{w}: {corr(w):+.1f}' for w in [3900, 4048, 4302, 4600, 4846, 5400]))
