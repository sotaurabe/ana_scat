"""空に写る街明かりの水銀線（Hg I 4358.34・5460.75 Å, NIST ASD）で、青い側の目盛りを独立に確かめる。
python sky_hg.py <ver の出力の親> <夜,...> <ver,...>  天体フレームの空（*_1dim_sky.csv）を星ごとに積み重ね、波長解（太陽系重心補正の前）で線の位置を測る。"""
import glob, os, sys, numpy as np, pandas as pd, warnings
from scipy.optimize import curve_fit
warnings.simplefilter('ignore')
sys.path.insert(0, os.path.expanduser('~/Desktop/lab/scat_archive'))
from scat_archive.qc_bench import _pix2lam
root, NN, VV = sys.argv[1], sys.argv[2].split(','), sys.argv[3].split(','); R = []
g = lambda x, a, m, s, c, d: c + d * (x - m) + a * np.exp(-.5 * ((x - m) / s) ** 2)
for n in NN:
    for v in VV:
        d = f'{root}/{v}/{n}'; q = os.path.join(d, 'barycorr.csv')
        if not os.path.exists(d + '/df_info.csv'): continue
        i = pd.read_csv(d + '/df_info.csv', index_col=0); b = pd.read_csv(q).set_index('Name_1dim').v_corr_kms
        i = i[(i.Star_type == 'Object') & i.Name_wave.notna()]; grid = np.arange(3900, 5700, 1.0); S = []
        for f1, fw in zip(i.Name_1dim, i.Name_wave):
            try:
                p = _pix2lam(d, fw[:-9]) / (1 + b[f1] / 299792.458); s = pd.read_csv(f'{d}/{f1[:-4]}_sky.csv', index_col=0).Sky_median.reindex(p.index)
                S.append(np.interp(grid, p.values, s.values / np.nanmedian(s.values)))
            except Exception: pass
        if not S: continue
        y = np.median(S, axis=0); r = dict(night=n, ver=v, n=len(S))
        for w in (4358.34, 5460.75):
            best = None
            for c0 in np.arange(w - 45, w + 46, 5):
                m = abs(grid - c0) < 40
                try: o, cv = curve_fit(g, grid[m], y[m], p0=[np.ptp(y[m]), c0, 6, np.median(y[m]), 0])
                except Exception: continue
                sn = o[0] / np.std(y[m] - g(grid[m], *o))
                if o[0] > 0 and 3 < abs(o[2]) < 12 and abs(o[1] - c0) < 15 and (best is None or o[0] > best[1]): best = (o[1] - w, o[0], sn, np.sqrt(cv[1, 1]))
            if best: r[f'd{w:.0f}'], r[f'sn{w:.0f}'], r[f'e{w:.0f}'] = best[0], best[2], best[3]
        R.append(r)
D = pd.DataFrame(R); print(D.round(2).to_string()); D.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sky_hg.csv'), index=False)
