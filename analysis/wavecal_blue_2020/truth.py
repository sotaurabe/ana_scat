"""夜ごとに、標準星の Balmer 線（Hβ・Hγ・Hδ・Hε・H8）の並びから、赤い解に対する青い側の本当の補正 (b, c, d) を求める。
補正 Δλ = b t + c t² + d t³（t = (λ0 − 5750)/1000、λ0 は赤い解の波長）。比較光は使わない（答え合わせ用に独立）。→ truth.csv"""
import os, sys, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[k] = '1'
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', '..', 'script'))
from anapy_commands import wavecal_atlas as wa
from scipy.ndimage import maximum_filter1d, uniform_filter1d
Z = np.load(os.path.join(H, 'std_all.npz')); pix = Z['pix'].astype(float)
BAL = np.array([4861.33, 4340.47, 4101.74, 3970.07, 3889.05])
G = np.array([(b, c, d) for d in range(-40, 41, 8) for c in range(-60, 61, 4) for b in np.arange(-110, 31, 2.)])
T0 = lambda w: (w - 5750) / 1000

def one(i):
    try:
        import warnings; warnings.simplefilter('ignore')
        red = wa.fit_comp(pd.Series(Z['comp'][i].astype(float), index=Z['pix']))
    except Exception as e:
        return dict(night=Z['night'][i], err=str(e)[:60])
    lam0 = red['pix2lam'](pix); s = Z['std'][i].astype(float); s = np.where(s > 0, s, np.nan)
    y = np.log(pd.Series(s).interpolate().bfill().values); m = (lam0 > 3600) & (lam0 < 5100)
    w, yy = lam0[m], y[m]; cont = uniform_filter1d(maximum_filter1d(uniform_filter1d(yy, 3), 41), 41); dip = np.clip(cont - yy, 0, None); dip = uniform_filter1d(dip, 3)
    # 補正した目盛りで Balmer 線の位置にあたる λ0 を、逆に引いて谷の深さを足す（Δ は緩やかなので λ0 = λ − Δ(λ−Δ(λ))）
    B = BAL[None, :]; D = lambda x: G[:, :1] * T0(x) + G[:, 1:2] * T0(x) ** 2 + G[:, 2:] * T0(x) ** 3
    x = B - D(B)
    for _ in range(4): x = B - D(x)
    v = np.interp(x, w, dip, left=0, right=0); mid = (x[:, 1:] + x[:, :-1]) / 2; score = np.sum(np.sqrt(v), 1) - np.sum(np.sqrt(np.interp(mid, w, dip, left=0, right=0)), 1) 
    ok = np.all(np.diff(x, axis=1) < -30, 1); score[~ok] = -9; j = int(np.argmax(score)); xb = x[j].copy()
    for k in range(5):           # 谷の底へ寄せる
        q = np.abs(w - xb[k]) < 18
        if q.sum() > 5: xb[k] = np.sum(w[q] * dip[q] ** 3) / np.sum(dip[q] ** 3)
    pb = np.interp(xb, lam0[np.argsort(lam0)], pix[np.argsort(lam0)])
    r = dict(night=str(Z['night'][i]), fwhm=red['qc']['fwhm_A_ha'], disp=red['qc']['disp_A_ha'], pix_ha=red['qc']['pix_ha'], score=score[j], b=G[j, 0], c=G[j, 1], d=G[j, 2])
    for k, n in enumerate(['Hb', 'Hg', 'Hd', 'He', 'H8']): r['p' + n] = pb[k]; r['D' + n] = BAL[k] - xb[k]
    return r

if __name__ == '__main__':
    with ProcessPoolExecutor(10) as ex: D = pd.DataFrame(ex.map(one, range(len(Z['night'])), chunksize=8))
    D.to_csv(os.path.join(H, 'truth.csv'), index=False)
    D['y'] = D.night.astype(str).str[:4]; D['h'] = np.where(D.fwhm > 14, '広', '細')
    print(D.groupby(['y', 'h'])[['fwhm', 'score', 'DHb', 'DHg', 'DHd', 'DHe', 'pHb', 'pHg', 'pHd', 'pix_ha']].median().round(1).to_string()); print(D.isna().any(axis=1).sum())
    print(D.groupby(['y', 'h'])[['DHb', 'DHg', 'DHd']].agg(lambda x: 1.4826*np.median(abs(x-x.median()))).round(1).to_string())
