"""「Hα からの画素の距離 → 波長」の共通の曲線を作り、夜ごとの Balmer 線の位置をどれだけ当てられるかを調べる。
u = (p − p_Hα)/s。s はその夜の赤い側の縮尺（赤い解での 5852 Å と 7245 Å の間の画素数 ÷ 全夜の中央値）。答え合わせは標準星だけ（truth.csv）。"""
import os, sys, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[k] = '1'
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', '..', 'script'))
from anapy_commands import wavecal_atlas as wa
Z = np.load(os.path.join(H, 'std_all.npz')); R = [5852.49, 5944.83, 6143.06, 6402.25, 6562.79, 6678.28, 7032.41, 7245.17]
def red(i):
    try: r = wa.fit_comp(pd.Series(Z['comp'][i].astype(float), index=Z['pix'])); return [str(Z['night'][i]), *map(float, r['lam2pix'](np.array(R)))]
    except Exception: return [str(Z['night'][i])] + [np.nan] * len(R)
if __name__ == '__main__':
    T = pd.read_csv(os.path.join(H, 'truth.csv'), dtype={'night': str}); T['good'] = (T.score > 2.8) & T.pHg.between(830, 890)
    f = os.path.join(H, 'red.csv')
    if not os.path.exists(f):
        with ProcessPoolExecutor(10) as ex: pd.DataFrame(ex.map(red, range(len(Z['night'])), chunksize=8), columns=['night'] + [f'{x:.0f}' for x in R]).to_csv(f, index=False)
    D = T.merge(pd.read_csv(f, dtype={'night': str}), on='night'); g = D[D.good].copy(); print('Balmer が見つかった夜', len(g), '/', len(D), '外れ', D[~D.good].night.str[:4].value_counts().to_dict())
    B = dict(Hb=4861.33, Hg=4340.47, Hd=4101.74, He=3970.07)
    for scale in ('なし', '5852-7245', '5852-6563'):
        a, b = dict([('なし', ('5852', '7245')), ('5852-7245', ('5852', '7245')), ('5852-6563', ('5852', '6563'))])[scale]
        L = g[b] - g[a]; s = L / L.median() if scale != 'なし' else 1.0
        X = [((g[f'{w:.0f}'] - g['6563']) / s, np.full(len(g), w)) for w in R] + [((g['p' + k] - g['6563']) / s, np.full(len(g), w)) for k, w in B.items()]
        u = np.concatenate([x[0] for x in X]); w = np.concatenate([x[1] for x in X]); W = np.concatenate([np.ones(len(g))] * len(X)); c = np.polyfit(u / 1000, w, 6)
        for _ in range(3): k = np.abs(w - np.polyval(c, u / 1000)) < 15; c = np.polyfit(u[k] / 1000, w[k], 6)
        o = {k: np.polyval(c, (g['p' + k] - g['6563']) / s / 1000) - v for k, v in B.items()}
        o = pd.DataFrame(o).assign(h=np.where(g.fwhm > 14, '広', '細'), y=g.night.str[:4]); print('縮尺', scale, c.tolist()); print(o.groupby(['h', 'y']).agg(['median', lambda x: x.abs().max()]).round(1).to_string())
