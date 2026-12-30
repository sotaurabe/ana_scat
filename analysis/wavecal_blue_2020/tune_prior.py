"""共通の曲線への縛りの強さ（PRIOR_W）を、標準星の Balmer 線で決める。  python tune_prior.py <seed> <k ごとの夜数> <強さ,...>  → tune_prior_<seed>.csv
ベンチマークの 9 夜は使わない。"""
import os, sys, numpy as np, pandas as pd, warnings
from concurrent.futures import ProcessPoolExecutor
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[k] = '1'
warnings.simplefilter('ignore')
from check_starts import wa, Z, N, T, B, H
BENCH = '20161209 20170111 20180127 20190223 20201219 20210215 20221208 20231113 20240114'.split()
def one(a):
    n, W = a; sr = pd.Series(Z['comp'][N.index(n)].astype(float), index=Z['pix']); out = []
    try: red = wa.fit_comp(sr)
    except Exception: return out
    for k in W:
        try: j = wa.fit_comp_joined(sr, red=red, prior_w=k)
        except Exception: continue
        if j['blue'] is None: continue
        f = j['blue']['pix2lam']; out.append(dict(night=n, w=k, rel=j['blue_qc']['rel_resid'], ok=j['blue_ok'], fwhm=red['qc']['fwhm_A_ha'], **{q: float(f(np.array([T.at[n, 'p' + q]]))[0]) - v for q, v in B.items()}))
    return out
if __name__ == '__main__':
    seed, m, W = int(sys.argv[1]), int(sys.argv[2]), [float(x) for x in sys.argv[3].split(',')]
    g = T[(T.score > 2.8) & T.pHg.between(830, 890)].reset_index(); g = g[~g.night.isin(BENCH)]; g['k'] = g.night.str[:4] + (g.fwhm > 14).map({True: 'w', False: 'n'})
    sel = list(g.groupby('k', group_keys=False)[['night']].apply(lambda x: x.sample(min(m, len(x)), random_state=seed)).night)
    with ProcessPoolExecutor(9) as ex: D = pd.DataFrame([r for x in ex.map(one, [(n, W) for n in sel]) for r in x])
    D.to_csv(os.path.join(H, f'tune_prior_{seed}.csv'), index=False); D['h'] = np.where(D.fwhm > 14, '広', '細')
    q = lambda x: x.abs().median(); q.__name__ = '|中央|'; p = lambda x: x.abs().quantile(.9); p.__name__ = '90%'
    print(D.groupby(['h', 'w']).agg(n=('night', 'size'), ok=('ok', 'sum'), rel=('rel', 'median')).round(4).to_string()); print(D.groupby(['h', 'w'])[['Hb', 'Hg', 'Hd']].agg([q, p]).round(2).to_string())
