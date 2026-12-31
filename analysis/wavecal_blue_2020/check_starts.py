"""年ごとに選んだ夜の標準星の比較光を、固定の補正（ver 8.3.1）と共通の曲線（ver 8.3.2）の出発点から解き、Balmer 線の位置と比べる → check_starts.csv"""
import os, sys, numpy as np, pandas as pd, warnings
from concurrent.futures import ProcessPoolExecutor
for k in ('OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'): os.environ[k] = '1'
warnings.simplefilter('ignore')
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', '..', 'script'))
from anapy_commands import wavecal_atlas as wa
Z = np.load(os.path.join(H, 'std_all.npz')); N = [str(n) for n in Z['night']]; T = pd.read_csv(os.path.join(H, 'truth.csv'), dtype={'night': str}).set_index('night')
B = dict(Hb=4861.33, Hg=4340.47, Hd=4101.74)
def one(n):
    sr = pd.Series(Z['comp'][N.index(n)].astype(float), index=Z['pix']); red = wa.fit_comp(sr); out = []
    for mode, starts in (('fixed', (-4, -2, 0, 2, 4)), ('master', (-6, -4, -2, 0, 2, 4, 6))):
        for sh in starts:
            try: j = wa.fit_comp_joined(sr, red=red, starts=(float(sh),), blue_init=mode)
            except Exception: continue
            if j['blue'] is None: continue
            f = j['blue']['pix2lam']; out.append(dict(night=n, mode=mode, start=sh, rel=j['blue_qc']['rel_resid'], ok=j['blue_ok'], fwhm=red['qc']['fwhm_A_ha'], **{k: float(f(np.array([T.at[n, 'p' + k]]))[0]) - v for k, v in B.items()}))
    return out
if __name__ == '__main__':
    g = T[(T.score > 2.8) & T.pHg.between(830, 890)].reset_index(); g['k'] = g.night.str[:4] + (g.fwhm > 14).map({True: 'w', False: 'n'}); m = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    sel = list(g.groupby('k', group_keys=False)[['night']].apply(lambda x: x.sample(min(m, len(x)), random_state=1)).night)
    with ProcessPoolExecutor(10) as ex: D = pd.DataFrame([r for x in ex.map(one, sel) for r in x])
    D.to_csv(os.path.join(H, 'check_starts.csv'), index=False)
    D['w'] = np.where(D.fwhm > 14, '広', '細'); D['bad'] = D[['Hg', 'Hd']].abs().max(axis=1) > 6
    b = D.sort_values(['ok', 'rel'], ascending=[False, True]).drop_duplicates(['night', 'mode']); print('残差が最小の解'); print(b.groupby(['mode', 'w']).agg(n=('night', 'size'), ok=('ok', 'sum'), bad=('bad', 'sum'), rel=('rel', 'median'), Hb=('Hb', 'median'), Hg=('Hg', 'median'), Hd=('Hd', 'median'), Hgabs=('Hg', lambda x: x.abs().median()), Hdabs=('Hd', lambda x: x.abs().median())).round(3).to_string())
    print(D[(D['mode'] == 'master')].groupby(['w', 'start']).agg(bad=('bad', 'mean'), rel=('rel', 'median'), Hg=('Hg', 'median')).round(3).to_string()); print(b[(b['mode'] == 'master')].round(2)[['night', 'start', 'rel', 'ok', 'fwhm', 'Hb', 'Hg', 'Hd', 'bad']].to_string())
