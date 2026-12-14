"""天体ごとに夜の比較光を積み重ね（足し合わせ）、青い解を 7 つの出発点から解く。
    python scan_stack.py <夜> <夜のディレクトリ> <出力 pickle>"""
import os, sys, time, pickle
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from scan_starts import wa, lam2pix, L, STARTS


def one(args):
    star, comps, sh = args
    sr = sum(pd.read_csv(c, index_col=0, dtype={0: int}).iloc[:, 0] for c in comps)
    pix = sr.index.values.astype(float)
    red = wa.fit_comp(sr, return_model=True)
    t = time.process_time(); j = wa.fit_comp_joined(sr, red=red, starts=(sh,)); dt = time.process_time() - t
    r = dict(star=star, n=len(comps), start=sh, ok=j['blue_ok'], rel=(j['blue_qc']['rel_resid'] if j['blue_qc'] else np.nan), t=dt,
             warm=(dict(theta=j['blue']['theta'], active=j['blue']['active']) if j['blue'] is not None else None),
             pix_Ha=lam2pix(red['pix2lam'], 6562.8, pix))
    for n, l in L.items():
        r['pix_' + n] = lam2pix(j['pix2lam'], l, pix)
    return r


if __name__ == '__main__':
    night, root, outp = sys.argv[1:4]
    d = pd.read_csv(os.path.join(root, 'df_info.csv'), index_col=0); d = d[d.Name_wave.notnull()]
    todo = [(st, [os.path.join(root, c) for c in g.Name_1dim_comp], sh) for st, g in d.groupby('Star_name') for sh in STARTS]
    with ProcessPoolExecutor(8, mp_context=mp.get_context('spawn')) as ex:
        res = list(ex.map(one, todo))
    for r in res: r['night'] = night
    pickle.dump(res, open(outp, 'wb'))
