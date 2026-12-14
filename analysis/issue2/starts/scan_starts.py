"""比較光（*_1dim_comp.csv）ごとに、青い解を 7 つの出発点（−6〜+6 Å）から 1 から解き、
残差（rel_resid）と Hδ・Hγ・Hβ が来る画素の位置を記録する。局所解がどれだけあり、残差最小がどこに集まるかを見るため。
    python scan_starts.py <夜> <夜のディレクトリ> <出力 pickle> [並列数]"""
import os, sys, time, pickle
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'script'))
from anapy_commands import wavecal_atlas as wa

L = {'Hd': 4101.74, 'Hg': 4340.47, 'Hb': 4861.33}
STARTS = (-6.0, -4.0, -2.0, 0.0, 2.0, 4.0, 6.0)


def lam2pix(f, lam, pix):
    w = f(pix); o = np.argsort(w)
    return float(np.interp(lam, w[o], pix[o]))


def one(args):
    star, comp = args
    sr = pd.read_csv(comp, index_col=0, dtype={0: int}).iloc[:, 0]
    pix = sr.index.values.astype(float)
    t = time.process_time(); red = wa.fit_comp(sr, return_model=True); t_red = time.process_time() - t
    out = []
    for sh in STARTS:
        t = time.process_time()
        j = wa.fit_comp_joined(sr, red=red, starts=(sh,))
        dt = time.process_time() - t
        r = dict(star=star, comp=os.path.basename(comp).replace('_1dim_comp.csv', ''), start=sh, ok=j['blue_ok'],
                 rel=(j['blue_qc']['rel_resid'] if j['blue_qc'] else np.nan), t=dt, t_red=t_red,
                 nfev=(j['blue_qc'].get('nfev') if j['blue_qc'] else np.nan),
                 warm=(dict(theta=j['blue']['theta'], active=j['blue']['active']) if j['blue'] is not None else None))
        for n, l in L.items():
            r['pix_' + n] = lam2pix(j['pix2lam'], l, pix)
        out.append(r)
    return out


if __name__ == '__main__':
    night, root, outp = sys.argv[1:4]
    jobs = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    d = pd.read_csv(os.path.join(root, 'df_info.csv'), index_col=0)
    todo = [(r.Star_name, os.path.join(root, r.Name_1dim_comp)) for r in d[d.Name_wave.notnull()].itertuples()
            if os.path.exists(os.path.join(root, r.Name_1dim_comp))]
    import multiprocessing as mp
    with ProcessPoolExecutor(jobs, mp_context=mp.get_context('spawn')) as ex:
        res = [x for o in ex.map(one, todo) for x in o]
    for r in res:
        r['night'] = night
    pickle.dump(res, open(outp, 'wb'))
    print(len(todo), 'frames')
