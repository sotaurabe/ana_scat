"""天体ごとに候補の解（時間の離れた 3 フレーム: 最初・真ん中・最後。それぞれ 7 つの出発点で残差最小）を作り、
各フレームの青い解を、全候補から始めて解いて残差最小を採る。scan_starts.py の結果を使う。
    python eval_cands.py <夜> <夜のディレクトリ> <scan pickle> <出力 pickle>"""
import os, sys, time, pickle
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from scan_starts import wa, lam2pix, L


def one(args):
    star, comp, cands = args
    sr = pd.read_csv(comp, index_col=0, dtype={0: int}).iloc[:, 0]; pix = sr.index.values.astype(float)
    red = wa.fit_comp(sr, return_model=True)
    out = []
    for cname, c in cands:
        t = time.process_time(); j = wa.fit_comp_joined(sr, red=red, prev=c); dt = time.process_time() - t
        r = dict(star=star, comp=os.path.basename(comp).replace('_1dim_comp.csv', ''), cand=cname, ok=j['blue_ok'],
                 rel=(j['blue_qc']['rel_resid'] if j['blue_qc'] else np.nan), t=dt)
        for n, l in L.items():
            r['pix_' + n] = lam2pix(j['pix2lam'], l, pix)
        out.append(r)
    return out


if __name__ == '__main__':
    night, root, scan, outp = sys.argv[1:5]
    s = pd.DataFrame(pickle.load(open(scan, 'rb')))
    best = s.loc[s[s.ok].groupby('comp').rel.idxmin()].set_index('comp')
    d = pd.read_csv(os.path.join(root, 'df_info.csv'), index_col=0)
    d = d[d.Name_wave.notnull()]
    todo = []
    for star, g in d.groupby('Star_name', sort=False):
        names = [x.replace('_1dim_comp.csv', '') for x in g.Name_1dim_comp]
        pick = sorted({names[0], names[len(names) // 2], names[-1]})
        cands = [(p, best.loc[p, 'warm']) for p in pick if p in best.index]
        todo += [(star, os.path.join(root, c), cands) for c in g.Name_1dim_comp]
    with ProcessPoolExecutor(8, mp_context=mp.get_context('spawn')) as ex:
        res = [x for o in ex.map(one, todo) for x in o]
    pickle.dump(res, open(outp, 'wb')); print(len(res), 'fits')
