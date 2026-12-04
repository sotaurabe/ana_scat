"""青い波長解の初期値を、夜ごとの格子探索（identify.py）ではなく固定の補正（2 夜の平均）にしても、同じ解に収束するかを見る。
    python blue_init_test.py  →  画面に Balmer の位置の差（固定の初期値 − 夜ごとの初期値）"""
import sys, glob
import numpy as np, pandas as pd
sys.argv = ['fit_blue.py', '20231222', '5']
src = open('fit_blue.py').read().split('for deg in degs:')[0]
DEG = 5
out = []
for night in ['20231222', '20231028']:
    sys.argv = ['fit_blue.py', night, '5']
    ns = {}; exec(src, ns)
    wa = ns['wa']; LINES = ns['LINES']; sr = ns['sr']; pix = ns['pix']; lam0 = ns['lam0']
    for tag, (b, c, d) in {'夜ごと': tuple(pd.read_csv(f'identify_{night}.csv').iloc[0][['b', 'c', 'd']]), '固定（平均）': (-31.0, -28.5, -16.0)}.items():
        red = wa.fit_comp(sr)
        def f0(p, red=red, b=b, c=c, d=d):
            w = red['pix2lam'](p); t = (w - 5750) / 1000
            return w + np.where(w < 5750, b * t + c * t ** 2 + d * t ** 3, 0.0)
        blue = wa.fit_comp(sr, deg=DEG, lmin=3800.0, lmax=6000.0, lines=LINES, init=f0)
        for k, w in {'Hδ': 4101.73, 'Hγ': 4340.47, 'Hβ': 4861.33}.items():
            p = np.interp(w, blue['pix2lam'](pix), pix)
            out.append(dict(night=night, init=tag, line=k, pix=p, rel_resid=blue['qc']['rel_resid']))
O = pd.DataFrame(out)
P = O.pivot_table(index=['night', 'line'], columns='init', values='pix')
P['差 [pix]'] = P['固定（平均）'] - P['夜ごと']
print(P.round(3).to_string()); print(O.groupby(['night', 'init']).rel_resid.first().round(4).to_string())
