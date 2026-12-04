"""比較光 1 枚ずつで、青い側を入れた波長解（赤い側は今の解とつなぐ）が安定するか。  python single.py <夜> <次数>
夜の積み重ねで決めた解からの差を、Hδ・Hγ・Hβ・Hα で見る。出力: single_<夜>_deg<次数>.csv"""
import sys, glob
import numpy as np, pandas as pd
night, deg = sys.argv[1], int(sys.argv[2])
sys.argv = ['x', night, str(deg)]
exec(open('fit_blue.py').read().split('g = lambda x, a, m, s, c0, c1')[0])
exec(open('fit_blue.py').read().split('def joined')[1].split('for deg in degs')[0].join(['def joined', '']))
ref = joined(sr, deg)['pix2lam'](pix)
BAL = {'Hδ': 4101.73, 'Hγ': 4340.47, 'Hβ': 4861.33, 'Hα': 6562.80}
comps = sorted(glob.glob(f'{DB}/{night}/*_1dim_comp.csv'))
rows = []
for f in comps[:: max(1, len(comps) // 12)][:12]:
    s1 = pd.read_csv(f, index_col=0).Counts
    try:
        l1 = joined(s1, deg)['pix2lam'](pix)
    except Exception as e:
        rows.append(dict(comp=f.split('/')[-1], error=str(e))); continue
    r = dict(comp=f.split('/')[-1])
    for k, w in BAL.items():
        p = np.interp(w, ref, pix); r[k] = float(np.interp(p, pix, l1) - w)
    rows.append(r); print(r, flush=True)
d = pd.DataFrame(rows); d.to_csv(f'single_{night}_deg{deg}.csv', index=False)
print(d.describe().round(2).to_string())
