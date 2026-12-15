"""cold（毎回 1 から解く）と warm（天体ごとの基準フレームの解から始める）で、各バルマー線が来る画素の位置と、
青い側の当てはめの残差をフレームごとに出す。
    python line_pix.py <夜> <cold の夜のディレクトリ> <warm の夜のディレクトリ> <出力 CSV>"""
import os, sys
import numpy as np, pandas as pd
night, cold, warm, out = sys.argv[1:5]
L = {'Hd': 4101.74, 'Hg': 4340.47, 'Hb': 4861.33, 'Ha': 6562.8}
d = pd.read_csv(os.path.join(cold, 'df_info.csv'), index_col=0)
rows = []
for m, root in [('cold', cold), ('warm', warm)]:
    q = pd.read_csv(os.path.join(root, 'wavecal_qc.csv')).set_index('Name_1dim_comp')
    for r in d[d.Name_wave.notnull()].itertuples():
        f = os.path.join(root, r.Name_wave)
        if not os.path.exists(f):
            continue
        w = pd.read_csv(f, index_col=0); lam = w.index.values.astype(float); c = w.iloc[:, 0].values
        one = pd.read_csv(os.path.join(root, r.Name_1dim), index_col=0).iloc[:, 0]
        k = next(i for i in range(len(one) - 1) if np.isclose(one.values[i], c[0]) and np.isclose(one.values[i + 1], c[1]))
        pix = one.index.values[k:k + len(c)].astype(float)
        row = dict(night=night, m=m, star=r.Star_name, frame=r.Name_wave.replace('_wave.csv', ''),
                   blue_ok=q.loc[r.Name_1dim_comp, 'blue_ok'], blue_rel_resid=q.loc[r.Name_1dim_comp, 'blue_rel_resid'],
                   rel_resid=q.loc[r.Name_1dim_comp, 'rel_resid'], nfev=q.loc[r.Name_1dim_comp, 'nfev'])
        for n, l in L.items():
            row['pix_' + n] = np.interp(l, lam, pix)
        rows.append(row)
pd.DataFrame(rows).to_csv(out, index=False)
