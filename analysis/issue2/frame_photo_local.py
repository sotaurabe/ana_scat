"""Issue #2: 解析の出力（夜のディレクトリの *_wave.csv）から、1 フレームずつ光球の吸収線で青い線の目盛りの食い違い E を測り、
Hδ・Hγ・Hβ が来る画素の位置と並べる。ver 8.2 と ver 8.3 の夜のディレクトリを比べるのに使う。
    python frame_photo_local.py <夜> <方式の名前> <夜のディレクトリ> <出力 CSV>"""
import sys, os
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/scat_archive')
import numpy as np, pandas as pd
from scat_archive import wave_qc as W
night, method, root, out = sys.argv[1:5]
L = {'Hd': 4101.74, 'Hg': 4340.47, 'Hb': 4861.33}
d = pd.read_csv(os.path.join(root, 'df_info.csv'), index_col=0)
q = pd.read_csv(os.path.join(root, 'wavecal_qc.csv')).set_index('Name_1dim_comp')
rows = []
for r in d[d.Name_wave.notnull() & (d.Star_type == 'Object')].itertuples():
    f = os.path.join(root, r.Name_wave)
    if not os.path.exists(f):
        continue
    w = pd.read_csv(f, index_col=0); lam = w.index.values.astype(float); c = w.iloc[:, 0].values
    one = pd.read_csv(os.path.join(root, r.Name_1dim), index_col=0).iloc[:, 0]
    k = next(i for i in range(len(one) - 1) if np.isclose(one.values[i], c[0]) and np.isclose(one.values[i + 1], c[1]))
    pix = one.index.values[k:k + len(c)].astype(float)
    sp = pd.DataFrame(dict(frame_id=0, wave_A=lam, counts=c))
    g, y, n = W.stacked_spectrum(sp, {0})
    row = dict(night=night, method=method, star=r.Star_name, frame=r.Name_wave.replace('_wave.csv', ''),
               blue_rel_resid=q.loc[r.Name_1dim_comp, 'blue_rel_resid'],
               blue_cand=(q.loc[r.Name_1dim_comp, 'blue_cand'] if 'blue_cand' in q.columns else ''))
    for nme, l in L.items():
        row['pix_' + nme] = float(np.interp(l, lam, pix))
    if y is not None:
        row.update(W.measure_photo(g, y))
    rows.append(row)
pd.DataFrame(rows).to_csv(out, index=False)
print(len(rows), 'frames')
