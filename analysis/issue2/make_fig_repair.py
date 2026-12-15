"""Issue #2: 2023-10-28 の II Peg で、光球の線でよく合う谷（iipeg_60s_065@-2）と、全フレームがそろう谷（iipeg_60s_065@-4）の、
フレームごとの比較光の残差（青い解の rel_resid）。谷から外れたフレームは、近いフレームの解から解き直したあとの値。1 パネル、同名の CSV。
入力: repair_iipeg_20231028_frames.csv（解き直しを試したときの wavecal_blue_cands_frames.csv。コードは repair_try.patch）"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
O = os.path.dirname(os.path.abspath(__file__)) + '/'
f = pd.read_csv(O + 'repair_iipeg_20231028_frames.csv'); f = f[f.Star_name == 'II Peg']
A, B = 'iipeg_60s_065@-4', 'iipeg_60s_065@-2'
p = f[f.cand.isin([A, B])].pivot_table(index='Name_wave', columns='cand', values=['rel', 'pix_Hg'])
p['no'] = [int(s.split('_')[2]) for s in p.index]
out = (p['pix_Hg'][B] - p['pix_Hg'][B].median()).abs() > 0.1
fig, ax = plt.subplots(figsize=(7.6, 4.0))
ax.plot(p.no, p['rel'][A], 'o', ms=5, color='#2ca02c', mfc='#2ca02c')
ax.plot(p.no[~out], p['rel'][B][~out], 's', ms=5, color='0.4', mfc='none')
ax.plot(p.no[out], p['rel'][B][out], 'x', ms=8, color='k')
ax.set_xlabel('フレーム番号（iipeg_60s_NNN）'); ax.set_ylabel('比較光の青い解の残差 rel_resid')
ax.legend(handles=[Line2D([], [], ls='', marker='o', color='#2ca02c', label='全フレームがそろう谷（採用）'),
                   Line2D([], [], ls='', marker='s', mfc='none', color='0.4', label='光球の線でよく合う谷'),
                   Line2D([], [], ls='', marker='x', color='k', label='同じ谷（解き直したあと）\nから外れたフレーム')],
          bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(O + 'fig_iipeg_basins_resid.png', dpi=120)
q = pd.DataFrame(dict(frame=p.index, no=p.no, rel_stable=p['rel'][A].values, rel_photo=p['rel'][B].values, out_of_photo_basin=out.values))
q.to_csv(O + 'fig_iipeg_basins_resid.csv', index=False)
print(q.describe().round(4)); print('photo > stable in', (q.rel_photo > q.rel_stable).sum(), '/', len(q))
