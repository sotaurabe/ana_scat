"""Issue #2: ver 8.3 の青い解の候補ごとの、そろい方と光球の吸収線の合い方（wavecal_blue_cands.csv）。1 パネル、同名の CSV。
    python make_fig_cands.py <夜のディレクトリ> ..."""
import os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
O = os.path.dirname(os.path.abspath(__file__)) + '/'
COL = {'HR1099': '#1f77b4', 'UX Ari': '#d62728', 'II Peg': '#2ca02c', 'IM Peg': '#9467bd'}
d = pd.concat([pd.read_csv(os.path.join(p, 'wavecal_blue_cands.csv')).assign(night=os.path.basename(p.rstrip('/'))[-8:]) for p in sys.argv[1:]])
d = d[d.Star_name.isin(COL) & np.isfinite(d.photo_chi2)].copy()
fig, ax = plt.subplots(figsize=(7.6, 4.6))
for (n, st), g in d.groupby(['night', 'Star_name']):
    ax.scatter(g.spread_px, g.photo_chi2, s=40, facecolor='none', edgecolor=COL[st], lw=1.2)
    c = g[g.chosen]
    ax.scatter(c.spread_px, c.photo_chi2, s=40, color=COL[st], edgecolor=COL[st])
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('全フレームでの Hγ・Hβ の位置の標準偏差の和 [px]（小さいほどそろう）')
ax.set_ylabel('光球の吸収線の $\\Sigma (E/\\sigma_E)^2$（小さいほど合う）')
h = [Line2D([], [], ls='', marker='o', mfc=c, mec=c, label=f'2023-10-28 {s}') for s, c in COL.items()]
h += [Line2D([], [], ls='', marker='o', mfc='none', mec='k', label='候補'), Line2D([], [], ls='', marker='o', mfc='k', mec='k', label='採った候補')]
ax.legend(handles=h, bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(O + 'fig_v83_cands.png', dpi=120)
d.to_csv(O + 'fig_v83_cands.csv', index=False)
print(d[['night', 'Star_name', 'cand', 'chosen', 'how', 'spread_px', 'photo_chi2']].round(3).to_string())
