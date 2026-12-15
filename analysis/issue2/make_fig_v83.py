"""Issue #2: ver 8.2 と ver 8.3（青い解の候補をそろえる）の比較図。1 パネル 1 ファイル、同名の CSV。
入力: local_<夜>_v82.csv, local_<夜>_v83.csv（frame_photo_local.py の出力）"""
import os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
O = os.path.dirname(os.path.abspath(__file__)) + '/'
COL = {'HR1099': '#1f77b4', 'UX Ari': '#d62728', 'II Peg': '#2ca02c', 'IM Peg': '#9467bd'}
d = pd.concat([pd.read_csv(O + f'local_{n}_{m}.csv') for n in ['20220903', '20231028'] for m in ['v82', 'v83']])
d = d[d.star.isin(COL)].copy()
d['grp'] = d.night.astype(str).str[:4] + '-' + d.night.astype(str).str[4:6] + '-' + d.night.astype(str).str[6:] + '\n' + d.star
d['dHg_pix'] = d.pix_Hg - d.groupby(['night', 'star', 'method']).pix_Hg.transform('median')
groups = sorted(d.grp.unique())

# 図 1: 同じ天体の中での Hγ の位置のずれ
fig, ax = plt.subplots(figsize=(8.4, 4.4))
rng = np.random.default_rng(0)
for i, g in enumerate(groups):
    for m, dx, mk in [('v8.2', -0.18, 'o'), ('v8.3', 0.18, 's')]:
        x = d[(d.grp == g) & (d.method == m)]
        ax.scatter(i + dx + rng.uniform(-0.07, 0.07, len(x)), x.dHg_pix, s=18, marker=mk,
                   facecolor=('none' if m == 'v8.2' else COL[x.star.iloc[0]]), edgecolor=COL[x.star.iloc[0]], lw=0.8,
                   label=('ver 8.2（1 つの出発点）' if (m == 'v8.2' and i == 0) else ('ver 8.3（候補をそろえる）' if (m == 'v8.3' and i == 0) else None)))
ax.axhline(0, color='0.6', lw=0.8)
ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups, fontsize=9)
ax.set_ylabel('Hγ の位置 − 天体の中央値 [px]'); ax.set_ylim(-1.6, 1.0)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], ls='', marker='o', mfc='none', mec='k', label='ver 8.2（1 つの出発点）'),
                   Line2D([], [], ls='', marker='s', mfc='k', mec='k', label='ver 8.3（候補をそろえる）')],
          bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(O + 'fig_v83_hg_spread.png', dpi=120); plt.close(fig)
d[['night', 'star', 'method', 'frame', 'pix_Hd', 'pix_Hg', 'pix_Hb', 'dHg_pix', 'blue_rel_resid', 'blue_cand']].to_csv(O + 'fig_v83_hg_spread.csv', index=False)

# 図 2: 1 フレームの光球の E_Hγ のばらつき（標準偏差）と、測定誤差（中央値）
e = d[d.r_red > 0.3].groupby(['grp', 'method']).agg(n=('E_Hg_A', 'size'), E_sd=('E_Hg_A', 'std'), E_err=('E_Hg_err_A', 'median'),
                                                    E_med=('E_Hg_A', 'median')).reset_index()
e = e[e.n >= 10]
gs = sorted(e.grp.unique())
fig, ax = plt.subplots(figsize=(7.2, 4.2))
for i, g in enumerate(gs):
    for m, dx, fc in [('v8.2', -0.18, 'none'), ('v8.3', 0.18, None)]:
        r = e[(e.grp == g) & (e.method == m)].iloc[0]; c = COL[g.split('\n')[1]]
        ax.bar(i + dx, r.E_sd, width=0.34, facecolor=(c if fc is None else 'white'), edgecolor=c, lw=1.2,
               label=('ver 8.2' if (m == 'v8.2' and i == 0) else ('ver 8.3' if (m == 'v8.3' and i == 0) else None)))
    ax.plot([i - 0.38, i + 0.38], [r.E_err] * 2, color='k', lw=1.5, ls='--', label=('1 フレームの測定誤差' if i == 0 else None))
ax.set_xticks(range(len(gs))); ax.set_xticklabels([f'{g}\n（{int(e[(e.grp == g)].n.iloc[0])} 枚）' for g in gs], fontsize=9)
ax.set_ylabel('$E_{\\mathrm{H}\\gamma}$ のフレーム間の標準偏差 [Å]')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor='white', edgecolor='k', label='ver 8.2'), Patch(facecolor='0.4', edgecolor='k', label='ver 8.3'),
                   Line2D([], [], color='k', ls='--', label='1 フレームの測定誤差')], bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(O + 'fig_v83_E_scatter.png', dpi=120); plt.close(fig)
e.to_csv(O + 'fig_v83_E_scatter.csv', index=False)
print(e.round(3).to_string())
