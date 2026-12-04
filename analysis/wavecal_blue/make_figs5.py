"""B−A の切り分けの続き。1 図 1 パネル、同じ名前の CSV。
    python make_figs5.py
  fig_bma_window.png    : 当てはめ範囲を帯の頭に絞った B−A と、全範囲の B−A（window_test_<夜>.csv から）
  fig_comp_line_tilt.png: 2 次元の比較光で、線の位置（画素）が空間方向の行でどう変わるか（20231222, comp 10 枚の中央値）
"""
import sys, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
NC = {'20231028': '#1b9e77', '20231222': '#7570b3'}
HOT = {'2Ori'}

# ---- 1. 当てはめ範囲を変えた B−A
rows = []
for n in NC:
    W = pd.read_csv(f'window_test_{n}.csv')
    for s, g in W.groupby('Star_name'):
        rows.append(dict(night=n, star=s, n=len(g), BmA_full=(g.B_full - g.A_full).median(), BmA_head=(g.B_head - g.A_head).median()))
S = pd.DataFrame(rows); S.to_csv('fig_bma_window.csv', index=False)
fig, ax = plt.subplots(figsize=(6.6, 4.6))
for r in S.itertuples():
    ax.plot(r.BmA_full, r.BmA_head, 's' if r.star in HOT else 'o', color=NC[r.night], mfc='white' if r.star in HOT else NC[r.night], ms=8)
    off = {('20231028', '2Ori'): (6, -12), ('20231028', 'IM Peg'): (-48, 4), ('20231222', 'VY Ari'): (-42, 4)}.get((r.night, r.star), (6, -3))
    ax.annotate(r.star, (r.BmA_full, r.BmA_head), xytext=off, textcoords='offset points', fontsize=8)
lim = [-2, 4.5]; ax.plot(lim, lim, color='0.6', lw=0.8); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel('B−A：全範囲（O$_2$ B 6820–6960, O$_2$ A 7540–7740 Å）[Å]')
ax.set_ylabel('B−A：帯の頭だけ（6855–6905, 7585–7640 Å）[Å]')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=c, marker='o', ls='', label=n) for n, c in NC.items()] +
          [Line2D([], [], color='0.3', marker='s', mfc='white', ls='', label='高温星 2 Ori')],
          bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_bma_window.png', dpi=120); plt.close(fig)

# ---- 2. 比較光の線の傾き
n = '20231222'
a = np.median([fits.getdata(f).astype(float) for f in sorted(glob.glob(f'{DB}/{n}/comp_*.fit'))], axis=0)
sol = wa.fit_comp(pd.read_csv(sorted(glob.glob(f'{DB}/{n}/*_1dim_comp.csv'))[0], index_col=0).Counts)
LINES = {6871.29: 'O$_2$ B の近く', 6965.43: 'O$_2$ B の近く', 7635.11: 'O$_2$ A の近く', 7724.20: 'O$_2$ A の近く'}
rows = []
for wl in LINES:
    c0 = int(round(float(sol['lam2pix'](wl))))
    for r0 in range(900, 1200, 10):
        seg = a[r0:r0 + 10, c0 - 6:c0 + 7].mean(0) - np.median(a[r0:r0 + 10, c0 - 20:c0 + 21]); seg = np.clip(seg, 0, None)
        rows.append(dict(line=wl, row=r0 + 5, xc=(seg * np.arange(c0 - 6, c0 + 7)).sum() / seg.sum()))
L = pd.DataFrame(rows)
L['dx'] = L.xc - L.groupby('line').xc.transform(lambda v: np.interp(1030, L.loc[v.index, 'row'], v))
L.to_csv('fig_comp_line_tilt.csv', index=False)
fig, ax = plt.subplots(figsize=(6.6, 4.4))
col = {6871.29: '#08519c', 6965.43: '#6baed6', 7635.11: '#a50f15', 7724.20: '#fb6a4a'}
for wl, g in L.groupby('line'):
    ax.plot(g.row, g.dx, '-o', ms=3, color=col[wl], label=f'{wl:.2f} Å（{LINES[wl]}）')
ax.axvspan(955, 1085, color='0.9', zorder=0)
ax.axhline(0, color='0.5', lw=0.8)
ax.set_xlabel('空間方向の行 [画素]（灰色: 星のいた行の範囲）'); ax.set_ylabel('線の位置（行 1030 からの差）[画素]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_comp_line_tilt.png', dpi=120); plt.close(fig)
print(S.round(2).to_string())
