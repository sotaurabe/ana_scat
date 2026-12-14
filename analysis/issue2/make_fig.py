"""Issue #2: v8.2 の Hγ の画素のずれ（局所解）と、1 フレームの光球の E_Hγ（青い窓と赤い窓の速度の差）の関係の図。"""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
O = os.path.dirname(os.path.abspath(__file__)) + '/'
D = pd.read_csv(O + 'frame_photo_20231028.csv').dropna(subset=['E_Hg_A', 'dHg_pix_cold'])
L = pd.read_csv('/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/speed/warmstart/ms_line_pix_20231028.csv')
c = L[L.m == 'cold']
disp = np.median((4861.33 - 4340.47) / (c.pix_Hb - c.pix_Hg))          # Hγ〜Hβ の間の 1 画素あたりの波長 [Å/px]
COL = {'hr_1099': '#1f77b4', 'ux_ari': '#d62728', 'ii_peg': '#2ca02c', 'im_peg': '#9467bd'}
NAME = {'hr_1099': 'HR 1099', 'ux_ari': 'UX Ari', 'ii_peg': 'II Peg', 'im_peg': 'IM Peg'}
D['local'] = D.dHg_pix_cold < -0.5
D[['star_key', 'frame', 'dHg_pix_cold', 'dHg_pix_warm', 'E_Hg_A', 'E_Hg_err_A', 'r_red', 'r_Hg', 'local']].to_csv(O + 'fig_local_min_vs_photo.csv', index=False)
fig, ax = plt.subplots(figsize=(7, 4.5))
for k, g in D.groupby('star_key'):
    ax.errorbar(g.dHg_pix_cold, g.E_Hg_A, yerr=g.E_Hg_err_A, fmt='o', ms=5, color=COL[k], alpha=0.8, label=f'{NAME[k]}（{len(g)}）', lw=0.8)
x = np.array([-1.0, 0.2])
base = D[~D.local].E_Hg_A.median()
ax.plot(x, base - disp * x, 'k--', lw=1)
ax.set_xlabel('v8.2 で Hγ が来る画素の、天体ごとの中央値からのずれ [px]')
ax.set_ylabel('1 フレームの光球の $E_{\\mathrm{H}\\gamma}$ [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
fig.tight_layout(); fig.savefig(O + 'fig_local_min_vs_photo.png', dpi=120)
s = D.groupby(['star_key', 'local']).E_Hg_A.agg(['median', 'size']).unstack()
print(s.round(2)); print('dispersion', round(disp, 3), 'expected shift', round(0.85 * disp, 2))
loc, oth = D[D.local].E_Hg_A, D[~D.local].E_Hg_A
print('local median', round(loc.median(), 2), 'others median', round(oth.median(), 2), 'diff', round(loc.median() - oth.median(), 2), len(loc), len(oth))
