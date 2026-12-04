"""注入試験の図。1 図 1 パネル、同じ名前の CSV。
    python make_figs6.py
  fig_inject_bma.png   : 星の線を注入したときの B−A の偏りと視線速度。灰色の帯は、観測の B−A の「冷たい星 − 同じ夜の高温星」の範囲
  fig_inject_bands.png : O2 B と O2 A それぞれの偏り（FWHM 11 Å）
"""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
NC = {'20231028': '#1b9e77', '20231222': '#7570b3', '20230903': '#d95f02'}
HOTNAME = {'20231028': '2 Ori', '20231222': '2 Ori', '20230903': '58 Aql'}
R = pd.read_csv('inject.csv', dtype={'night': str})

# 観測: 冷たい星の B−A − 同じ夜の高温星の B−A（当てはめ誤差 1 Å 未満の星だけ）
S = pd.read_csv('fig_bma_by_star.csv', dtype={'night': str})
hot = S[S.hot].set_index('night').BmA
obs = S[~S.hot & (S.err < 1.0)].copy(); obs['excess'] = obs.BmA - obs.night.map(hot)
obs.to_csv('fig_inject_obs_excess.csv', index=False)

R.to_csv('fig_inject_bma.csv', index=False)
fig, ax = plt.subplots(figsize=(7.6, 4.4))
ax.axhspan(obs.excess.min(), obs.excess.max(), color='0.88', zorder=0)
for n, g in R.groupby('night'):
    for fw, ls in [(11.0, '-'), (8.0, '--')]:
        h = g[g.fwhm_A == fw].sort_values('v_kms')
        ax.plot(h.v_kms, h.bias_BmA, ls, marker='o' if fw == 11 else None, ms=3, color=NC[n],
                label=f'土台 {n}（{HOTNAME[n]}）, FWHM {fw:.0f} Å')
for r in obs.itertuples():
    ax.plot(128, r.excess, '<', color=NC[r.night], ms=6, clip_on=False)
ax.axhline(0, color='0.5', lw=0.8); ax.set_xlim(-125, 125)
ax.set_xlabel('注入した星の視線速度 v（地上の観測者から見た値）[km/s]')
ax.set_ylabel('B−A の偏り [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_inject_bma.png', dpi=120); plt.close(fig)

g = R[(R.fwhm_A == 11.0)]
g[['night', 'v_kms', 'bias_B', 'bias_A']].to_csv('fig_inject_bands.csv', index=False)
fig, ax = plt.subplots(figsize=(7.2, 4.2))
for n, h in g.groupby('night'):
    h = h.sort_values('v_kms')
    ax.plot(h.v_kms, h.bias_B, '-o', ms=3, color=NC[n], label=f'O$_2$ B（土台 {n}）')
    ax.plot(h.v_kms, h.bias_A, ':s', ms=3, color=NC[n], label=f'O$_2$ A（土台 {n}）')
ax.axhline(0, color='0.5', lw=0.8)
ax.set_xlabel('注入した星の視線速度 v [km/s]'); ax.set_ylabel('δ の偏り [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_inject_bands.png', dpi=120); plt.close(fig)
print(obs[['night', 'star', 'BmA', 'excess']].round(2).to_string())
