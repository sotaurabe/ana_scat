"""青い側の波長較正の現状を図にする。  python make_figs.py
fig_blue_spread.png  … 1 夜の比較光 8 枚で作った波長解のばらつき（標準偏差）を波長の関数で（外挿の不安定さ）
fig_comp_blue.png    … 夜の比較光を積み重ねたスペクトル。今の当てはめ範囲（5750–7800 Å）の外にも線がある
CSV は同じ名前で保存。"""
import glob, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
PIX = np.arange(500, 2749, dtype=float)
COL = {'20231028': '#1f77b4', '20231222': '#d62728'}
BAL = {'Hγ': 4340.47, 'Hβ': 4861.33, 'Hα': 6562.80}
spread, comp = {}, {}
for night in COL:
    comps = sorted(glob.glob(f'{DB}/{night}/*_1dim_comp.csv'))
    L = np.array([wa.fit_comp(pd.read_csv(f, index_col=0).Counts)['pix2lam'](PIX) for f in comps[:: max(1, len(comps) // 8)][:8]])
    med = np.median(L, axis=0)
    spread[night] = (med, L.std(axis=0, ddof=1))
    C = np.mean([pd.read_csv(f, index_col=0).Counts.reindex(PIX.astype(int)).values for f in comps], axis=0)
    comp[night] = (med, C)
# (1) ばらつき
fig, ax = plt.subplots(figsize=(7.5, 4))
rows = []
for n, (lam, s) in spread.items():
    ax.plot(lam, s, color=COL[n], label=n); rows += [dict(night=n, lam_A=a, std_A=b) for a, b in zip(lam[::5], s[::5])]
ax.axvspan(5750, 7800, color='0.9', zorder=0, label='比較光の線を当てている範囲')
for k, w in BAL.items():
    ax.axvline(w, color='k', ls=':', lw=0.8); ax.text(w, 1.02, k, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
ax.set(xlim=(3700, 7900), yscale='log', ylim=(0.02, 30), xlabel='波長 [Å]', ylabel='比較光ごとの波長解のばらつき σ [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_blue_spread.png', dpi=120); pd.DataFrame(rows).to_csv('fig_blue_spread.csv', index=False)
# (2) 比較光
fig, ax = plt.subplots(figsize=(7.5, 4))
rows = []
for n, (lam, C) in comp.items():
    ax.plot(lam, C / np.nanmax(C), color=COL[n], lw=0.8, label=n); rows += [dict(night=n, lam_A=a, counts_norm=b) for a, b in zip(lam, C / np.nanmax(C))]
ax.axvspan(5750, 7800, color='0.9', zorder=0, label='比較光の線を当てている範囲')
for k, w in BAL.items():
    ax.axvline(w, color='k', ls=':', lw=0.8); ax.text(w, 1.02, k, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
ax.set(xlim=(3700, 7900), yscale='log', ylim=(3e-4, 1.5), xlabel='波長 [Å]（今の波長解。5750 Å より青い側は外挿）', ylabel='比較光（夜で平均, 最大で規格化）')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_comp_blue.png', dpi=120); pd.DataFrame(rows).to_csv('fig_comp_blue.csv', index=False)
print('ok')
