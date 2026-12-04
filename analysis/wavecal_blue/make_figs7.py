"""旧既定（'night': 3 帯を通る直線）と新既定（'night_A': O2 A だけ・傾きなし）で、掛かる補正 δ を比べる。
    python make_figs7.py  →  fig_corr_night_vs_nightA.png / .csv
各夜の telluric_frames.csv（v8 の測定）から、telluric_corr.night_solution で天体ごとに両方の補正を計算し直す。
Hα（6562.8 Å）と Hβ（4861.3 Å）での δ を並べる。"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import telluric_corr as tc
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
NC = {'20231028': '#1b9e77', '20231222': '#7570b3', '20230903': '#d95f02'}
LINES = {'Hα': 6562.8, 'Hβ': 4861.3}
rows = []
for n in NC:
    T = pd.read_csv(f'{DB}/{n}/telluric_frames.csv')
    for s, g in T.groupby('Star_name'):
        ns = tc.night_solution(g)
        for ln, lam in LINES.items():
            rows.append(dict(night=n, star=s, n=len(g), line=ln,
                             delta_night_A=ns['delta0_A'] + ns['delta1_A_per_1000A'] / 1000 * (lam - tc.HA),
                             delta_nightA_A=ns['O2_A_median_A'], err_nightA_A=ns['O2_A_median_err_A'],
                             slope_night_A_per_1000A=ns['delta1_A_per_1000A']))
R = pd.DataFrame(rows); R['diff_A'] = R.delta_night_A - R.delta_nightA_A
R.to_csv('fig_corr_night_vs_nightA.csv', index=False)

fig, ax = plt.subplots(figsize=(7.8, 4.8))
S = R[R.line == 'Hβ'].sort_values(['night', 'diff_A']).reset_index(drop=True)
for i, r in S.iterrows():
    c = NC[r.night]
    ha = R[(R.night == r.night) & (R.star == r.star) & (R.line == 'Hα')].delta_night_A.iloc[0]
    ax.plot([r.delta_nightA_A], [i], 'o', color=c, ms=7)
    ax.plot([ha], [i], 'D', color=c, mfc='white', ms=6)
    ax.plot([r.delta_night_A], [i], 's', color=c, mfc='white', ms=7)
    ax.plot([r.delta_nightA_A, r.delta_night_A], [i, i], '-', color=c, lw=0.8)
ax.set_yticks(range(len(S))); ax.set_yticklabels([f'{r.night}  {r.star}' for r in S.itertuples()], fontsize=9)
ax.axvline(0, color='0.6', lw=0.8)
ax.set_xlabel('掛ける補正 δ [Å]（λ$_{corr}$ = λ$_{comp}$ − δ）')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=c, marker='o', ls='', label=n) for n, c in NC.items()] +
          [Line2D([], [], color='0.3', marker='o', ls='', label='新: O$_2$ A だけ（全波長で同じ）'),
           Line2D([], [], color='0.3', marker='D', mfc='white', ls='', label='旧: 3 帯の直線の Hα での値'),
           Line2D([], [], color='0.3', marker='s', mfc='white', ls='', label='旧: 3 帯の直線の Hβ での値')],
          bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_corr_night_vs_nightA.png', dpi=120); plt.close(fig)
print(R.pivot_table(index=['night', 'star'], columns='line', values='diff_A').round(2).to_string())
