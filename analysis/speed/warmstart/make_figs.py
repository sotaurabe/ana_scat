"""波長較正の出発点の試験（2026/12/12）の図。1 図 1 パネル、図と同名の CSV を残す。"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
COL = {'HR1099': '#1f77b4', 'UX Ari': '#d62728', 'II Peg': '#2ca02c', 'IM Peg': '#9467bd'}

# 図 1: 同じ天体のフレームの中で Hγ が来る画素の位置（天体ごとの中央値からの差）
t = pd.read_csv('ms_line_pix_20231028.csv'); t = t[t.star.isin(COL)].copy()
t['dHg'] = t.pix_Hg - t.groupby(['m', 'star']).pix_Hg.transform('median')
t['i'] = t.groupby('m').cumcount()
t[['night', 'm', 'star', 'frame', 'pix_Hg', 'dHg', 'blue_rel_resid']].to_csv('fig_blue_hg_scatter.csv', index=False)
fig, ax = plt.subplots(figsize=(8, 4.2))
for (m, mk, lab) in [('cold', 'o', '今の方式（毎回 1 から解く）'), ('warm', 'x', '試した方式（基準フレームから始める）')]:
    for s, c in COL.items():
        u = t[(t.m == m) & (t.star == s)]
        ax.scatter(u.i, u.dHg, marker=mk, s=22, color=c, facecolors='none' if mk == 'o' else c, label=f'{s}・{lab}')
ax.axhspan(-0.05, 0.05, color='0.85', zorder=0)
ax.set_ylim(-2.5, 2.5); ax.set_xlabel('フレームの順番（2023-10-28）'); ax.set_ylabel('Hγ の位置 − 天体ごとの中央値 [px]')
ax2 = ax.secondary_yaxis('right', functions=(lambda p: p * 2.4, lambda a: a / 2.4)); ax2.set_ylabel('[Å]（約 2.4 Å/px）')
ax.legend(bbox_to_anchor=(1.12, 1), loc='upper left', fontsize=7.5, frameon=False)
fig.tight_layout(); fig.savefig('fig_blue_hg_scatter.png', dpi=120); plt.close(fig)

# 図 2: Phase 7 の CPU 時間の合計（2023-10-28、107 フレーム、10 並列、Mac）
sp = pd.DataFrame(dict(方式=['今の方式\n（毎回 1 から解く）', '前の解から始める\n（青い側の局所解は未対策）', '基準フレームを 5 回解く＋失敗時は解き直す\n（Phase 8〜10 の数秒を含む）'],
                       cpu_s=[539.9, 201.5, 370.6], wall_s=[66.9, 32.3, 122.6]))
sp.to_csv('fig_phase7_cpu.csv', index=False)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.barh(sp.方式, sp.cpu_s, color=['0.6', '#2ca02c', '#1f77b4']); ax.invert_yaxis()
for y, v in enumerate(sp.cpu_s): ax.text(v + 8, y, f'{v:.0f} s', va='center')
ax.set_xlabel('Phase 7 の CPU 時間の合計 [s]'); ax.set_xlim(0, 650)
fig.tight_layout(); fig.savefig('fig_phase7_cpu.png', dpi=120); plt.close(fig)
