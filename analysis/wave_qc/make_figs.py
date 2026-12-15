"""天体フレームから見積もった波長決定精度（scat_archive/wave_qc.py）の図。入力: wave_photo_all.csv（全夜・全天体の測定）"""
import sys, os
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/scat_archive')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
from scat_archive import wave_qc as W
O = os.path.dirname(os.path.abspath(__file__)) + '/'
D = pd.read_csv(O + 'wave_photo_all.csv', dtype={'night': str})
COL = {'Hb': '#17becf', 'Hg': '#1f77b4', 'Hd': '#9467bd'}
JA = {'Hb': 'Hβ', 'Hg': 'Hγ', 'Hd': 'Hδ'}

# 図 1: 星ごとの r_赤 の中央値（閾値が自然な隙間にあること）
g = D.groupby('star').agg(n=('night', 'size'), r_red=('r_red', 'median')).sort_values('r_red')
g.to_csv(O + 'fig_r_red_by_star.csv')
fig, ax = plt.subplots(figsize=(7, 9))
c = np.where(g.r_red >= W.R_MIN, '#2ca02c', '#7f7f7f')
ax.barh(range(len(g)), g.r_red, color=c)
ax.set_yticks(range(len(g))); ax.set_yticklabels([f'{s}（{n}）' for s, n in zip(g.index, g.n)], fontsize=8)
ax.axvline(W.R_MIN, color='r', ls='--')
ax.set_xlabel('赤い窓の r の中央値（星ごと。夜ごとの値の中央値）'); ax.set_xlim(0, 1); ax.set_ylim(-0.6, len(g) - 0.4)
fig.tight_layout(); fig.savefig(O + 'fig_r_red_by_star.png', dpi=120)

# 図 2: 夜・天体ごとの r_赤 の分布
fig, ax = plt.subplots(figsize=(7, 4))
b = np.linspace(-0.2, 1, 61)
h, _ = np.histogram(D.r_red.clip(-0.2, 1), b)
pd.DataFrame(dict(bin_lo=b[:-1], bin_hi=b[1:], n=h)).to_csv(O + 'fig_r_red_hist.csv', index=False)
ax.stairs(h, b, color='k'); ax.axvline(W.R_MIN, color='r', ls='--')
ax.set_xlabel('赤い窓の r（合成スペクトルが説明する分散の割合）'); ax.set_ylabel('夜・天体の数')
fig.tight_layout(); fig.savefig(O + 'fig_r_red_hist.png', dpi=120)

# 図 3: 線ごとの E（符号つき）の分布（使う夜・天体）
S = W.combine(D.assign(version=D.version.fillna('')), pd.DataFrame())
u = S[S.used & S.line.isin(['Hb', 'Hg', 'Hd'])]
u[['night', 'star', 'line', 'E_A', 'E_err_A']].to_csv(O + 'fig_E_hist.csv', index=False)
fig, ax = plt.subplots(figsize=(7, 4))
b = np.linspace(-5, 5, 81)
for k in ['Hb', 'Hg', 'Hd']:
    e = u[u.line == k].E_A
    ax.hist(e.clip(-5, 5), b, histtype='step', color=COL[k], lw=1.5,
            label=f'{JA[k]}（{len(e)}）中央値 {e.median():+.2f} Å')
ax.axvline(0, color='#999', ls=':')
ax.set_xlabel('赤い側に対する目盛りの食い違い $E$ [Å]'); ax.set_ylabel('夜・天体の数')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9)
fig.tight_layout(); fig.savefig(O + 'fig_E_hist.png', dpi=120)

# 図 4: 星ごとの E の中央値（スペクトル型の違う星で同じか → 合成スペクトルの偏りの目安）
m = u.groupby(['star', 'line']).E_A.agg(['median', 'size']).reset_index()
m = m[m['size'] >= 5]
m.to_csv(O + 'fig_E_by_star.csv', index=False)
order = m.groupby('star')['size'].sum().sort_values(ascending=False).index
fig, ax = plt.subplots(figsize=(9, 4))
for i, k in enumerate(['Hb', 'Hg', 'Hd']):
    mm = m[m.line == k].set_index('star').reindex(order)
    ax.plot(np.arange(len(order)) + (i - 1) * 0.2, mm['median'], 'o', color=COL[k], label=JA[k])
ax.axhline(0, color='#999', ls=':')
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=60, ha='right', fontsize=8)
ax.set_ylabel('星ごとの $E$ の中央値 [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
fig.tight_layout(); fig.savefig(O + 'fig_E_by_star.png', dpi=120)

T = W.summary(S); T.to_csv(O + 'summary_blue_E_only.csv', index=False); print(T.round(2).to_string())
