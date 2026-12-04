"""O2 B と O2 A の食い違い（B−A）の切り分けの図。1 図 1 パネル、同じ名前の CSV を残す。
    python make_figs4.py
  fig_bma_by_star.png      : 星ごとの B−A（中央値）。K I を隠す前と後。夜ごとに色を分ける
  fig_comp_resid_red.png   : 比較光の波長解の残差（全線で当てた解）と 1 本抜きのずれ。O2 B / O2 A の範囲を塗る
  fig_bma_within_star.png  : 星の中のゆらぎ（星ごとの平均を引いた B−A）と、星の行・高度
"""
import glob, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
NC = {'20231028': '#1b9e77', '20231222': '#7570b3', '20230903': '#d95f02'}
HOT = {'2Ori', '58Aql'}

# ---- 1. 星ごとの B−A
rows = []
for n in NC:
    M = pd.read_csv(f'mask_ki_{n}.csv')
    M['BmA'] = M.O2_B - M.O2_A; M['BmA_mask'] = M.O2_B - M.O2_A_maskKI
    for s, g in M.groupby('Star_name'):
        k = len(g)
        rows.append(dict(night=n, star=s, n=k, hot=s in HOT,
                         BmA=g.BmA.median(), BmA_mask=g.BmA_mask.median(),
                         # 中央値の誤差: 1 枚なら当てはめ誤差、複数なら 1.25 σ / √n
                         err=(np.hypot(g.O2_B_err, g.O2_A_err).iloc[0] if k == 1 else 1.25 * g.BmA.std() / np.sqrt(k))))
S = pd.DataFrame(rows).sort_values(['night', 'BmA'])
S.to_csv('fig_bma_by_star.csv', index=False)
fig, ax = plt.subplots(figsize=(8.4, 4.6))
ylab = []
for i, r in enumerate(S.itertuples()):
    c = NC[r.night]
    ax.errorbar(r.BmA, i, xerr=r.err, fmt='o' if not r.hot else 's', color=c, mfc=c if not r.hot else 'white', ms=7, capsize=2)
    ax.plot(r.BmA_mask, i, 'x', color='k', ms=6)
    ylab.append(f'{r.night}  {r.star}（{r.n} 枚）')
ax.set_yticks(range(len(S))); ax.set_yticklabels(ylab, fontsize=9)
ax.axvline(0, color='0.6', lw=0.8)
ax.set_xlabel('B−A = δ(O$_2$ B) − δ(O$_2$ A) [Å]（星ごとの中央値）')
from matplotlib.lines import Line2D
h = [Line2D([], [], color=c, marker='o', ls='', label=n) for n, c in NC.items()] + \
    [Line2D([], [], color='0.3', marker='s', mfc='white', ls='', label='高温星（標準星）'),
     Line2D([], [], color='k', marker='x', ls='', label='K I を隠して当て直した値')]
ax.legend(handles=h, bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_bma_by_star.png', dpi=120); plt.close(fig)

# ---- 2. 比較光の残差（赤い端）
rows = []
for n in ['20231028', '20231222']:
    fs = sorted(glob.glob(f'{DB}/{n}/*_1dim_comp.csv'))
    c = wa.fit_comp(pd.read_csv(fs[0], index_col=0).Counts, diagnose=True)['components']
    c = c[(c.wl_eff > 6600) & (c.wl_eff < 7800) & c.resid_A.notna()]
    for r in c.itertuples():
        rows.append(dict(night=n, kind='全線で当てた解の残差', wl=r.wl_eff, dA=r.resid_A, label=r.label))
    L = pd.read_csv(f'loo_red_{n}.csv').groupby('line').free_shift_A.median()
    for wl, v in L.items():
        rows.append(dict(night=n, kind='1 本抜いたときのずれ', wl=wl, dA=v, label=f'Ar {wl:.2f}'))
R = pd.DataFrame(rows); R.to_csv('fig_comp_resid_red.csv', index=False)
fig, ax = plt.subplots(figsize=(8.4, 4.0))
for b, (lo, hi) in {'O$_2$ B': (6820, 6960), 'O$_2$ A': (7540, 7740)}.items():
    ax.axvspan(lo, hi, color='0.9', zorder=0); ax.text((lo + hi) / 2, 1.6, b, ha='center', fontsize=10)
for n in ['20231028', '20231222']:
    g = R[(R.night == n) & (R.kind == '全線で当てた解の残差')]
    ax.plot(g.wl, g.dA, 'o', color=NC[n], ms=5, label=f'{n} 全線で当てた解の残差')
    g = R[(R.night == n) & (R.kind == '1 本抜いたときのずれ')]
    ax.plot(g.wl, g.dA, 'D', color=NC[n], mfc='white', ms=7, label=f'{n} 1 本抜いたときのずれ')
ax.axhline(0, color='0.5', lw=0.8); ax.set_ylim(-1.9, 1.9)
ax.set_xlabel('波長 [Å]'); ax.set_ylabel('比較光の線の位置のずれ [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_comp_resid_red.png', dpi=120); plt.close(fig)

# ---- 3. 星の中のゆらぎ
D = pd.read_csv('bma_frames.csv', dtype={'night': str})
G = D.groupby(['night', 'Star_name'])
D = D[G.BmA.transform('size') >= 10].copy()
G = D.groupby(['night', 'Star_name'])
D['dBmA'] = D.BmA - G.BmA.transform('mean'); D['drow'] = D.row_B - G.row_B.transform('mean'); D['dalt'] = D.alt_deg - G.alt_deg.transform('mean')
D = D[D.O2_B_err < 1.5]  # 当てはめ誤差の大きいフレーム（主に薄雲の UX Ari）は除く
D[['night', 'Star_name', 'Name_1dim', 'BmA', 'dBmA', 'row_B', 'drow', 'alt_deg', 'dalt']].to_csv('fig_bma_within_star.csv', index=False)
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for n, g in D.groupby('night'):
    ax.plot(g.dalt, g.dBmA, '.', color=NC[n], alpha=0.6, label=n)
r = D.dalt.corr(D.dBmA)
ax.axhline(0, color='0.5', lw=0.8)
ax.set_xlabel('高度（星ごとの平均からの差）[度]'); ax.set_ylabel('B−A（星ごとの平均からの差）[Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False, title=f'r = {r:.2f}（{len(D)} 枚）')
fig.tight_layout(); fig.savefig('fig_bma_within_star.png', dpi=120); plt.close(fig)
print('done', len(S), len(R), len(D), round(r, 3), round(D.drow.corr(D.dBmA), 3))
