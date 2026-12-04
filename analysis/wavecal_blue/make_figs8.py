"""'night_split'（既定）を組み込んだあとの確かめの図。1 図 1 パネル、同じ名前の CSV。
    python make_figs8.py <新しい出力の夜のディレクトリ>
  fig_slope_photo_vs_telluric.png : 星ごとの目盛りの傾き。光球の吸収線（rv_slope_stars.csv）と大気吸収帯 O2 B − O2 A
  fig_balmer_dv_candidates.png    : 高温の標準星の Balmer 線の速度の Hα との差（青い側の補正の候補ごと, blue_offset_eval.csv）
  fig_balmer_new_vs_old.png       : 20231222 の標準星（2 Ori）の Balmer 線の速度。旧出力（v8 の _wave.csv）と新出力
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'blue_offset_eval.py')).read()
exec(src.split('rows = []')[0])   # blue_offset_eval.py の center, BAL, C だけを使う（評価そのものは走らせない）
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
NC = {'20231028': '#1b9e77', '20231222': '#7570b3', '20230903': '#d95f02'}
NEW = sys.argv[1] if len(sys.argv) > 1 else None
OLD = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db/20231222'

# ---- 1. 傾きの一致
S = pd.read_csv('rv_slope_stars.csv', dtype={'night': str})
S = S[(S.n >= 5)].copy()
S.to_csv('fig_slope_photo_vs_telluric.csv', index=False)
fig, ax = plt.subplots(figsize=(6.6, 4.8))
for r in S.itertuples():
    ax.errorbar(r.slope_tell, r.slope_ph, yerr=r.slope_ph_err, fmt='o', color=NC[r.night], ms=7, capsize=2)
    off = {('20231028', 'HR1099'): (-52, 6), ('20231028', 'IM Peg'): (6, -12), ('20230903', 'II Peg'): (-46, 6)}.get((r.night, r.star), (6, -3))
    ax.annotate(f'{r.star}（{r.night[4:6]}/{r.night[6:]}）', (r.slope_tell, r.slope_ph), xytext=off, textcoords='offset points', fontsize=8)
lim = [-6, 2.5]; ax.plot(lim, lim, color='0.6', lw=0.8); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel('大気吸収帯から: −(δ$_B$ − δ$_A$)/750 Å [Å/1000 Å]')
ax.set_ylabel('光球の吸収線から（R1–R5, 5930–7560 Å）[Å/1000 Å]')
ax.legend(handles=[Line2D([], [], color=c, marker='o', ls='', label=n) for n, c in NC.items()],
          bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_slope_photo_vs_telluric.png', dpi=120); plt.close(fig)

# ---- 2. 青い側の補正の候補
R = pd.read_csv('blue_offset_eval.csv', dtype={'night': str})
R.to_csv('fig_balmer_dv_candidates.csv', index=False)
CAND = {'none': '補正なし（comp だけ）', 'O2A': 'O$_2$ A の値（一定）', 'line_Ha': '直線の Hα での値（一定）= 採用', 'line': '直線をそのまま外挿（旧）'}
fig, ax = plt.subplots(figsize=(7.6, 4.4))
mk = {'Hβ': 'o', 'Hγ': 's', 'Hδ': '^'}
for j, (cn, lab) in enumerate(CAND.items()):
    for r in R[R.cand == cn].itertuples():
        x = j + {'20231028': -0.2, '20231222': 0.0, '20230903': 0.2}[r.night]
        ax.errorbar(x, r.dv_kms, yerr=r.err_kms, fmt=mk[r.line], color=NC[r.night], ms=6, capsize=2)
ax.axhline(0, color='0.5', lw=0.8)
ax.set_xticks(range(len(CAND))); ax.set_xticklabels([CAND[k].replace('（', '\n（') for k in CAND], fontsize=8)
ax.set_ylabel('Balmer 線の速度 − Hα の速度 [km/s]')
ax.legend(handles=[Line2D([], [], color=c, marker='o', ls='', label=f'{n}（{"58 Aql" if n == "20230903" else "2 Ori"}）') for n, c in NC.items()] +
          [Line2D([], [], color='0.3', marker=m, ls='', label=k) for k, m in mk.items()],
          bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig('fig_balmer_dv_candidates.png', dpi=120); plt.close(fig)

# ---- 3. 新旧の出力（20231222 の標準星）
if NEW:
    rows = []
    for tag, d in [('旧（v8 の出力）', OLD), ('新（night_split）', NEW)]:
        w = pd.read_csv(os.path.join(d, 'standard_median_10s_wave.csv'), index_col=0).iloc[:, 0]
        for k, lam0 in BAL.items():
            c, e = center(w.index.values, w.values, lam0, scan=(70 if tag.startswith('旧') else 20))   # 旧は青い側が数十 Å ずれているので広く探す
            rows.append(dict(output=tag, line=k, lab_A=lam0, center_A=c, err_A=e, v_kms=C * (c - lam0) / lam0, err_kms=C * e / lam0))
    B = pd.DataFrame(rows); B.to_csv('fig_balmer_new_vs_old.csv', index=False)
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    g = B[B.output == '新（night_split）']
    ax.errorbar(g.lab_A, g.v_kms, yerr=g.err_kms, fmt='o-', color=NC['20231222'], ms=7, capsize=2)
    ax.axhline(g[g.line == 'Hα'].v_kms.iloc[0], color=NC['20231222'], ls=':', lw=1)
    for k, lam0 in BAL.items():
        ax.annotate(k, (lam0, g[g.line == k].v_kms.iloc[0]), xytext=(0, 10), textcoords='offset points', ha='center', fontsize=9)
    ax.set_ylim(-50, 200)
    ax.set_xlabel('静止波長 [Å]'); ax.set_ylabel('視線速度（太陽系重心）[km/s]')
    fig.tight_layout(); fig.savefig('fig_balmer_new_vs_old.png', dpi=120); plt.close(fig)
    print(B.pivot_table(index='line', columns='output', values='v_kms').round(0).to_string())
