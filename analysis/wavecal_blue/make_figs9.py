"""Confluence「波長較正の精度改善③Hα以外のバルマー線」用の図。1 図 1 パネル、同じ名前の CSV。
    python make_figs9.py schematic   →  fig_delta_split_schematic.png / .csv
    python make_figs9.py result      →  fig_balmer_error_before_after.png / .csv（再解析のあとに）

fig_delta_split_schematic : 補正 δ(λ) の形（20231222 の σ Gem）。3 帯の δ、赤い側の直線、青い側の一定値、旧方式の外挿
fig_balmer_error_before_after : 標準星の Balmer 線の位置の誤差 Δλ（Hα の速度を基準にした予測位置からのずれ）。旧出力と新出力
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import telluric_corr as tc
exec(open(os.path.join(HERE, 'blue_offset_eval.py')).read().split('rows = []')[0])   # center, BAL, C だけを使う
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
NC = {'20220903': '#e7298a', '20230723': '#66a61e', '20231028': '#1b9e77', '20231222': '#7570b3'}
os.chdir(HERE)
what = sys.argv[1] if len(sys.argv) > 1 else 'schematic'

if what == 'schematic':
    T = pd.read_csv('/Users/urabesouta/Desktop/lab/ana_scat_v8_db/20231222/telluric_frames.csv')
    ns = tc.night_solution(T[T.Star_name == 'sig Gem'])
    d0, d1 = ns['delta0_A'], ns['delta1_A_per_1000A'] / 1000
    lam = np.arange(3900, 7800, 5.0)
    D = pd.DataFrame(dict(lam_A=lam, delta_night_split_A=tc.delta_split(lam, d0, d1, d0), delta_night_old_A=d0 + d1 * (lam - tc.HA)))
    D.to_csv('fig_delta_split_schematic.csv', index=False)
    bands = pd.DataFrame([dict(band=b, lam_A=tc.LAM_C[b], delta_A=ns[f'{b}_median_A'], err_A=ns[f'{b}_median_err_A']) for b in tc.BANDS])
    bands.to_csv('fig_delta_split_schematic_bands.csv', index=False)
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.axvspan(*tc.JOIN_A, color='0.92', zorder=0)
    ax.plot(D.lam_A, D.delta_night_old_A, '--', color='0.55', lw=1.5)
    ax.plot(D.lam_A, D.delta_night_split_A, '-', color='#d62728', lw=2)
    ax.errorbar(bands.lam_A, bands.delta_A, yerr=bands.err_A, fmt='o', color='k', ms=6, capsize=2)
    for k, w in BAL.items():
        ax.axvline(w, color='#1f77b4', lw=0.8, ls=':')
        ax.text(w, ax.get_ylim()[1] if False else 9.3, k, ha='center', va='bottom', fontsize=9, color='#1f77b4')
    ax.set_ylim(-1, 10)
    ax.set_xlabel('波長 λ [Å]'); ax.set_ylabel('掛ける補正 δ(λ) [Å]')
    ax.legend(handles=[Line2D([], [], color='k', marker='o', ls='', label='大気吸収帯で測った δ\n（O$_2$ B, H$_2$O, O$_2$ A）'),
                       Line2D([], [], color='#d62728', lw=2, label='新（night_split）'),
                       Line2D([], [], color='0.55', ls='--', lw=1.5, label='旧（直線を全波長に外挿）'),
                       Line2D([], [], color='0.85', lw=8, label='つなぎの範囲\n5650–5850 Å')],
              bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
    fig.tight_layout(); fig.savefig('fig_delta_split_schematic.png', dpi=120); plt.close(fig)
    print('d0', round(d0, 2), 'd1 per 1000', round(d1 * 1000, 2))

if what == 'result':
    NIGHTS = {'20220903': '/Users/urabesouta/Desktop/lab/ana_scat_improve/sample_data/20220903',
              '20230723': '/Users/urabesouta/Desktop/lab/ana_scat_improve/sample_data/20230723',
              '20231028': '/Users/urabesouta/Desktop/lab/ana_scat_v8_db/20231028',
              '20231222': '/Users/urabesouta/Desktop/lab/ana_scat_v8_db/20231222'}
    BK = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db/_backup_0a656d9'
    rows = []
    for n, d in NIGHTS.items():
        f = [x for x in os.listdir(d) if x.startswith('standard_median_') and x.endswith('_wave.csv')][0]
        # 旧は v8（commit 0a656d9）の出力がある夜だけ。sample_data の 2 夜の旧出力は v8 より前の版で、Hδ が別の線を拾っている疑いがある
        old = [('旧', os.path.join(BK, n, 'wave', f), 70)] if n in ('20231028', '20231222') else []
        for tag, path, scan in old + [('新', os.path.join(d, f), 20)]:
            w = pd.read_csv(path, index_col=0).iloc[:, 0]
            cs = {k: center(w.index.values, w.values, lam0, scan=scan) for k, lam0 in BAL.items()}
            v_ha = C * (cs['Hα'][0] - BAL['Hα']) / BAL['Hα']
            for k, lam0 in BAL.items():
                pred = lam0 * (1 + v_ha / C)          # Hα と同じ速度なら来るはずの位置
                rows.append(dict(night=n, output=tag, line=k, lab_A=lam0, center_A=cs[k][0], err_A=cs[k][1],
                                 v_Ha_kms=v_ha, dlam_A=cs[k][0] - pred, dv_kms=C * (cs[k][0] - pred) / lam0))
    R = pd.DataFrame(rows); R.to_csv('fig_balmer_error_before_after.csv', index=False)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    off = {n: (i - 1.5) * 25 for i, n in enumerate(NIGHTS)}
    for (n, tag), g in R.groupby(['night', 'output']):
        g = g[g.line != 'Hα']
        ax.errorbar(g.lab_A + off[n], g.dlam_A, yerr=g.err_A, fmt='o' if tag == '新' else 's', color=NC[n],
                    mfc=NC[n] if tag == '新' else 'white', ms=7, capsize=2)
    ax.axhline(0, color='0.5', lw=0.8)
    for k in ['Hδ', 'Hγ', 'Hβ']:
        ax.text(BAL[k], 4.5, k, ha='center', fontsize=10)
    ax.set_ylim(-62, 8)
    ax.set_xlabel('静止波長 [Å]'); ax.set_ylabel('線の位置の誤差 Δλ [Å]')
    ax.legend(handles=[Line2D([], [], color=c, marker='o', ls='', label=n) for n, c in NC.items()] +
              [Line2D([], [], color='0.3', marker='s', mfc='white', ls='', label='旧（v8 の出力）'),
               Line2D([], [], color='0.3', marker='o', ls='', label='新（night_split）')],
              bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, frameon=False)
    fig.tight_layout(); fig.savefig('fig_balmer_error_before_after.png', dpi=120); plt.close(fig)
    print(R.pivot_table(index=['night', 'line'], columns='output', values='dlam_A').round(2).to_string())
