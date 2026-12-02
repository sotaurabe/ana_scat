"""帯ごとのずれ δ（夜の中央値）を帯の波長に対して描き、直線で Hα まで外挿する（1 図 1 パネル + CSV）。

    TELLURIC_MODEL=lbl_scat python plot_delta_vs_wavelength.py
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
MODEL = os.environ.get('TELLURIC_MODEL', 'lbl_scat'); SUF = '' if MODEL == 'skycalc' else '_' + MODEL
HA = 6562.8
LAM = {'O2_gamma': 6290.0, 'O2_B': 6890.0, 'H2O_7200': 7250.0, 'O2_A': 7640.0}   # 帯の吸収の重心のおよその波長 [Å]
NIGHTS = {'20230723': ('2023-07-23 IM Peg', '#d62728'), '20220903': ('2022-09-03 II Peg', '#1f77b4')}

rows = []
fig, ax = plt.subplots(figsize=(7.5, 4.3))
ax.axhline(0, color='k', lw=0.6)
ax.axvline(HA, color='k', lw=0.8, ls=':')
for night, (lab, col) in NIGHTS.items():
    f = os.path.join(OUT, f'telluric_delta_{night}{SUF}.csv')
    if not os.path.exists(f):
        continue
    df = pd.read_csv(f)
    x, y, e = [], [], []
    for b, lam in LAM.items():
        if f'{b}_delta_A' not in df:
            continue
        d = df.loc[~df[f'{b}_at_edge'].astype(bool), f'{b}_delta_A'].dropna()   # 格子の端に張り付いた解は除く
        mad = 1.4826 * np.median(np.abs(d - d.median()))
        x.append(lam); y.append(d.median()); e.append(1.2533 * mad / np.sqrt(len(d)))
        rows.append(dict(night=night, band=b, lambda_A=lam, median_delta_A=d.median(), err_A=e[-1], n=len(d), n_edge=int(df[f'{b}_at_edge'].astype(bool).sum())))
    x, y, e = map(np.array, (x, y, e))
    c, cov = np.polyfit(x - HA, y, 1, w=1 / e, cov='unscaled')
    c3 = np.polyfit(x[1:] - HA, y[1:], 1, w=1 / e[1:]) if 'O2_gamma' in LAM and len(x) == 4 else c   # γ 帯なし（外挿）
    xx = np.linspace(HA - 50, 7700, 50)
    ax.plot(xx, np.polyval(c, xx - HA), '-', color=col, lw=1)
    ax.errorbar(x, y, yerr=e, fmt='o', color=col, ms=7, capsize=3, label=lab)
    ax.plot([HA], [c[1]], 'D', color=col, mfc='white', ms=8)
    resid = y - np.polyval(c, x - HA)
    rows.append(dict(night=night, band='fit_at_Ha', lambda_A=HA, median_delta_A=c[1], err_A=np.sqrt(cov[1, 1]), without_gamma_at_Ha_A=c3[1],
                     slope_A_per_1000A=c[0] * 1000, max_abs_resid_A=np.abs(resid).max()))
ax.text(HA, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
ax.set_xlabel('波長 [Å]'); ax.set_ylabel('ずれ δ [Å]')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.07), ncol=2, frameon=False)
name = f'fig_delta_vs_wavelength{SUF}'
fig.savefig(os.path.join(OUT, name + '.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(rows).to_csv(os.path.join(OUT, name + '.csv'), index=False)
print(pd.DataFrame(rows).round(3).to_string())
