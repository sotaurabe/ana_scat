"""空の Hg 線のずれと、大気吸収帯（星の光）のずれを、波長に対して並べる（1 図 1 パネル + CSV）。

・大気吸収帯: analysis/telluric/out/telluric_delta_<night>_lbl_scat.csv（夜の中央値）と、B・H2O・A の 3 帯の直線
・空の Hg 線: out/hg_delta.csv（スカイの窓, 夜の中央値）。comp の線が無い 5850 Å より青い側は comp の波長解の外挿なので、
  comp の Ne I 5400.562 Å で測った外挿誤差 e(5400) を、5852 Å で 0 になる直線で割り振って差し引く:
      e(λ) = e(5400) · (5852.49 − λ) / (5852.49 − 5400.56)
  その誤差も誤差棒に足す。
"""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
TEL = os.path.join(HERE, '..', 'telluric', 'out')
HA = 6562.8
BANDS = {'O2_B': 6890.0, 'H2O_7200': 7250.0, 'O2_A': 7640.0}
HGW = {'Hg5461': 5460.735, 'Hg5770+5791': 5780.13}       # 2 本の組は平均の波長に置く
NIGHTS = {'20230723': ('2023-07-23', '#d62728'), '20220903': ('2022-09-03', '#1f77b4')}

hg = pd.read_csv(os.path.join(OUT, 'hg_delta.csv')); hg = hg[hg['kind'] == 'sky']
ex = pd.read_csv(os.path.join(OUT, 'comp_ne5400_extrapolation.csv')).set_index('night')
rows = []
fig, ax = plt.subplots(figsize=(8.0, 4.4))
ax.axhline(0, color='k', lw=0.6); ax.axvline(HA, color='k', lw=0.8, ls=':')
for night, (lab, col) in NIGHTS.items():
    td = pd.read_csv(os.path.join(TEL, f'telluric_delta_{night}_lbl_scat.csv'))
    xb = np.array(list(BANDS.values()))
    yb = np.array([td[f'{b}_delta_A'].median() for b in BANDS])
    eb = np.array([1.2533 * 1.4826 * np.median(np.abs(td[f'{b}_delta_A'] - td[f'{b}_delta_A'].median())) / np.sqrt(len(td)) for b in BANDS])
    c = np.polyfit(xb - HA, yb, 1)
    xx = np.linspace(5400, 7700, 50)
    ax.plot(xx, np.polyval(c, xx - HA), '-', color=col, lw=1)
    ax.errorbar(xb, yb, yerr=eb, fmt='o', color=col, ms=7, capsize=3, label=f'{lab} 大気吸収帯（星の光）')
    for b, x, y, e in zip(BANDS, xb, yb, eb):
        rows.append(dict(night=night, source='telluric', feature=b, lambda_A=x, delta_A=y, err_A=e))
    e54, e54e = ex.loc[int(night), 'extrap_err_A'], ex.loc[int(night), 'err_A']
    hx, hy, he = [], [], []
    for ln, lw in HGW.items():
        g = hg[(hg['night'] == int(night)) & (hg['line'] == ln)]['delta_A']
        stat = 1.2533 * 1.4826 * np.median(np.abs(g - g.median())) / np.sqrt(len(g))
        fr = (5852.49 - lw) / (5852.49 - 5400.562)
        y = g.median() - fr * e54; e = np.hypot(stat, fr * e54e)
        hx.append(lw); hy.append(y); he.append(e)
        rows.append(dict(night=night, source='sky_Hg', feature=ln, lambda_A=lw, delta_A=y, err_A=e, delta_raw_A=g.median(),
                         comp_extrap_corr_A=-fr * e54, telluric_line_at_lambda_A=np.polyval(c, lw - HA)))
    ax.errorbar(hx, hy, yerr=he, fmt='D', color=col, mfc='white', ms=7, capsize=3, label=f'{lab} 空の Hg 線（街明かり）')
    rows.append(dict(night=night, source='telluric_line', feature='at_Ha', lambda_A=HA, delta_A=c[1], slope_A_per_1000A=c[0] * 1000))
ax.text(HA, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
ax.set_xlabel('波長 [Å]'); ax.set_ylabel('ずれ δ [Å]')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.07), ncol=2, frameon=False, fontsize=10)
fig.savefig(os.path.join(OUT, 'fig_sky_vs_telluric.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, 'fig_sky_vs_telluric.csv'), index=False)
print(df.round(2).to_string())
