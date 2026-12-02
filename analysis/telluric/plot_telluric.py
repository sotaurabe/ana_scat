"""measure_telluric.py の結果を図にする（1 図 1 パネル、図と同名の CSV）。

    python plot_telluric.py [night]
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
HERE = os.path.dirname(os.path.abspath(__file__))
NIGHT = sys.argv[1] if len(sys.argv) > 1 else '20230723'
OUT = os.path.join(HERE, 'out')
C_KMS = 299792.458
COL = {'O2_B': '#1f77b4', 'H2O_7200': '#2ca02c', 'O2_A': '#9467bd'}
NAME = {'O2_B': 'O$_2$ B 帯（6870 Å）', 'H2O_7200': 'H$_2$O（7200 Å）', 'O2_A': 'O$_2$ A 帯（7600 Å）'}


def save(fig, name, df):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
    df.to_csv(os.path.join(OUT, name + '.csv'), index=False); print('saved', name)


df = pd.read_csv(os.path.join(OUT, f'telluric_delta_{NIGHT}.csv'), parse_dates=['t'])
bands = [b for b in COL if f'{b}_delta_A' in df]

# (1) δ の時間変化（帯ごと）
fig, ax = plt.subplots(figsize=(8.5, 4.2))
ax.axhline(0, color='k', lw=0.6)
rows = []
for b in bands:
    d = df[f'{b}_delta_A']; sm = d.rolling(11, center=True, min_periods=5).median()
    ax.plot(df['t'], d, 'o', ms=3, color=COL[b], alpha=0.35)
    ax.plot(df['t'], sm, '-', lw=2, color=COL[b], label=NAME[b])
    rows.append(pd.DataFrame({'t': df['t'], 'band': b, 'delta_A': d, 'delta_err_A': df[f'{b}_delta_err_A'], 'running_median_11': sm}))
ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
ax.set_xlabel(f'UT（{NIGHT[:4]}-{NIGHT[4:6]}-{NIGHT[6:]}）'); ax.set_ylabel('ずれ δ [Å]')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=3, frameon=False)
save(fig, f'fig_telluric_delta_vs_time_{NIGHT}', pd.concat(rows))

# (2) B 帯と A 帯のずれのフレームごとの相関（同じように動けば本物の動き、無相関なら測定ノイズ）
if 'O2_A' in bands:
    x0 = df['O2_B_delta_A'] - df['O2_B_delta_A'].median(); y0 = df['O2_A_delta_A'] - df['O2_A_delta_A'].median()
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.axhline(0, color='k', lw=0.5); ax.axvline(0, color='k', lw=0.5)
    ax.plot(x0, y0, 'o', ms=4, color='#1f77b4')
    lim = np.nanpercentile(np.abs(np.r_[x0, y0]), 98) * 1.15
    ax.plot([-lim, lim], [-lim, lim], ':', color='gray', lw=0.8)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect('equal')
    ax.set_xlabel('B 帯の δ − 中央値 [Å]'); ax.set_ylabel('A 帯の δ − 中央値 [Å]')
    save(fig, f'fig_telluric_B_vs_A_{NIGHT}', pd.DataFrame({'frame': df['frame'], 'dB_rel_A': x0, 'dA_rel_A': y0}))

# (3) 当てはめの例（B 帯）
ex = os.path.join(OUT, f'telluric_example_fit_{NIGHT}_O2_B.csv')
if os.path.exists(ex):
    e = pd.read_csv(ex)
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.plot(e['lambda_A'], e['counts'], 'k.', ms=6)
    ax.plot(e['lambda_A'][~e['used']], e['counts'][~e['used']], 'x', color='gray', ms=8)
    ax.plot(e['lambda_A'], e['model'], '-', color='#d62728', lw=1.5)
    ax.set_xlabel('波長 [Å]（comp で較正）'); ax.set_ylabel('カウント')
    save(fig, f'fig_telluric_example_fit_{NIGHT}_O2_B', e)

# 数値のまとめ
summ = []
for b in bands:
    d = df[f'{b}_delta_A']; e = df[f'{b}_delta_err_A']
    summ.append(dict(band=b, n=int(d.notna().sum()), median_A=d.median(), median_kms_at_Ha=d.median() / 6562.8 * C_KMS,
                     robust_std_A=1.4826 * np.median(np.abs(d - d.median())), median_err_A=e.median(),
                     err_of_night_mean_A=1.2533 * 1.4826 * np.median(np.abs(d - d.median())) / np.sqrt(d.notna().sum())))
if 'O2_A' in bands:
    summ.append(dict(band='corr(B,A)', n=len(df), median_A=np.corrcoef(df['O2_B_delta_A'], df['O2_A_delta_A'])[0, 1]))
s = pd.DataFrame(summ); s.to_csv(os.path.join(OUT, f'telluric_summary_{NIGHT}.csv'), index=False)
print(s.round(3).to_string())
