"""stack_test.py を複数の夜・天体で流した結果をまとめる（2026-12-16）。1 図 1 パネル、同名の CSV を out/ に出す。

    python stack_all_figs.py

各組（夜・天体）について、N 枚を足してから当てた δ(Hα) のアラン偏差 σ_A(τ)（τ = N × 露光時間）を求め、
    σ_A(τ)² = a² · (t_exp / τ) + b²
を重み付きで当てる。a は 1 枚あたりの雑音、b は積算しても減らない部分（夜の中の本物の変化や系統誤差）の大きさ。
雑音と下げ止まりが等しくなる積算時間 τ* = t_exp · a² / b² を「それ以上足しても得をしない時間」とする。
  fig_delta_allan_all   : 全組の σ_A(τ)
  fig_delta_allan_norm  : σ_A / a を N に対して（雑音だけなら 1/√N の線に乗る）
  fig_delta_tau_star_full: 組ごとの τ*（掲載しない。差の数が 2〜5 個の組が多く、b と τ* が決まらない）
  fig_delta_a_vs_noise  : 1 枚の雑音 a と、帯の中の画素ごとの雑音（フレーム間の差から実測）の関係
  fig_delta_fail_vs_noise: 3 帯がそろわないフレームの割合と、画素ごとの雑音
"""
import os, glob, re
import numpy as np, pandas as pd
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
C, HA = 299792.458, 6562.8
FIX = {'HR1099': '#1f77b4', 'UXAri': '#d62728'}
OTHER = ['#2ca02c', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf', '#ff7f0e', '#393b79']
EXP = {('20230723', 'IMPeg'): 60, ('20231222', 'UXAri'): 60, ('20231222', 'sigGem'): 10, ('20231222', 'IIPeg'): 60,
       ('20231222', 'VYAri'): 60, ('20231222', 'LYCMa'): 120, ('20231028', 'IMPeg'): 30, ('20231028', 'IIPeg'): 60,
       ('20231028', 'HR1099'): 30, ('20220903', 'IIPeg'): 120, ('20231228', 'IGRJ06074+2205'): 300}
NAME = {'IMPeg': 'IM Peg', 'UXAri': 'UX Ari', 'sigGem': 'σ Gem', 'IIPeg': 'II Peg', 'VYAri': 'VY Ari', 'LYCMa': 'LY CMa',
        'HR1099': 'HR 1099', 'IGRJ06074+2205': 'IGR J06074'}


def adev(y):
    y = np.asarray(y, float); y = y[np.isfinite(y)]
    return (np.sqrt(0.5 * np.mean(np.diff(y) ** 2)) if len(y) > 1 else np.nan), len(y) - 1


runs = []
for f in sorted(glob.glob(os.path.join(OUT, 'stack_test_*_stack.csv'))):
    tag = re.sub(r'^stack_test_|_stack\.csv$', '', os.path.basename(f))
    night, star = (tag.split('_', 1) + ['IMPeg'])[:2]
    if (night, star) not in EXP:
        continue
    st = pd.read_csv(f); fr = pd.read_csv(f.replace('_stack.csv', '_frames.csv'))
    rows = []
    for N, g in st.groupby('N'):
        a, k = adev(g['delta_ha_A'])
        if k >= 2:
            rows.append(dict(N=N, adev_A=a, n_diff=k, err_A=a / np.sqrt(2 * k), fit_err_A=g['err_ha_A'].median()))
    d = pd.DataFrame(rows)
    t_exp = EXP[(night, star)]
    tau = d.N.values * t_exp
    w = 1 / d.err_A.values

    def res(p):
        return (np.sqrt(p[0] ** 2 * t_exp / tau + p[1] ** 2) - d.adev_A.values) * w
    p = least_squares(res, [min(d.adev_A.iloc[0], 40), 0.05], bounds=([0, 0], [50, 50])).x
    a1, b = abs(p[0]), abs(p[1])
    tau_star = t_exp * a1 ** 2 / b ** 2 if b > 1e-4 else np.inf
    frac_edge = float((fr['n_band'] < 3).mean())
    runs.append(dict(night=night, star=star, label=f'{night[:4]}-{night[4:6]}-{night[6:]} {NAME.get(star, star)}（{t_exp} s）',
                     t_exp_s=t_exp, n_frames=len(fr), a_A=a1, b_A=b, tau_star_min=tau_star / 60,
                     a_kms=C * a1 / HA, b_kms=C * b / HA, frac_frames_lt3bands=frac_edge,
                     counts_med_O2A=float(fr['O2_A_counts_med'].median()), d=d))
R = sorted(runs, key=lambda r: r['a_A'])
ci = 0
for r in R:
    r['col'] = FIX.get(r['star']) or OTHER[ci % len(OTHER)]; ci += 0 if r['star'] in FIX else 1

# 1. 全組の σ_A(τ)
fig, ax = plt.subplots(figsize=(6.8, 4.4)); rows = []
for r in R:
    d = r['d']; tmin = d.N * r['t_exp_s'] / 60
    ax.errorbar(tmin, d.adev_A, yerr=d.err_A, fmt='o-', color=r['col'], ms=4, lw=1.2, capsize=2, label=r['label'])
    for _, q in d.iterrows():
        rows.append(dict(night=r['night'], star=r['star'], t_exp_s=r['t_exp_s'], N=q.N, t_int_min=q.N * r['t_exp_s'] / 60,
                         adev_A=q.adev_A, adev_err_A=q.err_A, n_diff=q.n_diff, fit_err_A=q.fit_err_A))
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('積算時間 $\\tau$ [分]'); ax.set_ylabel('$\\delta$(H$\\alpha$) のばらつき $\\sigma_A$ [Å]')
sec = ax.secondary_yaxis('right', functions=(lambda a: C * a / HA, lambda v: v * HA / C)); sec.set_ylabel('[km/s]')
ax.legend(loc='upper left', bbox_to_anchor=(1.13, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_delta_allan_all.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'fig_delta_allan_all.csv'), index=False)

# 2. 規格化
fig, ax = plt.subplots(figsize=(6.8, 4.4)); nn = np.array([1, 64])
ax.plot(nn, 1 / np.sqrt(nn), '--', color='0.4', lw=1.5, label='雑音だけの場合 $1/\\sqrt{N}$')
rows = []
for r in R:
    d = r['d']
    ax.errorbar(d.N * (1 + 0.03 * (R.index(r) - len(R) / 2)), d.adev_A / r['a_A'], yerr=d.err_A / r['a_A'], fmt='o-', color=r['col'],
                ms=4, lw=1.0, capsize=2, label=r['label'])
    for _, q in d.iterrows():
        rows.append(dict(night=r['night'], star=r['star'], N=q.N, adev_over_a=q.adev_A / r['a_A'], err=q.err_A / r['a_A']))
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xticks([1, 2, 4, 8, 16, 32, 64]); ax.set_xticklabels(['1', '2', '4', '8', '16', '32', '64'])
ax.set_xlabel('積算枚数 N'); ax.set_ylabel('$\\sigma_A\\,/\\,a$（1 枚の雑音で割った値）')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_delta_allan_norm.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'fig_delta_allan_norm.csv'), index=False)

# 3. τ* と下げ止まり b
S = pd.DataFrame([{k: v for k, v in r.items() if k != 'd'} for r in R])
S.drop(columns='col').to_csv(os.path.join(OUT, 'fig_delta_tau_star_full.csv'), index=False)
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for r in R:
    ts = min(r['tau_star_min'], 300)
    ax.plot(r['b_kms'], ts, 'o', color=r['col'], ms=8, mec='k' if r['tau_star_min'] < 300 else r['col'],
            mfc=r['col'] if r['tau_star_min'] < 300 else 'none', label=r['label'])
ax.set_yscale('log'); ax.set_xlabel('積算しても減らない部分 $b$ [km/s]'); ax.set_ylabel('$\\tau^*$ [分]（300 分以上は 300 に置く）')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_delta_tau_star_full.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
print(S.drop(columns='col').round(3).to_string())


# 4. 1 枚の雑音 a と画素ごとの雑音
for r in R:
    tag = r['night'] if (r['night'] == '20230723' and r['star'] == 'IMPeg') else f"{r['night']}_{r['star']}"
    z = np.load(os.path.join(OUT, f'stack_test_{tag}_resid.npz')); v = []
    for bnd in ['O2_B', 'H2O_7200', 'O2_A']:
        Rr = z[bnd + '_R']; dd = np.diff(Rr, axis=0) / np.sqrt(2)
        v.append(np.nanmedian(1.4826 * np.nanmedian(np.abs(dd - np.nanmedian(dd, 0)), 0)))
    r['noise_pct'] = 100 * float(np.mean(v))
ok = [r for r in R if r['frac_frames_lt3bands'] < 0.1]
kk = np.median([r['a_A'] / r['noise_pct'] for r in ok if r['t_exp_s'] >= 30])
fig, ax = plt.subplots(figsize=(6.4, 4.4)); xx = np.array([0.8, 1000])
ax.plot(xx, kk * xx, '--', color='0.4', label=f'$a$ = {kk:.2f} Å × 画素の雑音 [%]（露光 30 s 以上の組の中央値）')
for r in R:
    good = r['frac_frames_lt3bands'] < 0.1
    ax.plot(r['noise_pct'], r['a_A'], 'o', ms=8, color=r['col'], mfc=r['col'] if good else 'none', label=r['label'] + ('' if good else '（当てはめが崩れる）'))
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(0.8, 1000)
ax.set_xlabel('帯の中の画素ごとの雑音（1 枚）[連続光の %]'); ax.set_ylabel('1 枚の $\\delta$(H$\\alpha$) の雑音 $a$ [Å]')
sec = ax.secondary_yaxis('right', functions=(lambda a: C * a / HA, lambda v: v * HA / C)); sec.set_ylabel('[km/s]')
ax.legend(loc='upper left', bbox_to_anchor=(1.15, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_delta_a_vs_noise.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
T = pd.DataFrame([{k: r[k] for k in ['night', 'star', 't_exp_s', 'n_frames', 'counts_med_O2A', 'noise_pct', 'a_A', 'a_kms', 'frac_frames_lt3bands']} for r in R])
T['a_over_noise'] = T.a_A / T.noise_pct
T.to_csv(os.path.join(OUT, 'fig_delta_a_vs_noise.csv'), index=False)

# 5. 当てはめが崩れる割合
fig, ax = plt.subplots(figsize=(6.4, 4.0))
for r in R:
    ax.plot(r['noise_pct'], 100 * r['frac_frames_lt3bands'], 'o', ms=8, color=r['col'], label=r['label'])
ax.axvline(5, color='0.4', ls=':')
ax.set_xscale('log'); ax.set_xlim(0.8, 1000)
ax.set_xlabel('帯の中の画素ごとの雑音（1 枚）[連続光の %]'); ax.set_ylabel('3 帯がそろわないフレーム [%]')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_delta_fail_vs_noise.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
T[['night', 'star', 'noise_pct', 'frac_frames_lt3bands']].to_csv(os.path.join(OUT, 'fig_delta_fail_vs_noise.csv'), index=False)
print(T.round(3).to_string()); print('k', kk)
