"""stack_test.py の結果を図にする（2026-12-16）。1 図 1 パネル、同名の CSV を out/ に出す。

    python stack_figs.py [night]
  fig_delta_allan_<night>      : δ(Hα) のばらつき（アラン偏差）と当てはめの誤差を、積算時間に対して
  fig_delta_resid_split_<night>: 当てはめ残差を「全フレームで共通の形」と「フレームごとに変わる部分」に分けた大きさ（帯ごと）
  fig_delta_extrap_<night>     : 3 帯の δ から直線で Hα へ外挿したときの 1σ の幅（1 枚の場合）
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
NIGHT = sys.argv[1] if len(sys.argv) > 1 else '20230723'
C, HA, EXP = 299792.458, 6562.8, 60.0
COL = '#d62728'     # IM Peg（UX Ari と同じ赤ではないが、2023-07-23 の図で使ってきた色に揃える）
fr = pd.read_csv(os.path.join(OUT, f'stack_test_{NIGHT}_frames.csv'))
st = pd.read_csv(os.path.join(OUT, f'stack_test_{NIGHT}_stack.csv'))
NS = sorted(st.N.unique())


def adev(y):
    y = np.asarray(y, float); y = y[np.isfinite(y)]
    return np.sqrt(0.5 * np.mean(np.diff(y) ** 2)), len(y) - 1


# 1. アラン偏差
rows = []
s1 = adev(fr['delta_ha_A'])[0]
for N in NS:
    y = fr['delta_ha_A'].values; n = len(y) // N
    a_mean, k = adev(np.nanmean(y[:n * N].reshape(n, N), 1))
    a_stack, _ = adev(st.loc[st.N == N, 'delta_ha_A'])
    rows.append(dict(N=N, t_int_min=N * EXP / 60, n_diff=k, adev_mean_of_frames_A=a_mean, adev_stacked_fit_A=a_stack,
                     adev_err_A=a_stack / np.sqrt(2 * max(k, 1)), white_noise_A=s1 / np.sqrt(N),
                     fit_err_median_A=st.loc[st.N == N, 'err_ha_A'].median()))
d = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.plot(d.t_int_min, d.white_noise_A, '--', color='0.5', label='1 枚のばらつき $/\\sqrt{N}$（雑音だけなら）')
ax.errorbar(d.t_int_min, d.adev_stacked_fit_A, yerr=d.adev_err_A, fmt='o-', color=COL, capsize=3, label='N 枚を足してから当てた δ のばらつき')
ax.plot(d.t_int_min, d.adev_mean_of_frames_A, 's', mfc='none', color='k', ms=8, label='1 枚ずつの δ を N 枚で平均した値のばらつき')
ax.plot(d.t_int_min, d.fit_err_median_A, '^:', color='#1f77b4', label='当てはめの誤差（$\\chi^2$ から。今の誤差棒）')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xticks([1, 2, 4, 8, 16, 32]); ax.set_xticklabels(['1', '2', '4', '8', '16', '32'])
ax.set_yticks([0.05, 0.1, 0.2, 0.5]); ax.set_yticklabels(['0.05', '0.1', '0.2', '0.5'])
ax.set_xlabel('積算時間 [分]（= 積算枚数 N × 60 s）'); ax.set_ylabel('$\\delta$(H$\\alpha$) のばらつき [Å]')
sec = ax.secondary_yaxis('right', functions=(lambda a: C * a / HA, lambda v: v * HA / C)); sec.set_ylabel('[km/s]'); sec.set_yticks([3, 5, 10, 20]); sec.set_yticklabels(['3', '5', '10', '20'])
ax.legend(loc='upper left', bbox_to_anchor=(0, -0.17), frameon=False, fontsize=9.5)
fig.savefig(os.path.join(OUT, f'fig_delta_allan_{NIGHT}.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
d.to_csv(os.path.join(OUT, f'fig_delta_allan_{NIGHT}.csv'), index=False)

# 2. 残差の内訳
z = np.load(os.path.join(OUT, f'stack_test_{NIGHT}_resid.npz'))
rows = []
for b, lab in [('O2_B', 'O$_2$ B\n6890 Å'), ('H2O_7200', 'H$_2$O\n7250 Å'), ('O2_A', 'O$_2$ A\n7640 Å')]:
    R = z[b + '_R']
    common = np.median(R, 0)
    bad = np.abs(common) > 0.1                       # 6933 Å の毎フレーム同じ画素の飛び（当てはめでは 4σ で除かれる）
    dd = np.diff(R, axis=0) / np.sqrt(2)
    rand = 1.4826 * np.median(np.abs(dd - np.median(dd, 0)), 0)
    rows.append(dict(band=b, label=lab, common_rms_pct=100 * np.sqrt(np.mean(common[~bad] ** 2)),
                     random_rms_pct=100 * np.median(rand[~bad]), n_bad_bins=int(bad.sum()),
                     random_rms_pct_N16=100 * np.median(rand[~bad]) / 4))
r = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(6.0, 3.8))
x = np.arange(len(r)); w = 0.27
ax.bar(x - w, r.random_rms_pct, w, color='0.55', label='フレームごとに変わる部分（1 枚）')
ax.bar(x, r.random_rms_pct_N16, w, color='0.85', edgecolor='0.55', label='同（16 枚積算、$1/\\sqrt{16}$）')
ax.bar(x + w, r.common_rms_pct, w, color=COL, label='全フレームで共通の形（モデルの合わなさ）')
ax.set_xticks(x); ax.set_xticklabels(r.label)
ax.set_ylabel('残差の大きさ [連続光の %]')
ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), frameon=False, fontsize=9.5)
fig.savefig(os.path.join(OUT, f'fig_delta_resid_split_{NIGHT}.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
r.drop(columns='label').to_csv(os.path.join(OUT, f'fig_delta_resid_split_{NIGHT}.csv'), index=False)

# 3. 外挿
lam_b = np.array([6890.0, 7250.0, 7640.0])
e_b = np.array([fr[f'{b}_err_A'].median() for b in ['O2_B', 'H2O_7200', 'O2_A']])
A = np.vstack([np.ones(3), lam_b - HA]).T
cov = np.linalg.inv(A.T @ np.diag(1 / e_b ** 2) @ A)
xx = np.linspace(6400, 7800, 141)
B = np.vstack([np.ones_like(xx), xx - HA]).T
sig = np.sqrt(np.einsum('ij,jk,ik->i', B, cov, B))
fig, ax = plt.subplots(figsize=(6.4, 3.6))
ax.fill_between(xx, -sig, sig, color=COL, alpha=0.25, lw=0)
ax.plot(xx, sig, color=COL, lw=1.2); ax.plot(xx, -sig, color=COL, lw=1.2)
ax.errorbar(lam_b, np.zeros(3), yerr=e_b, fmt='o', color='k', capsize=4)
ax.axvline(HA, color='0.4', ls=':'); ax.axvspan(lam_b[0], lam_b[-1], color='0.92', lw=0, zorder=0)
ax.text(HA, 0.52, 'H$\\alpha$', ha='center', va='bottom'); ax.set_ylim(-0.5, 0.5)
ax.set_xlabel('波長 [Å]'); ax.set_ylabel('直線の 1$\\sigma$ の幅 [Å]（1 枚）')
fig.savefig(os.path.join(OUT, f'fig_delta_extrap_{NIGHT}.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(dict(lambda_A=xx, sigma_line_A=sig)).to_csv(os.path.join(OUT, f'fig_delta_extrap_{NIGHT}.csv'), index=False)
print(d.round(3).to_string()); print(r.round(2).to_string()); print('Ha sigma', sig[np.argmin(abs(xx - HA))], 'bands', e_b, 'mean', 1 / np.sqrt(np.sum(1 / e_b ** 2)))
