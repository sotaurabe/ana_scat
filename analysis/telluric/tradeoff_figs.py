"""波長のずれ δ の決定精度と時間分解能の落とし所を決めるための図（2026-12-17）。1 図 1 パネル、同名の CSV を out/ に出す。

    python tradeoff_figs.py
入力: out/stack_test_*_frames.csv（stack_test.py）と、Hα の当てはめ結果 df_anaew_*.csv（GausF_ects_p2 = Hα のガウシアンの中心 [Å]）

考え方
  Hα の時系列の時間分解能 Δt と、δ を平滑化する窓 τ_δ は別々に選べる（δ は装置と大気の量で、星の変化とは関係ない）。
  時間分解能 Δt で束ねた Hα の速度の誤差は
      σ_tot(Δt)² = σ_Hα² · t_exp/Δt  +  σ_δ(τ_δ)²
  σ_Hα は 1 枚の Hα の中心速度の雑音、σ_δ(τ_δ) は窓 τ_δ で平滑化した δ の誤差。
  τ_δ を広げると雑音は減るが、夜の中の本物の変化を取りこぼす（一つ抜き予測の誤差で見る）。

  fig_tradeoff_loo         : 平滑化の窓 τ_δ と、一つ抜き予測の誤差（最小値で割った値）
  fig_tradeoff_total_<tag> : 2023-07-23 IM Peg で、Hα の時間分解能 Δt と速度の誤差
  fig_tradeoff_jitter_sigGem: 露光 10 s の σ Gem で、隣り合うフレームの Hα 速度の差と δ の差
"""
import os, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
LAB = '/Users/urabesouta/Desktop/lab'
C, HA = 299792.458, 6562.8
kms = lambda dA: C * np.asarray(dA) / HA
COLS = {'20230723': '#9467bd', '20231028_IIPeg': '#ff7f0e', '20231028_IMPeg': '#8c564b', '20231222_IIPeg': '#e377c2',
        '20231222_VYAri': '#bcbd22', '20231222_sigGem': '#7f7f7f'}
LABEL = {'20230723': '2023-07-23 IM Peg（60 s, 124 分）', '20231028_IIPeg': '2023-10-28 II Peg（60 s, 39 分）',
         '20231028_IMPeg': '2023-10-28 IM Peg（30 s, 28 分）', '20231222_IIPeg': '2023-12-22 II Peg（60 s, 69 分）',
         '20231222_VYAri': '2023-12-22 VY Ari（60 s, 33 分）', '20231222_sigGem': '2023-12-22 σ Gem（10 s, 36 分）'}
WIN = np.array([2, 3, 5, 7, 10, 15, 20, 30, 40, 60, 80, 120, 160])
ANAEW = {'20230723': LAB + '/ana_scat_improve/sample_data/20230723/df_anaew_IMPeg_ha3sigsumLR20v4_5.csv',
         '20231222_sigGem': LAB + '/ana_scat_v8_db/20231222/df_anaew_sigGem_ha3sigsumLR20v4_5.csv'}


def frames(tag):
    d = pd.read_csv(os.path.join(OUT, f'stack_test_{tag}_frames.csv'), parse_dates=['t'])
    d['tmin'] = (d.t - d.t.min()).dt.total_seconds() / 60
    return d


def loo(d, W):
    y, t = d.delta_ha_A.values, d.tmin.values; r = []
    for i in range(len(y)):
        m = (np.abs(t - t[i]) <= W / 2) & (np.arange(len(y)) != i) & np.isfinite(y)
        if m.sum() >= 1 and np.isfinite(y[i]):
            r.append(y[i] - y[m].mean())
    return np.sqrt(np.mean(np.square(r))) if len(r) > len(y) / 2 else np.nan


def ha_v(tag, d):
    a = pd.read_csv(ANAEW[tag]); a['key'] = a.Name_spec.str.replace('_spec.csv', '', regex=False)
    d = d.copy(); d['key'] = d.frame.str.replace('.fit', '', regex=False)
    m = d.merge(a[['key', 'GausF_ects_p2']], on='key')
    m['v_ha'] = kms(m.GausF_ects_p2 - HA); m['v_delta'] = kms(m.delta_ha_A)
    return m


rs = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))

# 1. 一つ抜き予測の誤差
fig, ax = plt.subplots(figsize=(6.6, 4.2)); rows = []
for tag in COLS:
    d = frames(tag)
    e = np.array([loo(d, W) for W in WIN]); ok = np.isfinite(e) & (WIN <= d.tmin.max() * 1.3)
    ax.plot(WIN[ok], e[ok] / np.nanmin(e[ok]), 'o-', color=COLS[tag], ms=4, label=LABEL[tag])
    for W, v in zip(WIN[ok], e[ok]):
        rows.append(dict(tag=tag, window_min=W, loo_rmse_A=v, loo_over_min=v / np.nanmin(e[ok])))
ax.axvspan(20, 40, color='0.9', lw=0, zorder=0)
ax.set_xscale('log'); ax.set_xticks([2, 5, 10, 20, 40, 80, 160]); ax.set_xticklabels(['2', '5', '10', '20', '40', '80', '160'])
ax.set_xlabel('δ を平滑化する窓 $\\tau_\\delta$ [分]'); ax.set_ylabel('一つ抜き予測の誤差（最小値で割った値）')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, 'fig_tradeoff_loo.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
L = pd.DataFrame(rows); L.to_csv(os.path.join(OUT, 'fig_tradeoff_loo.csv'), index=False)

# 2. 2023-07-23 IM Peg: Hα の時間分解能と速度の誤差
tag = '20230723'; d = frames(tag); m = ha_v(tag, d); t_exp = 60.0
s_ha = rs(m.v_ha.diff().dropna() / np.sqrt(2))                  # 1 枚の Hα 中心速度の雑音
a_n = np.sqrt(0.5 * np.nanmean(np.diff(d.delta_ha_A.values) ** 2))   # 1 枚の δ の雑音 [Å]
lall = loo(d, 1e9)
TAU = 30.0                                                            # 案: δ の窓は max(Δt, 30 分)
s_dall = kms(np.sqrt(max(lall ** 2 - a_n ** 2, 0)))                     # 夜全体で 1 つの値（夜の中の変化を取りこぼす分。一つ抜きから）
dt = np.geomspace(1, 120, 60)
ha = s_ha * np.sqrt(t_exp / (dt * 60))
same = kms(a_n) * np.sqrt(t_exp / (dt * 60))                          # δ も Δt と同じ幅で平滑化した場合（雑音だけ）
rec = kms(a_n) * np.sqrt(t_exp / (np.maximum(dt, TAU) * 60))          # 窓 max(Δt, 30 分)。40 分以下の窓では取りこぼしは見えない（図の一つ抜き）
tot_same = np.hypot(ha, same); tot_rec = np.hypot(ha, rec); tot_all = np.hypot(ha, s_dall)
s_d30 = kms(a_n) * np.sqrt(t_exp / (TAU * 60)); dt_star = np.nan
fig, ax = plt.subplots(figsize=(6.6, 4.2))
ax.plot(dt, ha, ':', color='k', label='H$\\alpha$ だけの雑音（δ の誤差が 0 の場合）')
ax.plot(dt, tot_same, '-', color='#1f77b4', lw=1, label='δ も $\\Delta t$ と同じ幅で平滑化')
ax.plot(dt, tot_all, '--', color='0.5', label='δ を夜全体で 1 つの値（今の既定 night）')
ax.plot(dt, tot_rec, '-', color='#9467bd', lw=2.4, label='δ を max($\\Delta t$, 30 分) の窓で平滑化（案）')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xticks([1, 2, 5, 10, 20, 60, 120]); ax.set_xticklabels(['1', '2', '5', '10', '20', '60', '120'])
ax.set_yticks([3, 5, 10, 20, 40]); ax.set_yticklabels(['3', '5', '10', '20', '40'])
ax.set_xlabel('H$\\alpha$ の時間分解能 $\\Delta t$ [分]'); ax.set_ylabel('H$\\alpha$ の中心速度の誤差 [km/s]')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
fig.savefig(os.path.join(OUT, f'fig_tradeoff_total_{tag}.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(dict(dt_min=dt, ha_only_kms=ha, total_same_window_kms=tot_same, total_recommended_kms=tot_rec, total_night_kms=tot_all)).to_csv(
    os.path.join(OUT, f'fig_tradeoff_total_{tag}.csv'), index=False)
print(f'IM Peg: sigma_Ha/frame {s_ha:.1f} km/s, a {kms(a_n):.1f} km/s, delta err 30min {s_d30:.1f}, night {s_dall:.1f}; ratio rec/ha at 1,10,30,120 min: {np.interp([1,10,30,120], dt, tot_rec/ha).round(2)}')

# 3. σ Gem: 隣り合うフレームの差
tag = '20231222_sigGem'; m = ha_v(tag, frames(tag))
dv = (m.v_ha.diff() / np.sqrt(2)).values[1:]; dd = (m.v_delta.diff() / np.sqrt(2)).values[1:]
ok = np.isfinite(dv) & np.isfinite(dd); r = np.corrcoef(dv[ok], dd[ok])[0, 1]
fig, ax = plt.subplots(figsize=(4.8, 4.4))
ax.plot(dd[ok], dv[ok], 'o', color='#7f7f7f', ms=4)
p = np.polyfit(dd[ok], dv[ok], 1); xx = np.array([-100, 100]); ax.plot(xx, np.polyval(p, xx), '-', color='k', lw=1)
ax.plot(xx, xx, ':', color='0.5', lw=1)
ax.set_xlim(-100, 100); ax.set_ylim(-150, 150)
ax.set_xlabel('隣り合うフレームの δ(H$\\alpha$) の差 / $\\sqrt{2}$ [km/s]'); ax.set_ylabel('隣り合うフレームの H$\\alpha$ 速度の差 / $\\sqrt{2}$ [km/s]')
fig.savefig(os.path.join(OUT, 'fig_tradeoff_jitter_sigGem.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
pd.DataFrame(dict(d_delta_kms=dd[ok], d_vha_kms=dv[ok])).to_csv(os.path.join(OUT, 'fig_tradeoff_jitter_sigGem.csv'), index=False)
print(f'sigGem: r={r:.2f}, slope={p[0]:.2f}, Ha before {rs(dv[ok]):.1f} after per-frame delta {rs((dv - dd)[ok]):.1f} km/s, n={ok.sum()}')
