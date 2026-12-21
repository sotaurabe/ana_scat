"""--telluric adaptive（ver 8.4）を実際の夜に流した結果の図（2026-12-21）。1 図 1 パネル、同名の CSV を同じディレクトリに出す。

    python adaptive_result_figs.py <夜のディレクトリ> [<夜のディレクトリ> ...]
入力: Phase 7 を --telluric adaptive で流した夜の telluric_frames.csv, telluric_night.csv
  fig_adaptive_map        : 天体ごとの判定の地図（横: 帯の画素の雑音、縦: 3 帯の揺れの相関）。閾値 5 % と 0.5 を線で
  fig_adaptive_<夜>_<星>  : 1 枚ごとに当てた δ(Hα)（灰）と、実際に掛けた δ₀（色）、夜で 1 つの値（night_split、破線）
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../script'))
from anapy_commands import telluric_corr as tc

HERE = os.path.dirname(os.path.abspath(__file__))
C, HA = 299792.458, 6562.8
BCOL = {'window': '#2ca02c', 'frame': '#9467bd', 'stack': '#ff7f0e'}
BNAME = {'window': '30 分の窓で均す', 'frame': '1 枚ごとに引く', 'stack': '足してから測る'}
SHOW = [('20231222', 'sig Gem'), ('20231222', 'II Peg'), ('20231222', 'UX Ari')]
STARCOL = {'UX Ari': '#d62728', 'HR1099': '#1f77b4'}

rows, frames = [], {}
for d in sys.argv[1:]:
    night = os.path.basename(os.path.normpath(d))
    n = pd.read_csv(os.path.join(d, 'telluric_night.csv')); f = pd.read_csv(os.path.join(d, 'telluric_frames.csv'))
    f['t'] = pd.to_datetime(f['t_mid_utc'])
    for _, r in n.iterrows():
        g = f[f.Star_name == r.Star_name].sort_values('t')
        if len(g) < 2:
            continue
        frames[(night, r.Star_name)] = (g, r)
        jr = tc._jitter_r(g.to_dict('records')) if len(g) >= 11 else np.nan      # 表示用（stack の星も 1 枚ずつの値で計算）
        rows.append(dict(night=night, star=r.Star_name, n_frames=len(g), noise_pct=r.adaptive_noise_pct, jitter_r_display=jr,
                         jitter_r_used=r.adaptive_jitter_r, n_stack=r.adaptive_n_stack, branch=r.adaptive_branch,
                         sigma_unit_A=r.adaptive_sigma_unit_A, delta0_night_split_A=r.delta0_A,
                         delta0_applied_median_A=g.delta_ha_applied_A.median(), err_applied_median_A=g.adaptive_err_A.median()))
R = pd.DataFrame(rows)
R.to_csv(os.path.join(HERE, 'fig_adaptive_map.csv'), index=False)
print(R.round(3).to_string())

# 判定の地図
fig, ax = plt.subplots(figsize=(6.4, 4.4))
ax.axvline(tc.NOISE_MAX, color='0.3', ls='--', lw=1); ax.axhline(tc.JITTER_R, color='0.3', ls=':', lw=1)
OFF = {('20231222', 'II Peg'): (-8, 2, 'right'), ('20231028', 'HR1099'): (6, 4, 'left'), ('20231028', 'IM Peg'): (-8, -14, 'right'),
       ('20231222', 'VY Ari'): (-2, 12, 'left'), ('20231028', 'II Peg'): (8, -14, 'left')}
for _, r in R.iterrows():
    fin = np.isfinite(r.jitter_r_display)
    y = r.jitter_r_display if fin else -0.55
    ax.plot(r.noise_pct, y, 'o' if fin else 's', ms=9, color=BCOL[r.branch], mec='k', mew=0.6)
    dx, dy, ha = OFF.get((r.night, r.star), (6, 4, 'left'))
    ax.annotate(f"{r.star}（{r.night[4:6]}/{r.night[6:]}）", (r.noise_pct, y), xytext=(dx, dy), textcoords='offset points', fontsize=8.5, ha=ha)
for b in ['window', 'frame', 'stack']:
    ax.plot([], [], 'o', ms=9, color=BCOL[b], mec='k', mew=0.6, label=BNAME[b])
ax.plot([], [], 's', ms=9, color='w', mec='k', mew=0.6, label='枚数が 11 枚未満で相関を計算できない\n（縦の位置は便宜上）')
ax.set_xscale('log'); ax.set_xlim(1, 100); ax.set_ylim(-0.7, 1.0)
ax.set_xlabel('帯の中の画素の雑音（1 枚）[連続光の %]'); ax.set_ylabel('3 帯の δ の揺れの相関')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9.5)
fig.savefig(os.path.join(HERE, 'fig_adaptive_map.png'), dpi=120, bbox_inches='tight'); plt.close(fig)

# 天体ごとの時系列
for night, star in SHOW:
    if (night, star) not in frames:
        continue
    g, r = frames[(night, star)]
    tt = g.t
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    ax.errorbar(tt, g.delta_ha_frame_A, yerr=g.err_ha_frame_A, fmt='o', color='0.6', ms=3, elinewidth=0.5, label='1 枚ずつ当てた δ(H$\\alpha$)（3 帯の直線から）')
    ax.axhline(r.delta0_A, color='k', ls='--', lw=1.2, label='夜で 1 つの値（night_split）')
    col = STARCOL.get(star, BCOL[r.adaptive_branch])
    ax.plot(tt, g.delta_ha_applied_A, '-', color=col, lw=2, label=f'adaptive で掛けた値（{BNAME[r.adaptive_branch]}）')
    ax.fill_between(tt, g.delta_ha_applied_A - g.adaptive_err_A, g.delta_ha_applied_A + g.adaptive_err_A, color=col, alpha=0.2, lw=0)
    lo, hi = np.nanpercentile(g.delta_ha_frame_A, [5, 95]); pad = 0.3 * (hi - lo) + 0.3
    ax.set_ylim(min(lo, g.delta_ha_applied_A.min()) - pad, max(hi, g.delta_ha_applied_A.max()) + pad)
    ax.set_xlabel(f'時刻（UTC, {night[:4]}-{night[4:6]}-{night[6:]}）'); ax.set_ylabel('$\\delta$(H$\\alpha$) [Å]')
    import matplotlib.dates as md
    ax.xaxis.set_major_formatter(md.DateFormatter('%H:%M'))
    sec = ax.secondary_yaxis('right', functions=(lambda a: C * a / HA, lambda v: v * HA / C)); sec.set_ylabel('[km/s]')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=1, frameon=False, fontsize=9)
    tag = f"{night}_{star.replace(' ', '')}"
    fig.savefig(os.path.join(HERE, f'fig_adaptive_{tag}.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
    g[['Name_wave', 't_mid_utc', 'delta_ha_frame_A', 'err_ha_frame_A', 'applied', 'delta_ha_applied_A', 'adaptive_err_A',
       'adaptive_n_in_window']].assign(delta0_night_split_A=r.delta0_A).to_csv(os.path.join(HERE, f'fig_adaptive_{tag}.csv'), index=False)
