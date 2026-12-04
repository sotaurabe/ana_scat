"""空の輝線のずれと、大気の吸収線のずれの比較の図。  python make_figs3.py（先に sky_vs_telluric.py）
fig_shift_by_star.png        … 観測した天体（望遠鏡の向き）ごとの中央値: 大気の吸収線（Hα に寄せた値）と空の Hg 4358 Å
fig_shift_time_20231222.png  … 20231222 の時系列（1 フレームずつと 30 分ごとの中央値）
CSV は同じ名前。"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
TEL, SKY = 'delta_ha_frame_A', 'Hg 4358_delta_A'
rows = []
for n in ['20231028', '20231222']:
    d = pd.read_csv(f'sky_vs_tell_{n}.csv'); d['blk'] = (d.Star_name != d.Star_name.shift()).cumsum()
    for b, g in d.groupby('blk'):
        if len(g) < 5: continue
        r = dict(night=n, star=g.Star_name.iloc[0], t_start=g.t_mid_utc.min(), n=len(g))
        for k, c in [('tell', TEL), ('sky', SKY), ('tell_O2B', 'O2_B_delta_A'), ('tell_O2A', 'O2_A_delta_A')]:
            v = g[c].dropna(); r[k] = v.median(); r[k + '_err'] = 1.2533 * v.std() / np.sqrt(len(v)) if len(v) > 2 else np.nan
        rows.append(r)
B = pd.DataFrame(rows).sort_values(['night', 't_start']).reset_index(drop=True)
B.to_csv('fig_shift_by_star.csv', index=False)
fig, ax = plt.subplots(figsize=(8, 4.2))
x = np.arange(len(B))
ax.errorbar(x - 0.1, B.tell, B.tell_err, fmt='o', color='k', label='大気の吸収線のずれ（Hα に寄せた値）＝ 装置 ＋ 星の位置')
ax.errorbar(x + 0.1, B.sky, B.sky_err, fmt='s', mfc='none', color='#2ca02c', label='空の Hg 4358 Å のずれ ＝ 装置')
ax.axhline(0, color='k', lw=0.6)
ax.set_xticks(x, [f'{r.night[4:6]}/{r.night[6:]}\n{r.star}' for r in B.itertuples()], fontsize=8)
ax.axvline(B[B.night == '20231028'].index.max() + 0.5, color='0.6', lw=0.8)
ax.set(ylabel='ずれ δ [Å]（比較光の波長解に対して）', xlabel='観測夜 / 天体（観測した順）')
ax.legend(bbox_to_anchor=(0, 1.02), loc='lower left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_shift_by_star.png', dpi=120)
# 時系列
d = pd.read_csv('sky_vs_tell_20231222.csv'); d['t'] = pd.to_datetime(d.t_mid_utc)
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(d.t, d[TEL], '.', color='0.6', ms=3, label='大気の吸収線（1 フレーム）')
ax.plot(d.t, d[SKY], '.', color='#98df8a', ms=3, label='空の Hg 4358 Å（1 フレーム）')
b = d.set_index('t')[[TEL, SKY]].resample('30min').median()
ax.plot(b.index + pd.Timedelta('15min'), b[TEL], 'o-', color='k', label='大気の吸収線（30 分の中央値）')
ax.plot(b.index + pd.Timedelta('15min'), b[SKY], 's-', color='#2ca02c', mfc='none', label='空の Hg 4358 Å（30 分の中央値）')
for s, g in d.groupby((d.Star_name != d.Star_name.shift()).cumsum()):
    if len(g) >= 5: ax.text(g.t.iloc[len(g) // 2], 1.02, g.Star_name.iloc[0], transform=ax.get_xaxis_transform(), ha='center', fontsize=8)
ax.set(ylim=(-6, 8), xlabel='時刻（UTC, 2023-12-22）', ylabel='ずれ δ [Å]'); ax.axhline(0, color='k', lw=0.6)
import matplotlib.dates as md; ax.xaxis.set_major_formatter(md.DateFormatter('%H:%M'))
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_shift_time_20231222.png', dpi=120)
b.to_csv('fig_shift_time_20231222.csv')
print(B.round(2).to_string())
