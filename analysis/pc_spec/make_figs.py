"""maxi-tsuboi の代わりの PC を選ぶための図（Confluence「maxi-tsuboiのPC代替案」）。

    python analysis/pc_spec/make_figs.py

入力: bench_frame_m5pro.csv（bench_frame.py をこの Mac で 1 本）、concurrency/k*.csv（同時に k 本走らせたとき）、
      maxi-tsuboi の 1 フレームの時間（profile_wave1.py の結果。2026-12-13 に研究室で測った: wave 全体 18.99 s, fit_comp 6.18 s）
"""
import glob, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
H = os.path.dirname(os.path.abspath(__file__))
LIMIT = 3.0          # Algol の露光時間 [s]

b = pd.read_csv(f'{H}/bench_frame_m5pro.csv')
t_rt = b.realtime_s.median(); t_cold = b.cold_s.median()
# 1 フレームの時間は 1 コアの速さに反比例するとして、Geekbench 6 の single-core の比で他の PC に直す。
# 確かめ: この Mac（M5 Pro）と maxi-tsuboi（i7-6800K）の比は、実測 18.99 / 5.8 = 3.3、Geekbench 6 で 4242 / 1236 = 3.4
M = pd.DataFrame([
    # name, GB6 single, source, CPU コア, 価格（税込・円）, 価格の出典, 種類
    ('maxi-tsuboi（今）\ni7-6800K', 1236, 'Geekbench Browser 集計', 6, 0, '—', 'now'),
    ('Mac mini\nM6', 4007, 'Geekbench Browser 集計（3403 件の平均）', 12, 149800, '価格.com ニュース 2026-08', 'mac'),
    ('Mac mini\nM5 Pro 18 コア', 4290, 'topcpu.net', 18, 335800, 'smartwatchlife.jp 2026-08（24GB/512GB）', 'mac'),
    ('MacBook Pro 14"\nM5 Pro 15 コア', 4242, 'Wccftech（18 コアの値。single は同じとみなす）', 15, 429800, 'Amazon.co.jp（24GB/1TB）', 'mac'),
    ('Mac Studio\nM5 Max 18 コア', 4260, 'Notebookcheck', 18, 419800, 'gori.me・PC Watch 2026-08（36GB/512GB）', 'mac'),
    ('自作・BTO\nRyzen 9 9950X', 3400, 'Club386・Notebookcheck（3359〜3447）', 16, 238480, 'パソコンショップ SEVEN（最安構成）', 'pc'),
], columns=['name', 'gb6_single', 'gb6_source', 'cores', 'price_jpy', 'price_source', 'kind'])
REF = 4242                                              # この Mac（M5 Pro 15 コア）の Geekbench 6 single-core
M['realtime_s'] = t_rt * REF / M.gb6_single
M['cold_s'] = t_cold * REF / M.gb6_single
M.loc[0, ['realtime_s', 'cold_s']] = [t_rt * 18.99 / 5.8, t_cold * 18.99 / 5.8]   # maxi-tsuboi は実測の比を使う
C = {'now': '#7f7f7f', 'mac': '#1f77b4', 'pc': '#ff7f0e'}

# 図 1: 機種ごとの 1 フレームの時間（リアルタイム解析の解き方）
fig, ax = plt.subplots(figsize=(8.5, 4.3))
x = np.arange(len(M))
ax.bar(x, M.realtime_s, color=[C[k] for k in M.kind], width=0.6)
for i, v in enumerate(M.realtime_s):
    ax.text(i, v + 0.08, f'{v:.1f}', ha='center', fontsize=10)
ax.axhline(LIMIT, color='#d62728', ls='--', lw=1.2)
ax.set_xticks(x); ax.set_xticklabels(M.name, fontsize=9)
ax.set_ylabel('1 フレームの解析時間 [s]'); ax.set_ylim(0, 4.8)
fig.tight_layout(); fig.savefig(f'{H}/fig_pc_frame_time.png', dpi=120); plt.close(fig)
M.drop(columns='kind').to_csv(f'{H}/fig_pc_frame_time.csv', index=False)

# 図 2: 解き方による違い（この Mac の実測、フレームごと）
fig, ax = plt.subplots(figsize=(6.5, 4.0))
for j, (col, lab, c) in enumerate([('cold_s', '毎回 1 から解く\n（全夜の一括解析）', '#9467bd'), ('realtime_s', '前のフレームの解から解く\n（リアルタイム解析）', '#2ca02c')]):
    ax.scatter(np.full(len(b), j) + np.random.default_rng(0).uniform(-0.12, 0.12, len(b)), b[col], color=c, s=25)
    ax.hlines(b[col].median(), j - 0.25, j + 0.25, color='k', lw=1.5)
ax.axhline(LIMIT, color='#d62728', ls='--', lw=1.2)
ax.set_xticks([0, 1]); ax.set_xticklabels(['毎回 1 から解く\n（全夜の一括解析）', '前のフレームの解から解く\n（リアルタイム解析）'])
ax.set_ylabel('1 フレームの解析時間 [s]'); ax.set_ylim(0, 5); ax.set_xlim(-0.6, 1.6)
fig.tight_layout(); fig.savefig(f'{H}/fig_pc_cold_vs_realtime.png', dpi=120); plt.close(fig)
b.to_csv(f'{H}/fig_pc_cold_vs_realtime.csv', index=False)

# 図 3: 同時に走らせる本数と 1 フレームの時間（この Mac の実測）
d = pd.concat([pd.read_csv(f) for f in glob.glob(f'{H}/concurrency/k*.csv')])
d = d[d.groupby(['concurrent'])['frame'].transform(lambda s: s != s.iloc[0])]   # 各プロセスの 1 枚目（基準を作るだけ）は除く
one = b.realtime_s.iloc[1:]
g = pd.concat([pd.DataFrame(dict(concurrent=1, realtime_s=one)), d[['concurrent', 'realtime_s']]])
s = g.groupby('concurrent').realtime_s.agg(median='median', p90=lambda v: v.quantile(0.9), max='max', n='size').reset_index()
fig, ax = plt.subplots(figsize=(7.5, 4.0))
ax.plot(s.concurrent, s['median'], 'o-', color='#1f77b4', label='中央値')
ax.plot(s.concurrent, s['max'], 's--', color='#1f77b4', mfc='white', label='最大')
ax.axhline(LIMIT, color='#d62728', ls='--', lw=1.2)
ax.axvline(15, color='#7f7f7f', ls=':', lw=1)
ax.set_xlabel('同時に走らせた解析の本数'); ax.set_ylabel('1 フレームの解析時間 [s]'); ax.set_ylim(0, 4.2); ax.set_xticks(s.concurrent)
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9)
fig.tight_layout(); fig.savefig(f'{H}/fig_pc_concurrency.png', dpi=120); plt.close(fig)
s.to_csv(f'{H}/fig_pc_concurrency.csv', index=False)

# 図 4（掲載しない）: 価格と 1 フレームの時間。主張が図 1 と表で足りるので *_full として残すだけ
fig, ax = plt.subplots(figsize=(7.8, 4.3))
for _, r in M.iterrows():
    ax.scatter(r.price_jpy / 1e4, r.realtime_s, s=40 + 6 * r.cores, color=C[r.kind])
    ax.annotate(r['name'].replace('\n', ' '), (r.price_jpy / 1e4, r.realtime_s), textcoords='offset points', xytext=(6, 6), fontsize=8)
ax.axhline(LIMIT, color='#d62728', ls='--', lw=1.2)
ax.set_xlabel('価格（税込, 最小構成） [万円]'); ax.set_ylabel('1 フレームの解析時間 [s]'); ax.set_ylim(0, 4.8); ax.set_xlim(-5, 52)
fig.tight_layout(); fig.savefig(f'{H}/fig_pc_price_full.png', dpi=120); plt.close(fig)
M[['name', 'price_jpy', 'realtime_s', 'cores']].to_csv(f'{H}/fig_pc_price_full.csv', index=False)
print(M[['name', 'gb6_single', 'cores', 'price_jpy', 'realtime_s', 'cold_s']].round(2).to_string()); print(s.round(2))
