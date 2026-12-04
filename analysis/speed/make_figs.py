"""処理速度改善のページ用の図（1 図 1 パネル、図ごとに同名の CSV）を作る。

    python make_figs.py <ベンチマークのログのディレクトリ>

入力:
  time_v7_v8_20220903.csv            改善前後のフェーズ別時間（2022-09-03, 98 fits, 21 スペクトル）
  time_v5_20220903.csv               元の版 v5.0 のフェーズ別時間（bench_v5.py で測定）
  <logdir>/scale_<jobs>[--no-plots].log   anascat_v8.py の並列数ごとのログ（--upto 10）
  realtime_latency.csv               realtime_latency.py の出力
  disk_20220903.csv                  中間ファイルの容量（du で測った値、下の DISK）
"""
import os, re, sys, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 11
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
LOGDIR = sys.argv[1] if len(sys.argv) > 1 else None
DPI = 120


def save(fig, name, df):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=DPI, bbox_inches='tight')
    df.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    plt.close(fig)
    print(name)


# ---------- (1) フェーズ別の時間: 改善前 / 修正後 v7 / v8 ----------
PH_LABEL = {'Phase2-5': '較正画像の作成\n(Phase 2–5)', 'Phase6': '1 次元化\n(Phase 6)',
            'Phase7': '波長較正・大気吸収線\n(Phase 7)', 'Phase9': 'フラックス較正\n(Phase 8–9)',
            'Phase10': '等価幅の測定\n(Phase 10)'}
PH_COLOR = {'Phase2-5': '#9ecae1', 'Phase6': '#4292c6', 'Phase7': '#d62728',
            'Phase9': '#bdbdbd', 'Phase10': '#636363'}
def phase_table(t):
    rows = []
    for v, g in t.groupby('version', sort=False):
        s = dict(zip(g.phase, g.sec))
        p25 = s.get('Phase2-5', sum(s.get('Phase%d' % i, 0) for i in (2, 3, 4, 5)))
        rows.append(dict(version=v, **{'Phase2-5': p25, 'Phase6': s['Phase6'], 'Phase7': s['Phase7'],
                                       'Phase9': s.get('Phase8', 0) + s.get('Phase9', 0),
                                       'Phase10': s['Phase10'], 'total_real': s['total(real)']}))
    return pd.DataFrame(rows)


def phase_bars(ph, labels, name, figsize=(8.2, 3.6)):
    fig, ax = plt.subplots(figsize=figsize)
    for i, r in ph.iterrows():
        left = 0
        for k in PH_LABEL:
            ax.barh(i, r[k], left=left, color=PH_COLOR[k], edgecolor='white', label=PH_LABEL[k] if i == 0 else None)
            left += r[k]
        ax.text(r.total_real + 2, i, '{:.0f} s'.format(r.total_real), va='center')
    ax.set_yticks(range(len(ph))); ax.set_yticklabels(labels); ax.invert_yaxis()
    ax.set_xlabel('1 夜の処理時間 [s]（2022-09-03, fits 98 枚・スペクトル 21 本）')
    ax.set_xlim(0, ph.total_real.max() * 1.15)
    ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left', frameon=False, fontsize=9.5)
    save(fig, name, ph)


t = pd.read_csv(os.path.join(HERE, 'time_v7_v8_20220903.csv'))
ph = phase_table(t)
phase_bars(ph, ['改善前\n(v7)', '不具合修正のみ\n(v7)', '改善後\n(v8, 8 並列)'], 'fig_speed_phase_bars')

# ---------- (1b) 元の版 v5.0 を加えたもの（bench_v5.py で測った time_v5_20220903.csv）----------
t5 = pd.read_csv(os.path.join(HERE, 'time_v5_20220903.csv'))
t5 = t5[t5.phase.str.startswith('Phase') | (t5.phase == 'total(real)')]
ph5 = phase_table(pd.concat([t5, t], ignore_index=True))
phase_bars(ph5, ['元の版\n(v5.0)', '新しい波長較正\n(v7, 改善前)', '不具合修正のみ\n(v7)', '改善後\n(v8, 8 並列)'],
           'fig_speed_phase_bars_with_v5', figsize=(8.2, 4.4))

# ---------- (2) 並列数と処理時間 ----------
def parse_log(path):
    txt = open(path, encoding='utf-8', errors='ignore').read().splitlines()
    out, cur = {}, None
    for line in txt:
        m = re.match(r'\*\*\* (Phase[0-9\-]+)', line)
        if m: cur = m.group(1); continue
        m = re.match(r'\s+\(([0-9.]+) s\)$', line)
        if m and cur: out[cur] = float(m.group(1)); cur = None
    return out

if LOGDIR:
    rows = []
    for p in sorted(glob.glob(os.path.join(LOGDIR, 'scale_*.log'))):
        m = re.match(r'scale_(\d+)(--no-plots)?\.log', os.path.basename(p))
        d = parse_log(p)
        if 'Phase10' not in d: continue
        rows.append(dict(jobs=int(m.group(1)), plots=m.group(2) is None, **d, total=sum(d.values())))
    sc = pd.DataFrame(rows).sort_values(['plots', 'jobs'])
    sc.to_csv(os.path.join(HERE, 'time_v8_scaling_20220903.csv'), index=False)
else:
    sc = pd.read_csv(os.path.join(HERE, 'time_v8_scaling_20220903.csv'))
fig, ax = plt.subplots(figsize=(6.4, 4.2))
g = sc[sc.plots == True]
ax.plot(g.jobs, g.total, 'o-', color='#1f77b4')
for j, v in zip(g.jobs, g.total):
    ax.text(j, v + 4, '{:.0f} s'.format(v), ha='center', fontsize=9.5)
for v, lab in [(ph.total_real.iloc[0], '改善前 (v7)'), (ph.total_real.iloc[1], '不具合修正のみ (v7)')]:
    ax.axhline(v, color='gray', lw=1, ls=':')
    ax.text(12, v + 2, lab, fontsize=9, color='gray', ha='right')
ax.set_xscale('log', base=2); ax.set_xticks([1, 2, 4, 8, 12]); ax.set_xticklabels(['1', '2', '4', '8', '12'])
ax.set_xlabel('並列数 --jobs'); ax.set_ylabel('1 夜の処理時間 [s]（Phase 1–10 の和）')
ax.set_ylim(0, 165)
save(fig, 'fig_speed_jobs_scaling', sc)

# ---------- (3) ディスク容量 ----------
DISK = pd.DataFrame([  # du -sk で測定（2022-09-03）。生データの fits 1158 MB は両方に共通
    dict(version='改善前 (v7)', fits_MB=1158, intermediate_MB=2296 - 1158),
    dict(version='改善後 (v8, 図あり)', fits_MB=1158, intermediate_MB=1178 - 1158),
    dict(version='改善後 (v8, --no-plots)', fits_MB=1158, intermediate_MB=1170 - 1158)])
fig, ax = plt.subplots(figsize=(7.4, 2.9))
for i, r in DISK.iterrows():
    ax.barh(i, r.fits_MB, color='#d9d9d9', label='生データ（fits）' if i == 0 else None)
    ax.barh(i, r.intermediate_MB, left=r.fits_MB, color='#d62728', label='解析で作るファイル' if i == 0 else None)
    ax.text(r.fits_MB + r.intermediate_MB + 30, i, '+{:.0f} MB'.format(r.intermediate_MB), va='center')
ax.set_yticks(range(len(DISK))); ax.set_yticklabels(DISK.version); ax.invert_yaxis()
ax.set_xlabel('1 夜のディレクトリの容量 [MB]（2022-09-03）'); ax.set_xlim(0, 2700)
ax.legend(bbox_to_anchor=(0.5, 1.02), loc='lower center', ncol=2, frameon=False)
save(fig, 'fig_speed_disk', DISK)

# ---------- (4) リアルタイム解析: 1 フレームの遅れ ----------
rl = pd.read_csv(os.path.join(HERE, 'realtime_latency.csv'))
STEPS = [('reduce_2d', 'fits 読み込み・dark・flat', '#9ecae1'), ('onedim', '1 次元化', '#4292c6'),
         ('wavecal', 'comp の波長解', '#d62728'), ('telluric', '大気吸収線の δ', '#ff9896')]
fig, ax = plt.subplots(figsize=(7.4, 3.8))
y = np.arange(len(rl))
left = np.zeros(len(rl))
for k, lab, c in STEPS:
    ax.barh(y, rl[k], left=left, color=c, label=lab, edgecolor='white', lw=0.5); left += rl[k].values
for yi, v in zip(y, left):
    ax.text(v + 0.2, yi, '{:.1f} s'.format(v), va='center', fontsize=9)
ax.set_yticks(y); ax.set_yticklabels([f.replace('.fit', '') for f in rl.frame], fontsize=9); ax.invert_yaxis()
ax.set_xlabel('1 フレームが届いてから処理が終わるまでの時間 [s]（1 プロセス）')
ax.set_xlim(0, left.max() * 1.15)
ax.legend(bbox_to_anchor=(0.5, 1.02), loc='lower center', ncol=4, frameon=False, fontsize=9)
save(fig, 'fig_speed_realtime_latency', rl)

# ---------- (5) 全データの再解析に掛かる時間の見積もり ----------
# 仮定: 10 天体 × 10 年、1 天体あたり年 30 夜、1 夜 30 スペクトル → 3000 夜・9 万スペクトル
N_NIGHT, N_SPEC_PER_NIGHT = 3000, 30
per_spec = {'改善前 (v7)': ph.total_real.iloc[0] / 21, '不具合修正のみ (v7)': ph.total_real.iloc[1] / 21,
            '改善後 (v8, 8 並列)': ph.total_real.iloc[2] / 21}
# 図あり / なしの差は 1 夜 0.5 s 程度なので、図ありの値だけを示す
proj = pd.DataFrame([dict(version=k, sec_per_spectrum=v,
                          hours_all=v * N_NIGHT * N_SPEC_PER_NIGHT / 3600) for k, v in per_spec.items()])
proj['assumption'] = '{} 夜 × {} スペクトル（10 天体 × 10 年 × 年 30 夜）'.format(N_NIGHT, N_SPEC_PER_NIGHT)
fig, ax = plt.subplots(figsize=(7.4, 3.0))
cols = ['#bdbdbd', '#969696', '#1f77b4', '#08519c'][:len(proj)]
ax.barh(range(len(proj)), proj.hours_all, color=cols)
for i, r in proj.iterrows():
    ax.text(r.hours_all + 1, i, '{:.0f} 時間（{:.1f} 日）'.format(r.hours_all, r.hours_all / 24), va='center')
ax.set_yticks(range(len(proj))); ax.set_yticklabels(proj.version); ax.invert_yaxis()
ax.set_xlabel('全データの再解析に掛かる時間 [時間]（9 万スペクトルを仮定）')
ax.set_xlim(0, proj.hours_all.max() * 1.35)
save(fig, 'fig_speed_projection', proj)
