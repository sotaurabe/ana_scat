"""フレームごとの δ の誤差の原因を調べ、積算枚数を増やすと誤差がどう減るかを試す（2026-12-16）。

    python stack_test.py [night または データのディレクトリ] [star]      （既定 20230723 'IM Peg'）

やること
  1. 1 枚ずつ、パイプラインと同じ telluric_corr.fit_band で 3 帯の δ を測り、残差を保存する。
     残差を「全フレームで共通の形（モデルの合わなさ）」と「フレームごとに変わる部分」に分ける。
     フレームごとに変わる部分を、カウントから見積もった光子雑音と比べる。
  2. 時間で隣り合う N 枚（N = 1, 2, 4, 8, 16, 32）を画素のまま足し、真ん中のフレームの comp で較正して δ を測る。
     δ(Hα) の積算グループ間のばらつき（夜の中の 1 次の変化を引いたあと）と、当てはめの誤差を N に対して記録する。
出力: out/stack_test_<night>_frames.csv, out/stack_test_<night>_stack.csv, out/stack_test_<night>_resid.npz
"""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from anapy_commands import wavecal_atlas as wa
from anapy_commands import telluric_corr as tc

ARG = sys.argv[1] if len(sys.argv) > 1 else '20230723'
STAR = sys.argv[2] if len(sys.argv) > 2 else 'IM Peg'
DATA = ARG if os.path.isdir(ARG) else os.path.join(ROOT, 'sample_data', ARG)
NIGHT = os.path.basename(os.path.normpath(DATA))
if STAR != 'IM Peg' or NIGHT != '20230723':          # 2023-07-23 IM Peg 以外は天体名も付ける
    NIGHT = NIGHT + '_' + STAR.replace(' ', '')
OUT = os.path.join(HERE, 'out')
NS = [1, 2, 4, 8, 16, 32, 64]

info = pd.read_csv(os.path.join(DATA, 'df_info.csv'), index_col=0)
ob = info[(info['Star_name'] == STAR) & info['Name_1dim'].notnull() & info['Name_1dim_comp'].notnull()].copy()
ob = ob[[os.path.exists(os.path.join(DATA, f)) for f in ob['Name_1dim']]]
ob['t'] = pd.to_datetime(ob['OBS-START_UTtime']) + pd.to_timedelta(ob['EXP-Time(sec)'] / 2, unit='s')
ob = ob.sort_values('t').reset_index(drop=True)
print(len(ob), 'frames', flush=True)

specs, sols, prev = [], [], None
for o in ob.itertuples():
    comp = pd.read_csv(os.path.join(DATA, o.Name_1dim_comp), index_col=0).iloc[:, 0]
    spec = pd.read_csv(os.path.join(DATA, o.Name_1dim), index_col=0).iloc[:, 0]
    sol = wa.fit_comp(comp, prev=prev); prev = sol
    specs.append(spec); sols.append(sol)


def measure(sol, spec):
    x = spec.index.values.astype(float); y = spec.values.astype(float)
    row, lams, ds, es, res = {}, [], [], [], {}
    for b in tc.BANDS:
        r = tc.fit_band(sol, x, y, b)
        if r is None:
            continue
        row[f'{b}_delta_A'] = r['delta_A']; row[f'{b}_err_A'] = r['delta_err_A']; row[f'{b}_rel_rms'] = r['rel_rms']
        row[f'{b}_counts_med'] = float(np.median(r['y']))
        res[b] = r
        if not r['at_edge'] and np.isfinite(r['delta_err_A']):
            lams.append(tc.LAM_C[b]); ds.append(r['delta_A']); es.append(r['delta_err_A'])
    d0, d1, cov = tc.line_through(lams, ds, es)
    row.update(delta_ha_A=d0, err_ha_A=np.sqrt(cov[0, 0]) if np.isfinite(cov[0, 0]) else np.nan, n_band=len(lams))
    return row, res


# 1. 1 枚ずつ
rows, resid = [], {b: [] for b in tc.BANDS}
for i, (s, sol) in enumerate(zip(specs, sols)):
    row, res = measure(sol, s)
    row.update(frame=ob.loc[i, 'First_name'], t=ob.loc[i, 't'])
    rows.append(row)
    for b, r in res.items():
        resid[b].append((r['lam'], r['y'], r['fit'], r['used']))
fr = pd.DataFrame(rows)
fr.to_csv(os.path.join(OUT, f'stack_test_{NIGHT}_frames.csv'), index=False)

# 残差: 帯ごとに共通の波長格子へ内挿して、共通の形とフレームごとの部分に分ける
npz = {}
for b, lst in resid.items():
    lo, hi = tc.BANDS[b]
    grid = np.arange(lo + 5, hi - 5, 2.0)
    R = np.array([np.interp(grid, lam, (y - f) / np.median(f)) for lam, y, f, u in lst])       # 残差 / 連続光
    Y = np.array([np.interp(grid, lam, y) for lam, y, f, u in lst])
    npz[f'{b}_grid'] = grid; npz[f'{b}_R'] = R; npz[f'{b}_Y'] = Y
np.savez(os.path.join(OUT, f'stack_test_{NIGHT}_resid.npz'), **npz)

# 2. N 枚ずつ積算
t_h = ((fr['t'] - fr['t'].min()).dt.total_seconds() / 3600).values
srows = []
for N in NS:
    if len(specs) < 2 * N:
        break
    for g0 in range(0, len(specs) - N + 1, N):
        idx = list(range(g0, g0 + N))
        tot = sum(specs[j] for j in idx)
        mid = idx[len(idx) // 2]
        row, _ = measure(sols[mid], tot)
        row.update(N=N, t_h=float(np.mean(t_h[idx])), first=ob.loc[idx[0], 'First_name'])
        srows.append(row)
    print('N', N, 'done', flush=True)
st = pd.DataFrame(srows)
st.to_csv(os.path.join(OUT, f'stack_test_{NIGHT}_stack.csv'), index=False)
print('saved')
