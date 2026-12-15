"""1 フレームの波長較正（Phase 7）の時間を、1 プロセス・1 スレッドで測る（PC 選びの基準にする）。

    python analysis/pc_spec/bench_frame.py <Phase 6 まで流した夜のディレクトリ> [出力 CSV] [フレーム数]

測る方式:
  cold     : 毎回 1 から解く（ver 8.2 と同じ。全夜の一括解析の重さ）
  realtime : 同じ天体の 1 つ前のフレームの解から始める（観測中のリアルタイム解析で使う解き方。ver 8.3 の候補 1 つ分）
出力は一時ディレクトリに書き、夜のディレクトリには何も書かない。
"""
import os, sys
for v in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']:
    os.environ[v] = '1'
import platform, tempfile, time
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'script'))
from anapy_commands import mkspec_v7 as mkspec

night = os.path.abspath(sys.argv[1]); out_csv = sys.argv[2] if len(sys.argv) > 2 else 'bench_frame.csv'
n = int(sys.argv[3]) if len(sys.argv) > 3 else 12
out_csv = os.path.abspath(out_csv)
os.chdir(night)
info = pd.read_csv('df_info.csv', index_col=0)
ob = [r for r in info[info['Name_wave'].notnull()].itertuples() if os.path.exists(r.Name_1dim) and os.path.exists(r.Name_1dim_comp)]
star = pd.Series([r.Star_name for r in ob]).value_counts().index[0]      # いちばんフレームの多い天体
ob = [r for r in ob if r.Star_name == star][:n]
tmp = tempfile.mkdtemp(); rows = []; warm = None
print('マシン:', platform.platform(), platform.processor(), '| 天体', star, len(ob), '枚', flush=True)
for r in ob:
    o = os.path.join(tmp, 'x_wave.csv')
    if os.environ.get('BENCH_MODE') == 'realtime' and warm is not None:
        tc = float('nan')                       # 同時に何本も走らせて混み具合を見るときは、realtime だけ測る
    else:
        t = time.perf_counter(); res, _ = mkspec.wave(r.Name_1dim, r.Name_1dim_comp, r._7, r._6, o, r.Star_name, prev=None, plots=False); tc = time.perf_counter() - t
    if warm is None:
        warm = res['warm']
    t = time.perf_counter()
    res2, _ = mkspec.wave(r.Name_1dim, r.Name_1dim_comp, r._7, r._6, o, r.Star_name, prev=warm['red'], plots=False,
                          blue_cands=[('prev', warm['blue'])] if warm['blue'] else None)
    tw = time.perf_counter() - t
    warm = res2['warm']
    rows.append(dict(concurrent=int(os.environ.get('BENCH_K', 1)), machine=platform.processor() or platform.machine(), frame=r.Name_1dim, cold_s=round(tc, 3), realtime_s=round(tw, 3)))
    print(rows[-1], flush=True)
d = pd.DataFrame(rows); d.to_csv(out_csv, index=False)
print(d[['cold_s', 'realtime_s']].describe().round(2).to_string())
