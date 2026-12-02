"""観測中に 1 フレームが届いてから、波長較正と大気吸収線の測定まで終わる時間（リアルタイム解析の目安）を測る。

    python realtime_latency.py <夜のディレクトリ（fits と df_info.csv がある）> [出力 CSV]

較正用の画像（dark / comp / flat の中央値）は夜の始めに 1 回だけ作ってあるとする（build_calibrations）。
1 フレームごとに: fits の読み込み → trim → dark 引き → flat 割り → 1 次元化 → comp の波長解 → 大気吸収線の δ → 書き出し
（1 プロセス、図なし）。
"""
import os, sys, time
import numpy as np, pandas as pd
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../script'))
from anapy_commands import mkspec_v7 as mk, wavecal_atlas as wa, telluric_corr as tc

D = sys.argv[1]; OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'realtime_latency.csv')
os.chdir(D)
info = pd.read_csv('df_info.csv', index_col=0)
X0, X1, Y0, Y1 = 500, 2749, 800, 1350
t = time.perf_counter(); cal = mk.build_calibrations(info, X0, X1, Y0, Y1); t_cal = time.perf_counter() - t
ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull()]
rows = []
for r in list(ob.itertuples())[:10]:
    tt = {}
    t0 = time.perf_counter()
    arr = mk.reduce_frame(r.First_name, r._6, cal, X0, X1, Y0, Y1); tt['reduce_2d'] = time.perf_counter() - t0
    t1 = time.perf_counter()
    mk.onedim(arr, cal['rows'], cal['cols'], cal['comp_flat'], 'rt_' + r.Name_1dim, 'rt_' + r.Name_1dim_comp, plots=False); tt['onedim'] = time.perf_counter() - t1
    t2 = time.perf_counter()
    comp = pd.read_csv('rt_' + r.Name_1dim_comp, index_col=0).iloc[:, 0]
    sol = wa.fit_comp(comp); tt['wavecal'] = time.perf_counter() - t2
    t3 = time.perf_counter()
    spec = pd.read_csv('rt_' + r.Name_1dim, index_col=0).iloc[:, 0]
    m = tc.measure_frame(sol, spec); tt['telluric'] = time.perf_counter() - t3
    tt['total'] = time.perf_counter() - t0
    rows.append(dict(frame=r.First_name, exp_s=r._6, **{k: round(v, 3) for k, v in tt.items()}, delta_ha_frame_A=m['delta_ha_frame_A']))
    print(rows[-1], flush=True)
    for f in ['rt_' + r.Name_1dim, 'rt_' + r.Name_1dim_comp, 'rt_' + r.Name_1dim.replace('.csv', '_sky.csv')]:
        os.remove(f)
df = pd.DataFrame(rows); df['calibration_once_s'] = round(t_cal, 2)
df.to_csv(OUT, index=False)
print(df.describe().round(2).to_string())
