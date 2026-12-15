"""波長較正（Phase 7）の 1 フレーム分の時間と内訳を測る。マシンによる速さの違いを調べるため。

    python analysis/speed/profile_wave1.py <夜のディレクトリ>

夜のディレクトリは、anascat_v8.py で Phase 6 まで流したもの（*_1dim_comp.csv がある）。
出力は一時ディレクトリに書き、夜のディレクトリには何も書かない。
"""
import os
import sys
for v in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']:
    os.environ[v] = '1'                    # 並列の子プロセスと同じく 1 スレッドで測る
import cProfile
import pstats
import platform
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'script'))
from anapy_commands import mkspec_v7 as mkspec, wavecal_atlas

night = os.path.abspath(sys.argv[1])
os.chdir(night)
info = pd.read_csv('df_info.csv', index_col=0)
r = next(r for r in info[info['Name_wave'].notnull()].itertuples() if os.path.exists(r.Name_1dim) and os.path.exists(r.Name_1dim_comp))
print('マシン:', platform.platform(), platform.processor(), '| numpy', np.__version__)
try:
    np.show_config(mode='dicts') and None
    cfg = np.show_config(mode='dicts')
    print('BLAS:', cfg['Build Dependencies']['blas'].get('name'), cfg['Build Dependencies']['blas'].get('version'))
except Exception as e:
    print('BLAS: 不明', e)
print('フレーム:', r.Name_1dim)

sr = pd.read_csv(r.Name_1dim_comp, index_col=0, dtype={0: int}).iloc[:, 0]
t = time.perf_counter(); wavecal_atlas.fit_comp(sr, prev=None, return_model=True); t_fit = time.perf_counter() - t
out = os.path.join(tempfile.mkdtemp(), 'x_wave.csv')
t = time.perf_counter(); mkspec.wave(r.Name_1dim, r.Name_1dim_comp, r._7, r._6, out, r.Star_name, prev=None, plots=False); t_wave = time.perf_counter() - t
print('fit_comp（比較光の線の当てはめ）: {:.2f} s / wave 全体: {:.2f} s'.format(t_fit, t_wave))

pr = cProfile.Profile()
pr.enable()
mkspec.wave(r.Name_1dim, r.Name_1dim_comp, r._7, r._6, out, r.Star_name, prev=None, plots=False)
pr.disable()
pstats.Stats(pr).sort_stats('cumulative').print_stats(25)
