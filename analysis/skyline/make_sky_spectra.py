"""既存のフラット補正済み 2 次元画像（*_flat.csv）から、mkspec_v6.onedim() で 1 次元化をやり直し、
引いているスカイ（*_1dim_sky.csv）を作る。元データは触らず、作業用ディレクトリで実行する。

    python make_sky_spectra.py <night> <作業ディレクトリ>
"""
import os, sys, shutil, types
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
for m in ['specutils', 'specutils.fitting']:
    sys.modules[m] = types.ModuleType(m)
sys.modules['specutils'].Spectrum1D = None; sys.modules['specutils.fitting'].fit_lines = None
from anapy_commands import mkspec_v6

night, work = sys.argv[1], os.path.abspath(sys.argv[2])
src = os.path.join(ROOT, 'sample_data', night)
os.makedirs(work, exist_ok=True)
info = pd.read_csv(os.path.join(src, 'df_info.csv'), index_col=0)
comp = info[info['Head_name'] == 'comp_median']['Name_flat'].iloc[0]
ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull()]
for f in ['df_info.csv', comp] + ob['Name_flat'].tolist():
    if not os.path.exists(os.path.join(work, f)):
        shutil.copy(os.path.join(src, f), work)
os.chdir(work)
for o in ob.itertuples():
    out = o.Name_1dim
    if not os.path.exists(out.replace('.csv', '_sky.csv')):
        mkspec_v6.onedim(o.Name_flat, None, comp, out, o.Name_1dim_comp)
    a = pd.read_csv(out, index_col=0)['Counts'].values
    b = pd.read_csv(os.path.join(src, out), index_col=0)['Counts'].values
    assert np.allclose(a, b), out    # 1 次元スペクトルは既存と同じ
print('done', len(ob))
