"""mkspec_v5.py の各関数を 1 フレーム分だけ実行して処理時間を測る。

元コードは無改変で import する。手元環境に無い specutils / PyAstronomy は空のスタブで置き換え、
pandas 2 で廃止された read_csv(squeeze=True) だけ互換シムを当てる。
太陽系重心補正の SkyCoord.from_name（ネットワーク問い合わせ）は別途 1 回だけ実測する。

使い方: python time_phases.py <作業ディレクトリ> <出力CSV>
"""
import sys, os, time, types, glob, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')

workdir, out_csv = sys.argv[1], os.path.abspath(sys.argv[2])
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')

# --- スタブと互換シム ---
for m in ['specutils', 'specutils.fitting', 'PyAstronomy']:
    sys.modules[m] = types.ModuleType(m)
sys.modules['specutils'].Spectrum1D = None
sys.modules['specutils.fitting'].fit_lines = None
pyasl = types.SimpleNamespace(helcorr=lambda *a, **k: (21.39, 0.0))
sys.modules['PyAstronomy'].pyasl = pyasl
_read_csv = pd.read_csv
def read_csv(*a, squeeze=False, **k):
    df = _read_csv(*a, **k)
    return df.squeeze('columns') if squeeze else df
pd.read_csv = read_csv
from astropy.coordinates import SkyCoord
_from_name = SkyCoord.from_name
SkyCoord.from_name = classmethod(lambda cls, n: SkyCoord('22h53m02.26s', '+16d50m28.5s'))

from anapy_commands import mkspec_v5 as mk
os.chdir(workdir)
rx = pd.RangeIndex(500, 2749)
rows = []
def timeit(phase, label, fn, n=1):
    t0 = time.perf_counter(); fn(); dt = time.perf_counter() - t0
    rows.append(dict(phase=phase, label=label, sec=dt, n_calls=n))
    print(f'{phase:8s} {label:40s} {dt:7.2f} s')

f = 'impeg_60s_021'
timeit('P2', 'trim: FITS→CSV (1 frame)', lambda: mk.trim(f + '.fit', 't_trim.csv', 500, 2749, 800, 1350))
darks = sorted(glob.glob('dark_*_60s_trim.csv'))[:10]
timeit('P3', f'medn: median of {len(darks)} frames', lambda: mk.medn(darks, 't_med.csv'), n=len(darks))
timeit('P4', 'dsub: dark subtraction (1 frame)', lambda: mk.dsub(f + '_trim.csv', 't_dark.csv', 'dark_median_60s.csv'))
timeit('P5', 'fdiv: flat division (1 frame)', lambda: mk.fdiv(f + '_dark.csv', 't_flat.csv', 'flat_median_3s_dark.csv'))
timeit('P6', 'onedim: trace+extraction (1 frame)', lambda: mk.onedim(f + '_flat.csv', rx, 'comp_median_3s_flat.csv', 't_1dim.csv', 't_1dim_comp.csv'))
timeit('P7', 'wave: wavelength cal (1 frame, no network)', lambda: mk.wave(f + '_1dim.csv', f + '_1dim_comp.csv', '2023/07/23 14:00:00', 't_wave.csv', 'IM Peg'))
sens = pd.Series(np.ones(1600), index=np.linspace(3600, 7600, 1600))
timeit('P9', 'spec: flux cal (1 frame)', lambda: mk.spec('t_wave.csv', 't_spec.csv', sens, 60))
t0 = time.perf_counter()
try:
    _from_name('IM Peg'); ok = True
except Exception as e:
    ok = False; print('from_name failed:', e)
rows.append(dict(phase='P7', label='SkyCoord.from_name (network, 1 call)', sec=time.perf_counter() - t0 if ok else np.nan, n_calls=1))
print(rows[-1])
pd.DataFrame(rows).to_csv(out_csv, index=False)
