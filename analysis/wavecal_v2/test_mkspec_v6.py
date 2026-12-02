"""mkspec_v6.wave()（新しい波長較正）を実データで動かし、mkspec_v5.wave() と出力を比べる。

  ・元データは触らない（作業用ディレクトリにコピーして実行）
  ・手元に無い specutils / PyAstronomy はスタブ、SkyCoord.from_name（ネットワーク）は座標の固定値で置き換え
    （v6 は太陽系重心補正も astropy の定義通りに変えたので、v5−v6 には較正の差と補正の差の両方が入る）

    python test_mkspec_v6.py <作業ディレクトリ> [フレーム数]
"""
import sys, os, shutil, types, time, warnings
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../..'))
work = os.path.abspath(sys.argv[1]); nframe = int(sys.argv[2]) if len(sys.argv) > 2 else 6
sys.path.insert(0, os.path.join(ROOT, 'script'))

for m in ['specutils', 'specutils.fitting', 'PyAstronomy']:
    sys.modules[m] = types.ModuleType(m)
sys.modules['specutils'].Spectrum1D = None
sys.modules['specutils.fitting'].fit_lines = None
sys.modules['PyAstronomy'].pyasl = types.SimpleNamespace(helcorr=lambda *a, **k: (21.39, 0.0))
_read_csv = pd.read_csv
def read_csv(*a, squeeze=False, **k):          # pandas 2 で廃止された squeeze=True の互換（v5 用）
    df = _read_csv(*a, **k)
    return df.squeeze('columns') if squeeze else df
pd.read_csv = read_csv
from astropy.coordinates import SkyCoord
SkyCoord.from_name = classmethod(lambda cls, n: SkyCoord('22h53m02.26s', '+16d50m28.5s'))

from anapy_commands import mkspec_v5, mkspec_v6, wavecal_atlas as wa

src = os.path.join(ROOT, 'sample_data', '20230723')
info = pd.read_csv(os.path.join(src, 'df_info.csv'), index_col=0)
fr = info[info['Name_1dim_comp'].notna() & (info['Star_name'] == 'IM Peg')].head(nframe)
os.makedirs(work, exist_ok=True)
shutil.copy(os.path.join(src, 'df_info.csv'), work)
for _, o in fr.iterrows():
    for c in ['Name_1dim', 'Name_1dim_comp']:
        shutil.copy(os.path.join(src, o[c]), work)
os.chdir(work)
if os.path.exists('wavecal_qc.csv'):
    os.remove('wavecal_qc.csv')

rows = []
for _, o in fr.iterrows():
    a, c, t = o['Name_1dim'], o['Name_1dim_comp'], o['OBS-START_UTtime']
    t0 = time.time(); mkspec_v5.wave(a, c, t, 'v5_' + o['Name_wave'], 'IM Peg'); t5 = time.time() - t0
    t0 = time.time(); mkspec_v6.wave(a, c, t, 'v6_' + o['Name_wave'], 'IM Peg'); t6 = time.time() - t0
    w5 = pd.read_csv('v5_' + o['Name_wave'], index_col=0); w6 = pd.read_csv('v6_' + o['Name_wave'], index_col=0)
    # 同じ画素（同じカウント列）どうしで波長を比べる
    src1 = pd.read_csv(a, index_col=0).iloc[:, 0]
    j = np.argmin(np.abs(w6.index.values - 6562.8))
    k = np.where(np.isclose(w5['Counts'].values, w6['Counts'].values[j]))[0]
    rows.append(dict(frame=o['First_name'], sec_v5=t5, sec_v6=t6, n_v5=len(w5), n_v6=len(w6),
                     same_columns=list(w5.columns) == list(w6.columns),
                     v5_minus_v6_at_ha_A=float(w5.index.values[k[0]] - w6.index.values[j]) if len(k) else np.nan))
df = pd.DataFrame(rows)
print(df.round(3).to_string())
print(pd.read_csv('wavecal_qc.csv').round(3).to_string())
print(pd.read_csv('df_info.csv', index_col=0).loc[lambda d: d['Name_1dim'].isin(fr['Name_1dim']), ['Func_a', 'Func_b', 'Func_c', 'Func_d']])
print('fit png:', [f for f in os.listdir('.') if f.endswith('_fit.png')][:3])
