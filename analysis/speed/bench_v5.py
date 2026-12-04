"""v5.0（anascat_v5.py, 2022/09/22）の Phase ごとの処理時間を測る。元のスクリプトは書き換えず、計測用に次の 8 点だけを補う（どれも計算の中身は変えない）。

  1. データの場所（dir_DB）: v5.0 は研究室のマシンの場所に固定なので、引数の場所に差し替える。
  2. 波長較正の呼び出し: v5.0 は mkspec_v5.wave を引数 4 つで呼ぶが、残っている mkspec_v5.py は v5.1 で
     天体名（太陽系重心補正用）の引数が足されている。v6 と同じく df_info.csv から天体名を引いて渡す。
  7. v5.0 は当てはめが収束しない（RuntimeError）と止まるので、v6 と同じくそのフレームを記録して飛ばす（数を出力する）。
  8. 失敗したフレームは、Phase 8〜10 を同じ本数（21 本）で測れるように、入力の夜のディレクトリにある
     以前の出力（2022 年に研究室のマシンで作った *_wave.csv）を代わりに置く。時間の計測だけのための代用。
  3. pandas 2 で廃止された read_csv(squeeze=True): pandas 1 と同じ動き（1 列なら Series）にする。

    python bench_v5.py <fits の夜のディレクトリ> <作業用の DB ディレクトリ>
    → time_v5_20220903.csv（version, phase, sec）。Phase 11（1 日積算）は研究室のマシンのモジュールが無いので測らない。
"""
import builtins
import os
import shutil
import sys
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.abspath(os.path.join(HERE, '..', '..', 'script'))
src, db = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
night = os.path.basename(src.rstrip('/'))
work = os.path.join(db, night)
if os.path.exists(work):
    shutil.rmtree(work)
os.makedirs(work)
for f in sorted(os.listdir(src)):
    if f.lower().endswith('.fit'):
        shutil.copy2(os.path.join(src, f), work)
print('fits:', len([f for f in os.listdir(work) if f.endswith('.fit')]))

# 5. NumPy 1.24 で消えた別名（np.str など）。NumPy 1.x と同じく組み込みの型を指す
import numpy as np  # noqa: E402
for _k, _v in dict(str=str, int=int, float=float, bool=bool, object=object, complex=complex).items():
    if _k not in np.__dict__:
        setattr(np, _k, _v)

# 3. pandas 1 の squeeze=True と同じ動き
_read_csv = pd.read_csv
def read_csv(*a, squeeze=False, **k):
    df = _read_csv(*a, **k)
    return df.squeeze('columns') if squeeze and df.shape[1] == 1 else df
pd.read_csv = read_csv

# 6. pandas 2 で消えた DataFrame.append / Series.append（pandas 1 と同じく concat した新しいものを返す）
def _append(self, other, ignore_index=False, verify_integrity=False, sort=False):
    if isinstance(other, dict) or (isinstance(other, list) and other and isinstance(other[0], dict)):
        other = pd.DataFrame(other if isinstance(other, list) else [other])
    if isinstance(self, pd.DataFrame) and isinstance(other, pd.Series):
        other = other.to_frame().T
    objs = [self] + (list(other) if isinstance(other, (list, tuple)) else [other])
    return pd.concat(objs, ignore_index=ignore_index, verify_integrity=verify_integrity, sort=sort)
for _cls in (pd.DataFrame, pd.Series):
    if not hasattr(_cls, 'append'):
        _cls.append = _append

# 4. specutils は mkspec_v5.py で import されるだけで使われていない（Spectrum1D / fit_lines の呼び出しが無い）ので、空のモジュールで通す
import types  # noqa: E402
if 'specutils' not in sys.modules:
    try:
        import specutils  # noqa: F401
    except ImportError:
        su = types.ModuleType('specutils'); su.Spectrum1D = None
        sf = types.ModuleType('specutils.fitting'); sf.fit_lines = None; su.fitting = sf
        sys.modules['specutils'] = su; sys.modules['specutils.fitting'] = sf

sys.path.insert(0, SCRIPT)
from anapy_commands import mkspec_v5  # noqa: E402

# 2. 天体名を df_info.csv から引いて渡す（v6 と同じ）
_wave = mkspec_v5.wave
FAILED = {'onedim': [], 'wave': []}
def wave4(in_wave, in_wave_comp, date_time, out_wave):
    info = pd.read_csv('df_info.csv', index_col=0)
    star = info.loc[info['Name_1dim'] == in_wave, 'Star_name'].values[0]
    try:                                   # 7. v5.0 はここで止まる。v6 と同じく RuntimeError だけ記録して飛ばす
        return _wave(in_wave, in_wave_comp, date_time, out_wave, star)
    except RuntimeError:
        FAILED['wave'].append(out_wave)
mkspec_v5.wave = wave4
_onedim = mkspec_v5.onedim
def onedim(*a):
    try:
        return _onedim(*a)
    except RuntimeError:
        FAILED['onedim'].append(a[3])
mkspec_v5.onedim = onedim

# 1. データの場所
code = open(os.path.join(SCRIPT, 'anapy_commands', 'anascat_v5.py')).read()
a = code.index("    if os.path.isdir('/Users/pro-tsuboi2/'):"); b = code.index('    # 解析パラメータの定義')
code = code[:a] + f'    dir_DB = {db!r}\n' + code[b:]

marks = []
SUBST = []
def substitute():
    """8. Phase 8 の前に、df_info.csv にあるのにできていない *_wave.csv を、入力の夜の以前の出力で置き換える。"""
    info = pd.read_csv('df_info.csv', index_col=0)
    for w in info['Name_wave'].dropna():
        if not os.path.exists(w) and os.path.exists(os.path.join(src, w)):
            shutil.copy2(os.path.join(src, w), w); SUBST.append(w)

def tprint(*args, **kw):
    s = ' '.join(map(str, args))
    if s.startswith('*** Phase8'):
        substitute()                        # 計測の区切りより前に済ませる（コピーの時間は Phase 7 に入るが 0.01 s 未満）
    if s.startswith('*** Phase'):
        marks.append((s.split(':')[0].replace('*** ', ''), time.perf_counter()))
    builtins.print(*args, **kw)

g = {'__name__': 'anascat_v5_bench', 'print': tprint}
exec(compile(code, 'anascat_v5.py', 'exec'), g)
t0 = time.perf_counter()
try:
    g['ana'](night)
except ModuleNotFoundError as e:          # Phase 11 の mk1day_avewave_v2 は研究室のマシンにしかない
    builtins.print('Phase 11 は測らない:', e)
t_end = time.perf_counter()
os.chdir(HERE)

rows = []
for i, (ph, t) in enumerate(marks):
    t_next = marks[i + 1][1] if i + 1 < len(marks) else t_end
    rows.append(dict(version='v5.0（元の版）', phase=ph, sec=round(t_next - t, 2)))
rows.append(dict(version='v5.0（元の版）', phase='total(real)', sec=round(t_end - t0, 2)))
rows.append(dict(version='v5.0（元の版）', phase='failed_onedim', sec=len(FAILED['onedim'])))
rows.append(dict(version='v5.0（元の版）', phase='failed_wave', sec=len(FAILED['wave'])))
rows.append(dict(version='v5.0（元の版）', phase='substituted_wave', sec=len(SUBST)))
builtins.print('飛ばしたフレーム:', FAILED, '\n代わりに置いたファイル:', SUBST)
out = pd.DataFrame(rows)
out.to_csv(os.path.join(HERE, f'time_v5_{night}.csv'), index=False)
builtins.print(out.to_string(index=False))
