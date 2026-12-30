"""較正用フレーム（dark / flat / comp）が欠けている夜に、近い夜のフレームを借りる。

(2026/12/12 S. Urabe) 目的星を撮っているのに較正用フレームが無いだけで夜ごと解析しないのは勿体無いので、
- dark・flat は日によって大きくは変わらないので、日付の最も近い夜のものを借りる
- comp も前後の最も近い夜から借りる（波長のずれは大気吸収線による補正で直る）
- 標準星は借りない（その夜の空の状態に依存するため）。標準星が無い夜は波長較正までで止め、強度較正・等価幅（Phase 8〜10）を飛ばす

借りたフレームは、夜のディレクトリに「<種類>_b<借りた夜>_<元の名前の残り>.fit」というシンボリックリンクとして置く
（例: dark_b20220311_507_3s.fit）。df_info はこれを普通の dark / flat / comp として扱う。
何をどの夜から借りたかは borrowed_cal.csv に書く（scat_archive の取り込みが読む）。
"""
import os
import re
import glob
import datetime

import pandas as pd

BORROW_RE = re.compile(r'^(dark|comp|flat)_b\d{8}_')   # 借りたフレームの名前
NIGHT_RE = re.compile(r'^\d{8}$')
MAX_DAYS = 365                                          # これより離れた夜からは借りない
RECORD = 'borrowed_cal.csv'


def clear(night_dir):
    """前に借りたリンクと記録を消す（流し直しのとき、借り直す）。リンク以外は消さない。"""
    for f in os.listdir(night_dir):
        p = os.path.join(night_dir, f)
        if BORROW_RE.match(f) and os.path.islink(p):
            os.remove(p)
    if os.path.exists(os.path.join(night_dir, RECORD)):
        os.remove(os.path.join(night_dir, RECORD))


def _own_frames(night_dir, kind):
    """その夜が自分で撮った <kind> のフレーム（借りたリンクは除く）。df_info と同じく、名前の先頭（_ の前）で判定する。"""
    return sorted(f for f in os.listdir(night_dir)
                  if f.endswith('fit') and f.split('_')[0] == kind and not BORROW_RE.match(f))


def _exptime(path):
    """露光時間。fits として読めないファイルは NaN（借りる候補から外れる）。"""
    from astropy.io import fits
    try:
        return float(fits.getheader(path)['EXPTIME'])
    except Exception:
        return float('nan')


def _nights_by_distance(dir_DB, night):
    t0 = datetime.datetime.strptime(str(night), '%Y%m%d')
    out = []
    for d in os.listdir(dir_DB):
        if NIGHT_RE.match(d) and d != str(night) and os.path.isdir(os.path.join(dir_DB, d)):
            gap = (datetime.datetime.strptime(d, '%Y%m%d') - t0).days
            if abs(gap) <= MAX_DAYS:
                out.append((abs(gap), gap, d))
    return [(gap, d) for _, gap, d in sorted(out)]     # 同じ距離なら前の夜を先に


def _shape(path):
    """画像の大きさ（行, 列）。読めなければ None。"""
    from astropy.io import fits
    try:
        h = fits.getheader(path)
        return h['NAXIS2'], h['NAXIS1']
    except Exception:
        return None


def _usable(path, kind, shape):
    """(2026/12/30) 借りてよいか: 画像の大きさ（カメラ）が同じで、光の入った dark・点いていない flat でない。"""
    from anapy_commands import cal_check
    try:
        return (shape is None or _shape(path) == shape) and cal_check.problem(path, kind) is None
    except Exception:
        return False


def _find(dir_DB, night, kind, exptime=None, shape=None):
    """<kind> のフレームを持つ最も近い夜を探す。dark は露光時間 exptime が同じものだけ。戻り値 (夜, 日数, [ファイル])。"""
    for gap, d in _nights_by_distance(dir_DB, night):
        dd = os.path.join(dir_DB, d)
        fs = _own_frames(dd, kind)
        fs = [f for f in fs if _exptime(os.path.join(dd, f)) == _exptime(os.path.join(dd, f))]   # 読めない fits は借りない
        if exptime is not None:
            fs = [f for f in fs if abs(_exptime(os.path.join(dd, f)) - exptime) < 1e-6]
        fs = [f for f in fs if _usable(os.path.join(dd, f), kind, shape)]
        if fs:
            return d, gap, fs
    return None, None, []


def borrow(dir_DB, night, lack):
    """lack（df_info_v5 が書く LACK.json の中身）に従って借りる。借りたものの記録（list of dict）を返す。
    何も借りられなければ空のリスト。"""
    night_dir = os.path.join(dir_DB, str(night))
    todo = []
    if not lack['comp']:
        todo.append(('comp', None))
    if not lack['flat']:
        todo.append(('flat', None))
    for e in lack.get('dark_missing_exp', []):
        todo.append(('dark', float(e)))
    rec = []
    sh = None                                          # その夜の天体の画像の大きさ（違うカメラの夜からは借りない）
    for f in sorted(os.listdir(night_dir)):
        if f.endswith('fit') and f.split('_')[0] not in ('dark', 'comp', 'flat'):
            sh = _shape(os.path.join(night_dir, f))
            if sh:
                break
    for kind, exp in todo:
        d, gap, fs = _find(dir_DB, night, kind, exp, sh)
        if d is None:
            print('[借用] {0}{1} を借りられる夜が {2} 日以内に無い'.format(kind, '' if exp is None else ' {:g} s'.format(exp), MAX_DAYS), flush=True)
            continue
        for f in fs:
            src = os.path.realpath(os.path.join(dir_DB, d, f))
            dst = os.path.join(night_dir, '{0}_b{1}_{2}'.format(kind, d, f.split('_', 1)[1] if '_' in f else f))
            if not os.path.lexists(dst):
                os.symlink(src, dst)
        rec.append(dict(kind=kind, exptime_s=exp, donor_night=d, gap_days=gap, n_frames=len(fs)))
        print('[借用] {0}{1}: {2} の {3} 枚（{4:+d} 日）'.format(kind, '' if exp is None else ' {:g} s'.format(exp), d, len(fs), gap), flush=True)
    if rec:
        p = os.path.join(night_dir, RECORD)
        old = pd.read_csv(p) if os.path.exists(p) else None
        pd.concat([old, pd.DataFrame(rec)] if old is not None else [pd.DataFrame(rec)]).to_csv(p, index=False)
    return rec
