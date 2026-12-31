"""較正用の画像（dark / flat）が使えるかを、明るさで調べる。

(2026/12/30 S. Urabe) 光の入った dark、比較光を撮ってしまった「dark」、ランプの点いていない flat をそのまま使うと、
その夜の全フレームの 1 次元化・波長較正が壊れる（2020-03-17, 2020-07-02, 2021-10-23, 2021-11-14, 2021-11-28, 2021-11-29）。
スリットの像の中と外の明るさの差（ADU）で判定する。
  dark … 差が DARK_MAX_EXCESS より大きければ、光が入っている（正常な dark の差は 10 以下、比較光の画像は 60〜90）
  flat … 差が FLAT_MIN_SIGNAL より小さければ、ランプが点いていない（正常な flat は 1 万以上）
使えない画像は無いものとして扱い（df_info_v5）、必要なら近い夜から借りる（cal_borrow）。
"""
import numpy as np

DARK_MAX_EXCESS = 30.0
FLAT_MIN_SIGNAL = 1000.0

# 画像の大きさ（行, 列）→ カメラごとの範囲。
#   x, y: 1 次元化に使う範囲（画素）、dx, dy: 行・列のラベルに足す数、slit, outside: 検査に使う行、cols: 検査に使う列
# ATIK-460ex（ふだんのカメラ）は、anascat_v8 の PIXX_MIN などと同じ。
# ATIK-420（2018-10-30〜11-07）は画素が 4.4 µm（460ex は 4.54 µm）で、読み出しの範囲も違う。
#   ラベルに dx, dy を足すと、スリットの行と、比較光の線の位置（Ar 6965 Å が 1931 → 1933）が 460ex とほぼ同じ数になる。
CAMERAS = {
    (2199, 2749): dict(name='ATIK-460ex', x=None, y=None, dx=0, dy=0, slit=(1090, 1130), outside=(400, 440), cols=(1500, 1700)),
    (1219, 1619): dict(name='ATIK-420', x=(0, 1619), y=(268, 818), dx=500, dy=532, slit=(560, 600), outside=(100, 140), cols=(700, 1100)),
}


def problem(path, kind):
    """使えない理由（日本語の文字列）。使えるなら None。kind: 'dark' / 'flat'。知らない大きさの画像は調べない。"""
    import astropy.io.fits as ft
    if kind not in ('dark', 'flat'):
        return None
    with ft.open(path, memmap=False) as h:
        cam = CAMERAS.get((h[0].header.get('NAXIS2'), h[0].header.get('NAXIS1')))
        if cam is None:
            return None
        c0, c1 = cam['cols']
        lv = [float(np.median(np.asarray(h[0].section[r0:r1, c0:c1]))) for r0, r1 in (cam['slit'], cam['outside'])]
    d = lv[0] - lv[1]
    if kind == 'dark' and d > DARK_MAX_EXCESS:
        return 'dark に光が入っている（スリットの中が外より {:.0f} ADU 明るい）'.format(d)
    if kind == 'flat' and d < FLAT_MIN_SIGNAL:
        return 'flat のランプが点いていない（スリットの中と外の差が {:.0f} ADU）'.format(d)
    return None
