"""星の光球吸収線で視線速度を測り、大気吸収線による波長補正が星の光にも効いているかを確かめる。

    python rv_check.py [night]          （既定 20230723）

考え方
  ・大気吸収帯で測ったずれは δ(λ) = δ₀ + δ₁ (λ − 6562.8 Å) とほぼ直線だった（LOGIC.md 10 章）。
  ・この目盛りの違いが星の光そのものに効いているなら、comp だけで較正した波長で星の視線速度を測ると、
    速度が領域の波長によって変わるはず:  v_raw(λ_c) ≈ v_true + c · δ(λ_c) / λ_c
  ・補正後の速度  v_corr(λ_c) = v_raw(λ_c) − c · δ(λ_c) / λ_c  は、領域によらず一定になるはず。
  ・この確かめは系の速度 γ を知らなくてもできる（領域どうしの差だけを見る）。

手順（フレームごと、領域ごと）
  1. comp で波長解と線の形を求める（wavecal_atlas）。
  2. PHOENIX の合成スペクトル（Husser et al. 2013, A&A 553, A6; Teff 4600 K, log g 3.0, [M/H] 0）を
     空気中波長に直し、画素の細かい格子に写して、comp で得た線の形で畳み込む。
  3. 速度 v をずらしたモデルに連続光（画素の 3 次式）を掛けて線形に解き、χ²(v) の最小を放物線で求める。
"""
import os, sys, warnings
import numpy as np, pandas as pd
from astropy.io import fits
warnings.filterwarnings('ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from anapy_commands import wavecal_atlas as wa

NIGHT = sys.argv[1] if len(sys.argv) > 1 else '20230723'
DATA = os.path.join(ROOT, 'sample_data', NIGHT)
OUT = os.path.join(HERE, 'out')
C_KMS = 299792.458
HA = 6562.8
# 大気の強い吸収帯と Hα（彩層の放射）を避けた領域 [Å]
REGIONS = {'R1': (5930.0, 6250.0), 'R2': (6330.0, 6520.0), 'R3': (6610.0, 6850.0),
           'R4': (6970.0, 7150.0), 'R5': (7390.0, 7560.0)}
V_GRID = np.arange(-300.0, 300.1, 2.0)
DPIX = 0.05


def vac_to_air(lam_vac_A):
    s2 = (1e4 / lam_vac_A) ** 2
    return lam_vac_A / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2))


TD = os.path.join(HERE, 'template')
_w = fits.getdata(os.path.join(TD, 'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')).astype(float)
_f = fits.getdata(os.path.join(TD, 'lte04600-3.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits')).astype(float)
_m = (_w > 5700) & (_w < 7900)
T_LAM = vac_to_air(_w[_m]); T_FLX = _f[_m] / np.median(_f[_m])


def region_rv(sol, spec, lo, hi, clip=4.0):
    pix = spec.index.values.astype(float); lam = sol['pix2lam'](pix)
    m = (lam > lo) & (lam < hi)
    x, y = pix[m], spec.values[m].astype(float)
    if len(x) < 20 or np.median(y) <= 0:
        return np.nan, np.nan
    # テンプレートを細かい画素格子に写して、線の形で畳み込む
    pf = np.arange(x.min() - 25, x.max() + 25, DPIX)
    lf = sol['pix2lam'](pf)
    tf = np.interp(lf, T_LAM, T_FLX)
    W, sL, sR, f, sw = sol['basis']['shape'](0.5 * (lo + hi))
    kx = np.arange(-15, 15 + DPIX / 2, DPIX)
    k = wa.profile(kx, 0.0, W, sL, sR, f, sw); k /= k.sum()
    tc = np.convolve(tf, k, mode='same')
    disp = np.gradient(lf, pf)
    u = (x - x.mean()) / (x.max() - x.min())
    ok = np.ones(len(x), bool)
    for it in range(4):
        c2 = []
        for v in V_GRID:
            # 視線速度 v の星の、静止波長 λ の光は λ(1 + v/c) に写る → 画素 x では x − Δx の値を見る
            shift = np.interp(x, pf, lf) * v / C_KMS / np.interp(x, pf, disp)
            M = np.interp(x - shift, pf, tc)
            A = np.vstack([M * u ** i for i in range(4)]).T
            cc, *_ = np.linalg.lstsq(A[ok], y[ok], rcond=None)
            r = y - A @ cc
            c2.append(np.sum(r[ok] ** 2))
        c2 = np.array(c2); j = int(np.argmin(c2))
        v = V_GRID[j]
        shift = np.interp(x, pf, lf) * v / C_KMS / np.interp(x, pf, disp)
        M = np.interp(x - shift, pf, tc); A = np.vstack([M * u ** i for i in range(4)]).T
        cc, *_ = np.linalg.lstsq(A[ok], y[ok], rcond=None); r = y - A @ cc
        sig = 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok])))
        new_ok = np.abs(r) < clip * sig
        if (new_ok == ok).all():
            break
        ok = new_ok
    if not (0 < j < len(V_GRID) - 1):
        return np.nan, np.nan
    h = V_GRID[1] - V_GRID[0]
    a2 = (c2[j - 1] - 2 * c2[j] + c2[j + 1]) / h ** 2
    vb = V_GRID[j] + 0.5 * h * (c2[j - 1] - c2[j + 1]) / (c2[j - 1] - 2 * c2[j] + c2[j + 1])
    s2 = c2[j] / max(ok.sum() - 5, 1)
    return vb, (np.sqrt(2 * s2 / a2) if a2 > 0 else np.nan)


def main():
    info = pd.read_csv(os.path.join(DATA, 'df_info.csv'), index_col=0)
    ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull() & info['Name_1dim_comp'].notnull()].copy()
    ob = ob[[os.path.exists(os.path.join(DATA, f)) for f in ob['Name_1dim']]]
    ob['t'] = pd.to_datetime(ob['OBS-START_UTtime']) + pd.to_timedelta(ob['EXP-Time(sec)'] / 2, unit='s')
    ob = ob.sort_values('t')
    rows, prev = [], None
    for i, o in enumerate(ob.itertuples()):
        comp = pd.read_csv(os.path.join(DATA, o.Name_1dim_comp), index_col=0).iloc[:, 0]
        spec = pd.read_csv(os.path.join(DATA, o.Name_1dim), index_col=0).iloc[:, 0]
        sol = wa.fit_comp(comp, prev=prev); prev = sol
        row = dict(frame=o.First_name, star=o.Star_name, t=o.t)
        for rn, (lo, hi) in REGIONS.items():
            v, e = region_rv(sol, spec, lo, hi)
            row[f'{rn}_v_raw'] = v; row[f'{rn}_err'] = e
        rows.append(row)
        print(i, o.First_name, {k: round(v, 1) for k, v in row.items() if k.endswith('_v_raw')}, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, f'rv_regions_{NIGHT}.csv'), index=False)


if __name__ == '__main__':
    main()
