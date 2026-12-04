"""注入試験: 星の吸収線が O2 B / O2 A の δ をどれだけ偏らせるかを、視線速度ごとに量る。
    python inject.py [並列数]  →  inject.csv（土台・速度・分解能ごとの δ とその偏り）

土台: 星の線がほとんど無い高温星の実フレーム（2 Ori: 20231028, 20231222 / 58 Aql: 20230903）。
      大気の吸収と、その夜の本物の δ をそのまま含む。
注入: PHOENIX 合成スペクトル（Husser et al. 2013, A&A 553, A6; Teff 4600 K, log g 3.0, [M/H] 0。
      analysis/telluric/template/ にあるもの）を、真空 → 空気に直し（rv_check.py と同じ式）、
      視線速度 v [km/s]（地上の観測者から見た値）だけずらし、ガウシアン（FWHM = 11 Å。星の像が細い場合として 8 Å も）でぼかして、
      帯の範囲の 2 次式で連続光を 1 にそろえてから、土台に掛ける。
測り方: v8 と同じ telluric_corr.fit_band。偏り = δ(注入あり) − δ(注入なし)。
"""
import sys, os, glob
import numpy as np, pandas as pd
from multiprocessing import Pool
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa, telluric_corr as tc
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
TD = '/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/telluric/template'
C = 299792.458
BASES = [('20231028', 'standard_median_10s'), ('20231222', 'standard_median_10s'), ('20230903', 'standard_median_60s')]   # 標準星の中央値スペクトル（2 Ori, 2 Ori, 58 Aql）
VS = np.arange(-120, 121, 10)
FWHMS = [11.0, 8.0]
NJ = int(sys.argv[1]) if len(sys.argv) > 1 else 8


def vac_to_air(lam):
    s2 = (1e4 / lam) ** 2
    return lam / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2))


_w = fits.getdata(os.path.join(TD, 'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')).astype(float)
_f = fits.getdata(os.path.join(TD, 'lte04600-3.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits')).astype(float)
_m = (_w > 6500) & (_w < 8000)
T_LAM = vac_to_air(_w[_m]); T_FLX = _f[_m] / np.median(_f[_m])
GRID = np.arange(6600, 7900, 0.05)


def template(v, fwhm):
    """速度 v でずらし、FWHM でぼかした星のスペクトル（0.05 Å 刻み）。"""
    f = np.interp(GRID, T_LAM * (1 + v / C), T_FLX)
    return gaussian_filter1d(f, fwhm / 2.3548 / 0.05)


def norm_in_band(lam, f, band):
    lo, hi = tc.BANDS[band]
    m = (lam > lo - 30) & (lam < hi + 30)
    p = np.polyfit(lam[m] - lam[m].mean(), f[m], 2)
    return f / np.polyval(p, lam - lam[m].mean())


def load(night, prefix):
    names = sorted(glob.glob(f'{DB}/{night}/{prefix}*_1dim.csv'))
    name = names[len(names) // 2]
    sol = wa.fit_comp(pd.read_csv(name.replace('_1dim.csv', '_1dim_comp.csv'), index_col=0).Counts)
    s = pd.read_csv(name, index_col=0).iloc[:, 0]
    return os.path.basename(name), sol, s.index.values.astype(float), s.values.astype(float)


def one(args):
    night, prefix, v, fwhm = args
    name, sol, x, y = load(night, prefix)
    lam = sol['pix2lam'](x)
    out = dict(night=night, base=name, v_kms=v, fwhm_A=fwhm)
    for band in ['O2_B', 'O2_A']:
        f0 = tc.fit_band(sol, x, y, band)
        if v is None:
            yy = y
        else:
            # 星の線の観測波長 λ_true が、較正後の波長 λ_true + δ（土台で測った δ）に来るように置く
            t = np.interp(lam - f0['delta_A'], GRID, template(v, fwhm))
            yy = y * norm_in_band(lam, t, band)
        f = tc.fit_band(sol, x, yy, band)
        out[band] = f['delta_A'] if f else np.nan
        out[band + '_err'] = f['delta_err_A'] if f else np.nan
    return out


if __name__ == '__main__':
    jobs = [(n, p, None, np.nan) for n, p in BASES] + [(n, p, v, fw) for n, p in BASES for fw in FWHMS for v in VS]
    with Pool(NJ) as pool:
        R = pd.DataFrame(pool.map(one, jobs))
    base = R[R.v_kms.isna()].set_index('night')[['O2_B', 'O2_A']]
    R = R[R.v_kms.notna()].copy()
    R['bias_B'] = R.O2_B - R.night.map(base.O2_B); R['bias_A'] = R.O2_A - R.night.map(base.O2_A)
    R['bias_BmA'] = R.bias_B - R.bias_A
    R.to_csv('inject.csv', index=False)
    print(base.round(2).to_string())
    print(R.groupby(['night', 'fwhm_A'])[['bias_B', 'bias_A', 'bias_BmA']].agg(['min', 'max']).round(2).to_string())
    print(R[R.fwhm_A == 11].pivot_table(index='v_kms', columns='night', values='bias_BmA').round(2).to_string())
