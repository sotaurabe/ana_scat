"""mkspec_v5.wave() の波長較正を、太陽系重心補正の手前まで忠実に再現する。

ana_scat（anascat_v6.py → mkspec_v5.py）の波長較正を検証するための関数群。
元コードと同じ手順・同じパラメータで計算し、途中の量（ピーク位置・残差など）を返す。

使い方:
    from wavecal_repro import wavecal
    res = wavecal(sr_comp_1dim)
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

# mkspec_v5.wave() に書かれている線リスト（そのまま）
COARSE_WL = [5852, 6965, 7067, 7272, 7383, 7503, 7635, 7723]          # Step1: 8 本、整数 Å
FINE_WL = [6334.43, 6402.25, 6506.53, 6598.95, 6677.28, 6717.04, 6752.83]  # Step2: 7 本
# 参照: NIST ASD の空気中波長（Ne I 6678.276 Å / Ar I 6752.834 Å など）
FINE_WL_NIST = [6334.428, 6402.248, 6506.528, 6598.953, 6678.276, 6717.043, 6752.834]


def gcf(x, A, mu, sigma, cont):
    return A * np.exp(-(x - mu) ** 2 / (2 * sigma ** 2)) + cont


def step1_peaks(sr_mean):
    """pix 1300–2300 で強い順に 8 本のピークを拾う（元コードと同じ）。"""
    sr2 = sr_mean.loc[1300:2300]
    peaks = {}
    for _ in range(8):
        p = sr2.idxmax()
        peaks[p] = sr2.at[p]
        sr2 = sr2.mask(sr2.index.isin(range(p - 12, p + 13))).dropna()
    return pd.Series(peaks).sort_index()


def wavecal(sr_mean, fine_wl=FINE_WL):
    """元コードの Step1（3 次）→ Step2（1 次）を再現し、途中結果を dict で返す。"""
    pk = step1_peaks(sr_mean)
    mu1, sig1 = [], []
    for x in pk.index:
        d = sr_mean.loc[x - 12:x + 12]
        popt, _ = curve_fit(gcf, d.index.values, d.values,
                            p0=[max(d.values), x, 10, 500], maxfev=20000)
        mu1.append(popt[1]); sig1.append(abs(popt[2]))
    mu1 = np.array(mu1)
    c1 = np.polyfit(mu1, COARSE_WL, 3)
    f1 = np.poly1d(c1)
    lam_pre = f1(sr_mean.index.values.astype(float))
    sr_pre = pd.Series(sr_mean.values, index=lam_pre)

    mu2, sig2 = [], []
    for wl in fine_wl:
        d = sr_pre[wl - 15:wl + 15]
        popt, _ = curve_fit(gcf, d.index.values, d.values,
                            p0=[1000, wl, 10, 1000], maxfev=20000)
        mu2.append(popt[1]); sig2.append(abs(popt[2]))
    mu2 = np.array(mu2)
    c2 = np.polyfit(mu2, fine_wl, 1)
    f2 = np.poly1d(c2)

    def pix2lam(pix):
        return f2(f1(np.asarray(pix, dtype=float)))

    return dict(peaks_pix=pk.index.values, peaks_amp=pk.values,
                mu1=mu1, sig1=np.array(sig1), c1=c1,
                resid1=np.array(COARSE_WL) - f1(mu1),
                mu2=mu2, sig2=np.array(sig2), c2=c2,
                resid2=np.array(fine_wl) - f2(mu2),
                pix2lam=pix2lam, f1=f1, f2=f2)
