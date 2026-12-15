"""(2026/12/15 ver 8.3) 天体の光球の吸収線で、青い側（Hβ・Hγ・Hδ）の波長の目盛りを赤い側と比べる。
Phase 7 で、青い側の波長解の候補（比較光の残差では区別できない局所解）から 1 つを選ぶのに使う（ana_scat Issue #2）。

同じ星の吸収線は、どの波長でも同じ視線速度を持つ。青い窓で測った速度 v_線 と赤い窓（5930–6250・6330–6520 Å）で測った
速度 v_赤 の差を、その線での「赤い側に対する目盛りの食い違い」E_線 = (v_線 − v_赤) · λ_線 / c [Å] とする。
赤い側は大気の吸収帯で補正してあるので、波長解が正しければ E は 0 の近くになる。
速度は PHOENIX の合成スペクトル（Husser et al. 2013, A&A 553, A6。Teff 4600 K, log g 3.0, [M/H] 0）をぼかし、窓ごとに
「3 次式 × 合成スペクトル + 定数（線を薄める光）」を当てて χ² が最小になる速度。
scat_archive の wave_qc.py（品質管理の「1. 波長決定精度」）と同じ計算。解析だけで完結するように写した。"""
import os
import warnings
import numpy as np

C_KMS = 299792.458
BAL = {'Hd': 4101.73, 'Hg': 4340.47, 'Hb': 4861.33}     # 空気中の静止波長 [Å]（NIST ASD）
WIN = {'Hb': [(4700, 4836), (4886, 5100)], 'Hg': [(4150, 4315), (4365, 4520)], 'Hd': [(4000, 4077), (4127, 4260)],
       'red': [(5930, 6250), (6330, 6520)]}
TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'phoenix_4600_30_00_air.npz')
FWHM_GRID = (8.0, 10.0, 12.0, 14.0)       # 星の線をぼかす幅の候補 [Å]（赤い窓で選び、青い窓にも使う）
V_GRID = np.arange(-400.0, 400.1, 4.0)
R_MIN = 0.5                               # 合成スペクトルが窓の分散を説明する割合 r がこれ以上の窓だけ使う（K 型の光球の線が見える星）
GRID = np.arange(3700.0, 7500.0, 2.0)
_T = None


def template():
    global _T
    if _T is None:
        z = np.load(TEMPLATE)
        g, f = z['wave_air_A'], z['flux']
        step = g[1] - g[0]
        conv = {}
        for fw in FWHM_GRID:
            s = fw / 2.3548 / step
            k = np.exp(-0.5 * (np.arange(-int(5 * s), int(5 * s) + 1) / s) ** 2)
            conv[fw] = np.convolve(f, k / k.sum(), 'same')
        _T = (g, conv)
    return _T


def window_velocity(lam, y, wins, fw):
    g, conv = template()
    tc = conv[fw]
    segs = []
    for lo, hi in wins:
        m = (lam > lo) & (lam < hi) & np.isfinite(y)
        if m.sum() < 20:
            return np.nan, np.nan, np.nan, np.nan
        x = lam[m]; u = (x - x.mean()) / (hi - lo)
        segs.append((x, y[m], np.vstack([u ** i for i in range(4)]).T))
    flat = sum(np.sum((yy - U @ np.linalg.lstsq(U, yy, rcond=None)[0]) ** 2) for x, yy, U in segs)
    c2 = np.zeros(len(V_GRID))
    for j, v in enumerate(V_GRID):
        for x, yy, U in segs:
            A = np.hstack([U * np.interp(x / (1 + v / C_KMS), g, tc)[:, None], U[:, :1]])
            cc = np.linalg.lstsq(A, yy, rcond=None)[0]
            c2[j] += np.sum((yy - A @ cc) ** 2)
    j = int(np.argmin(c2))
    if not 0 < j < len(V_GRID) - 1:
        return np.nan, np.nan, c2[j], flat
    h = V_GRID[1] - V_GRID[0]
    den = c2[j - 1] - 2 * c2[j] + c2[j + 1]
    vb = V_GRID[j] + 0.5 * h * (c2[j - 1] - c2[j + 1]) / den
    n = sum(len(x) for x, _, _ in segs)
    s2 = c2[j] / max(n - 5 * len(segs) - 1, 1)
    a2 = den / h ** 2
    return vb, (np.sqrt(2 * s2 / a2) if a2 > 0 else np.nan), c2[j], flat


def stack(spectra):
    """[(波長, カウント), ...] を連続光（6000–6500 Å の中央値）で揃え、2 Å の格子で中央値をとる。"""
    S = []
    for w, c in spectra:
        w, c = np.asarray(w, float), np.asarray(c, float); o = np.argsort(w)
        yy = np.interp(GRID, w[o], c[o], left=np.nan, right=np.nan)
        med = np.nanmedian(yy[(GRID > 6000) & (GRID < 6500)])
        if np.isfinite(med) and med > 0:
            S.append(yy / med)
    if not S:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmedian(S, axis=0)


def measure(y, lam=GRID):
    """積み重ねたスペクトルの r_red と、線ごとの E [Å]・誤差・r。"""
    best = None
    for fw in FWHM_GRID:
        v, e, c2, flat = window_velocity(lam, y, WIN['red'], fw)
        if np.isfinite(c2) and (best is None or c2 < best[3]):
            best = (fw, v, e, c2, flat)
    if best is None:
        return {}
    fw, vr, er, c2, flat = best
    out = dict(r_red=1 - c2 / flat if flat > 0 else np.nan)
    for k in BAL:
        v, e, c2k, flatk = window_velocity(lam, y, WIN[k], fw)
        out[f'r_{k}'] = 1 - c2k / flatk if np.isfinite(flatk) and flatk > 0 else np.nan
        out[f'E_{k}_A'] = (v - vr) * BAL[k] / C_KMS
        out[f'E_{k}_err_A'] = np.hypot(e, er) * BAL[k] / C_KMS
    return out


def chi2(m):
    """候補を比べる量: 使える窓（r_red と r_線 が R_MIN 以上）の Σ(E/誤差)² と、使えた線の数。"""
    if not m or not (m.get('r_red', np.nan) >= R_MIN):
        return np.nan, 0
    t, n = 0.0, 0
    for k in BAL:
        if m.get(f'r_{k}', np.nan) >= R_MIN and np.isfinite(m.get(f'E_{k}_A', np.nan)) and m[f'E_{k}_err_A'] > 0:
            t += (m[f'E_{k}_A'] / m[f'E_{k}_err_A']) ** 2; n += 1
    return (t if n else np.nan), n
