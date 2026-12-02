"""HITRAN の線リストから、地点（気圧）を指定して大気透過率を計算する（簡易 line-by-line）。

出典
  ・線リスト: HITRAN2020（Gordon et al. 2022, JQSRT 277, 107949）。hitran.org の公開 API（登録不要）で取得。
  ・空気中波長への換算: Morton (2000, ApJS 130, 403) の式（IAU 標準）。
  ・大気の温度構造: U.S. Standard Atmosphere 1976 を地上温度だけずらしたもの（簡易）。

モデル
  ・大気を気圧で等分した層に分け、各層で Voigt 形の吸収係数を足し合わせる。
      ローレンツ半値半幅 γ_L = γ_air (p/1 atm) (296 K / T)^n_air（H2O は自己広がりも入れる）
      ドップラー半値半幅 γ_D = ν/c √(2 ln2 k T / m)
      線の位置は ν + δ_air (p / 1 atm)（気圧シフト）
      強度の温度依存: 分配関数 Q ∝ T（O2）, T^1.5（H2O）で近似
  ・O2 の体積混合比 0.2095。H2O は地上から高さ 2 km の指数分布で、可降水量 PWV [mm] を与える。
  ・天頂方向（エアマス 1）。エアマスと水蒸気量の違いは、フィットの深さの倍率で吸収する。

    python make_lbl.py            → lbl_trans_<site>.csv（帯, 空気中波長 [Å], O2 と H2O それぞれの透過率）
"""
import os, io, requests
import numpy as np, pandas as pd
from scipy.special import wofz

HERE = os.path.dirname(os.path.abspath(__file__))
C2 = 1.4387769          # cm K
K_B = 1.380649e-23; AMU = 1.66053907e-27; C = 2.99792458e8; NA = 6.02214076e23; G = 9.80665
M_AIR = 28.964e-3

# 帯ごとの波数範囲 [cm^-1]（真空）と使う同位体（HITRAN の global iso id）
BANDS = {'O2_gamma': (15600.0, 16200.0), 'O2_B': (14200.0, 14800.0), 'O2_A': (12800.0, 13300.0), 'H2O_7200': (13400.0, 14150.0)}
ISOS = {'O2': [36, 37, 38], 'H2O': [1, 2, 3, 4]}
MASS = {'O2': 32.0, 'H2O': 18.0}
QEXP = {'O2': 1.0, 'H2O': 1.5}
SITES = {   # 地上気圧 [hPa], 地上温度 [K], 標高 [m]
    'scat': (1010.0, 298.0, 30.0),       # 夏の夜を想定。気圧は海面の標準値付近
    'paranal': (743.0, 285.0, 2635.0),   # SkyCalc との比較用
}


def fetch_lines(band, mol):
    lo, hi = BANDS[band]; isos = ISOS[mol]
    fn = os.path.join(HERE, f'hitran_{band}_{mol}.par')
    if not os.path.exists(fn):
        url = ('https://hitran.org/lbl/api?iso_ids_list=' + ','.join(map(str, isos)) +
               f'&numin={lo}&numax={hi}&head=False&fixwidth=0&sep=[comma]&request_params=par_line')
        r = requests.get(url, timeout=300)
        if r.status_code == 404:      # その範囲に線が無いと 404 が返る
            open(fn, 'w').write('')
        else:
            r.raise_for_status(); open(fn, 'w').write(r.text)
    rows = []
    for ln in open(fn):
        if len(ln) < 67:
            continue
        rows.append(dict(nu=float(ln[3:15]), S=float(ln[15:25]), g_air=float(ln[35:40]), g_self=float(ln[40:45]),
                         E=float(ln[45:55]) if ln[45:55].strip() else 0.0, n_air=float(ln[55:59]), d_air=float(ln[59:67])))
    return pd.DataFrame(rows)


def us_std_T(z_km, T0):
    """U.S. Standard Atmosphere 1976 の温度を地上 T0 にずらしたもの（47 km まで）。"""
    T = np.where(z_km < 11, 288.15 - 6.5 * z_km,
         np.where(z_km < 20, 216.65, np.where(z_km < 32, 216.65 + (z_km - 20), 228.65 + 2.8 * (z_km - 32))))
    return T + (T0 - 288.15) * np.clip(1 - z_km / 11, 0, 1)


def layers(site, n=24):
    p0, T0, h0 = SITES[site]
    pe = np.linspace(p0, 1.0, n + 1)                       # 層の境界 [hPa]
    pm = 0.5 * (pe[:-1] + pe[1:])
    # 高さは p から逆算（スケールハイト 7.6 km の近似; 温度構造と水蒸気の分布にだけ使う）
    z = 7.6 * np.log(1013.25 / pm) - 0.0                    # 海面からの高さ [km]
    T = us_std_T(np.maximum(z - h0 / 1000, 0), T0)
    col_air = (pe[:-1] - pe[1:]) * 100 / G / M_AIR * NA * 1e-4   # 層の空気の柱密度 [molec/cm^2]
    return pm, T, z, col_air


def tau_band(band, mol, site, pwv=15.0, step=0.005, wing=5.0, smin=1e-28):
    lines = fetch_lines(band, mol)
    lo, hi = BANDS[band]
    nu = np.arange(lo, hi, step)
    tau = np.zeros_like(nu)
    if len(lines) == 0:
        return nu, tau
    lines = lines[lines['S'] > smin]
    pm, T, z, col_air = layers(site)
    h0 = SITES[site][2] / 1000
    if mol == 'O2':
        col = 0.2095 * col_air
        vmr = np.full(len(pm), 0.2095)
    else:   # H2O: 地上からの指数分布（スケールハイト 2 km）を PWV に規格化
        w = np.exp(-np.maximum(z - h0, 0) / 2.0) * col_air
        tot = pwv * 0.1 / 18.015 * NA                         # PWV [mm] → [molec/cm^2]
        col = w / w.sum() * tot
        vmr = col / col_air
    for p, t, cl, x in zip(pm, T, col, vmr):
        patm = p / 1013.25
        S = lines['S'].values * (296.0 / t) ** QEXP[mol] * np.exp(-C2 * lines['E'].values * (1 / t - 1 / 296.0)) \
            * (1 - np.exp(-C2 * lines['nu'].values / t)) / (1 - np.exp(-C2 * lines['nu'].values / 296.0))
        gl = (lines['g_air'].values * (1 - x) + lines['g_self'].values * x) * patm * (296.0 / t) ** lines['n_air'].values
        nu0 = lines['nu'].values + lines['d_air'].values * patm
        gd = nu0 / C * np.sqrt(2 * np.log(2) * K_B * t / (MASS[mol] * AMU))
        for n0, s, l, d in zip(nu0, S, gl, gd):
            i0, i1 = np.searchsorted(nu, [n0 - wing, n0 + wing])
            if i1 <= i0:
                continue
            sig = d / np.sqrt(2 * np.log(2))
            zz = ((nu[i0:i1] - n0) + 1j * l) / (sig * np.sqrt(2))
            tau[i0:i1] += cl * s * wofz(zz).real / (sig * np.sqrt(2 * np.pi))
    return nu, tau


def vac_to_air(lam_vac_A):
    s2 = (1e4 / lam_vac_A) ** 2
    n = 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)
    return lam_vac_A / n


def make(site, pwv=15.0):
    out = []
    for b in BANDS:
        nu, t1 = tau_band(b, 'O2', site, pwv=pwv)
        _, t2 = tau_band(b, 'H2O', site, pwv=pwv)
        lam = vac_to_air(1e8 / nu)
        out.append(pd.DataFrame({'band': b, 'lambda_air_A': lam, 't_O2': np.exp(-t1), 't_H2O': np.exp(-t2)}).iloc[::-1])
        print(site, b, 'EW(O2) = %.2f A, EW(H2O) = %.2f A' % (np.trapezoid(1 - np.exp(-t1), lam[::-1][::-1]) * -1,
                                                           np.trapezoid(1 - np.exp(-t2), lam) * -1), flush=True)
    df = pd.concat(out)
    df.to_csv(os.path.join(HERE, f'lbl_trans_{site}.csv'), index=False)
    return df


if __name__ == '__main__':
    for s in SITES:
        make(s)
