"""rv_check.py の結果: 領域ごとの視線速度（夜の中央値）を、補正前・補正後で比べる（夜ごとに 1 図 1 パネル + CSV）。

補正: 大気吸収帯 3 本（O2 B, H2O 7200, O2 A）の δ の直線 δ(λ) = δ₀ + δ₁(λ − 6562.8)（LOGIC.md 10 章）。
    v_corr(λ_c) = v_raw(λ_c) − c · δ(λ_c) / λ_c
太陽系重心補正 v_bary（astropy, 露光中央）も足して、重心系の速度で示す。
天体座標は SIMBAD に繋がらなかったため固定値（下の COORD）。v_bary への影響は 0.01 km/s 未満。
"""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
import astropy.units as u

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out')
C_KMS = 299792.458; HA = 6562.8
REG = {'R1': (5930.0, 6250.0), 'R2': (6330.0, 6520.0), 'R3': (6610.0, 6850.0), 'R4': (6970.0, 7150.0), 'R5': (7390.0, 7560.0)}
BANDS = {'O2_B': 6890.0, 'H2O_7200': 7250.0, 'O2_A': 7640.0}
COORD = {'IM Peg': SkyCoord('22h53m02.26s', '+16d50m28.5s'), 'II Peg': SkyCoord('23h55m04.0s', '+28d38m01s')}
LOC = EarthLocation.from_geodetic(130.74844 * u.deg, 35.70839 * u.deg, 30 * u.m)

summary = []
for night in ['20230723', '20220903']:
    rv = pd.read_csv(os.path.join(OUT, f'rv_regions_{night}.csv'), parse_dates=['t'])
    td = pd.read_csv(os.path.join(OUT, f'telluric_delta_{night}_lbl_scat.csv'))
    xb = np.array(list(BANDS.values())); yb = np.array([td[f'{b}_delta_A'].median() for b in BANDS])
    d1, d0 = np.polyfit(xb - HA, yb, 1)
    star = rv['star'].iloc[0]
    tm = Time(rv['t'].astype(str).tolist(), scale='utc')
    vb = COORD[star].radial_velocity_correction('barycentric', obstime=tm, location=LOC).to(u.km / u.s).value
    rows = []
    for r, (lo, hi) in REG.items():
        lc = 0.5 * (lo + hi)
        v = rv[f'{r}_v_raw'] + vb
        ok = v.notna()
        med = v[ok].median(); err = 1.2533 * 1.4826 * np.median(np.abs(v[ok] - med)) / np.sqrt(ok.sum())
        dl = d0 + d1 * (lc - HA)
        rows.append(dict(night=night, star=star, region=r, lambda_c_A=lc, n=int(ok.sum()), v_raw_bary_kms=med, err_kms=err,
                         delta_at_lc_A=dl, v_corr_bary_kms=med - C_KMS * dl / lc, v_bary_mean_kms=vb.mean()))
    d = pd.DataFrame(rows)
    # 領域どうしの速度の傾き（km/s / 1000 Å）
    for col in ['v_raw_bary_kms', 'v_corr_bary_kms']:
        s, i0 = np.polyfit(d['lambda_c_A'] - HA, d[col], 1, w=1 / d['err_kms'])
        summary.append(dict(night=night, star=star, which=col, slope_kms_per_1000A=s * 1000, v_at_Ha_kms=i0,
                            weighted_mean_kms=np.average(d[col], weights=1 / d['err_kms'] ** 2),
                            chi2_const=float(np.sum(((d[col] - np.average(d[col], weights=1 / d['err_kms'] ** 2)) / d['err_kms']) ** 2)),
                            delta0_A=d0, delta1_A_per_1000A=d1 * 1000))
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ax.errorbar(d['lambda_c_A'], d['v_raw_bary_kms'], yerr=d['err_kms'], fmt='o', color='#7f7f7f', mfc='none', ms=8, capsize=3, label='補正前（comp のみ）')
    ax.errorbar(d['lambda_c_A'], d['v_corr_bary_kms'], yerr=d['err_kms'], fmt='s', color='#d62728', ms=7, capsize=3, label='補正後（大気吸収線）')
    ax.axvline(HA, color='k', lw=0.8, ls=':')
    ax.text(HA, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
    ax.set_xlabel('領域の中心波長 [Å]'); ax.set_ylabel('視線速度（重心系）[km/s]')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.07), ncol=2, frameon=False)
    name = f'fig_rv_regions_{night}'
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
    d.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print(d.round(2).to_string())
s = pd.DataFrame(summary); s.to_csv(os.path.join(OUT, 'rv_check_summary.csv'), index=False)
print(s.round(2).to_string())
