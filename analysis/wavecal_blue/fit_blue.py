"""比較光の青い側の線も入れて、3800–7800 Å で波長解を当てる（試し）。  python fit_blue.py <夜> [deg ...]
線リスト: 赤い側は今と同じ（nist_NeI_ArI_5600_8000.csv）、青い側（3760–5600 Å）は nist_ArI_ArII_NeI_HgI_3600_5800.csv の
  Ar I（強度のあるもの）、Ne I（NIST 強度 ≥ NE_MIN）、Ar II（NIST 強度 ≥ AR2_MIN。ランプが Ar II も光らせている）。いずれも NIST ASD（Kramida et al. 2023）。
初期解: 今の解 λ0 に identify.py の補正（Ar I の並びとの相関が最大）を足したもの。
確かめ: (1) 線ごとの残差（anchor の位置だけ動かして測り直す） (2) 標準星の Balmer 吸収線 (3) 空の Hg 線
出力: fitblue_<夜>_deg<次数>_lines.csv（線ごと）, fitblue_<夜>_check.csv（Balmer・Hg）"""
import sys, glob
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
night = sys.argv[1]; degs = [int(v) for v in sys.argv[2:]] or [3, 4, 5]
J0, J1 = 5650.0, 5850.0       # 青い解と赤い解をつなぐ範囲 [Å]
LMAXB = 6000.0
NE_MIN = 500
AR2_MIN = int(__import__('os').environ.get('AR2_MIN', 300))      # Ar II（NIST の強度の尺度は Ar I と別）
LMIN = 3800.0
B = pd.read_csv('/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/data/nist_ArI_ArII_NeI_HgI_3600_5800.csv')
B['wl'] = B.obs_wl_air_A.fillna(B.ritz_wl_air_A); B['elem'] = B.element.str.split().str[0]; B['nist_int'] = B.rel_int
B = B[B.wl.between(LMIN - 40, 5600) & (((B.element == 'Ar I') & B.rel_int.notna()) | ((B.element == 'Ne I') & (B.rel_int >= NE_MIN)) | ((B.element == 'Ar II') & (B.rel_int >= AR2_MIN)))]
R = wa.load_lines(5600, wa.LMAX + 40)
LINES = pd.concat([B[['elem', 'wl', 'nist_int']], R]).sort_values('wl').reset_index(drop=True)
LINES = LINES[LINES.wl < LMAXB + 40]
print('線', len(LINES), '本（青い側', len(B), '本）')

pix, lam0, C, _ = np.load(f'stack_{night}.npy').T
o = pd.read_csv(f'identify_{night}.csv').iloc[0]
corr = lambda w: np.where(w < 5750, o.b * (w - 5750) / 1000 + o.c * ((w - 5750) / 1000) ** 2 + o.d * ((w - 5750) / 1000) ** 3, 0.0)
lam_init = lam0 + corr(lam0)
f0 = lambda p: np.interp(p, pix, lam_init)
sr = pd.Series(C, index=pix.astype(int))

g = lambda x, a, m, s, c0, c1: c0 + c1 * (x - m) + a * np.exp(-0.5 * ((x - m) / s) ** 2)
BAL = {'Hδ': 4101.73, 'Hγ': 4340.47, 'Hβ': 4861.33, 'Hα': 6562.80}
HG = {'Hg 4047': 4046.57, 'Hg 4358': 4358.34, 'Hg 5461': 5460.75}       # NIST の観測波長（空気中）
std = pd.read_csv(glob.glob(f'{DB}/{night}/standard_median_*_1dim.csv')[0], index_col=0).iloc[:, 0]
stdc = pd.read_csv(glob.glob(f'{DB}/{night}/standard_median_*_1dim_comp.csv')[0], index_col=0).Counts
SKY = np.median([pd.read_csv(f, index_col='pix').Sky_mean.reindex(pix.astype(int)).values for f in glob.glob(f'{DB}/{night}/*_1dim_sky.csv')], axis=0)

def center(lam, y, w, sign, half=45, scan=20):
    best = None
    for c0 in np.arange(w - scan, w + scan + 0.1, 5):
        m = np.abs(lam - c0) < half
        try:
            q, cv = curve_fit(g, lam[m], y[m], p0=[sign * np.ptp(y[m]) * 0.3, c0, 8 if sign < 0 else 4, np.median(y[m]), 0], maxfev=5000)
            if sign * q[0] > 0 and 2 < q[2] < 30 and abs(q[1] - c0) < 15 and (best is None or abs(q[0]) > abs(best[0][0])):
                best = (q, np.sqrt(cv[1, 1]))
        except Exception:
            pass
    return (best[0][1] - w, best[1]) if best else (np.nan, np.nan)

checks = []
def joined(sr_, deg, diagnose=False):
    """赤い側は今と同じ解（5750–7800 Å, 5 次）、青い側は 3800–6000 Å を deg 次で当て、J0–J1 でなめらかにつなぐ。"""
    red = wa.fit_comp(sr_)
    blue = wa.fit_comp(sr_, deg=deg, lmin=LMIN, lmax=LMAXB, lines=LINES, init=f0, diagnose=diagnose, amp_min_diag=300)
    def p2l(p):
        lr, lb = red['pix2lam'](p), blue['pix2lam'](p)
        u = np.clip((lr - J0) / (J1 - J0), 0, 1); w = u * u * (3 - 2 * u)      # 0 → 1 のなめらかな重み
        return (1 - w) * lb + w * lr
    return dict(pix2lam=p2l, components=blue['components'], qc=blue['qc'])

for deg in degs:
    sol = joined(sr, deg, diagnose=True)
    ct = sol['components']; ct.to_csv(f'fitblue_{night}_deg{deg}_lines.csv', index=False)
    a = ct.dropna(subset=['resid_A'])
    blue, red = a[a.wl_eff < 5600], a[a.wl_eff >= 5600]
    strong = blue[blue.amp > 3000]
    rms = lambda s: np.sqrt(np.mean(s ** 2))
    print(f'deg {deg}: qc rel_resid {sol["qc"]["rel_resid"]:.4f}, 線の残差 RMS 青 {rms(blue.resid_A):.2f} Å（{len(blue)} 本）, 強い青い線 {rms(strong.resid_A):.2f} Å（{len(strong)} 本）')
    # 標準星（自分の比較光で別に当てる）
    ssol = joined(stdc, deg)
    sl = ssol['pix2lam'](std.index.values.astype(float))
    for k, w in BAL.items():
        d, e = center(sl, std.values, w, -1); checks.append(dict(deg=deg, kind='標準星 Balmer', line=k, lab_A=w, delta_A=d, err_A=e))
    ll = sol['pix2lam'](pix)
    for k, w in HG.items():
        d, e = center(ll, SKY, w, +1, half=25, scan=5); checks.append(dict(deg=deg, kind='空の Hg', line=k, lab_A=w, delta_A=d, err_A=e))
    # 今の解（v8）との差
    for k, w in BAL.items():
        p = np.interp(w, ll, pix); checks.append(dict(deg=deg, kind='新しい解 − 今の解', line=k, lab_A=w, delta_A=w - np.interp(p, pix, lam0), err_A=np.nan))
c = pd.DataFrame(checks); c.to_csv(f'fitblue_{night}_check.csv', index=False)
print(c.pivot_table(index=['kind', 'line'], columns='deg', values='delta_A').round(2).to_string())
