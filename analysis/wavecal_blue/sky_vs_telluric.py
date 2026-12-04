"""目的星フレームごとに、空の輝線のずれ（装置のずれ）と、大気の吸収線のずれ（装置 ＋ スリットの中の星の位置）を比べる。
    python sky_vs_telluric.py <夜> [並列数]  →  sky_vs_tell_<夜>.csv

ずれ δ = 測った位置 − 波長解での静止波長の位置（Å。正 = 赤い方へずれている。telluric_frames.csv の delta と同じ向き）
・波長解: フレームの比較光で、今と同じ赤い側の解（wavecal_atlas.fit_comp, 5750–7800 Å）を作る。
  5750 Å より青い線は、夜で積み重ねた比較光の「青い側を入れた解」（fit_blue.py, 次数 5）の形を使い、
  Hα でのピクセル位置の差だけ、このフレームの比較光に合わせて平行移動する。
・空: *_1dim_sky.csv の Sky_mean（星の上下の窓の平均）。線の形はガウシアン＋1 次の連続成分、ピクセルで当てる。
  Na D は 2 本（間隔を固定、強さの比 2:1 と仮定）。スリットの像の曲がり（星の行と空の窓の行の差）は直していない（夜を通して一定）。
・大気の吸収線: v8 が目的星のスペクトルで測った telluric_frames.csv の値（O2_B, H2O_7200, O2_A と、それを Hα に寄せた delta_ha_frame_A）。
静止波長（空気中）: Hg I は NIST ASD（2026-12-03 取得の表）。O I 5577.339 / 6300.304 / 6363.776、Na I 5889.950 / 5895.924 は
  NIST ASD の値として広く使われるもの（この作業では一次の表で再確認していない）。"""
import sys, glob, os
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.optimize import least_squares
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
SKY = {'Hg 4047': [4046.57], 'Hg 4358': [4358.34], 'Hg 5461': [5460.75], 'O I 5577': [5577.339],
       'Na D': [5889.950, 5895.924], 'O I 6300': [6300.304], 'O I 6364': [6363.776]}
HA = 6562.8
night = sys.argv[1]; NJ = int(sys.argv[2]) if len(sys.argv) > 2 else 8

def blue_stack():
    """夜で積み重ねた比較光での、青い側を入れた解（ピクセル → 波長）。fit_blue.py と同じもの。"""
    sys.argv = ['x', night, '5']
    src = open('fit_blue.py').read()
    ns = {}
    exec(src.split('g = lambda x, a, m, s, c0, c1')[0], ns)
    exec(src.split('def joined')[1].split('for deg in degs')[0].join(['def joined', '']), ns)
    return ns['pix'], ns['joined'](ns['sr'], 5)['pix2lam'](ns['pix'])

def fit_line(pix, y, pcs):
    """ピクセル pcs（予測位置）のまわりで線を当て、最初の線の位置のずれ [pix] と誤差を返す。"""
    lo, hi = min(pcs) - 12, max(pcs) + 12
    m = (pix > lo) & (pix < hi); x, yy = pix[m], y[m]
    if len(x) < 10 or not np.all(np.isfinite(yy)):
        return np.nan, np.nan, np.nan
    sep = np.array(pcs) - pcs[0]; ratio = np.array([1.0, 0.5])[:len(pcs)]
    u = (x - x.mean()) / 10
    model = lambda q: q[2] + q[3] * u + q[0] * sum(r * np.exp(-0.5 * ((x - pcs[0] - q[1] - s) / q[4]) ** 2) for r, s in zip(ratio, sep))
    q0 = [max(np.nanmax(yy) - np.nanmedian(yy), 1.0), 0.0, np.nanmedian(yy), 0.0, 2.0]
    try:
        r = least_squares(lambda q: model(q) - yy, q0, bounds=([0, -5, -np.inf, -np.inf, 1.0], [np.inf, 5, np.inf, np.inf, 4.0]))
        J = r.jac; cov = np.linalg.pinv(J.T @ J) * np.sum(r.fun ** 2) / max(len(yy) - 5, 1)
        ok = 1.2 < r.x[4] < 3.8 and abs(r.x[1]) < 4.8
        return (r.x[1], np.sqrt(cov[1, 1]), r.x[0]) if ok else (np.nan, np.nan, r.x[0])
    except Exception:
        return np.nan, np.nan, np.nan

def one(args):
    name1, PIXS, LAMS = args
    base = os.path.join(DB, night, name1.replace('_1dim.csv', ''))
    try:
        sol = wa.fit_comp(pd.read_csv(base + '_1dim_comp.csv', index_col=0).Counts)
    except Exception as e:
        return dict(Name_1dim=name1, error=str(e))
    sk = pd.read_csv(base + '_1dim_sky.csv', index_col='pix').Sky_mean
    pix = sk.index.values.astype(float); y = sk.values.astype(float)
    dp = float(sol['lam2pix'](HA)) - np.interp(HA, LAMS, PIXS)          # 夜の解に対するこのフレームの比較光の平行移動
    disp = np.gradient(LAMS, PIXS)
    row = dict(Name_1dim=name1, comp_shift_pix=dp)
    for k, wls in SKY.items():
        pcs = [float(sol['lam2pix'](w)) if w >= 5750 else float(np.interp(w, LAMS, PIXS)) + dp for w in wls]
        d, e, a = fit_line(pix, y, pcs)
        D = np.interp(wls[0], LAMS, disp)
        row.update({f'{k}_delta_A': d * D, f'{k}_err_A': e * D, f'{k}_amp': a})
    return row

if __name__ == '__main__':
    PIXS, LAMS = blue_stack()
    T = pd.read_csv(f'{DB}/{night}/telluric_frames.csv')
    with Pool(NJ) as p:
        rows = p.map(one, [(n, PIXS, LAMS) for n in T.Name_1dim])
    R = pd.DataFrame(rows)
    keep = ['Name_1dim', 'Star_name', 't_mid_utc', 'O2_B_delta_A', 'O2_B_delta_err_A', 'H2O_7200_delta_A', 'H2O_7200_delta_err_A',
            'O2_A_delta_A', 'O2_A_delta_err_A', 'delta_ha_frame_A', 'err_ha_frame_A', 'slope_frame_A_per_1000A', 'delta_ha_applied_A', 'slope_applied_A_per_1000A']
    out = T[keep].merge(R, on='Name_1dim', how='left')
    out.to_csv(f'sky_vs_tell_{night}.csv', index=False)
    print(night, len(out), 'frames'); print(out.filter(like='_delta_A').describe().round(2).T[['count', 'mean', '50%', 'std']].to_string())
