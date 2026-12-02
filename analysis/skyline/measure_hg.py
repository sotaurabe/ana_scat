"""空の Hg 線（街明かり）の位置を測り、comp の波長解でのずれ δ_sky（較正後の波長 − 静止波長）を求める。

    python measure_hg.py <スカイの作業ディレクトリ（make_sky_spectra.py の出力の親）>

・スカイ: mkspec_v6.onedim() が引いているスカイ（星の上下の窓の平均, *_1dim_sky.csv の Sky_mean）
・星の窓（スカイを引く前, Raw）でも同じ線を測って比べる（星の吸収線の影響を受ける）
・行による線の位置のずれ（スリット像の湾曲）: comp の 2 次元画像で測った 2 次式で、スカイの窓の平均位置から
  星の行の位置に直す（LOGIC 参照）。
・線の形は comp で決めた形（wavecal_atlas の shape）。連続光は 1 次式。Hg 5770/5791 は 2 本を間隔固定で同時に当てる。
・静止波長（空気中）: Hg I 5460.735, 5769.598, 5790.663 Å（NIST ASD, Kramida et al. 2023 の値として広く使われるもの。
  一次の表で再確認していない）
"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy.optimize import least_squares
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from anapy_commands import wavecal_atlas as wa

HERE = os.path.dirname(os.path.abspath(__file__))
SKY = sys.argv[1]
HG = {'Hg5461': [5460.735], 'Hg5770+5791': [5769.598, 5790.663]}
C_KMS = 299792.458


def tilt_shift(comp2d, sol, rows_src, rows_sky):
    """comp の 2 次元画像から、行による線の位置（列）の 2 次式を強い線 4 本で求め、
    スカイの窓（上下 2 か所の平均）と星の行の位置の差 [pix] を返す。"""
    d = pd.read_csv(comp2d, index_col=0); rows = d.index.values; cols = d.columns.astype(int).values; A = d.values.astype(float)
    prof = A.sum(1)
    cs = []
    for w in [5852.49, 6965.43, 7383.98, 7635.11]:          # 孤立した強い comp の線
        c0 = int(np.argmin(np.abs(cols - float(sol['lam2pix'](w)))))
        pts = []
        for r0 in range(rows.min() + 20, rows.max() - 20, 20):
            rr = (rows >= r0) & (rows < r0 + 20)
            y = A[rr][:, c0 - 6:c0 + 7].sum(0); x = cols[c0 - 6:c0 + 7].astype(float); y = y - y.min()
            if y.sum() > 0:
                pts.append((r0 + 10, np.sum(x * y) / np.sum(y), y.sum()))
        p = np.array(pts); p = p[p[:, 2] > 0.2 * p[:, 2].max()]
        cs.append(np.polyfit(p[:, 0], p[:, 1], 2))
    c = np.mean(cs, axis=0)
    sh = np.mean([np.polyval(c, r) for r in rows_sky]) - np.polyval(c, rows_src)
    return sh, c


def fit_lines(sol, pix, y, wls, half=14):
    pc = [float(sol['lam2pix'](w)) for w in wls]
    m = (pix > min(pc) - half) & (pix < max(pc) + half)
    x, yy = pix[m], y[m]
    W, sL, sR, f, sw = sol['basis']['shape'](np.mean(wls))
    pk = wa.peak_of(W, sL, sR, f, sw)
    sep = [p - pc[0] for p in pc]
    u = (x - x.mean()) / 10.0

    def model(q):
        d, c0, c1 = q[0], q[1], q[2]; amps = q[3:]
        return c0 + c1 * u + sum(a * wa.profile(x, pc[0] + d + s, W, sL, sR, f, sw) / pk for a, s in zip(amps, sep))
    q0 = [0.0, np.median(yy), 0.0] + [max(yy.max() - np.median(yy), 1.0)] * len(wls)
    r = least_squares(lambda q: model(q) - yy, q0, x_scale=[0.3, abs(q0[1]) + 1, abs(q0[1]) + 1] + [abs(q0[3])] * len(wls))
    dof = max(len(x) - len(q0), 1); s2 = np.sum(r.fun ** 2) / dof
    try:
        err = np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)) * s2)[0]
    except np.linalg.LinAlgError:
        err = np.nan
    return r.x[0], err, r.x[3:]


def main():
    rows = []
    for night in ['20230723', '20220903']:
        src = os.path.join(ROOT, 'sample_data', night)
        info = pd.read_csv(os.path.join(src, 'df_info.csv'), index_col=0)
        comp2d = os.path.join(src, info[info['Head_name'] == 'comp_median']['Name_flat'].iloc[0])
        ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull()]
        prev = None
        for o in ob.itertuples():
            sk = pd.read_csv(os.path.join(SKY, night, o.Name_1dim.replace('.csv', '_sky.csv')), index_col=0)
            comp = pd.read_csv(os.path.join(src, o.Name_1dim_comp), index_col=0).iloc[:, 0]
            sol = wa.fit_comp(comp, prev=prev); prev = sol
            pix = sk.index.values.astype(float)
            r_src = float(sk['row_src'].median()); r_sky = [float(sk['row_sky1'].median()), float(sk['row_sky2'].median())]
            if not rows or rows[-1].get('night') != night:
                tsh, tc = tilt_shift(comp2d, sol, r_src, r_sky)
            for name, wls in HG.items():
                for kind, col in [('sky', 'Sky_mean'), ('star_window_raw', 'Raw')]:
                    d, e, amps = fit_lines(sol, pix, sk[col].values.astype(float), wls)
                    p_meas = float(sol['lam2pix'](wls[0])) + d
                    if kind == 'sky':
                        p_meas -= tsh                      # スカイの窓の位置 → 星の行の位置に直す
                    lam_meas = float(sol['pix2lam'](p_meas))
                    rows.append(dict(night=night, frame=o.First_name, line=name, kind=kind, lab_A=wls[0],
                                     delta_A=lam_meas - wls[0], err_A=e * float(np.gradient(sol['pix2lam'](np.array([p_meas - 1, p_meas, p_meas + 1])))[1]),
                                     amp=float(amps[0]), tilt_shift_pix=tsh if kind == 'sky' else 0.0))
            print(night, o.First_name, {f"{r['line']}/{r['kind']}": round(r['delta_A'], 2) for r in rows[-4:]}, flush=True)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(HERE, 'out', 'hg_delta.csv'), index=False)
    print(df.groupby(['night', 'line', 'kind'])['delta_A'].agg(['median', 'std', 'count']).round(2).to_string())
    print('tilt shift [pix]:', df.groupby('night')['tilt_shift_pix'].max().round(3).to_dict())


if __name__ == '__main__':
    os.makedirs(os.path.join(HERE, 'out'), exist_ok=True)
    main()
