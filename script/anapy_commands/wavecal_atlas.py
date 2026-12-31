"""比較光（Ne/Ar）スペクトル全体を 1 つのモデルで当てて波長解を決める（mkspec_v5 の Step 1/2 の置き換え）。

モデル
  comp(pix) − 連続成分 = Σ_j a_j · P_j(pix)
    P_j   … 成分 j の線の形。NIST の線 i（空気中波長 λ_i）はピクセル位置 X(λ_i) に置く。
            X は λ のルジャンドル多項式（次数 deg）。
    線の形 … 箱型（幅 W）の左右の縁をガウシアン（左 s_L, 右 s_R）でぼかしたもの ＋ 裾（幅 s_w のガウシアン × 割合 f）を、
            1 画素の幅で積分したもの。W, s_L, s_R は波長の 2 次式、f, s_w は全線共通。
            ・画素で積分しないと、縁の鋭い箱型では線が画素のどこに落ちるかで中心が 0.1–0.3 pix ずれる
            ・裾が無いと、実際の線の裾（ピークの 1–3%）を近くの弱い NIST 線で埋めてしまい偽のブレンドができる
            ・左右の非対称と波長による変化が無いと、強い線（7000–7600 Å）の形が Hα 付近に押し付けられる
    a_j ≥ 0 … 成分の強さ。この comp から毎回決める（非負最小二乗）。NIST の強度がランプと違っても構わない。

成分（build_components）
  4.5 Å 以内に連なる NIST 線は 1 つの成分にする。
    anchor … 1 本だけ、または同じ元素で NIST 強度が全部分かっている組（強度比を NIST に固定した合成線）。波長解を決める。
    free   … 元素が混ざる／強度不明を含む組。中の配分が決まらず波長解と縮退するので、自由なずれを許し、
             カウントの再現にだけ使う（波長解には寄与しない）。

使い方
    from anapy_commands import wavecal_atlas as wa
    sol = wa.fit_comp(sr_comp)            # sr_comp: index = pix, 値 = カウント
    lam = sol['pix2lam'](pix)             # ピクセル → 空気中波長 [Å]（太陽系重心補正前）
    sol['qc'], wa.qc_flags(sol['qc'])     # 品質確認

線リスト: data/nist_NeI_ArI_5600_8000.csv（NIST ASD; Kramida et al. 2023, Ne I / Ar I の空気中波長）
"""
import os
import numpy as np
import pandas as pd
from numpy.polynomial import legendre as L
from scipy.optimize import curve_fit, least_squares, nnls, minimize_scalar  # noqa: F401
from scipy.special import erf
from scipy import sparse
from scipy.ndimage import minimum_filter1d, uniform_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
LINELIST = os.path.join(HERE, 'data', 'nist_NeI_ArI_5600_8000.csv')

# 初期解（mkspec_v5 の Step 1 相当）の 8 本。v5 は整数 Å だったので NIST の値にする。
# 7723.76 (Ar) と 7724.62 (Ne) は分離できないので初期解では 7724.0 とする（最終解には影響しない）。
COARSE_NIST = [5852.4878, 6965.4307, 7067.2181, 7272.9359, 7383.9805, 7503.8691, 7635.1060, 7724.0]

LMIN, LMAX = 5750.0, 7800.0    # 当てはめる波長範囲 [Å]
# (2026/12/30) ATIK-420（2018-10-30〜11-07）は赤い端が ~7390 Å で切れる（ラベル 2118 まで。460ex は 2748 まで）。
# 初期解は、写っている 4 本（Ne 5852、Ar 6965・7067・7273）から求める
SHORT_PIX = 2300               # 画素のラベルがここまで無い画像は、短い範囲とみなす
SHORT_LMAX = 7340.0            # 短い画像で当てはめる範囲の赤い端 [Å]
COARSE_SHORT = [(1460, 5852.4878), (1933, 6965.4307), (1977, 7067.2181), (2068, 7272.9359)]   # (線のおよその位置, 波長)
CLUSTER_A = 4.5                # これより近い NIST 線は 1 つの成分にする [Å]（FWHM ~11 Å の約 0.4 倍）
SYS_FRAC = 0.02                # モデルの系統誤差（カウントの 2%）。強い線だけで形が決まらないようにする
HA = 6562.8


# ---------------------------------------------------------------- 線の形
def _G(u, r):
    """∫ erf(u/r) du。"""
    return u * erf(u / r) + r / np.sqrt(np.pi) * np.exp(-(u / r) ** 2)


def _edge_int(u, r):
    """0.5·(1 + erf(u/r)) を u−0.5〜u+0.5 で積分した値（ぼかした段差の画素積分）。"""
    return 0.5 + 0.5 * (_G(u + 0.5, r) - _G(u - 0.5, r))


def profile(x, mu, W, sL, sR, f, sw):
    """画素で積分した線の形。中心 mu は箱の左右の縁の中点。"""
    rL = np.sqrt(2) * np.maximum(sL, 1e-3); rR = np.sqrt(2) * np.maximum(sR, 1e-3)
    u = x - mu
    box = _edge_int(u + W / 2, rL) - _edge_int(u - W / 2, rR)
    rw = np.sqrt(2) * sw
    wing = f * sw * np.sqrt(np.pi / 2) * (erf((u + 0.5) / rw) - erf((u - 0.5) / rw))
    return box + wing


def peak_of(W, sL, sR, f, sw):
    return profile(0.0, 0.0, W, sL, sR, f, sw)


def fwhm_pix(W, sL, sR, f=0.0, sw=1.0):
    """線の形の FWHM [pix]（画素積分の影響を除いた、連続な形で測る）。"""
    xx = np.linspace(-3 * (W + 3 * max(sL, sR) + 3 * sw), 3 * (W + 3 * max(sL, sR) + 3 * sw), 6001)
    rL, rR, rw = np.sqrt(2) * max(sL, 1e-3), np.sqrt(2) * max(sR, 1e-3), np.sqrt(2) * sw
    y = 0.5 * (erf((xx + W / 2) / rL) - erf((xx - W / 2) / rR)) + f * np.exp(-(xx / rw) ** 2)
    a = xx[y >= 0.5 * y.max()]
    return a[-1] - a[0]


# ---------------------------------------------------------------- 線リスト
def load_lines(lmin=LMIN - 40, lmax=LMAX + 40, path=LINELIST):
    """NIST 線リスト（空気中波長。観測値が無ければ Ritz 値）。"""
    t = pd.read_csv(path)
    t['wl'] = t['obs_wl_air_A'].fillna(t['ritz_wl_air_A'])
    t['nist_int'] = pd.to_numeric(t['rel_int'], errors='coerce')
    t['elem'] = t['element'].str.split().str[0]
    return t[(t['wl'] > lmin) & (t['wl'] < lmax)].sort_values('wl').reset_index(drop=True)[['elem', 'wl', 'nist_int']]


def build_components(lines, cluster_A=CLUSTER_A, free_wl=()):
    """free_wl: anchor のうち、この波長（±0.5 Å）に一致するものを free にする（1 本抜き検証用）。"""
    wl = lines['wl'].values
    gid = np.r_[0, np.cumsum(np.diff(wl) > cluster_A)]
    comps = []
    for g in np.unique(gid):
        d = lines[gid == g]
        lab = ' + '.join(f"{e} {x:.2f}" for e, x in zip(d['elem'], d['wl']))
        is_anchor = len(d) == 1 or (d['elem'].nunique() == 1 and d['nist_int'].notna().all())
        if is_anchor:
            w0 = d['nist_int'].fillna(1.0).values.astype(float)
            if any(abs(np.sum(w0 / w0.sum() * d['wl'].values) - fw) < 0.5 for fw in free_wl):
                is_anchor = False
        if is_anchor:
            w = d['nist_int'].fillna(1.0).values.astype(float); w = w / w.sum()
            comps.append(dict(kind='anchor', wl=d['wl'].values, w=w, label=lab, elem=d['elem'].iloc[0],
                              wl_eff=float(np.sum(w * d['wl'].values))))
        else:
            wv = d['wl'].values                                         # 1 Å 以内はまとめる（列の縮退を防ぐ）
            sub = np.r_[0, np.cumsum(np.diff(wv) > 1.0)]
            wm = np.array([wv[sub == j].mean() for j in np.unique(sub)])
            comps.append(dict(kind='free', wl=wm, w=None, label=lab, elem='mix', wl_eff=float(wv.mean())))
    return comps


# ---------------------------------------------------------------- 初期解
def _gcf(x, A, mu, sig, c):
    return A * np.exp(-(x - mu) ** 2 / (2 * sig ** 2)) + c


def initial_solution(sr, pix_lo=1300, pix_hi=2300):
    """mkspec_v5 の Step 1 と同じ手順（pix 1300–2300 の強い 8 本 → 3 次式）。線の波長だけ NIST の値。"""
    if sr.index.max() < SHORT_PIX:
        mu = []
        for p0, _ in COARSE_SHORT:
            p = sr.loc[p0 - 20:p0 + 20].idxmax(); d = sr.loc[p - 9:p + 9]
            popt, _ = curve_fit(_gcf, d.index.values.astype(float), d.values, p0=[d.max() - d.min(), p, 2, d.min()], maxfev=20000)
            mu.append(popt[1])
        return np.poly1d(np.polyfit(mu, [w for _, w in COARSE_SHORT], 2)), np.array(mu)
    s2 = sr.loc[pix_lo:pix_hi]
    pk = []
    for _ in range(8):
        p = s2.idxmax(); pk.append(p)
        s2 = s2[(s2.index < p - 12) | (s2.index > p + 12)]
    mu = []
    for p in sorted(pk):
        d = sr.loc[p - 12:p + 12]
        popt, _ = curve_fit(_gcf, d.index.values.astype(float), d.values, p0=[d.max(), p, 2, d.min()], maxfev=20000)
        mu.append(popt[1])
    return np.poly1d(np.polyfit(mu, COARSE_NIST, 3)), np.array(mu)


def profile_prefit(sr, f0, ref=(6965.4307, 7067.2181, 7147.0416, 7272.9359)):
    """孤立した強い Ar 線で線の形の初期値（W, s, f, s_w）を決める。"""
    pix = sr.index.values.astype(float); y = sr.values.astype(float); lam = f0(pix)
    fn = lambda x, A, mu, W, s, f, sw, c: A * profile(x, mu, W, s, s, f, sw) + c
    out = []
    for w in ref:
        pc = np.interp(w, lam, pix); m = (pix > pc - 14) & (pix < pc + 14)
        xx, v = pix[m], y[m]
        try:
            q, _ = curve_fit(fn, xx, v, p0=[v.max(), pc, 4.0, 0.6, 0.1, 2.3, v.min()], sigma=np.sqrt(np.abs(v) + 100),
                             bounds=([0, pc - 3, 2, 0.05, 0, 1, -np.inf], [np.inf, pc + 3, 9, 4, 0.5, 6, np.inf]), maxfev=20000)
            out.append(q[2:6])
        except (RuntimeError, ValueError):
            pass
    return np.median(out, axis=0) if out else np.array([4.0, 0.6, 0.1, 2.3])


def fnnls(AtA, Atb, P0=None, maxiter=None):
    """正規方程式での非負最小二乗（Lawson–Hanson を Bro & de Jong 1997 の形で）。

    P0（前回正だった変数の集合）から始めると、ほとんど 1–2 回の連立方程式で終わる。
    scipy.optimize.nnls と同じ解（許容誤差の範囲で）を返す。
    """
    n = len(Atb)
    tol = 1e-12 * max(np.abs(Atb).max(), 1e-300) * n
    P = np.zeros(n, bool) if P0 is None else P0.copy()
    x = np.zeros(n)
    maxiter = maxiter or 3 * n

    def solve_on(Pm):
        z = np.zeros(n)
        if Pm.any():
            idx = np.where(Pm)[0]
            try:
                z[idx] = np.linalg.solve(AtA[np.ix_(idx, idx)], Atb[idx])
            except np.linalg.LinAlgError:
                z[idx] = np.linalg.lstsq(AtA[np.ix_(idx, idx)], Atb[idx], rcond=None)[0]
        return z

    # 出発点: P0 で解き、負の変数だけを外して解き直す → 実行可能な x
    while P.any():
        z = solve_on(P)
        if (z[P] > 0).all():
            x = z
            break
        P &= z > 0
    for _ in range(maxiter):
        w = Atb - AtA @ x
        cand = (~P) & (w > tol)
        if not cand.any():
            break
        if _ < 5:
            P |= cand
        else:
            P[np.argmax(np.where(cand, w, -np.inf))] = True
        z = solve_on(P)
        while P.any() and (z[P] <= 0).any():        # 負になった変数を外す（実行可能な x からの後退）
            neg = P & (z <= 0)
            alpha = np.min(x[neg] / (x[neg] - z[neg]))
            x = x + alpha * (z - x)
            P &= ~(x <= tol)
            x[~P] = 0.0
            z = solve_on(P)
        x = z
    return x


# ---------------------------------------------------------------- 本体
def fit_comp(sr, deg=5, shape_deg=2, lmin=LMIN, lmax=LMAX, lines=None, init=None, mask=None,
             sys_frac=SYS_FRAC, return_model=False, diagnose=False, amp_min_diag=1000.0,
             free_wl=(), prev=None, cluster_A=CLUSTER_A, prior=None):
    """comp 1 本から波長解を求める。

    sr        : pandas.Series（index = pix, 値 = カウント）
    deg       : X(λ)（線のピクセル位置）の多項式の次数
    shape_deg : W, s_L, s_R を波長の何次式で変えるか
    init      : 初期解 λ(pix) の関数（None なら initial_solution）
    mask      : 当てはめから外すピクセルの bool 配列（検証用）
    free_wl   : この波長の anchor を free にする（1 本抜き検証。free_shift_pix が予測とのずれになる）
    prev      : 同じ夜の前のフレームの結果。初期値に使うと反復が減って速くなる
    diagnose  : True なら anchor ごとに位置だけ動かして測り直し、波長解からのずれ resid_A を components に入れる
    """
    pix = sr.index.values.astype(float); y = sr.values.astype(float)
    if pix.max() < SHORT_PIX:
        lmax = min(lmax, SHORT_LMAX)
    if lines is None:
        lines = load_lines(lmin - 40, lmax + 40)
    comps = build_components(lines, cluster_A=cluster_A, free_wl=free_wl)
    if prev is not None and init is None and 'init' in prev:
        init = prev['init']
    f0 = init if init is not None else initial_solution(sr)[0]
    lam0 = f0(pix)

    base = uniform_filter1d(minimum_filter1d(y, 25), 25)            # 連続成分（下側の包絡線）
    sel = (lam0 > lmin) & (lam0 < lmax)
    if mask is not None:
        sel &= ~mask
    x = pix[sel]; d = (y - base)[sel]
    wgt = 1.0 / (np.sqrt(np.abs(d) + 100.0) + sys_frac * np.abs(d))  # ポアソン＋読み出し＋モデルの系統誤差

    lc, lh = (lmin + lmax) / 2, (lmax - lmin) / 2
    tl = lambda lam: (np.asarray(lam, dtype=float) - lc) / lh

    # 列（基底関数）: anchor は合成線 1 列、free は中の線ごとに 1 列 ＋ 中心の微分を ± の 2 列
    col_wl, col_w, col_comp, col_kind = [], [], [], []
    for k, c in enumerate(comps):
        if c['kind'] == 'anchor':
            col_wl.append(c['wl']); col_w.append(c['w']); col_comp.append(k); col_kind.append(0)
        else:
            for wv in c['wl']:
                col_wl.append(np.array([wv])); col_w.append(np.array([1.0])); col_comp.append(k); col_kind.append(0)
            for sg in (+1.0, -1.0):
                col_wl.append(np.array([c['wl_eff']])); col_w.append(np.array([sg])); col_comp.append(k); col_kind.append(1)
    ncol = len(col_wl)
    flat_wl = np.concatenate(col_wl); flat_w = np.concatenate(col_w)
    owner = np.repeat(np.arange(ncol), [len(v) for v in col_wl])
    col_kind = np.array(col_kind); col_comp = np.array(col_comp)
    is_deriv = col_kind[owner] == 1
    ne_par = 0
    tw = tl(flat_wl)

    g = np.linspace(lmin - 60, lmax + 60, 400)
    c0 = L.legfit(tl(g), np.interp(g, lam0, pix), deg)
    ns = shape_deg + 1

    def unpack(th):
        i = deg + 1
        return th[:i], th[i:i + ns], th[i + ns:i + 2 * ns], th[i + 2 * ns:i + 3 * ns], th[i + 3 * ns], th[i + 3 * ns + 1]

    def shape_at(th, t):
        _, wc, lc_, rc, f, sw = unpack(th)
        return L.legval(t, wc), np.abs(L.legval(t, lc_)), np.abs(L.legval(t, rc)), f, sw

    # 線は ±HW pix より外には届かないので、その帯だけ計算する（全画素×全列より ~30 倍速い）
    HW = 16
    xg0 = int(x.min()); ng = int(x.max()) - xg0 + 1
    row_of_x = (x - xg0).astype(int)
    kk = np.arange(-HW, HW + 1)

    def design(th, dp=None, rows=None):
        c = unpack(th)[0]
        p = L.legval(tw, c)
        if dp is not None:
            p = p + dp[owner]
        W, sL, sR, f, sw = shape_at(th, tw)
        near = (p > x.min() - 3) & (p < x.max() + 3)
        Wn, sLn, sRn, pn, own = W[near], sL[near], sR[near], p[near], owner[near]
        pk = peak_of(Wn, sLn, sRn, f, sw)
        gi = np.round(pn).astype(int)[:, None] - xg0 + kk[None, :]          # (線, 帯)
        xx = (gi + xg0).astype(float)
        # (2026/12/12) 中心の微分の列（free 成分の ±）は、その行だけ形を計算する。
        # 以前は全部の線で形を 3 回計算してから微分の行だけを取り出していた（結果は同じで、波長較正が ~2 倍速い）。
        dn = is_deriv[near]
        P = lambda mu, m: profile(xx[m], mu[m][:, None], Wn[m][:, None], sLn[m][:, None], sRn[m][:, None], f, sw)
        prof = np.empty(xx.shape)
        nd = ~dn
        prof[nd] = P(pn, nd) / pk[nd][:, None]
        if dn.any():
            h = 0.05
            prof[dn] = (P(pn - h, dn) - P(pn + h, dn)) / (2 * h) / pk[dn][:, None]
        prof *= flat_w[near][:, None]
        ok = (gi >= 0) & (gi < ng)
        # (2026/12/03) 各列は ±HW 画素にしか値を持たないので疎行列で持つ（密な行列より 1 回の計算が ~10 倍速い）。
        # 同じ位置に重なる値は足し合わされる（以前の np.add.at と同じ）。
        Mg = sparse.coo_matrix((prof[ok], (gi[ok], np.broadcast_to(own[:, None], gi.shape)[ok])), shape=(ng, ncol)).tocsr()
        M = Mg[row_of_x]
        return M if rows is None else M[rows]

    state = dict(P=None)
    if prev is not None and len(prev.get('active', [])) == ncol:
        state['P'] = prev['active'].copy()

    def solve_amp(th, dp=None, rows=None, drop=None):
        M = design(th, dp, rows)
        if drop is not None:
            keep = np.ones(ncol); keep[drop] = 0.0
            M = M @ sparse.diags(keep)
        ww = wgt if rows is None else wgt[rows]
        dd = d if rows is None else d[rows]
        Mw = sparse.diags(ww) @ M
        AtA = (Mw.T @ Mw).toarray()
        nrm2 = np.diag(AtA).copy()
        ok = nrm2 > 1e-18 * max(nrm2.max(), 1e-300)      # 窓の中で 0 の列は解かない
        # ごく弱い減衰（列ノルムの 1e-3）: 縮退した方向で振幅が発散するのを防ぐだけ
        AtA = AtA[np.ix_(ok, ok)] + np.diag(1e-6 * nrm2[ok])
        Atb = (Mw.T @ (dd * ww))[ok]
        a = np.zeros(ncol)
        if rows is None:
            P0 = state['P'][ok] if state['P'] is not None else np.ones(ok.sum(), bool)
            a[ok] = fnnls(AtA, Atb, P0)
            state['P'] = a > 0
        else:
            a[ok] = fnnls(AtA, Atb, np.ones(ok.sum(), bool))
        return M, a

    def resid(th):
        M, a = solve_amp(th)
        r_ = (d - M @ a) * wgt
        if prior is not None:          # (2026/12/30 ver 8.3.2) 波長 prior[0] が来る画素を prior[1] の近くに縛る（prior[2]: 1 画素のずれの重み）
            r_ = np.r_[r_, prior[2] * (L.legval(tl(prior[0]), th[:deg + 1]) - prior[1])]
        return r_

    if prev is not None and len(prev['theta']) == deg + 1 + 3 * ns + 2 + ne_par and not free_wl:
        th0 = prev['theta'].copy()
    else:
        W_i, s_i, f_i, sw_i = profile_prefit(sr, f0)
        z = np.zeros(shape_deg)
        th0 = np.r_[c0, W_i, z, s_i, z, s_i, z, f_i, sw_i, np.zeros(ne_par)]
    scale = np.r_[np.full(deg + 1, 0.2), np.full(3 * ns, 0.1), 0.02, 0.2, np.full(ne_par, 0.05)]
    lo = np.r_[np.full(deg + 1 + 3 * ns, -np.inf), 0.0, 1.0, np.full(ne_par, -2.0)]
    hi = np.r_[np.full(deg + 1 + 3 * ns, np.inf), 0.5, 6.0, np.full(ne_par, 2.0)]
    sol = least_squares(resid, th0, x_scale=scale, diff_step=1e-5, method='trf', bounds=(lo, hi))
    th = sol.x
    M, a = solve_amp(th)
    c = unpack(th)[0]
    model = M @ a

    # λ(pix): X(λ) の逆関数を細かい格子で
    gl = np.linspace(lmin - 300, lmax + 300, 20001)
    gp = L.legval(tl(gl), c)
    if np.any(np.diff(gp) <= 0):
        raise RuntimeError('wavecal_atlas: 波長解が単調でない')

    def pix2lam(q):
        """当てはめ範囲（±300 Å）の外は、初期解（Step 1 の 3 次式）を端で連続になるようにずらして使う。"""
        q = np.asarray(q, dtype=float)
        lam = np.interp(q, gp, gl)
        out = (q < gp[0]) | (q > gp[-1])
        if np.any(out):
            edge = np.where(q < gp[0], gp[0], gp[-1])
            lam = np.where(out, f0(q) + (np.interp(edge, gp, gl) - f0(edge)), lam)
        return lam

    def lam2pix(lam):
        return L.legval(tl(lam), c)

    rows = []
    for k, cp in enumerate(comps):
        m0 = (col_comp == k) & (col_kind == 0); m1 = (col_comp == k) & (col_kind == 1)
        amp = float(a[m0].sum())
        rows.append(dict(kind=cp['kind'], wl_eff=cp['wl_eff'], label=cp['label'], amp=amp,
                         pix=float(lam2pix(cp['wl_eff'])),
                         free_shift_pix=float((a[m1] * [1, -1]).sum() / amp) if (cp['kind'] == 'free' and amp > 0) else 0.0))
    comp_tab = pd.DataFrame(rows)

    Wh, sLh, sRh, fw, sww = shape_at(th, tl(HA))
    Wh, sLh, sRh = float(Wh), float(sLh), float(sRh)
    disp_ha = float(lh / L.legval(tl(HA), L.legder(c)))           # dλ/dpix at Hα
    fwhm_h = fwhm_pix(Wh, sLh, sRh, fw, sww)

    def measure_comp(k, span=2.0):
        """成分 k の位置だけを動かし（周りの線の強さは毎回解き直す）、最もよく合う位置 [pix] を返す。
        free 成分ならずれの項を外して測る。測れない（窓が狭い／端に張り付く）ときは NaN。"""
        cols = np.where(col_comp == k)[0]
        dr = cols[col_kind[cols] == 1]
        pc = float(lam2pix(comps[k]['wl_eff']))
        rws = np.where(np.abs(x - pc) < 1.5 * fwhm_h)[0]
        if len(rws) < 5:
            return np.nan

        def cost(dl):
            dp = np.zeros(ncol); dp[cols] = dl
            M_, a_ = solve_amp(th, dp, rws, drop=dr if len(dr) else None)
            return np.sum(((d[rws] - M_ @ a_) * wgt[rws]) ** 2)
        r = minimize_scalar(cost, bounds=(-span, span), method='bounded', options=dict(xatol=1e-3))
        return pc + r.x if abs(abs(r.x) - span) > 0.01 else np.nan

    if diagnose:
        meas = np.full(len(comps), np.nan)
        for k, cp in enumerate(comps):
            if cp['kind'] == 'anchor' and comp_tab.at[k, 'amp'] >= amp_min_diag and lmin < cp['wl_eff'] < lmax:
                meas[k] = measure_comp(k)
        comp_tab['resid_pix'] = meas - comp_tab['pix'].values               # 測った位置 − 波長解の位置
        comp_tab['resid_A'] = pix2lam(np.nan_to_num(meas, nan=0.0)) - comp_tab['wl_eff'].values
        comp_tab.loc[np.isnan(meas), 'resid_A'] = np.nan

    # 使える anchor: ピークの S/N が 30 以上（ポアソン＋読み出し相当）
    good = (comp_tab['kind'] == 'anchor') & (comp_tab['amp'] / np.sqrt(comp_tab['amp'] + 100.0) > 30)
    qc = dict(success=bool(sol.success), nfev=int(sol.nfev),
              rel_resid=float(np.sqrt(np.mean((d - model) ** 2)) / d.max()),
              chi2_red=float(np.sum(((d - model) * wgt) ** 2) / max(len(d) - len(th) - (a > 0).sum(), 1)),
              W_pix_ha=Wh, sL_pix_ha=sLh, sR_pix_ha=sRh, wing_frac=float(fw), wing_sig_pix=float(sww),
              fwhm_pix_ha=float(fwhm_h), fwhm_A_ha=float(fwhm_h * disp_ha), disp_A_ha=disp_ha,
              pix_ha=float(lam2pix(HA)), dlam_vs_init_ha=float(HA - f0(float(lam2pix(HA)))),
              n_anchor=int(good.sum()),
              n_anchor_ha=int((good & (abs(comp_tab['wl_eff'] - HA) < 300)).sum()))
    shape_fn = lambda lam: shape_at(th, tl(lam))
    basis = dict(col_wl=col_wl, col_w=col_w, kind=col_kind, amp=a, shape=shape_fn)
    res = dict(pix2lam=pix2lam, lam2pix=lam2pix, coef=c, theta=th, components=comp_tab, qc=qc, init=f0, basis=basis,
               active=a > 0, measure_comp=measure_comp,
               lrange=(lmin, lmax))
    if return_model:
        res.update(x=x, data=d, model=model, weight=wgt, base=base)
    return res


def qc_flags(qc, fwhm_ref_A=11.2, fwhm_factor=1.2, rel_resid_max=0.02, n_anchor_ha_min=4):
    """品質確認。問題があれば理由（日本語の文字列）のリストを返す。空なら問題なし。

    fwhm_ref_A: 正常時の Hα での comp 線幅（2023-07-23 の 112 フレームの中央値 11.2 Å）。
    注入回復テストで、線幅が 13.4 Å（1.2 倍）を超えると Hα の波長の誤差が ±0.03 Å から ±0.3 Å 程度に増えた。
    """
    f = []
    if not qc['success']:
        f.append('最小二乗が収束しない')
    if qc['fwhm_A_ha'] > fwhm_factor * fwhm_ref_A:
        f.append(f"Hα での線幅 FWHM {qc['fwhm_A_ha']:.1f} Å が基準 {fwhm_ref_A:.1f} Å の {fwhm_factor} 倍超（ピントずれ？ 誤差 ~0.3 Å）")
    if qc['rel_resid'] > rel_resid_max:
        f.append(f"モデル残差 {qc['rel_resid']:.3f} が大きい")
    if abs(qc['dlam_vs_init_ha']) > 3:
        f.append(f"初期解との差 {qc['dlam_vs_init_ha']:.2f} Å が大きい（線の取り違え？）")
    if qc['n_anchor_ha'] < n_anchor_ha_min:
        f.append(f"Hα ±300 Å の anchor 線が {qc['n_anchor_ha']} 本しかない")
    return f


def synth_comp(sol, pix, lam2pix, extra_blur_pix=0.0, cont=None):
    """当てはめた comp のモデル（線の強さ・形）から、指定した波長解 lam2pix で比較光を合成する（注入回復テスト用）。

    extra_blur_pix: 箱の縁のぼかし s_L, s_R に二乗和で足すガウシアン幅 [pix]（ピントずれの模擬）
    free 成分のずれの項は使わない（線はすべて NIST の位置に置く）。
    """
    b = sol['basis']
    y = np.zeros(len(pix)) if cont is None else np.array(cont, dtype=float)
    for wl, w, k, a in zip(b['col_wl'], b['col_w'], b['kind'], b['amp']):
        if k != 0 or a <= 0:
            continue
        for wv, ww in zip(wl, w):
            W, sL, sR, f, sw = b['shape'](wv)
            sL2, sR2 = np.hypot(sL, extra_blur_pix), np.hypot(sR, extra_blur_pix)
            sw2 = np.hypot(sw, extra_blur_pix)
            # 面積（= 光子の数）を保つ: 元の形のピーク 1 に規格化した面積で合わせる
            area0 = W + f * sw * np.sqrt(2 * np.pi)
            area1 = W + f * sw2 * np.sqrt(2 * np.pi)
            pc = float(lam2pix(wv))
            y += a * ww * profile(pix, pc, W, sL2, sR2, f, sw2) / peak_of(W, sL, sR, f, sw) * area0 / area1
    return y


# ---------------------------------------------------------------- 青い側（Hβ・Hγ・Hδ）の波長解（2026-12-05）
# 赤い側の解（LMIN〜LMAX = 5750〜7800 Å）は 5750 Å より青い側では外挿で、Hδ で −54 Å、Hβ で −16 Å ずれていた
# （analysis/wavecal_blue/, 標準星の Balmer 線で確認）。comp の青い側の弱い Ar I / Ar II / Ne I 線で、3800〜6000 Å を別に当て、
# 5650〜5850 Å でなめらかにつなぐ。5850 Å より赤い側は赤い側の解そのもの（Hα の波長は 1 Å も変わらない）。
BLUE_LINELIST = os.path.join(HERE, 'data', 'nist_ArI_ArII_NeI_HgI_3600_5800.csv')   # NIST ASD（Kramida et al. 2023）, 2026-12-03 取得
BLUE_LMIN, BLUE_LMAX = 3800.0, 6000.0      # 青い解を当てる範囲 [Å]
BLUE_DEG = 5                               # 青い解の X(λ) の次数（3〜5 で Balmer の位置の差 < 0.5 Å。5 で線の残差が最小）
JOIN_A = (5650.0, 5850.0)                  # 青い解 → 赤い解へ移る範囲 [Å]
NE_MIN_BLUE, AR2_MIN_BLUE = 500, 300       # 青い側で使う Ne I / Ar II の NIST 強度の下限（Ar I は強度の書いてあるもの全部）
# 初期解 = 赤い解 + b t + c t² + d t³（t = (λ − 5750 Å)/1000 Å, λ < 5750 Å のみ）。
# 2023-10-28 と 2023-12-22 の comp で Ar I の並びとの相関が最大になる (b, c, d) を探した値の平均（analysis/wavecal_blue/identify.py）。
# この固定値から当てても、夜ごとに探した初期値と同じ解に収束した（Balmer の位置の差 < 0.01 pix, blue_init_test.py）。
BLUE_INIT = (-31.0, -28.5, -16.0)          # ver 8.3.1 まで。blue_init='fixed' のときだけ使う
# (2026/12/30 ver 8.3.2) 上の固定の補正は、比較光の線の幅が広い 2020-02〜2022-04 の夜では Hγ で ~30 Å 足りず、156 夜中 155 夜で Hγ・Hδ が
# 別の線の並びに合ってしまっていた。赤い解を青い側へ延ばした値は、線の形しだいで夜ごとに 30 Å 以上変わるため。
# 一方、Hα から青い線までの画素の距離は、赤い側の縮尺でそろえるとどの年もほぼ同じ（装置の分散そのもの）。そこで、この共通の曲線を出発点にする:
#   λ = polyval(MASTER_C, u/1000)、u = (p − p_Hα) × MASTER_SPAN / (p_7245 − p_5852)
# 係数は 2016〜2026 年の 697 夜の標準星の Balmer 線（Hβ〜H8）と赤い解の位置に、外れ（> 5 Å）を除いて 5 次式を当てた値（analysis/wavecal_blue_2020/）
MASTER_C = (20.98973513, 79.58160536, 26.03847024, -114.67285365, 2421.79181086, 6562.77318827)
MASTER_SPAN = 575.66256                    # 5852.49 Å と 7245.17 Å の間の画素数（全夜の中央値）
PRIOR_GRID = np.arange(3900.0, 5601.0, 100.0)   # 共通の曲線への縛りをかける波長 [Å]
# 縛りの強さ（1 画素のずれの重み）。線が細い夜は比較光が正確なので弱く、線が太く重なる夜は比較光だけでは決まらないので強くする。
# Hα での比較光の線の FWHM が PRIOR_FWHM[0] 以下で PRIOR_W[0]、PRIOR_FWHM[1] 以上で PRIOR_W[1]、間は対数でつなぐ（analysis/wavecal_blue_2020/tune_prior.py）
PRIOR_FWHM, PRIOR_W = (12.5, 16.0), (5.0, 100.0)
MASTER_UMIN = -1070.0                      # 曲線を決めた範囲の青い端（H8 付近）。ここより青い側は傾きを一定にして延ばす


def load_blue_lines():
    """青い側の解に使う線: 3760〜5600 Å の Ar I（強度あり）, Ne I（≥ NE_MIN_BLUE）, Ar II（≥ AR2_MIN_BLUE）と、5600 Å より赤い側の今の線。"""
    b = pd.read_csv(BLUE_LINELIST)
    b['wl'] = b['obs_wl_air_A'].fillna(b['ritz_wl_air_A'])
    b['nist_int'] = pd.to_numeric(b['rel_int'], errors='coerce')
    b['elem'] = b['element'].str.split().str[0]
    keep = (((b['element'] == 'Ar I') & b['nist_int'].notna()) | ((b['element'] == 'Ne I') & (b['nist_int'] >= NE_MIN_BLUE)) |
            ((b['element'] == 'Ar II') & (b['nist_int'] >= AR2_MIN_BLUE)))
    b = b[keep & (b['wl'] > BLUE_LMIN - 40) & (b['wl'] < 5600)][['elem', 'wl', 'nist_int']]
    r = load_lines(5600, BLUE_LMAX + 40)
    return pd.concat([b, r]).sort_values('wl').reset_index(drop=True)


_BLUE_LINES = None


def master_lambda(red, p):
    """赤い解 red の Hα の位置と縮尺から、共通の曲線で画素 p の波長 [Å] を見積もる（青い解の出発点）。"""
    a, h, b = np.asarray(red['lam2pix'](np.array([5852.4878, HA, 7245.1665])), dtype=float)
    u = (np.asarray(p, dtype=float) - h) * MASTER_SPAN / (b - a)
    e = np.maximum(u, MASTER_UMIN) / 1000.0
    return np.polyval(MASTER_C, e) + np.polyval(np.polyder(np.array(MASTER_C)), MASTER_UMIN / 1000.0) * np.minimum(u - MASTER_UMIN, 0.0) / 1000.0


def fit_comp_joined(sr, red=None, deg=BLUE_DEG, prev=None, starts=(0.0,), blue_init='master', prior_w=None):
    """赤い解（fit_comp の既定）と青い解をつないだ波長解。
    red: 同じ comp の fit_comp の結果（無ければ当てる）。
    戻り値 dict: pix2lam（つないだ解）, red, blue（青い解。失敗したら None）, blue_ok, blue_qc。
    青い解が失敗したとき（blue_ok=False）は、青い側に共通の曲線 master_lambda を使う（blue_init='fixed' なら赤い解の外挿）。5850 Å より赤い側はどちらでも赤い解と同じ。
    prev: 青い解の出発点（同じ夜・同じ天体の別のフレームの青い解の theta と active）。
    starts: 初期解を 5850 Å より青い側でずらす量 [Å] の組。複数なら全部から解き、残差（rel_resid）が最小の解を採る。
      (2026/12/12) 青い解は出発点によって Hγ の位置が最大 ~1.5 px 違う答えに落ちることがある（局所解）。"""
    global _BLUE_LINES
    if red is None:
        red = fit_comp(sr)
    if _BLUE_LINES is None:
        _BLUE_LINES = load_blue_lines()
    b, c, d = BLUE_INIT
    if prior_w is None:
        prior_w = float(np.exp(np.interp(red['qc']['fwhm_A_ha'], PRIOR_FWHM, np.log(PRIOR_W))))
    prior = None
    if blue_init == 'master' and prior_w > 0:
        pg = sr.index.values.astype(float); wg = master_lambda(red, pg)
        prior = (PRIOR_GRID, np.interp(PRIOR_GRID, wg, pg), prior_w)

    def make_f0(sh):
        def f0(p):
            w = red['pix2lam'](p)
            if blue_init == 'master':
                u = np.clip((w - 5750.0) / 200.0, 0.0, 1.0); u = u * u * (3 - 2 * u)      # 5750〜5950 Å で赤い解へなめらかに移る
                return (1 - u) * (master_lambda(red, p) + sh) + u * w
            t = (w - LMIN) / 1000.0
            return w + np.where(w < LMIN, b * t + c * t ** 2 + d * t ** 3 + sh, 0.0)
        return f0
    blue, ok = None, False
    for sh in starts:
        try:
            bl = fit_comp(sr, deg=deg, lmin=BLUE_LMIN, lmax=BLUE_LMAX, lines=_BLUE_LINES, init=make_f0(sh), prev=prev, prior=prior)
        except Exception:
            continue
        o = bool(bl['qc'].get('success', True)) and bl['qc']['rel_resid'] < 0.05
        if blue is None or (o and not ok) or (o == ok and bl['qc']['rel_resid'] < blue['qc']['rel_resid']):
            blue, ok = bl, o
    if prev is not None and not ok:
        # 出発点（ほかのフレームの解）から解いて失敗したら、出発点を使わずに複数の初期解から解き直す
        return fit_comp_joined(sr, red=red, deg=deg, prev=None, starts=(-4.0, -2.0, 0.0, 2.0, 4.0), blue_init=blue_init, prior_w=prior_w)
    j0, j1 = JOIN_A

    def pix2lam(p):
        lr = red['pix2lam'](p)
        if not ok and blue_init != 'master':
            return lr
        lb = blue['pix2lam'](p) if ok else master_lambda(red, p)    # (ver 8.3.2) 解けなければ、赤い解の外挿ではなく共通の曲線を使う
        u = np.clip((lr - j0) / (j1 - j0), 0.0, 1.0); w = u * u * (3 - 2 * u)
        return (1 - w) * lb + w * lr
    return dict(pix2lam=pix2lam, red=red, blue=blue, blue_ok=ok, blue_qc=(blue['qc'] if blue is not None else None))
