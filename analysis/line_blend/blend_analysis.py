"""比較光（Ne/Ar）の近接線が、線幅（ピントのずれ）によって中心測定をどれだけ狂わせるかを調べる。

手順
  1. 線の形を「箱型 ⊗ ガウシアン」で表す（2023-07-23 の comp から W ≈ 4.8 pix, s ≈ 0.85 pix）。
  2. NIST の Ne I / Ar I 全線（5600–8000 Å, nist_NeI_ArI_5600_8000.csv）の位置に線を置き、
     comp スペクトルに非負最小二乗（NNLS）で当てて、各線の「このランプでの実測強度」を求める（ランプ線表）。
  3. ランプ線表から合成スペクトルを作り、ガウシアン成分 s を広げて（＝ピントがずれて線幅が広がる）、
     各線の中心を 2 つの方法で測ったときのずれ（バイアス）を計算する。
       A: 現行の Step 2 と同じ（Step 1 後の波長軸で ±15 Å の窓、初期値 [1000, λ, 10, 1000]）
       B: 予測位置の ±1 FWHM の窓でガウシアン（初期値はデータから）
  4. 各線について「ずれが 0.1 Å を超えない最大の FWHM」を求め、使える線を分類する。

    python blend_analysis.py   →  figs/ に図と CSV
"""
import os, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, nnls
from scipy.special import erf
from scipy.ndimage import minimum_filter1d, uniform_filter1d

warnings.filterwarnings('ignore')
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 11

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
DATA = '/Users/urabesouta/Desktop/lab/ana_scat_improve/sample_data/20230723/'
FRAME = 'impeg_60s_021'
C_KMS = 299792.458
TOL_A = 0.1            # 許容するずれ [Å]（Hα で 4.6 km/s）
LMIN, LMAX = 5700, 7800
STEP2_LINES = [6334.43, 6402.25, 6506.53, 6598.95, 6677.28, 6717.04, 6752.83]   # 現行コード
DPI = 120


def save(fig, name, df=None):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=DPI, bbox_inches='tight'); plt.close(fig)
    if df is not None:
        df.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print('saved', name)


def boxg(x, mu, W, s):
    """ピーク 1 に規格化しない「箱型 ⊗ ガウシアン」（中心 mu, 箱の幅 W, ガウシアン s）。"""
    s = max(s, 1e-3)
    return 0.5 * (erf((x - mu + W / 2) / (np.sqrt(2) * s)) - erf((x - mu - W / 2) / (np.sqrt(2) * s)))


def unit_peak(W, s):
    xx = np.linspace(-20, 20, 4001)
    return boxg(xx, 0, W, s).max()


def fwhm_pix(W, s):
    xx = np.linspace(-30, 30, 12001); y = boxg(xx, 0, W, s); y /= y.max()
    above = xx[y >= 0.5]
    return above[-1] - above[0]


def gauss_c(x, A, mu, sig, c):
    return A * np.exp(-(x - mu) ** 2 / (2 * sig ** 2)) + c


# ---------------------------------------------------------------- 1. 波長解と線の形
comp = pd.read_csv(DATA + FRAME + '_1dim_comp.csv', index_col=0)['Counts']
pix = comp.index.values.astype(float); y = comp.values.astype(float)
ln28 = pd.read_csv(os.path.join(HERE, '../overview/figs/fig_wavecal_residuals_vs_nist.csv'))
cw = np.polyfit(ln28['pix'], ln28['nist_A'], 3)          # 28 本の 3 次式（LOO RMS 0.68 Å）
lam = np.polyval(cw, pix)
disp = np.gradient(lam)
lam2pix = lambda w: np.interp(w, lam, pix)
pix2lam = lambda p: np.polyval(cw, p)

prof = []
for w in [5852.4878, 6266.4952, 6506.5277, 6598.9528, 7032.4128]:
    pc = lam2pix(w); m = (pix > pc - 8) & (pix < pc + 8)
    f = lambda x, A, mu, W, s, c: A * boxg(x, mu, W, s) + c
    p, _ = curve_fit(f, pix[m], y[m], p0=[y[m].max(), pc, 4.5, 1, y[m].min()], maxfev=50000)
    prof.append(dict(nist_A=w, W_pix=p[2], s_pix=abs(p[3])))
prof = pd.DataFrame(prof)
W0, S0 = prof['W_pix'].median(), prof['s_pix'].median()
FWHM0_PIX = fwhm_pix(W0, S0)
print(prof.round(3)); print(f'W={W0:.2f} s={S0:.2f} pix → FWHM={FWHM0_PIX:.2f} pix')

# ---------------------------------------------------------------- 2. ランプ線表（NNLS）
nist = pd.read_csv(os.path.join(HERE, 'nist_NeI_ArI_5600_8000.csv'))
nist['wl'] = nist['obs_wl_air_A'].fillna(nist['ritz_wl_air_A'])
nist['nist_int'] = pd.to_numeric(nist['rel_int'], errors='coerce')
nist = nist[(nist['wl'] > LMIN - 30) & (nist['wl'] < LMAX + 30)].sort_values('wl').reset_index(drop=True)
# 0.3 Å 以内の線は分離できないので 1 つにまとめる（位置は NIST 強度の重み付き平均、強度不明は重み 1）
grp, gid = [], 0
for i in range(len(nist)):
    if i > 0 and nist['wl'][i] - nist['wl'][i - 1] > 0.3:
        gid += 1
    grp.append(gid)
nist['group'] = grp
wt = nist['nist_int'].fillna(1.0)
lines = nist.assign(w=wt).groupby('group').apply(
    lambda d: pd.Series(dict(wl=np.average(d['wl'], weights=d['w']),
                             label=' + '.join(f"{e.split()[0]} {x:.2f}" for e, x in zip(d['element'], d['wl'])),
                             element='/'.join(sorted(set(d['element']))),
                             nist_int=d['nist_int'].sum(min_count=1)))).reset_index(drop=True)

# 波長解と線の形を NNLS と同時に決める（variable projection）。
# 固定の 3 次式（残差 RMS ~0.7 Å）のままだと、位置のずれを隣の弱い線の強度で埋めてしまい、偽のブレンドができる。
from scipy.optimize import least_squares
base = uniform_filter1d(minimum_filter1d(y, 25), 25)          # 連続成分（下側の包絡線）
m0 = (lam > LMIN - 40) & (lam < LMAX + 40)
xfit = pix[m0]; yfit = (y - base)[m0]
pc0 = xfit.mean(); ph = (xfit.max() - xfit.min()) / 2
NDEG = 5
def lam_of(p, q):                                              # q: 3 次式に足す補正（ルジャンドル多項式, Å）
    return np.polyval(cw, p) + np.polynomial.legendre.legval((p - pc0) / ph, q)
fine_pix = np.linspace(pix.min(), pix.max(), 20001)
def design(q, W, s):
    lf = lam_of(fine_pix, q)
    pl = np.interp(lines['wl'].values, lf, fine_pix)
    up = unit_peak(W, s)
    return np.column_stack([boxg(xfit, p, W, s) / up for p in pl]), pl
def resid(th):
    M, _ = design(th[:NDEG + 1], th[-2], th[-1])
    a, _ = nnls(M, yfit)
    return (yfit - M @ a) / np.sqrt(np.abs(yfit) + 100)
th0 = np.r_[np.zeros(NDEG + 1), W0, S0]
sol = least_squares(resid, th0, x_scale=np.r_[np.full(NDEG + 1, 0.3), 0.2, 0.2], diff_step=1e-4)
Q, W0, S0 = sol.x[:NDEG + 1], sol.x[-2], sol.x[-1]
FWHM0_PIX = fwhm_pix(W0, S0)
M, plines = design(Q, W0, S0)
amp, _ = nnls(M, yfit)
lam = lam_of(pix, Q); disp = np.gradient(lam)
lam2pix = lambda w: np.interp(w, lam, pix)
pix2lam = lambda p: lam_of(p, Q)
print(f'varpro: W={W0:.2f} s={S0:.2f} pix → FWHM={FWHM0_PIX:.2f} pix; 補正の最大 {np.abs(lam - np.polyval(cw, pix))[m0].max():.2f} Å')
lines['amp_counts'] = amp                                     # ピーク高さ [ADU]
lines['pix'] = plines
model = M @ amp
print('NNLS: rel resid', np.std(yfit - model) / yfit.max())

fig, ax = plt.subplots(figsize=(13, 4.8))
ax.semilogy(pix2lam(xfit), np.clip(yfit, 1, None), 'k-', lw=0.8, label='comp（連続成分を除いたもの）')
ax.semilogy(pix2lam(xfit), np.clip(model, 1, None), '-', color='#d62728', lw=0.8, alpha=0.8, label='NIST 全線 × 実測強度（NNLS）のモデル')
ax.set_xlim(LMIN, LMAX); ax.set_ylim(50, yfit.max() * 2)
ax.set_xlabel('波長 [Å]'); ax.set_ylabel('カウント [ADU]')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False)
save(fig, 'fig_lamp_atlas_model',
     pd.DataFrame({'lambda_A': pix2lam(xfit), 'comp_minus_cont': yfit, 'model': model}))
lines.to_csv(os.path.join(OUT, 'lamp_line_atlas.csv'), index=False)


# ---------------------------------------------------------------- 3. 合成スペクトルで中心のずれ
def synth(s):
    up = unit_peak(W0, s)
    keep = lines['amp_counts'] > 0
    yy = np.zeros_like(pix)
    for p, a in zip(lines.loc[keep, 'pix'], lines.loc[keep, 'amp_counts']):
        # 線の総量（面積）を保つ: ピーク高さは up0/up 倍になる…のではなく、積分が一定になるよう規格化
        yy += a * boxg(pix, p, W0, s) / unit_peak(W0, S0)
    return yy + 1000.0          # 現行コードの初期値 cont=1000 に近い一定の連続成分


def center_A(yy, w_nom):
    """方法 A: 現行の Step 2（波長軸で ±15 Å の窓、初期値 [1000, λ, 10, 1000]）。"""
    m = (lam > w_nom - 15) & (lam < w_nom + 15)
    try:
        p, _ = curve_fit(gauss_c, lam[m], yy[m], p0=[1000, w_nom, 10, 1000], maxfev=20000)
        return p[1]
    except RuntimeError:
        return np.nan


def center_B(yy, w_nom, fw_pix):
    """方法 B: 予測位置の ±1 FWHM（pix）の窓、初期値はデータから。"""
    pc = lam2pix(w_nom); m = (pix > pc - fw_pix) & (pix < pc + fw_pix)
    x, v = pix[m], yy[m]
    try:
        p, _ = curve_fit(gauss_c, x, v, p0=[v.max() - v.min(), x[np.argmax(v)], fw_pix / 2.355, v.min()], maxfev=20000)
        return pix2lam(p[1])
    except RuntimeError:
        return np.nan


def center_C(yy, w_nom, fw_pix, s_guess, rng, frac_err=0.3):
    """方法 C: 近くの線をすべて入れた局所テンプレートで当てる。
    線の位置（NIST）と相対強度（ランプ線表）は固定し、ずらし量・全体の倍率・線幅 s・定数だけを動かす。
    ランプ線表の強度の不確かさを、隣の線の強度に ±frac_err（1σ）の乱数を掛けて模擬する。"""
    pc = lam2pix(w_nom); m = (pix > pc - 1.5 * fw_pix) & (pix < pc + 1.5 * fw_pix)
    x, v = pix[m], yy[m]
    near = lines[(abs(lines['pix'] - pc) < 3.5 * fw_pix) & (lines['amp_counts'] > 0)]
    a = near['amp_counts'].values.copy()
    me = np.isclose(near['wl'].values, w_nom)
    a[~me] *= np.clip(1 + frac_err * rng.standard_normal((~me).sum()), 0, None)
    a = a / a[me].sum()
    dp = near['pix'].values - pc
    def f(xx, d, A, s, c):
        return A * sum(ai * boxg(xx, pc + d + di, W0, s) for ai, di in zip(a, dp)) / unit_peak(W0, S0) + c
    try:
        p, _ = curve_fit(f, x, v, p0=[0, v.max(), s_guess, v.min()], bounds=([-3, 0, 0.2, -np.inf], [3, np.inf, 8, np.inf]))
        return pix2lam(pc + p[0])
    except RuntimeError:
        return np.nan


s_grid = np.unique(np.round(np.r_[S0, np.linspace(1.0, 5.0, 9)], 4))
fw_grid = np.array([fwhm_pix(W0, s) for s in s_grid])
disp_ha = float(np.interp(6563, lam, disp))
f_now, f_15 = FWHM0_PIX * disp_ha, 1.5 * FWHM0_PIX * disp_ha
NDRAW = 8

# 候補: 5700–7800 Å で、実測ピークが 500 ADU 以上の線（＝comp ではっきり見える線）
cand = lines[(lines['wl'] > LMIN) & (lines['wl'] < LMAX) & (lines['amp_counts'] > 500)].copy()
rng = np.random.default_rng(0)
rows = []
for s, fw in zip(s_grid, fw_grid):
    yy = synth(s)
    for _, L in cand.iterrows():
        cC = np.array([center_C(yy, L['wl'], fw, S0, rng) for _ in range(NDRAW)]) - L['wl']
        rows.append(dict(s_pix=s, fwhm_pix=fw, fwhm_A=fw * disp_ha, line_A=L['wl'], label=L['label'],
                         bias_A_methodA=center_A(yy, L['wl']) - L['wl'],
                         bias_A_methodB=center_B(yy, L['wl'], fw) - L['wl'],
                         bias_A_methodC_rms=np.sqrt(np.nanmean(cC ** 2)),
                         bias_A_methodC_max=np.nanmax(np.abs(cC))))
    print('s =', s, 'done')
bias = pd.DataFrame(rows)
bias.to_csv(os.path.join(OUT, 'blend_bias_vs_fwhm.csv'), index=False)
now = bias[np.isclose(bias['s_pix'], s_grid[np.argmin(abs(s_grid - S0))])]
print(now[now['line_A'].apply(lambda w: any(abs(w - s) < 1.5 for s in STEP2_LINES))]
      [['line_A', 'bias_A_methodA', 'bias_A_methodB', 'bias_A_methodC_rms']].round(3))

# ---------------------------------------------------------------- 4. 6402 の図（1 パネル）
fig, ax = plt.subplots(figsize=(9, 4.8))
d = bias[np.isclose(bias['line_A'], 6402.248, atol=0.05)].sort_values('fwhm_A')
ax.plot(d['fwhm_A'], d['bias_A_methodA'].clip(-4, 4), 'o--', color='#7f7f7f', ms=5, label='方法 A（現行: ±15 Å 窓のガウシアン）')
ax.plot(d['fwhm_A'], d['bias_A_methodB'], 's-', color='#d62728', ms=5, label='方法 B（±1 FWHM 窓のガウシアン）')
ax.fill_between(d['fwhm_A'], -d['bias_A_methodC_rms'], d['bias_A_methodC_rms'], color='#1f77b4', alpha=0.35,
                label='方法 C（隣の線ごと当てる、隣の強度に 30% の誤差）: ±RMS')
ax.axvline(f_now, color='k', lw=1, ls=':'); ax.axvline(f_15, color='#7f7f7f', lw=1, ls=':')
ax.axhspan(-TOL_A, TOL_A, color='#2ca02c', alpha=0.15)
ax.set_ylim(-4.2, 4.2)
ax.set_xlabel('線幅 FWHM [Å]'); ax.set_ylabel('6402.25 Å の中心のずれ（測定 − NIST）[Å]')
sec = ax.secondary_yaxis('right', functions=(lambda a: a / 6562.8 * C_KMS, lambda v: v * 6562.8 / C_KMS))
sec.set_ylabel('Hα での速度換算 [km/s]')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=1, frameon=False, fontsize=9)
save(fig, 'fig_blend_bias_6402', d)

# ---------------------------------------------------------------- 5. 線ごとの「使える最大 FWHM」
def max_ok_fwhm(d, col):
    d = d.sort_values('fwhm_A')
    ok = (d[col].abs() < TOL_A).values      # NaN（当てはめ失敗）は NG
    if not ok[0]:
        return 0.0
    bad = np.where(~ok)[0]
    return d['fwhm_A'].iloc[-1] if len(bad) == 0 else d['fwhm_A'].iloc[bad[0] - 1]


summ = []
lim = 3.5 * f_now
for (w, lab), d in bias.groupby(['line_A', 'label']):
    L = cand[np.isclose(cand['wl'], w)].iloc[0]
    nb = lines[(abs(lines['wl'] - w) < lim) & (abs(lines['wl'] - w) > 0.3) & (lines['amp_counts'] > 0.03 * L['amp_counts'])]
    summ.append(dict(line_A=w, label=lab, amp_counts=L['amp_counts'],
                     max_fwhm_methodA=max_ok_fwhm(d, 'bias_A_methodA'),
                     max_fwhm_methodB=max_ok_fwhm(d, 'bias_A_methodB'),
                     max_fwhm_methodC=max_ok_fwhm(d, 'bias_A_methodC_rms'),
                     nearest_neighbor_A=(nb['wl'] - w).abs().min() if len(nb) else np.nan,
                     neighbors='; '.join(f"{x:.2f} ({a / L['amp_counts']:.0%})" for x, a in zip(nb['wl'], nb['amp_counts'])),
                     in_step2=any(abs(w - s) < 1.5 for s in STEP2_LINES)))
summ = pd.DataFrame(summ).sort_values('line_A')
fmax_grid = fw_grid.max() * disp_ha
def klass(r):
    if r['max_fwhm_methodB'] >= f_15: return 'B: 単独ガウシアンで 1.5 倍まで OK'
    if r['max_fwhm_methodC'] >= f_15: return 'C: 隣ごと当てれば 1.5 倍まで OK'
    if max(r['max_fwhm_methodB'], r['max_fwhm_methodC']) >= f_now: return '今は OK、広がると NG'
    return 'NG: 今の線幅ですでに NG'
summ['class'] = summ.apply(klass, axis=1)
summ.to_csv(os.path.join(OUT, 'line_usability.csv'), index=False)
print(summ['class'].value_counts())

col = {'B: 単独ガウシアンで 1.5 倍まで OK': '#1f77b4', 'C: 隣ごと当てれば 1.5 倍まで OK': '#2ca02c',
       '今は OK、広がると NG': '#ff7f0e', 'NG: 今の線幅ですでに NG': '#d62728'}
fig, ax = plt.subplots(figsize=(8, max(6, 0.2 * len(summ))))
yy = np.arange(len(summ))
best = np.maximum(summ['max_fwhm_methodB'], summ['max_fwhm_methodC'])
ax.barh(yy, best, color=[col[c] for c in summ['class']], height=0.75)
ng = (summ['class'] == 'NG: 今の線幅ですでに NG').values
ax.plot(np.full(ng.sum(), 0.35), yy[ng], 's', color='#d62728', ms=4)
ax.plot(summ['max_fwhm_methodB'], yy, 'k|', ms=7, mew=1.5)
ax.set_yticks(yy); ax.set_yticklabels([f"{w:.2f}{' ★' if s else ''}" for w, s in zip(summ['line_A'], summ['in_step2'])], fontsize=7)
ax.axvline(f_now, color='k', ls=':', lw=1); ax.axvline(f_15, color='#7f7f7f', ls='--', lw=1)
ax.set_xlim(0, fmax_grid * 1.02); ax.set_ylim(len(summ) - 0.5, -0.5)
ax.set_xlabel('中心のずれが 0.1 Å 以内に収まる最大の FWHM [Å]（方法 B, C の良い方）')
ax.set_ylabel('比較光の線 [Å]（★ は現行 Step 2 の参照線）')
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in list(col.values())[:3]] + \
          [plt.Line2D([], [], color='#d62728', marker='s', ls='', ms=5), plt.Line2D([], [], color='k', marker='|', ls='', ms=8, mew=1.5),
           plt.Line2D([], [], color='k', ls=':'), plt.Line2D([], [], color='#7f7f7f', ls='--')]
labels = [f'棒の色: {k}' for k in list(col)[:3]] + ['赤い四角: 今の線幅ですでに NG（棒の長さ 0）', '縦線マーカー: 方法 B（単独ガウシアン）の値',
          f'今の FWHM（{f_now:.1f} Å）', f'今の 1.5 倍（{f_15:.1f} Å）']
ax.legend(handles, labels, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
save(fig, 'fig_line_usability', summ)
print(f'FWHM now = {f_now:.2f} A, 1.5x = {f_15:.2f} A, disp(Ha) = {disp_ha:.3f} A/pix')

# ---------------------------------------------------------------- 6. 近接ペアの危険域（2 本だけの模擬）と実際の隣の線
# 2 本の線（強度比 r、間隔 Δ）だけのスペクトルで方法 B のずれを計算し、0.1 Å の等高線を描く。
def two_line_bias(sep_fw, r, s):
    fw = fwhm_pix(W0, s); xx = np.arange(0, 200.)
    yy2 = (boxg(xx, 100, W0, s) + r * boxg(xx, 100 + sep_fw * fw, W0, s)) / unit_peak(W0, s) * 5000 + 1000
    m = (xx > 100 - fw) & (xx < 100 + fw)
    try:
        p, _ = curve_fit(gauss_c, xx[m], yy2[m], p0=[5000, 100, fw / 2.355, 1000], maxfev=20000)
        return abs(p[1] - 100) * disp_ha
    except RuntimeError:
        return np.nan
sep_ax = np.linspace(0.1, 2.5, 49); r_ax = np.logspace(-2, 1, 37)
S15 = s_grid[np.argmin([abs(fwhm_pix(W0, s) - 1.5 * FWHM0_PIX) for s in s_grid])]
grid = {k: np.array([[two_line_bias(a, r, s) for a in sep_ax] for r in r_ax]) for k, s in [('now', S0), ('x1.5', S15)]}
# 実際の線: 各候補線について、中心への寄与（強度比 × 中心での相手の高さ）が最大の隣の線
dom = []
for _, L in cand.iterrows():
    nb = lines[(abs(lines['wl'] - L['wl']) > 0.3) & (abs(lines['wl'] - L['wl']) < 2.5 * f_now) & (lines['amp_counts'] > 0)]
    sep = (nb['wl'] - L['wl']).abs() / f_now; rr = nb['amp_counts'] / L['amp_counts']
    cls = summ.loc[np.isclose(summ['line_A'], L['wl']), 'class'].iloc[0]
    if len(nb) == 0:     # 2.5 FWHM 以内に線が無い（孤立）
        dom.append(dict(line_A=L['wl'], neighbor_A=np.nan, pred_bias_A=0.0, sep_A=np.nan, sep_over_fwhm=2.5,
                        ratio=1e-2, cls=cls, in_step2=False)); continue
    k = np.nanargmax([two_line_bias(a, r, S0) for a, r in zip(sep, rr)])   # 2 本模擬でのずれが最大の隣
    cls = summ.loc[np.isclose(summ['line_A'], L['wl']), 'class'].iloc[0]
    dom.append(dict(line_A=L['wl'], neighbor_A=nb['wl'].iloc[k], pred_bias_A=two_line_bias(sep.iloc[k], rr.iloc[k], S0), sep_A=sep.iloc[k] * f_now, sep_over_fwhm=sep.iloc[k],
                    ratio=rr.iloc[k], cls=cls, in_step2=any(abs(L['wl'] - s) < 1.5 for s in STEP2_LINES)))
dom = pd.DataFrame(dom)
fig, ax = plt.subplots(figsize=(8.5, 5.5))
for k, ls in [('now', '-'), ('x1.5', '--')]:
    ax.contour(sep_ax, r_ax, grid[k], levels=[TOL_A], colors='k', linestyles=ls, linewidths=1.3)
for c, colr in col.items():
    dd = dom[dom['cls'] == c]
    ax.scatter(dd['sep_over_fwhm'].clip(upper=2.5), dd['ratio'].clip(1e-2, 10), s=28, color=colr, edgecolor='k', lw=0.4, label=c)
st = dom[dom['in_step2']]
ax.scatter(st['sep_over_fwhm'].clip(upper=2.5), st['ratio'].clip(1e-2, 10), s=130, facecolor='none', edgecolor='k', lw=1.2, label='現行 Step 2 の参照線')
for _, r in st.iterrows():
    ax.annotate(f"{r['line_A']:.0f}", (min(r['sep_over_fwhm'], 2.5), np.clip(r['ratio'], 1e-2, 10)), xytext=(6, 4), textcoords='offset points', fontsize=8)
ax.set_yscale('log'); ax.set_xlim(0, 2.5); ax.set_ylim(1e-2, 10)
ax.set_xlabel('最も影響の大きい隣の線までの間隔 Δλ / FWHM（今の FWHM = %.1f Å）' % f_now)
ax.set_ylabel('隣の線の強度比（隣 / 本人、ピーク高さ）')
h, l = ax.get_legend_handles_labels()
h += [plt.Line2D([], [], color='k', ls='-'), plt.Line2D([], [], color='k', ls='--')]
l += ['方法 B のずれ = 0.1 Å（今の線幅、2 本だけの模擬）', '同上（線幅 1.5 倍）']
ax.legend(h, l, loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
save(fig, 'fig_neighbor_danger_map', dom)
pd.DataFrame([dict(line=k, sep_over_fwhm=a, ratio=r, bias_A=grid[k][i, j]) for k in grid for i, r in enumerate(r_ax) for j, a in enumerate(sep_ax)]
             ).to_csv(os.path.join(OUT, 'two_line_bias_grid.csv'), index=False)
