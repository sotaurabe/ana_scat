"""ana_scat（anascat_v6.py + mkspec_v5.py）の処理内容を図にする。

Confluence「ana_scat の処理内容の整理」用。1 図 1 パネル、図と同名の CSV を figs/ に出す。
データ: sample_data/20230723（IM Peg, 111 フレーム）を主に使う。

    python make_overview_figs.py
"""
import os, glob, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.optimize import curve_fit
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
import astropy.units as u

from wavecal_repro import wavecal, gcf, COARSE_WL, FINE_WL, FINE_WL_NIST

warnings.filterwarnings('ignore')
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 11

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'figs')
DATA = '/Users/urabesouta/Desktop/lab/ana_scat_improve/sample_data/'
NIGHT = '20230723'
FRAME = 'impeg_60s_021'
C_KMS = 299792.458
DPI = 120
os.makedirs(OUT, exist_ok=True)

# NIST ASD（Kramida et al. 2023, NIST Atomic Spectra Database ver. 5.11）の空気中波長。
# 2026-12-02 に Ne I / Ar I の表で値を確認済み。
# 隣の線と 20 Å 以内で混ざる Ar I 7503.869/7514.652 は検証から外す。
NIST_LINES = [
    ('Ne I', 5852.488), ('Ne I', 5881.895), ('Ne I', 5944.834), ('Ne I', 5975.534),
    ('Ne I', 6029.997), ('Ne I', 6074.338), ('Ne I', 6096.163), ('Ne I', 6143.063),
    ('Ne I', 6163.594), ('Ne I', 6217.281), ('Ne I', 6266.495), ('Ne I', 6304.789),
    ('Ne I', 6334.428), ('Ne I', 6382.991), ('Ne I', 6402.248), ('Ne I', 6506.528),
    ('Ne I', 6532.882), ('Ne I', 6598.953), ('Ne I', 6678.276), ('Ne I', 6717.043),
    ('Ar I', 6752.834), ('Ar I', 6871.289), ('Ne I', 6929.467), ('Ar I', 6965.431),
    ('Ne I', 7032.413), ('Ar I', 7067.218), ('Ar I', 7147.042), ('Ne I', 7173.938),
    ('Ne I', 7245.167), ('Ar I', 7272.936), ('Ar I', 7383.980), ('Ne I', 7438.898),
    ('Ar I', 7635.106), ('Ar I', 7723.940),   # 7723.761+7724.207 の強度加重平均
]


def save(fig, name, df=None):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    if df is not None:
        df.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print('saved', name)


def load_night(night=NIGHT):
    info = pd.read_csv(DATA + night + '/df_info.csv', index_col=0)
    ob = info[(info['Star_type'] == 'Object') & info['Name_1dim'].notnull()].copy()
    ob = ob[[os.path.exists(DATA + night + '/' + f) for f in ob['Name_wave']]]
    ob['t'] = pd.to_datetime(ob['OBS-START_UTtime']) + pd.to_timedelta(ob['EXP-Time(sec)'] / 2, unit='s')
    return info, ob.sort_values('t')


def rd(night, f):
    return pd.read_csv(DATA + night + '/' + f, index_col=0)


# ---------------------------------------------------------------- (1) 処理フロー
def fig_pipeline_flow():
    steps = [
        ('P1', 'df_info 作成', 'FITS ヘッダ → 天体名・露光時間・\n中間ファイル名の表 (df_info.csv)', 'info'),
        ('P2', 'トリミング', '2D: x 500–2749, y 800–1350 を切り出し\nFITS → CSV（以降ずっと CSV）', 'img'),
        ('P3', 'メディアン合成', 'dark（露光時間別）/ comp / flat /\n標準星 をピクセルごとに中央値', 'img'),
        ('P4', 'ダーク減算', '星・comp・flat・標準星 − dark_median', 'img'),
        ('P5', 'フラット割り', '÷ (flat_median / 全体平均)', 'img'),
        ('P6', '1 次元化', '軌跡を直線フィット → 断面のガウシアン σ で\n星 ±5σ・空 7–12σ。comp も同じ開口で和', 'spec'),
        ('P7', '波長較正', 'Step1: comp 8 本 → 3 次式\nStep2: Hα 近傍 7 本 → 1 次で補正\nStep3: 太陽系重心補正', 'wave'),
        ('P8', '感度関数', '標準星 / モデル (13 次多項式)\n吸収線をマスクして線形補間', 'spec'),
        ('P9', '強度較正', 'counts/s × 感度関数 → フラックス密度', 'spec'),
        ('P10', '等価幅測定', 'anaew_v6: テンプレート作成 → Hα の\nガウシアン/積分で EW, flux', 'spec'),
        ('P11', '1 日積算 (wave)', 'mk1day_wave_fanc（リポジトリに無し）', 'na'),
        ('P12', '1 日積算 (spec)', 'mk1day_avespec_v2（リポジトリに無し）', 'na'),
    ]
    col = {'info': '#bbbbbb', 'img': '#9ecae1', 'spec': '#a1d99b', 'wave': '#d62728', 'na': '#eeeeee'}
    fig, ax = plt.subplots(figsize=(14.5, 7.2))
    ax.set_xlim(0, 4); ax.set_ylim(0, 3); ax.axis('off')
    pos = [(i % 4, 2 - i // 4) for i in range(12)]
    for (k, t, d, c), (x, y) in zip(steps, pos):
        fc = col[c]
        box = FancyBboxPatch((x + 0.05, y + 0.12), 0.9, 0.76, boxstyle='round,pad=0.02',
                             fc=fc, ec='#d62728' if c == 'wave' else '#444444',
                             lw=2.5 if c == 'wave' else 1, alpha=0.35 if c == 'wave' else 0.6)
        ax.add_patch(box)
        ax.text(x + 0.1, y + 0.8, k, fontsize=12, fontweight='bold', va='top')
        ax.text(x + 0.27, y + 0.8, t, fontsize=12, fontweight='bold', va='top')
        ax.text(x + 0.1, y + 0.58, d, fontsize=8.3, va='top', linespacing=1.35)
        if k != 'P12':
            if x < 3:
                ax.annotate('', xy=(x + 1.05, y + 0.5), xytext=(x + 0.95, y + 0.5),
                            arrowprops=dict(arrowstyle='->', lw=1.5))
            else:
                ax.annotate('', xy=(0.5, y - 0.12 + 0.0), xytext=(3.5, y + 0.12),
                            arrowprops=dict(arrowstyle='->', lw=1.2, color='#888888',
                                            connectionstyle='arc3,rad=0'))
    handles = [plt.Rectangle((0, 0), 1, 1, fc=col[k], alpha=0.6, ec='#444') for k in ['info', 'img', 'spec', 'wave', 'na']]
    ax.legend(handles, ['管理表', '2 次元画像 (CSV)', '1 次元スペクトル', '波長較正（本ページの主題）', '未収録モジュール'],
              loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=5, frameon=False, fontsize=10)
    df = pd.DataFrame(steps, columns=['phase', 'title', 'description', 'kind'])
    save(fig, 'fig_pipeline_flow', df)


# ---------------------------------------------------------------- (2) 2D 画像と軌跡
def trace_and_aperture(night=NIGHT, frame=FRAME):
    img = rd(night, frame + '_flat.csv')
    img.columns = img.columns.astype(int)
    ymax = img.idxmax()
    sub = ymax.loc[1000:2000]
    p = np.polyfit(sub.index, sub.values, 1)
    r = sub.values - np.polyval(p, sub.index)
    keep = np.abs(r) < 2 * r.std()
    p = np.polyfit(sub.index[keep], sub.values[keep], 1)
    col = img[1500]
    yp = np.polyval(p, 1500)
    popt, _ = curve_fit(gcf, col.index.values, col.values,
                        p0=[col.max() - col.median(), yp, 10, col.median()], maxfev=20000)
    s = max(abs(popt[2]), 5)
    return img, ymax, p, col, popt, s


def fig_2d_frame():
    img, ymax, p, col, popt, s = trace_and_aperture()
    fig, ax = plt.subplots(figsize=(12, 4))
    v = img.values
    lo, hi = np.percentile(v, [5, 99.7])
    ax.imshow(np.clip(v, lo, hi), origin='lower', aspect='auto', cmap='Reds',
              extent=[img.columns[0], img.columns[-1], img.index[0], img.index[-1]])
    xs = np.array([500, 2749])
    yc = np.polyval(p, xs)
    ax.plot(xs, yc, 'b-', lw=1, label='軌跡（直線フィット）')
    for k, c, lab in [(5, 'b', '星の開口 ±5σ'), (7, 'k', '空の開口 7–12σ'), (12, 'k', None)]:
        ax.plot(xs, yc + k * s, c + '--', lw=0.8, label=lab)
        ax.plot(xs, yc - k * s, c + '--', lw=0.8)
    ax.set_xlabel('分散方向 x [pix]'); ax.set_ylabel('空間方向 y [pix]')
    ax.set_ylim(yc.mean() - 80, yc.mean() + 80)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)
    df = pd.DataFrame({'x_pix': ymax.index, 'y_of_max_pix': ymax.values,
                       'y_trace_fit': np.polyval(p, ymax.index)})
    save(fig, 'fig_2d_frame_trace', df)


def fig_aperture_profile():
    img, ymax, p, col, popt, s = trace_and_aperture()
    mu = popt[1]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(col.index, col.values, 'k.', ms=3, label='x = 1500 pix の断面')
    yy = np.linspace(col.index[0], col.index[-1], 2000)
    ax.plot(yy, gcf(yy, *popt), 'r-', lw=1, label=f'ガウシアン (σ = {abs(popt[2]):.1f} pix)')
    ax.axvspan(mu - 5 * s, mu + 5 * s, color='#1f77b4', alpha=0.2, label='星の開口 ±5σ')
    for a, b in [(mu - 12 * s, mu - 7 * s), (mu + 7 * s, mu + 12 * s)]:
        ax.axvspan(a, b, color='#999999', alpha=0.3)
    ax.axvspan(0, 0, color='#999999', alpha=0.3, label='空の開口 7–12σ（中央値×画素数を差し引く）')
    ax.set_xlim(mu - 15 * s, mu + 15 * s)
    ax.set_xlabel('空間方向 y [pix]'); ax.set_ylabel('カウント [ADU]')
    ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), frameon=False, fontsize=9)
    df = pd.DataFrame({'y_pix': col.index, 'adu': col.values, 'gauss_fit': gcf(col.index.values, *popt)})
    save(fig, 'fig_aperture_profile', df)


# ---------------------------------------------------------------- (3) 波長較正 Step1
def fig_comp_step1():
    comp = rd(NIGHT, FRAME + '_1dim_comp.csv')['Counts']
    r = wavecal(comp)
    fig, ax = plt.subplots(figsize=(12, 4.5))
    ax.semilogy(comp.index, comp.values, 'k-', lw=0.7)
    ax.axvspan(1300, 2300, color='#ffd54f', alpha=0.25, label='ピーク探索範囲 1300–2300 pix')
    for m, w in zip(r['mu1'], COARSE_WL):
        ax.axvline(m, color='#d62728', lw=0.8)
        ax.text(m, comp.max() * 1.6, f'{w}', rotation=90, ha='center', va='bottom', fontsize=8, color='#d62728')
    ax.plot([], [], color='#d62728', label='強い順に 8 本 → 固定の波長表を順に割当 (Å)')
    ax.set_ylim(comp.min() * 0.7, comp.max() * 8)
    ax.set_xlabel('分散方向 x [pix]'); ax.set_ylabel('comp カウント [ADU]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False)
    df = pd.DataFrame({'peak_pix_fit': r['mu1'], 'assigned_wl_A': COARSE_WL, 'resid_A': r['resid1']})
    save(fig, 'fig_comp_step1_peaks', df)


# ---------------------------------------------------------------- (4) Step2 の窓
def fig_comp_step2():
    comp = rd(NIGHT, FRAME + '_1dim_comp.csv')['Counts']
    r = wavecal(comp)
    lam1 = r['f1'](comp.index.values.astype(float))
    fig, ax = plt.subplots(figsize=(12, 4.5))
    ax.semilogy(lam1, comp.values, 'k.-', lw=0.7, ms=3)
    for i, (w, m) in enumerate(zip(FINE_WL, r['mu2'])):
        ax.axvspan(w - 15, w + 15, color='#ffd54f', alpha=0.35, label='フィット窓 ±15 Å' if i == 0 else None)
        ax.axvline(m, color='#d62728', lw=1.2, label='ガウシアンの中心' if i == 0 else None)
    for i, (el, w) in enumerate([l for l in NIST_LINES if 6250 < l[1] < 6800]):
        ax.axvline(w, color='#2ca02c', lw=0.8, ls=':', label='NIST の線位置' if i == 0 else None)
    ax.set_xlim(6250, 6800)
    ax.set_xlabel('Step1 後の波長 [Å]'); ax.set_ylabel('comp カウント [ADU]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False)
    df = pd.DataFrame({'line_A': FINE_WL, 'fit_center_A': r['mu2'], 'fit_sigma_A': r['sig2'],
                       'resid_after_linear_A': r['resid2']})
    save(fig, 'fig_comp_step2_windows', df)


# ---------------------------------------------------------------- (5) 独立な線で精度検証
def measure_lines(comp, pix2lam):
    """NIST の各線について、現行解で予測した位置の ±4 pix をガウシアンで測る（pix 空間）。"""
    pix = comp.index.values.astype(float)
    lam = pix2lam(pix)
    rows = []
    for el, w in NIST_LINES:
        if not (lam.min() + 20 < w < lam.max() - 20):
            continue
        pc = np.interp(w, lam, pix)
        m = (pix > pc - 4.5) & (pix < pc + 4.5)
        x, y = pix[m], comp.values[m]
        try:
            popt, pcov = curve_fit(gcf, x, y, p0=[y.max() - y.min(), x[np.argmax(y)], 2, y.min()], maxfev=20000)
        except RuntimeError:
            continue
        ok = (popt[0] > 0) and (abs(popt[1] - pc) < 3.5) and (0.7 < abs(popt[2]) < 5)
        if ok:
            rows.append(dict(element=el, nist_A=w, pix=popt[1], pix_err=np.sqrt(pcov[1, 1]), amp=popt[0]))
    return pd.DataFrame(rows)


def fig_wavecal_residuals():
    comp = rd(NIGHT, FRAME + '_1dim_comp.csv')['Counts']
    r = wavecal(comp)
    ln = measure_lines(comp, r['pix2lam'])
    ln['resid_step1'] = ln['nist_A'] - r['f1'](ln['pix'].values)
    ln['resid_step2'] = ln['nist_A'] - r['pix2lam'](ln['pix'].values)
    # 参考: 全線で 3 次式を当てたときの leave-one-out 残差（同じ線で評価しない）
    loo = []
    for i in range(len(ln)):
        t = ln.drop(ln.index[i])
        c = np.polyfit(t['pix'], t['nist_A'], 3)
        loo.append(ln['nist_A'].iloc[i] - np.polyval(c, ln['pix'].iloc[i]))
    ln['resid_allline_cubic_loo'] = loo
    ln['used_in'] = ['Step2' if any(abs(w - f) < 1.5 for f in FINE_WL) else
                     'Step1' if any(abs(w - f) < 1.5 for f in COARSE_WL) else '—' for w in ln['nist_A']]

    fig, ax = plt.subplots(figsize=(11, 5))
    ax.axhline(0, color='k', lw=0.6)
    ax.axvspan(6300, 6800, color='#ffd54f', alpha=0.2)
    ax.axvline(6562.8, color='#d62728', lw=0.8, ls='--')
    ax.plot(ln['nist_A'], ln['resid_step1'], 'o', mfc='none', mec='#7f7f7f', ms=7, label='Step1 のみ（8 本・3 次）')
    ax.plot(ln['nist_A'], ln['resid_step2'], 'o', color='#d62728', ms=6, label='Step1+2（現行の出力）')
    ax.plot(ln['nist_A'], ln['resid_allline_cubic_loo'], 's', color='#1f77b4', ms=5,
            label='参考: 全 %d 本で 3 次式（leave-one-out）' % len(ln))
    ax.set_xlabel('NIST の波長 [Å]'); ax.set_ylabel('残差 = NIST の波長 − 較正後の波長 [Å]')
    sec = ax.secondary_yaxis('right', functions=(lambda a: a / 6562.8 * C_KMS, lambda v: v * 6562.8 / C_KMS))
    sec.set_ylabel('Hα での速度換算 [km/s]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False)
    save(fig, 'fig_wavecal_residuals_vs_nist', ln)

    band = ln[(ln['nist_A'] > 6300) & (ln['nist_A'] < 6800)]
    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    summ = pd.DataFrame([dict(region=reg, n=len(d), rms_step1=rms(d['resid_step1']), rms_step2=rms(d['resid_step2']),
                              rms_allline_loo=rms(d['resid_allline_cubic_loo']))
                         for reg, d in [('5800-7800', ln), ('6300-6800', band)]])
    summ.to_csv(os.path.join(OUT, 'wavecal_residual_rms.csv'), index=False)
    print(summ)
    return ln


# ---------------------------------------------------------------- (6) 全フレームでの Step2 残差
def fig_step2_all_frames():
    info, ob = load_night()
    rows = []
    for _, o in ob.iterrows():
        comp = rd(NIGHT, o['Name_1dim_comp'])['Counts']
        r = wavecal(comp)
        for w, res in zip(FINE_WL, r['resid2']):
            rows.append(dict(frame=o['First_name'], line_A=w, resid_A=res))
    df = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    rng = np.random.default_rng(0)
    for i, w in enumerate(FINE_WL):
        d = df[df['line_A'] == w]
        ax.plot(i + rng.uniform(-0.18, 0.18, len(d)), d['resid_A'], '.', color='#d62728', alpha=0.5, ms=4)
        ax.plot([i - 0.3, i + 0.3], [d['resid_A'].median()] * 2, 'k-', lw=2)
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xticks(range(len(FINE_WL))); ax.set_xticklabels([f'{w:.2f}' for w in FINE_WL])
    ax.set_xlabel('Step2 の参照線 [Å]（コード内の値）'); ax.set_ylabel('1 次フィットの残差 [Å]')
    sec = ax.secondary_yaxis('right', functions=(lambda a: a / 6562.8 * C_KMS, lambda v: v * 6562.8 / C_KMS))
    sec.set_ylabel('速度換算 [km/s]')
    save(fig, 'fig_step2_resid_all_frames', df)


# ---------------------------------------------------------------- (6b) フレームごとの Hα 位置の誤差
def fig_ha_error_per_frame():
    info, ob = load_night()
    rows = []
    for _, o in ob.iterrows():
        comp = rd(NIGHT, o['Name_1dim_comp'])['Counts']
        r = wavecal(comp)
        ln = measure_lines(comp, r['pix2lam'])
        ln = ln[(ln['nist_A'] > 6300) & (ln['nist_A'] < 6800)].sort_values('nist_A')
        err = lambda f: float(np.interp(6562.8, ln['nist_A'], ln['nist_A'] - f(ln['pix'].values)))
        r_fix = wavecal(comp, [w for w in FINE_WL if w != 6402.25])
        rows.append(dict(frame=o['First_name'], t=o['t'], step2_resid_6402_A=r['resid2'][1],
                         ha_err_current_A=err(r['pix2lam']), ha_err_drop6402_A=err(r_fix['pix2lam'])))
    df = pd.DataFrame(rows)
    for k in ['current', 'drop6402']:
        df[f'ha_err_{k}_kms'] = df[f'ha_err_{k}_A'] / 6562.8 * C_KMS
    fig, ax = plt.subplots(figsize=(10, 4.5))
    bad = df['step2_resid_6402_A'].abs() > 1
    ax.plot(df.loc[bad, 't'], df.loc[bad, 'ha_err_current_kms'], 'o', color='#d62728', ms=4,
            label=f'現行: 6402 Å のフィット失敗 ({bad.sum()} 枚)')
    ax.plot(df.loc[~bad, 't'], df.loc[~bad, 'ha_err_current_kms'], 'o', mfc='none', mec='#d62728', ms=7, mew=1.5,
            label=f'現行: 6402 Å のフィット成功 ({(~bad).sum()} 枚)')
    ax.plot(df['t'], df['ha_err_drop6402_kms'], 's', color='#1f77b4', ms=3.5,
            label='試算: 6402 Å を参照線から外す')
    ax.axhline(0, color='k', lw=0.6)
    import matplotlib.dates as mdates
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    ax.set_xlabel('UT (2023-07-23)、太陽系重心補正の前')
    ax.set_ylabel('Hα (6562.8 Å) での波長誤差 [km/s]')
    sec = ax.secondary_yaxis('right', functions=(lambda v: v * 6562.8 / C_KMS, lambda a: a / 6562.8 * C_KMS))
    sec.set_ylabel('[Å]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=9)
    save(fig, 'fig_ha_error_per_frame', df)
    print(df.groupby(bad)[['ha_err_current_kms', 'ha_err_drop6402_kms']].describe().T)


# ---------------------------------------------------------------- (7) 夜間ドリフト（大気吸収）
def xcorr_shift(y, tmpl):
    """1 次元の相互相関で tmpl に対する y のずれ [pix]（放物線で補間）。"""
    y = (y - y.mean()) / y.std(); t = (tmpl - tmpl.mean()) / tmpl.std()
    lags = np.arange(-6, 7)
    cc = np.array([np.sum(np.roll(y, -k)[8:-8] * t[8:-8]) for k in lags])
    i = np.argmax(cc)
    if 0 < i < len(cc) - 1:
        d = 0.5 * (cc[i - 1] - cc[i + 1]) / (cc[i - 1] - 2 * cc[i] + cc[i + 1])
    else:
        d = 0
    return lags[i] + d


def fig_telluric_drift():
    info, ob = load_night()
    comp0 = rd(NIGHT, ob['Name_1dim_comp'].iloc[0])['Counts']
    r0 = wavecal(comp0)
    pix = comp0.index.values
    lam = r0['pix2lam'](pix)
    bands = {'O$_2$ B 帯 (6867 Å)': (6855, 6935)}
    specs = [rd(NIGHT, f)['Counts'].values for f in ob['Name_1dim']]
    disp = np.gradient(lam)
    rows = []
    for name, (a, b) in bands.items():
        m = (lam > a) & (lam < b)
        cont = [s / np.median(s[m]) for s in specs]
        tmpl = np.median([c[m] for c in cont], axis=0)
        for o, c in zip(ob.itertuples(), cont):
            sh = xcorr_shift(c[m], tmpl)
            rows.append(dict(frame=o.First_name, t=o.t, band=name, shift_pix=sh,
                             shift_A=sh * np.median(disp[m]),
                             shift_kms=sh * np.median(disp[m]) / np.mean([a, b]) * C_KMS))
    df = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(10, 4.5))
    d = df.copy(); d['rel'] = d['shift_kms'] - d['shift_kms'].median()
    ax.plot(d['t'], d['rel'], 'o', ms=3.5, color='#9ecae1', label='各フレーム（O$_2$ B 帯, 6855–6935 Å の相互相関）')
    b = d.groupby(np.arange(len(d)) // 10).agg(t=('t', 'mean'), m=('rel', 'median'),
                                                 e=('rel', lambda x: 1.2533 * x.std() / np.sqrt(len(x))))
    ax.errorbar(b['t'], b['m'], yerr=b['e'], fmt='s', color='#1f77b4', ms=6, capsize=3, label='10 フレームごとの中央値')
    b.to_csv(os.path.join(OUT, 'fig_telluric_drift_binned.csv'), index=False)
    ax.axhline(0, color='k', lw=0.6)
    tc = pd.to_datetime(info.loc[info['Head_name'] == 'comp', 'OBS-START_UTtime'])
    ax.axvspan(tc.min(), tc.max() + pd.Timedelta(seconds=3), color='#d62728', alpha=0.4)
    ax.axvline(tc.min(), color='#d62728', lw=1.5, label='comp 撮影（この夜はこの 1 回のみ）')
    ax.set_xlabel('UT (2023-07-23)'); ax.set_ylabel('大気吸収帯の位置ずれ [km/s]\n（夜の中央値との差）')
    import matplotlib.dates as mdates
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False)
    save(fig, 'fig_telluric_drift', df)
    print(df.groupby('band')['shift_kms'].agg(['std', lambda s: s.max() - s.min()]))


# ---------------------------------------------------------------- (8) 太陽系重心補正の符号
def fig_barycentric_sign():
    # 実データから: 現行 wave.csv と、重心補正前の再現波長との差
    info, ob = load_night()
    shifts = []
    for _, o in ob.iterrows():
        comp = rd(NIGHT, o['Name_1dim_comp'])['Counts']; src = rd(NIGHT, o['Name_1dim'])['Counts']
        w = rd(NIGHT, o['Name_wave']).index.values
        lam = wavecal(comp)['pix2lam'](src.index.values)
        idx = np.clip(np.searchsorted(lam, w), 1, len(lam) - 1)
        near = np.where(np.abs(lam[idx] - w) < np.abs(lam[idx - 1] - w), lam[idx], lam[idx - 1])
        shifts.append(np.median(w - near))
    ob['applied_shift_A'] = shifts

    loc = EarthLocation.from_geodetic(lon=130.74844 * u.deg, lat=35.70839 * u.deg, height=30 * u.m)
    im = SkyCoord('22h53m02.26s', '+16d50m28.5s')   # IM Peg (SIMBAD, J2000)
    vc = im.radial_velocity_correction('barycentric', obstime=Time(list(ob['t'].dt.to_pydatetime()), scale='utc'),
                                       location=loc).to(u.km / u.s).value
    ob['correct_shift_A'] = vc * 6562.8 / C_KMS
    ob['vcorr_kms'] = vc

    # 1 年を通した誤差（符号が逆なら 2 v_corr）
    days = Time('2023-01-01 14:00:00') + np.arange(0, 365, 2) * u.day
    targets = {'IM Peg': ('22h53m02.26s', '+16d50m28.5s', '#2ca02c'),
               'HR 1099': ('03h36m47.29s', '+00d35m15.9s', '#1f77b4'),
               'UX Ari': ('03h26m35.39s', '+28d42m54.3s', '#d62728')}
    yr = pd.DataFrame({'date': days.to_datetime()})
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for n, (ra, de, c) in targets.items():
        v = SkyCoord(ra, de).radial_velocity_correction('barycentric', obstime=days, location=loc).to(u.km / u.s).value
        yr[n + '_vcorr_kms'] = v
        ax.plot(yr['date'], -2 * v, '-', color=c, lw=1.5, label=f'{n}（予測: −2 v$_{{corr}}$）')
    meas = (ob['applied_shift_A'] - ob['correct_shift_A']).median() / 6562.8 * C_KMS
    ax.plot(ob['t'].iloc[[len(ob) // 2]], [meas], '*', color='k', ms=14,
            label='実データ: 現行出力と正しい補正の差 (IM Peg 2023-07-23)')
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xlabel('観測日 (2023 年)'); ax.set_ylabel('現行出力の速度 − 正しい速度 [km/s]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=9)
    save(fig, 'fig_barycentric_sign', yr)
    ob[['First_name', 't', 'applied_shift_A', 'correct_shift_A', 'vcorr_kms']].to_csv(
        os.path.join(OUT, 'barycentric_applied_vs_correct.csv'), index=False)
    print(ob[['applied_shift_A', 'correct_shift_A', 'vcorr_kms']].describe())


# ---------------------------------------------------------------- (9) 処理時間
def fig_runtime():
    t = pd.read_csv(os.path.join(OUT, 'runtime_per_frame.csv'))
    n = 111
    per = dict(zip(t['label'], t['sec']))
    g = lambda key: [v for k, v in per.items() if k.startswith(key)][0]
    rows = [
        ('P2 トリミング (FITS→CSV)', g('trim') * 171),
        ('P3 メディアン合成', g('medn') * 4),
        ('P4 ダーク減算', g('dsub') * (n + 3)),
        ('P5 フラット割り', g('fdiv') * (n + 2)),
        ('P6 1 次元化（PNG 8 枚/フレーム）', g('onedim') * (n + 1)),
        ('P7 波長較正（計算）', g('wave') * (n + 1)),
        ('P7 天体座標のネット問合せ', g('SkyCoord') * (n + 1)),
        ('P9 強度較正', g('spec') * n),
        ('P10 等価幅測定（うち PNG 描画 87%）', 75.1),
    ]
    df = pd.DataFrame(rows, columns=['phase', 'sec_per_night'])
    df['min_per_night'] = df['sec_per_night'] / 60
    fig, ax = plt.subplots(figsize=(9, 4.8))
    c = ['#d62728' if ('ネット' in p or 'P10' in p or 'P6' in p) else '#7f7f7f' for p in df['phase']]
    ax.barh(df['phase'][::-1], df['min_per_night'][::-1], color=c[::-1])
    for y, v in enumerate(df['min_per_night'][::-1]):
        ax.text(v + 0.05, y, f'{v:.1f}', va='center', fontsize=9)
    ax.set_xlabel('1 夜あたりの処理時間 [分]（IM Peg 111 フレーム, 手元 Mac で実測）')
    save(fig, 'fig_runtime_per_night', df)
    print(df, df['min_per_night'].sum())


def fig_disk():
    import re, collections
    c = collections.Counter()
    d = DATA + NIGHT
    for f in os.listdir(d):
        s = os.path.getsize(os.path.join(d, f))
        if f.endswith('.fit'):
            k = '生 FITS'
        elif f.endswith('.png'):
            k = '診断 PNG'
        else:
            m = re.search(r'_(trim|dark|flat)\.csv$', f)
            k = {'trim': '2D CSV: _trim', 'dark': '2D CSV: _dark', 'flat': '2D CSV: _flat'}[m.group(1)] if m else '1D CSV・その他'
        c[k] += s
    order = ['生 FITS', '2D CSV: _trim', '2D CSV: _dark', '2D CSV: _flat', '診断 PNG', '1D CSV・その他']
    df = pd.DataFrame({'kind': order, 'GB': [c[k] / 1e9 for k in order]})
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.barh(df['kind'][::-1], df['GB'][::-1],
            color=['#7f7f7f', '#7f7f7f', '#d62728', '#d62728', '#d62728', '#1f77b4'][::-1])
    for y, v in enumerate(df['GB'][::-1]):
        ax.text(v + 0.03, y, f'{v:.2f}', va='center', fontsize=9)
    ax.set_xlabel('1 夜分の容量 [GB]（sample_data/20230723）')
    save(fig, 'fig_disk_usage', df)


if __name__ == '__main__':
    fig_pipeline_flow()
    fig_2d_frame()
    fig_aperture_profile()
    fig_comp_step1()
    fig_comp_step2()
    fig_wavecal_residuals()
    fig_step2_all_frames()
    fig_ha_error_per_frame()
    fig_telluric_drift()
    fig_barycentric_sign()
    fig_runtime()
    fig_disk()
