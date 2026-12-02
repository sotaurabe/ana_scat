"""新しい波長較正（wavecal_atlas: comp 全体の同時フィット）を、現行（mkspec_v5 の Step 1/2）と比べて検証する。

  A. 全フレーム（2023-07-23: 112, 2022-09-03: 21）で新旧の Hα 付近の波長と所要時間を比べる
  B. 1 本抜き検証（frame 021）: anchor 線を 1 本ずつ「波長解に使わない」扱いにして当て直し、
     その線の実測位置と予測位置の差を測る（＝その線が無いときの予測誤差）
  D. 独立な確認: comp に混ざっている水素の Hα 輝線（Ne/Ar の線ではないので当てはめに使っていない）の位置を、
     新旧の波長解で測る。真値は H I Hα の空気中波長 6562.79 Å（NIST ASD）
  C. 注入回復テスト: 当てはめたモデルから、既知の波長解・既知の線幅で比較光を合成し（ポアソン雑音つき）、
     新旧の方法で Hα の波長がどれだけ正しく戻るかを、線幅（ピントのずれ）を変えて調べる

    python validate.py      → figs/ に図と CSV
"""
import os, sys, glob, time, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
sys.path.insert(0, os.path.join(ROOT, 'analysis/overview'))
from anapy_commands import wavecal_atlas as wa          # noqa: E402
from wavecal_repro import wavecal as wavecal_old        # noqa: E402

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 11
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(ROOT, 'sample_data')
C_KMS = 299792.458
HA = 6562.8
TOL = 0.1
NIGHT_COL = {'20230723': '#1f77b4', '20220903': '#ff7f0e'}
OLD_C, NEW_C = '#7f7f7f', '#d62728'
DPI = 120


def save(fig, name, df):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=DPI, bbox_inches='tight'); plt.close(fig)
    df.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print('saved', name)


def kms(dA):
    return dA / HA * C_KMS


def read_comp(path):
    return pd.read_csv(path, index_col=0)['Counts']


# ================================================================ A. 全フレーム
def part_a():
    rows = []
    for night in ['20230723', '20220903']:
        info = pd.read_csv(os.path.join(DATA, night, 'df_info.csv'), index_col=0)
        info = info[info['Name_1dim_comp'].notna()].copy()
        info['t'] = pd.to_datetime(info['OBS-START_UTtime'], errors='coerce')
        prev = None
        for _, o in info.iterrows():
            sr = read_comp(os.path.join(DATA, night, o['Name_1dim_comp']))
            t0 = time.time(); old = wavecal_old(sr); t_old = time.time() - t0
            t0 = time.time(); new = wa.fit_comp(sr, prev=prev); t_new = time.time() - t0
            prev = new
            p_ha = float(new['lam2pix'](HA))
            q = new['qc']
            rows.append(dict(night=night, frame=o['First_name'], star=o['Star_name'], t=o['t'],
                             pix_ha=p_ha, lam_old_at_pixha=float(old['pix2lam'](p_ha)),
                             old_minus_new_A=float(old['pix2lam'](p_ha)) - HA,
                             sec_old=t_old, sec_new=t_new, fwhm_A_ha=q['fwhm_A_ha'], rel_resid=q['rel_resid'],
                             n_anchor_ha=q['n_anchor_ha'], flags='; '.join(wa.qc_flags(q))))
        print(night, 'done', len(info))
    return pd.DataFrame(rows)


# ================================================================ B. 1 本抜き
def part_b(sr):
    sol = wa.fit_comp(sr, return_model=True)
    ct = sol['components']
    targets = ct[(ct['kind'] == 'anchor') & (ct['amp'] > 1000) & (ct['wl_eff'] > 5800) & (ct['wl_eff'] < 7700)]
    p_ha0 = float(sol['lam2pix'](HA))
    old_sol = wavecal_old(sr)
    rows = []
    for _, r in targets.iterrows():
        s = wa.fit_comp(sr, free_wl=[r['wl_eff']], prev=sol)       # この線を波長解に使わない
        c = s['components']
        k = int(np.where(c['label'] == r['label'])[0][0])
        m = s['measure_comp'](k)                                    # 実測位置 [pix]
        rows.append(dict(wl_A=r['wl_eff'], label=r['label'], amp=r['amp'],
                         loo_A=float(s['pix2lam'](m)) - r['wl_eff'] if np.isfinite(m) else np.nan,
                         old_A=float(old_sol['pix2lam'](m)) - r['wl_eff'] if np.isfinite(m) else np.nan,
                         dlam_ha_when_dropped=float(s['pix2lam'](p_ha0)) - HA))
    df = pd.DataFrame(rows)
    return sol, df


# ================================================================ C. 注入回復
def part_c(sol, sr, blurs=(0.0, 0.75, 1.25, 1.75, 2.25, 2.75), nrep=4, seed=1):
    rng = np.random.default_rng(seed)
    pix = sr.index.values.astype(float)
    tl = lambda w: (np.asarray(w, dtype=float) - 6775.0) / 1025.0
    # 真の波長解 = 当てはめた解 ＋ なめらかな歪み（Hα で約 −0.3 pix）
    true_l2p = lambda w: sol['lam2pix'](w) + 0.4 * tl(w) ** 2 - 0.3 * tl(w) ** 3 - 0.3
    p_true = float(true_l2p(HA))
    rows = []
    for b in blurs:
        clean = wa.synth_comp(sol, pix, true_l2p, extra_blur_pix=b, cont=sol['base'])
        fw = None
        for r in range(nrep):
            y = rng.poisson(np.clip(clean, 0, None)).astype(float)
            s = pd.Series(y, index=sr.index)
            new = wa.fit_comp(s)
            fw = new['qc']['fwhm_A_ha']
            try:
                old_l = float(wavecal_old(s)['pix2lam'](p_true))
            except Exception:
                old_l = np.nan
            rows.append(dict(extra_blur_pix=b, rep=r, fwhm_A_fit=fw,
                             err_new_A=float(new['pix2lam'](p_true)) - HA, err_old_A=old_l - HA,
                             flags='; '.join(wa.qc_flags(new['qc']))))
        print('blur', b, 'FWHM', round(fw, 2))
    return pd.DataFrame(rows)


# ================================================================ D. ランプの水素 Hα
H_ALPHA_AIR = 6562.79      # H I Hα の空気中波長 [Å]（NIST ASD; 微細構造の成分をまとめた値）


def part_d():
    from scipy.optimize import curve_fit
    rows = []
    for night in ['20230723', '20220903']:
        info = pd.read_csv(os.path.join(DATA, night, 'df_info.csv'), index_col=0)
        info = info[info['Name_1dim_comp'].notna()]
        prev = None
        for _, o in info.iterrows():
            sr = read_comp(os.path.join(DATA, night, o['Name_1dim_comp']))
            s = wa.fit_comp(sr, prev=prev, return_model=True); prev = s
            x = s['x']; r = s['data'] - s['model']; lam = s['pix2lam'](x)
            m = (lam > 6540) & (lam < 6590)                 # モデル（Ne/Ar）を引いた残りに、同じ線の形を当てる
            W, sL, sR, f, sw = s['basis']['shape'](HA)
            fn = lambda xx, A, mu, c: A * wa.profile(xx, mu, W, sL, sR, f, sw) + c
            try:
                p, cv = curve_fit(fn, x[m], r[m], p0=[r[m].max(), x[m][np.argmax(r[m])], 0])
                mu, e = p[1], float(np.sqrt(cv[1, 1]))
            except RuntimeError:
                continue
            rows.append(dict(night=night, frame=o['First_name'], amp=p[0], pix=mu, pix_err=e,
                             lam_new=float(s['pix2lam'](mu)), lam_old=float(wavecal_old(sr)['pix2lam'](mu))))
    return pd.DataFrame(rows)


def fig_lamp_halpha(D):
    fig, ax = plt.subplots(figsize=(10, 4.8))
    x0 = 0
    for night, d in D.groupby('night', sort=False):
        idx = np.arange(len(d)) + x0
        ax.plot(idx, d['lam_old'] - H_ALPHA_AIR, 'o', color=OLD_C, ms=3, mfc='none')
        ax.plot(idx, d['lam_new'] - H_ALPHA_AIR, 's', color=NEW_C, ms=3)
        ax.axvspan(x0 - 0.5, x0 + len(d) - 0.5, color=NIGHT_COL[night], alpha=0.06)
        ax.text(x0 + len(d) / 2, 1.02, night, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
        x0 += len(d)
    ax.axhspan(-TOL, TOL, color='#2ca02c', alpha=0.25); ax.axhline(0, color='k', lw=0.6)
    ax.set_xlabel('フレーム番号（夜ごとに観測順）'); ax.set_ylabel('ランプの水素 Hα の位置 − 6562.79 Å [Å]')
    sec = ax.secondary_yaxis('right', functions=(kms, lambda v: v * HA / C_KMS)); sec.set_ylabel('速度換算 [km/s]')
    h = [plt.Line2D([], [], color=OLD_C, marker='o', mfc='none', ls=''), plt.Line2D([], [], color=NEW_C, marker='s', ls='')]
    ax.legend(h, ['従来の波長解で測った位置', '新方式の波長解で測った位置'], loc='upper center', bbox_to_anchor=(0.5, -0.15),
              ncol=2, frameon=False, fontsize=9)
    save(fig, 'fig_lamp_halpha_check', D)


# ================================================================ 図
def fig_model(sol, sr):
    s = wa.fit_comp(sr, return_model=True, prev=sol)
    lam = s['pix2lam'](s['x'])
    m = (lam > 6250) & (lam < 6800)
    ct = s['components']
    fig, ax = plt.subplots(figsize=(13, 4.8))
    ax.plot(lam[m], s['data'][m], 'k.', ms=4, label='comp（連続成分を除いたもの）')
    ax.plot(lam[m], s['model'][m], '-', color=NEW_C, lw=1.2, label='同時フィットのモデル')
    ax.plot(lam[m], (s['data'] - s['model'])[m] - 1500, '-', color='#2ca02c', lw=0.9, label='残差（−1500 ADU ずらして表示）')
    for _, r in ct[(ct['wl_eff'] > 6250) & (ct['wl_eff'] < 6800) & (ct['amp'] > 300)].iterrows():
        ax.axvline(r['wl_eff'], color='#1f77b4' if r['kind'] == 'anchor' else '#9467bd', lw=0.8,
                   ls='-' if r['kind'] == 'anchor' else '--', alpha=0.6, ymax=0.06)
    ax.axvline(HA, color='k', lw=0.8, ls=':')
    ax.set_xlim(6250, 6800); ax.set_xlabel('波長 [Å]'); ax.set_ylabel('カウント [ADU]')
    h, l = ax.get_legend_handles_labels()
    h += [plt.Line2D([], [], color='#1f77b4'), plt.Line2D([], [], color='#9467bd', ls='--'), plt.Line2D([], [], color='k', ls=':')]
    l += ['anchor（波長解を決める線）', 'free（ブレンド: カウントの再現のみ）', 'Hα 6562.8 Å']
    ax.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=9)
    save(fig, 'fig_model_vs_comp_ha', pd.DataFrame({'lambda_A': lam[m], 'comp': s['data'][m], 'model': s['model'][m]}))


def fig_loo(loo):
    """同じ「実測位置」（新方式の 1 本抜きで測ったピクセル）で、新旧の波長解が NIST からどれだけずれるか。"""
    d = loo.dropna(subset=['loo_A'])
    fig, ax = plt.subplots(figsize=(10, 4.8))
    ax.axhspan(-TOL, TOL, color='#2ca02c', alpha=0.25)
    ax.plot(d['wl_A'], d['old_A'], 'o', color=OLD_C, ms=6, mfc='none', label='従来の波長解（Step 1 → Step 2）')
    ax.plot(d['wl_A'], d['loo_A'], 's', color=NEW_C, ms=6, label='新方式（その線を抜いて決めた波長解）')
    ax.axhline(0, color='k', lw=0.6); ax.axvline(HA, color='k', lw=0.8, ls=':')
    ax.axvspan(6334, 6753, color='#7f7f7f', alpha=0.08)
    ax.set_xlabel('比較光の線の波長 [Å]'); ax.set_ylabel('波長解 − NIST（その線の位置で）[Å]')
    sec = ax.secondary_yaxis('right', functions=(kms, lambda v: v * HA / C_KMS)); sec.set_ylabel('Hα での速度換算 [km/s]')
    h, l = ax.get_legend_handles_labels()
    h += [plt.Rectangle((0, 0), 1, 1, color='#7f7f7f', alpha=0.2), plt.Line2D([], [], color='k', ls=':')]
    l += ['従来の Step 2 が使う範囲（6334–6753 Å）', 'Hα']
    ax.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=9)
    save(fig, 'fig_loo_residuals', d)


def fig_frames(A):
    fig, ax = plt.subplots(figsize=(10, 4.8))
    x0 = 0
    for night, d in A.groupby('night', sort=False):
        idx = np.arange(len(d)) + x0
        ax.plot(idx, d['old_minus_new_A'], 'o', color=OLD_C, ms=3, mfc='none')
        ax.axvspan(x0 - 0.5, x0 + len(d) - 0.5, color=NIGHT_COL[night], alpha=0.06)
        ax.text(x0 + len(d) / 2, 1.02, night, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
        x0 += len(d)
    ax.axhline(0, color=NEW_C, lw=1.5)
    ax.set_xlabel('フレーム番号（夜ごとに観測順）')
    ax.set_ylabel('従来 − 新方式（Hα の位置）[Å]')
    sec = ax.secondary_yaxis('right', functions=(kms, lambda v: v * HA / C_KMS)); sec.set_ylabel('Hα での速度換算 [km/s]')
    h = [plt.Line2D([], [], color=OLD_C, marker='o', mfc='none', ls=''), plt.Line2D([], [], color=NEW_C, lw=1.5)]
    ax.legend(h, ['従来の方法で求めた Hα の位置（新方式との差）', '新方式（基準 = 0）'],
              loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=9)
    save(fig, 'fig_old_minus_new_ha', A)


def fig_injection(C):
    g = C.groupby('extra_blur_pix').agg(fwhm=('fwhm_A_fit', 'median'),
                                        new_m=('err_new_A', 'mean'), new_s=('err_new_A', 'std'),
                                        old_m=('err_old_A', 'mean'), old_s=('err_old_A', 'std')).reset_index()
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.axhspan(-TOL, TOL, color='#2ca02c', alpha=0.15)
    ax.errorbar(g['fwhm'], g['old_m'], yerr=g['old_s'], fmt='o--', color=OLD_C, capsize=3, label='従来の方法（Step 1 → Step 2）')
    ax.errorbar(g['fwhm'], g['new_m'], yerr=g['new_s'], fmt='s-', color=NEW_C, capsize=3, label='新方式（同時フィット）')
    ax.axhline(0, color='k', lw=0.6)
    ax.axvline(g['fwhm'].iloc[0], color='k', ls=':', lw=1)
    ax.set_xlabel('比較光の線幅 FWHM（Hα 付近）[Å]'); ax.set_ylabel('Hα の波長の誤差（推定 − 真）[Å]')
    sec = ax.secondary_yaxis('right', functions=(kms, lambda v: v * HA / C_KMS)); sec.set_ylabel('Hα での速度換算 [km/s]')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=9)
    save(fig, 'fig_injection_vs_fwhm', g)
    C.to_csv(os.path.join(OUT, 'injection_all.csv'), index=False)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'D':
        D = part_d(); fig_lamp_halpha(D)
        print(D.groupby('night')[['amp', 'lam_new', 'lam_old', 'pix_err']].median().round(3)); sys.exit()
    sr021 = read_comp(os.path.join(DATA, '20230723', 'impeg_60s_021_1dim_comp.csv'))
    sol, loo = part_b(sr021)
    loo.to_csv(os.path.join(OUT, 'loo_new.csv'), index=False)
    print(loo.round(3).to_string())
    fig_model(sol, sr021)
    fig_loo(loo)
    C = part_c(sol, sr021)
    fig_injection(C)
    D = part_d(); fig_lamp_halpha(D)
    A = part_a()
    fig_frames(A)
    print(A.groupby('night')[['old_minus_new_A', 'sec_old', 'sec_new', 'fwhm_A_ha']].describe().T.round(3))
    print(A['flags'].value_counts())
