"""Confluence「波長較正の精度改善②object」の図（1 図 1 パネル + 同名の CSV）。

    python make_figs.py <夜のディレクトリの親>      （anascat_v8.py --telluric night の出力がある場所）

使う出力（夜ごと）: telluric_frames.csv, telluric_night.csv, wavecal_qc.csv, *_1dim.csv, *_1dim_comp.csv
"""
import os, sys, shutil
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from anapy_commands import wavecal_atlas as wa, telluric_corr as tc

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
DB = sys.argv[1]
C = 299792.458; HA = 6562.8
NIGHTS = {'20230723': ('2023-07-23 IM Peg', 'IM Peg', '#d62728'), '20220903': ('2022-09-03 II Peg', 'II Peg', '#1f77b4')}


def load(night):
    d = os.path.join(DB, night)
    fr = pd.read_csv(os.path.join(d, 'telluric_frames.csv'))
    ns = pd.read_csv(os.path.join(d, 'telluric_night.csv')).set_index('Star_name')
    qc = pd.read_csv(os.path.join(d, 'wavecal_qc.csv'))
    return d, fr, ns, qc


def save(fig, name, df):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=120, bbox_inches='tight'); plt.close(fig)
    df.to_csv(os.path.join(OUT, name + '.csv'), index=False)


def kms(dA):
    return C * dA / HA


def within_night(fr, n, star):
    """night で補正したときに残る、夜の中の変化（時刻の 1 次式の値と夜の値の差の rms）[Å]。"""
    g = fr[fr['Star_name'] == star]
    if 'delta_ha_trend_A' not in g:
        return np.nan
    return float(np.sqrt(np.mean((g['delta_ha_trend_A'] - n['delta0_A']) ** 2)))


def profile_sys(fr, qc, star):
    """comp の当てはめの 2 つの解の系統（残差 < 1% と ≥ 1%）で、フレームの δ(Hα) の平均がどれだけ違うか [Å]。"""
    q = qc.copy(); q['Name_1dim'] = q['Name_1dim_comp'].str.replace('_1dim_comp.csv', '_1dim.csv')
    m = fr[fr['Star_name'] == star].merge(q[['Name_1dim', 'rel_resid']], on='Name_1dim')
    good = m['rel_resid'] < 0.01
    if good.sum() < 2 or (~good).sum() < 2:
        return np.nan, m
    return abs(m.loc[good, 'delta_ha_frame_A'].mean() - m.loc[~good, 'delta_ha_frame_A'].mean()), m


# ---------------------------------------------------------------- 図: 結論（Hα でのずれと、補正後に残る不確かさ）
def fig_summary():
    rows = []
    for night, (lab, star, col) in NIGHTS.items():
        d, fr, ns, qc = load(night)
        n = ns.loc[star]
        psys, _ = profile_sys(fr, qc, star)
        wn = within_night(fr, n, star)
        tot = np.sqrt(n['err_night_stat_A'] ** 2 + n['err_extrap_sys_A'] ** 2 + np.nan_to_num(psys) ** 2 + np.nan_to_num(wn) ** 2)
        rows.append(dict(night=night, label=lab, delta0_A=n['delta0_A'], delta0_kms=kms(n['delta0_A']),
                         err_total_A=tot, err_total_kms=kms(tot), n_frames=int(n['n_frames'])))
    df = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    y = np.arange(len(df))
    for i, r in df.iterrows():
        col = NIGHTS[r['night']][2]
        ax.barh(i + 0.18, r['delta0_kms'], height=0.34, color=col, alpha=0.85)
        ax.barh(i - 0.18, r['err_total_kms'], height=0.34, color=col, alpha=0.35, hatch='//', edgecolor=col)
        ax.text(r['delta0_kms'] + 2, i + 0.18, f"{r['delta0_kms']:.0f} km/s（{r['delta0_A']:.2f} Å）", va='center', fontsize=11)
        ax.text(r['err_total_kms'] + 2, i - 0.18, f"±{r['err_total_kms']:.0f} km/s", va='center', fontsize=11)
    ax.set_yticks(y); ax.set_yticklabels(df['label']); ax.invert_yaxis()
    ax.set_xlabel('Hα での波長のずれ（速度に換算）[km/s]'); ax.set_xlim(0, df['delta0_kms'].max() * 1.45)
    from matplotlib.patches import Patch
    hs = [Patch(facecolor='0.45', label='comp だけで較正したときのずれ（補正する量）'),
          Patch(facecolor='0.85', edgecolor='0.45', hatch='//', label='補正したあとに残る不確かさ')]
    ax.legend(handles=hs, loc='lower center', bbox_to_anchor=(0.45, 1.02), ncol=1, frameon=False, fontsize=11)
    save(fig, 'fig_summary_offset', df)


# ---------------------------------------------------------------- 図: 測り方（O2 B 帯の当てはめ）
def fig_method():
    night = '20220903'                    # ずれが大きい夜（O2 B 帯で約 +1.9 Å）を例にする
    d, fr, ns, qc = load(night)
    row = fr.iloc[len(fr) // 2]
    spec = pd.read_csv(os.path.join(d, row['Name_1dim']), index_col=0).iloc[:, 0]
    comp = pd.read_csv(os.path.join(d, row['Name_1dim'].replace('_1dim.csv', '_1dim_comp.csv')), index_col=0).iloc[:, 0]
    sol = wa.fit_comp(comp)
    band = 'O2_B'; lo, hi = tc.BANDS[band]
    x = spec.index.values.astype(float); y = spec.values.astype(float)
    r = tc.fit_band(sol, x, y, band)
    # 同じ深さ・連続光で δ = 0 としたモデル（ずれが無かったらこう見えるはず）
    lam = sol['pix2lam'](x); m = (lam > lo) & (lam < hi); xm = x[m]
    TB, combos, kernel = tc._band_setup(sol, xm, band, lo, hi)
    j = combos.index((r['depth_o2'], r['depth_h2o']))
    t_best = kernel(r['delta_A']) @ TB[:, j]; t0 = kernel(0.0) @ TB[:, j]
    cont = r['fit'] / t_best
    df = pd.DataFrame(dict(lambda_comp_A=r['lam'], counts=r['y'], model_best=r['fit'], model_delta0=cont * t0, used=r['used']))
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.plot(df['lambda_comp_A'], df['counts'] / 1e3, 'k.', ms=6, label='星のスペクトル（comp だけで較正した波長）')
    ax.plot(df['lambda_comp_A'], df['model_delta0'] / 1e3, '-', color='0.6', lw=1.6, label='大気の吸収のモデル（ずれ 0 のとき）')
    ax.plot(df['lambda_comp_A'], df['model_best'] / 1e3, '-', color='#d62728', lw=1.8, label=f"同じモデルを δ = {r['delta_A']:+.2f} Å ずらしたもの（最もよく合う）")
    ax.set_xlabel('波長 [Å]（comp で較正）'); ax.set_ylabel('カウント [10$^3$]')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=1, frameon=False, fontsize=10.5)
    save(fig, 'fig_method_band_fit', df)
    return r['delta_A']


# ---------------------------------------------------------------- 図: 帯ごとの δ と、Hα への直線
def fig_delta_vs_lambda():
    rows = []
    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    ax.axhline(0, color='k', lw=0.6); ax.axvline(HA, color='k', lw=0.8, ls=':')
    for night, (lab, star, col) in NIGHTS.items():
        d, fr, ns, qc = load(night)
        n = ns.loc[star]; g = fr[fr['Star_name'] == star]
        xs, ys, es = [], [], []
        for b, lc in tc.LAM_C.items():
            v = g[f'{b}_delta_A'].dropna()
            e = 1.2533 * 1.4826 * np.median(np.abs(v - v.median())) / np.sqrt(len(v))
            xs.append(lc); ys.append(v.median()); es.append(e)
            rows.append(dict(night=night, band=b, lambda_A=lc, median_delta_A=v.median(), err_A=e, n=len(v)))
        xx = np.linspace(HA - 60, 7700, 50)
        ax.plot(xx, n['delta0_A'] + n['delta1_A_per_1000A'] / 1000 * (xx - HA), '-', color=col, lw=1)
        ax.errorbar(xs, ys, yerr=es, fmt='o', color=col, ms=7, capsize=3, label=lab + '（大気吸収帯 3 本）')
        ax.errorbar([HA], [n['delta0_A']], yerr=[np.hypot(n['err_night_stat_A'], n['err_extrap_sys_A'])], fmt='D', color=col, mfc='white', ms=8, capsize=3)
        rows.append(dict(night=night, band='line_at_Ha', lambda_A=HA, median_delta_A=n['delta0_A'], err_A=n['err_night_stat_A'],
                         err_extrap_sys_A=n['err_extrap_sys_A'], slope_A_per_1000A=n['delta1_A_per_1000A']))
    ax.plot([], [], 'D', color='0.3', mfc='white', ms=8, label='直線で Hα へ外挿した値')
    ax.text(HA, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
    ax.set_xlabel('波長 [Å]'); ax.set_ylabel('ずれ δ [Å]（較正後 − 正しい波長）')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.07), ncol=1, frameon=False, fontsize=10.5)
    save(fig, 'fig_delta_vs_wavelength', pd.DataFrame(rows))


# ---------------------------------------------------------------- 図: フレームごとの δ(Hα) の時間変化（2023-07-23）
def fig_frames_time():
    night = '20230723'; lab, star, col = NIGHTS[night]
    d, fr, ns, qc = load(night)
    g = fr[fr['Star_name'] == star].copy(); n = ns.loc[star]
    g['t'] = pd.to_datetime(g['t_mid_utc'])
    fig, ax = plt.subplots(figsize=(8.0, 3.8))
    ax.axhspan(n['delta0_A'] - n['err_night_stat_A'], n['delta0_A'] + n['err_night_stat_A'], color=col, alpha=0.2, lw=0)
    ax.axhline(n['delta0_A'], color=col, lw=1.4)
    if 'delta_ha_trend_A' in g:
        ax.plot(g['t'], g['delta_ha_trend_A'], '--', color='k', lw=1.4)
    ax.errorbar(g['t'], g['delta_ha_frame_A'], yerr=g['err_ha_frame_A'], fmt='o', color='0.3', ms=3.5, elinewidth=0.6, capsize=0)
    ax.set_xlabel('時刻（UTC, 2023-07-23）'); ax.set_ylabel('δ(Hα) [Å]')
    import matplotlib.dates as mdates
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    ax.errorbar([], [], yerr=[], fmt='o', color='0.3', ms=3.5, label='フレームごと（3 帯の直線から）')
    ax.plot([], [], color=col, lw=1.4, label='夜で共通の値（帯ごとの中央値から）と統計誤差: --telluric night')
    ax.plot([], [], '--', color='k', lw=1.4, label='帯ごとの δ を時刻の 1 次式で当てた値: --telluric trend')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=1, frameon=False, fontsize=10.5)
    out = g[['Name_wave', 't_mid_utc', 'delta_ha_frame_A', 'err_ha_frame_A'] + (['delta_ha_trend_A'] if 'delta_ha_trend_A' in g else [])].copy()
    out['night_delta0_A'] = n['delta0_A']; out['sigma_frame_A'] = n['sigma_frame_A']; out['sigma_expected_A'] = n['sigma_frame_expected_A']
    save(fig, 'fig_frames_delta_time', out)


# ---------------------------------------------------------------- 図: 誤差の内訳（km/s）
def fig_error_budget():
    rows = []
    for night, (lab, star, col) in NIGHTS.items():
        d, fr, ns, qc = load(night)
        n = ns.loc[star]
        psys, _ = profile_sys(fr, qc, star)
        items = [('1 枚だけで測ったときの雑音', n['sigma_frame_expected_A'], 'frame'),
                 ('夜で平均した値の統計誤差', n['err_night_stat_A'], 'night'),
                 ('Hα への外挿の形（直線か 2 次か）', n['err_extrap_sys_A'], 'night'),
                 ('comp の線の形の解の違い', psys, 'night'),
                 ('夜の中の変化（night で補正したときに残る）', within_night(fr, n, star), 'frame')]
        for name, v, kind in items:
            rows.append(dict(night=night, label=lab, item=name, kind=kind, err_A=v, err_kms=kms(v) if np.isfinite(v) else np.nan))
    df = pd.DataFrame(rows)
    items = df['item'].unique()
    fig, ax = plt.subplots(figsize=(8.0, 4.0))
    y = np.arange(len(items))
    for k, (night, (lab, star, col)) in enumerate(NIGHTS.items()):
        g = df[df['night'] == night].set_index('item').loc[items]
        ax.barh(y + (0.2 if k == 0 else -0.2), g['err_kms'], height=0.38, color=col, alpha=0.8, label=lab)
    ax.set_yticks(y); ax.set_yticklabels(items); ax.invert_yaxis()
    ax.set_xlabel('Hα での不確かさ（速度に換算）[km/s]')
    ax.legend(loc='lower center', bbox_to_anchor=(0.35, 1.02), ncol=2, frameon=False, fontsize=10.5)
    save(fig, 'fig_error_budget', df)


def copy_existing():
    """前の解析で作った図（独立な確かめ）を、CSV ごと写す。"""
    src = [(os.path.join(ROOT, 'analysis/telluric/out/fig_rv_regions_20230723'), 'fig_check_rv_regions_20230723'),
           (os.path.join(ROOT, 'analysis/skyline/out/fig_sky_vs_telluric'), 'fig_check_sky_hg')]
    for s, dname in src:
        for ext in ['.png', '.csv']:
            shutil.copy(s + ext, os.path.join(OUT, dname + ext))


if __name__ == '__main__':
    fig_summary(); fig_method(); fig_delta_vs_lambda(); fig_frames_time(); fig_error_budget(); copy_existing()
    print(sorted(os.listdir(OUT)))
