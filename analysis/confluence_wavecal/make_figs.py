"""Confluence「波長較正の精度改善」用のシンプルな図（1 図 1 パネル、凡例は最小限、図と同名の CSV）。

ずれの符号はすべて「較正後の波長 − 正しい波長」（正 = 赤い側にずれている）。

    python make_figs.py
"""
import os, sys, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, os.path.join(ROOT, 'analysis', 'overview'))
sys.path.insert(0, os.path.join(ROOT, 'script'))
from wavecal_repro import wavecal                       # 従来（mkspec_v5）の波長較正の再現
from anapy_commands import wavecal_atlas as wa          # 新方式

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(ROOT, 'sample_data')
V2 = os.path.join(ROOT, 'analysis', 'wavecal_v2', 'figs')
OLD_C, NEW_C = '#7f7f7f', '#d62728'
H_ALPHA_AIR = 6562.79   # H I Hα の空気中波長 [Å]（NIST ASD, Kramida et al. 2023）
DPI = 120


def save(fig, name, df):
    fig.savefig(os.path.join(OUT, name + '.png'), dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    df.to_csv(os.path.join(OUT, name + '.csv'), index=False)
    print('saved', name)


def comp_2023():
    return pd.read_csv(os.path.join(DATA, '20230723', 'impeg_60s_021_1dim_comp.csv'), index_col=0).iloc[:, 0]


# (1) 課題: 6402 Å の窓に 6383 Å も入り、ガウシアンの中心が谷に落ちる
def fig_issue():
    comp = comp_2023()
    r = wavecal(comp)
    lam = r['f1'](comp.index.values.astype(float))
    mu = float(r['mu2'][1])                      # 6402 Å 窓のガウシアンの中心
    m = (lam > 6355) & (lam < 6435)
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.axvspan(6402.248 - 15, 6402.248 + 15, color='#ffd54f', alpha=0.35, lw=0)
    ax.plot(lam[m], comp.values[m], 'k.-', lw=0.8, ms=4)
    ax.axvline(mu, color=NEW_C, lw=1.5)
    top = comp.values[m].max()
    for w, t in [(6382.991, '6383 Å'), (6402.248, '6402 Å')]:
        i = np.argmax(np.where(np.abs(lam - w) < 6, comp.values, -np.inf))
        ax.text(lam[i], comp.values[i] + 0.04 * top, t, ha='center', va='bottom', fontsize=11)
    ax.set_ylim(0, top * 1.18)
    ax.set_xlabel('波長 [Å]'); ax.set_ylabel('カウント')
    save(fig, 'fig_issue_6402_window',
         pd.DataFrame({'lambda_step1_A': lam[m], 'counts': comp.values[m], 'gauss_center_A': mu,
                       'window_lo_A': 6402.248 - 15, 'window_hi_A': 6402.248 + 15}))


# (2) 従来の較正のずれ（comp の各線で、較正後の波長 − NIST の波長）
def fig_offset_old():
    d = pd.read_csv(os.path.join(V2, 'fig_loo_residuals.csv')).dropna(subset=['old_A'])
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.axhline(0, color='k', lw=0.6)
    ax.axvline(H_ALPHA_AIR, color='k', lw=0.8, ls=':')
    ax.plot(d['wl_A'], d['old_A'], 'o', color=OLD_C, ms=7)
    ax.text(H_ALPHA_AIR, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
    ax.set_xlabel('NIST の波長 [Å]'); ax.set_ylabel('ずれ [Å]')
    save(fig, 'fig_offset_old', d[['wl_A', 'label', 'old_A']])


# (3) 修正方法: 近くの線を NIST の位置に並べたモデルを comp に当てる（課題の図と同じ 6383/6402 Å 付近）
def fig_method():
    comp = comp_2023()
    sol = wa.fit_comp(comp, return_model=True)
    x = sol['x']; lam = sol['pix2lam'](x)
    m = (lam > 6355) & (lam < 6435)
    b = sol['basis']
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    rows = []
    for wl, w, k, a in zip(b['col_wl'], b['col_w'], b['kind'], b['amp']):
        if k != 0 or a <= 0:
            continue
        y = np.zeros(len(x))
        for wv, ww in zip(wl, w):
            W, sL, sR, f, sw = b['shape'](wv)
            y += a * ww * wa.profile(x, float(sol['lam2pix'](wv)), W, sL, sR, f, sw) / wa.peak_of(W, sL, sR, f, sw)
        if y[m].max() < 0.03 * sol['data'][m].max():
            continue
        ax.plot(lam[m], y[m], color='#1f77b4', lw=1.0)
        wc = float(np.average(wl, weights=w)); ax.axvline(wc, color='#1f77b4', lw=0.6, ls=':')
        rows.append(pd.DataFrame({'lambda_A': lam[m], 'component_nist_A': float(np.average(wl, weights=w)), 'counts': y[m]}))
    ax.plot(lam[m], sol['data'][m], 'k.', ms=6)
    ax.plot(lam[m], sol['model'][m], color=NEW_C, lw=1.5)
    ax.set_ylim(0, sol['data'][m].max() * 1.1)
    ax.set_xlabel('波長 [Å]'); ax.set_ylabel('カウント')
    tot = pd.DataFrame({'lambda_A': lam[m], 'comp': sol['data'][m], 'model': sol['model'][m]})
    save(fig, 'fig_method_model_ha', tot)
    pd.concat(rows).to_csv(os.path.join(OUT, 'fig_method_model_ha_components.csv'), index=False)


# (4a) 修正前後: comp の各線のずれ（新方式はその線を抜いて決めた波長解で評価）
def fig_resid_compare():
    d = pd.read_csv(os.path.join(V2, 'fig_loo_residuals.csv')).dropna(subset=['loo_A'])
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.axhline(0, color='k', lw=0.6)
    ax.axvline(H_ALPHA_AIR, color='k', lw=0.8, ls=':')
    ax.plot(d['wl_A'], d['old_A'], 'o', color=OLD_C, ms=7, mfc='none', label='修正前')
    ax.plot(d['wl_A'], d['loo_A'], 's', color=NEW_C, ms=6, label='修正後')
    ax.text(H_ALPHA_AIR, ax.get_ylim()[1], 'Hα', ha='center', va='bottom', fontsize=11)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.06), ncol=2, frameon=False)
    ax.set_xlabel('NIST の波長 [Å]'); ax.set_ylabel('ずれ [Å]')
    save(fig, 'fig_resid_before_after', d[['wl_A', 'label', 'old_A', 'loo_A']])


# (4b) 修正前後: ランプの水素 Hα（較正に使っていない線）で測った Hα のずれ、フレームごと
def fig_lamp_ha():
    d = pd.read_csv(os.path.join(V2, 'fig_lamp_halpha_check.csv'))
    d = d[d['night'] == 20230723].reset_index(drop=True)
    d['old_err_A'] = d['lam_old'] - H_ALPHA_AIR; d['new_err_A'] = d['lam_new'] - H_ALPHA_AIR
    d['frame_no'] = np.arange(1, len(d) + 1)
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.axhline(0, color='k', lw=0.6)
    ax.plot(d['frame_no'], d['old_err_A'], 'o', color=OLD_C, ms=4, mfc='none', label='修正前')
    ax.plot(d['frame_no'], d['new_err_A'], 's', color=NEW_C, ms=3.5, label='修正後')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False)
    ax.set_xlabel('フレーム番号（2023-07-23, IM Peg）'); ax.set_ylabel('Hα のずれ [Å]')
    save(fig, 'fig_lamp_ha_before_after', d[['frame_no', 'frame', 'lam_old', 'lam_new', 'old_err_A', 'new_err_A']])


# (0) 結論: Hα でのずれ（ランプの水素 Hα、夜ごとの中央値）
def fig_summary():
    d = pd.read_csv(os.path.join(V2, 'fig_lamp_halpha_check.csv'))
    g = d.groupby('night').agg(old=('lam_old', 'median'), new=('lam_new', 'median'), n=('lam_new', 'size')).reset_index()
    g['old'] -= H_ALPHA_AIR; g['new'] -= H_ALPHA_AIR
    g = g.sort_values('night', ascending=False)
    labels = ['2023-07-23', '2022-09-03']
    xx = np.arange(len(g))
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.axhline(0, color='k', lw=0.6)
    ax.bar(xx - 0.18, g['old'], 0.34, color=OLD_C, label='修正前')
    ax.bar(xx + 0.18, g['new'], 0.34, color=NEW_C, label='修正後')
    for i, (o, n) in enumerate(zip(g['old'], g['new'])):
        ax.text(i - 0.18, o + 0.05, '%+.2f' % o, ha='center', va='bottom', fontsize=11)
        ax.text(i + 0.18, n + (0.05 if n >= 0 else -0.05), '%+.2f' % n, ha='center',
                va='bottom' if n >= 0 else 'top', fontsize=11)
    ax.set_xticks(xx); ax.set_xticklabels(labels)
    ax.set_ylim(-0.6, 2.2)
    ax.set_ylabel('Hα のずれ [Å]')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False)
    save(fig, 'fig_summary_ha_offset', g.rename(columns={'old': 'old_err_A', 'new': 'new_err_A'}))


if __name__ == '__main__':
    todo = sys.argv[1:] or ['summary', 'issue', 'offset_old', 'method', 'resid_compare', 'lamp_ha']
    for t in todo:
        globals()['fig_' + t]()
