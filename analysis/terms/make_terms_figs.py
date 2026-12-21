"""「波長解」「当てはめ」「出発点」「局所解」を、前提知識なしで読めるようにするための図（COA の解説と Confluence 90046475）。

    python analysis/terms/make_terms_figs.py <比較光 *_1dim_comp.csv> <出発点の調査 scan_*.pkl>

例: c20231028/hr1099_30s_095_1dim_comp.csv と analysis/issue2/starts/scan_20231028.pkl（scan_starts.py の出力）
"""
import os, sys, pickle
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', '..', 'script'))
from anapy_commands import wavecal_atlas as wa

comp, scan = sys.argv[1], sys.argv[2]
name = os.path.basename(comp).replace('_1dim_comp.csv', '')
L = [('H$\\delta$', 4101.74), ('H$\\gamma$', 4340.47), ('H$\\beta$', 4861.33), ('H$\\alpha$', 6562.80)]

# 図 1: 波長解（画素 → 波長の対応）
sr = pd.read_csv(comp, index_col=0, dtype={0: int}).iloc[:, 0]
pix = sr.index.values.astype(float)
red = wa.fit_comp(sr, return_model=True); j = wa.fit_comp_joined(sr, red=red)
lam = j['pix2lam'](pix)
fig, ax = plt.subplots(figsize=(7.5, 4.3))
ax.plot(pix, lam, color='k', lw=1.5)
rows = []
for lab, l0 in L:
    o = np.argsort(lam); p = float(np.interp(l0, lam[o], pix[o]))
    ax.plot([p, p], [lam.min() - 200, l0], ls=':', color='#d62728', lw=1)
    ax.plot([pix.min() - 100, p], [l0, l0], ls=':', color='#d62728', lw=1)
    ax.plot(p, l0, 'o', color='#d62728', ms=6)
    ax.text(p + 25, l0 - 170, lab, color='#d62728', fontsize=10)
    rows.append(dict(line=lab.replace('$', '').replace('\\', ''), lam0_A=l0, pixel=round(p, 2)))
ax.set_xlim(pix.min() - 100, pix.max()); ax.set_ylim(lam.min() - 200, lam.max() + 100)
ax.set_xlabel('画素の番号（スペクトルの横方向の位置）'); ax.set_ylabel('波長 [Å]')
fig.tight_layout(); fig.savefig(f'{H}/fig_term_wavesol.png', dpi=120); plt.close(fig)
pd.DataFrame(dict(pixel=pix, wavelength_A=lam)).iloc[::10].to_csv(f'{H}/fig_term_wavesol.csv', index=False)
pd.DataFrame(rows).to_csv(f'{H}/fig_term_wavesol_lines.csv', index=False)
print(name, rows)

# 図 2: 谷の模式図（当てはめの「残差」を、Hγ が来る画素の関数として見たもの）
x = np.linspace(-1.6, 0.9, 500)
y = 1.0 - 0.55 * np.exp(-0.5 * (x / 0.13) ** 2) - 0.52 * np.exp(-0.5 * ((x + 0.85) / 0.13) ** 2) + 0.12 * x ** 2
fig, ax = plt.subplots(figsize=(7.0, 3.8))
ax.plot(x, y, color='k', lw=1.5)
for x0, c in [(0.55, '#2ca02c'), (-1.35, '#9467bd')]:           # 2 つの出発点と、転がり落ちる先
    y0 = np.interp(x0, x, y); x1 = 0.0 if x0 > 0 else -0.85; y1 = np.interp(x1, x, y)
    ax.plot(x0, y0 + 0.04, 'o', color=c, ms=10)
    ax.annotate('', xy=(x1, y1 + 0.03), xytext=(x0, y0 + 0.04), arrowprops=dict(arrowstyle='->', color=c, lw=1.5, connectionstyle='arc3,rad=0.25'))
    ax.plot(x1, y1 + 0.03, 'o', color=c, ms=10, mfc='white', mew=2)
ax.set_xlabel('答えの Hγ の位置 − 正しい位置 [画素]'); ax.set_ylabel('残差（模型と比較光の食い違い）')
ax.set_yticks([]); ax.set_ylim(0.3, 1.45)
fig.tight_layout(); fig.savefig(f'{H}/fig_term_valleys_schematic.png', dpi=120); plt.close(fig)
pd.DataFrame(dict(dpix=x, residual_schematic=y)).iloc[::5].to_csv(f'{H}/fig_term_valleys_schematic.csv', index=False)

# 図 3: 実際に出発点を変えて解いた結果（同じ比較光 1 本を 7 つの出発点から）
d = pd.DataFrame([{k: v for k, v in r.items() if k != 'warm'} for r in pickle.load(open(scan, 'rb'))])
d = d[d.comp == name].copy()
d['dHg'] = d.pix_Hg - d.pix_Hg.min()
fig, ax = plt.subplots(figsize=(7.5, 4.0))
sc = ax.scatter(d.dHg, d.rel * 100, c=d.start, cmap='coolwarm', s=70, edgecolor='k', vmin=-6, vmax=6)
cb = fig.colorbar(sc, ax=ax, pad=0.02); cb.set_label('出発点（初めの波長のずらし量） [Å]')
ax.set_xlabel('答えの Hγ の位置（最も左の答えからの差） [画素]'); ax.set_ylabel('残差 [%]')
ax.set_ylim(0, d.rel.max() * 100 * 1.25)
fig.tight_layout(); fig.savefig(f'{H}/fig_term_starts_real.png', dpi=120); plt.close(fig)
d[['star', 'comp', 'start', 'pix_Hg', 'dHg', 'rel']].to_csv(f'{H}/fig_term_starts_real.csv', index=False)
print(d[['start', 'dHg', 'rel']].round(4).to_string())
