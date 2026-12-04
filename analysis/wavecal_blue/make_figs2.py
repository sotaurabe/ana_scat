"""青い側を入れた波長解の試しの結果を図にする。  python make_figs2.py（先に fit_blue.py 20231028/20231222 を流す）
fig_balmer_before_after.png … 標準星の Balmer 吸収線の位置のずれ: 今の解（v8）と青い側を入れた解（次数 5）
fig_balmer_after_zoom.png   … 青い側を入れた解だけを拡大（標準星の Balmer と空の Hg）
fig_comp_blue_ids.png       … 青い側を入れた解で見た比較光と、同定した線（Ar I / Ar II / Ne I）
CSV は同じ名前で保存。今の解の Balmer のずれは、v8 の standard_median_*_wave.csv をガウシアンで当てた値（この会話の測定）。"""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
COL = {'20231028': '#1f77b4', '20231222': '#d62728'}
BAL = {'Hδ': 4101.73, 'Hγ': 4340.47, 'Hβ': 4861.33, 'Hα': 6562.80}
OLD = {'20231028': {'Hδ': -59.5, 'Hγ': -42.2, 'Hβ': -16.8, 'Hα': 0.9}, '20231222': {'Hδ': -54.0, 'Hγ': -38.6, 'Hβ': -16.2, 'Hα': 0.5}}
rows = []
for n in COL:
    c = pd.read_csv(f'fitblue_{n}_check.csv'); c = c[c.deg == 5]
    for k, w in BAL.items():
        new = c[(c.kind == '標準星 Balmer') & (c.line == k)].delta_A.iloc[0]
        rows.append(dict(night=n, kind='標準星 Balmer', line=k, lab_A=w, old_A=OLD[n][k], new_A=new))
    for _, r in c[c.kind == '空の Hg'].iterrows():
        rows.append(dict(night=n, kind='空の Hg', line=r.line, lab_A=r.lab_A, old_A=np.nan, new_A=r.delta_A))
D = pd.DataFrame(rows)
# (1) 前後
fig, ax = plt.subplots(figsize=(7.5, 4.2))
for n, d in D[D.kind == '標準星 Balmer'].groupby('night'):
    ax.plot(d.lab_A, d.old_A, 'o--', mfc='none', color=COL[n], label=f'{n} 今の解（v8）')
    ax.plot(d.lab_A, d.new_A, 'o-', color=COL[n], label=f'{n} 青い側を入れた解')
ax.axhline(0, color='k', lw=0.6); ax.axvspan(5750, 7800, color='0.9', zorder=0, label='今の解で比較光の線を当てている範囲')
for k, w in BAL.items(): ax.text(w, 1.02, k, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
ax.set(xlim=(3900, 7000), xlabel='静止波長 [Å]', ylabel='吸収線の中心 − 静止波長 [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_balmer_before_after.png', dpi=120)
D.to_csv('fig_balmer_before_after.csv', index=False)
# (2) 拡大
fig, ax = plt.subplots(figsize=(7.5, 4.2))
for n, d in D.groupby('night'):
    b = d[d.kind == '標準星 Balmer']; h = d[d.kind == '空の Hg']
    ax.plot(b.lab_A, b.new_A, 'o-', color=COL[n], label=f'{n} 標準星の Balmer 線')
    ax.plot(h.lab_A, h.new_A, 's', mfc='none', color=COL[n], ms=8, label=f'{n} 空の Hg 線')
ax.axhline(0, color='k', lw=0.6); ax.axhspan(-0.5, 0.5, color='C2', alpha=0.15, label='目標 ±0.5 Å')
for k, w in BAL.items(): ax.text(w, 1.02, k, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
ax.set(xlim=(3900, 7000), ylim=(-6, 6), xlabel='静止波長 [Å]', ylabel='線の中心 − 静止波長 [Å]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_balmer_after_zoom.png', dpi=120)
# (3) 比較光と同定
sys.argv = ['x', '20231222', '5']
exec(open('fit_blue.py').read().split('g = lambda x, a, m, s, c0, c1')[0])
sol = wa.fit_comp(sr, deg=5, lmin=LMIN, lmax=LMAXB, lines=LINES, init=f0, return_model=True)
lam = sol['pix2lam'](sol['x']); m = lam < 5100
fig, ax = plt.subplots(figsize=(9, 4))
ax.plot(lam[m], sol['data'][m] / 1e3, 'k', lw=0.8, label='比較光（夜で積み重ね, 連続成分を引いたもの）')
ax.plot(lam[m], sol['model'][m] / 1e3, color='#d62728', lw=0.8, label='モデル（NIST の線）')
ct = sol['components']; ct = ct[(ct.wl_eff < 5100) & (ct.amp > 0.03 * ct[ct.wl_eff < 5100].amp.max())]
el = lambda lab: 'Ar II' if 'Ar' in lab and any(abs(float(v) - w) < 0.02 for v in re.findall(r'\d+\.\d+', lab) for w in B[B.element == 'Ar II'].wl) else lab.split()[0]
import re
cols = {'Ar': '#2ca02c', 'Ar II': '#9467bd', 'Ne': '#ff7f0e'}
for _, r in ct.iterrows():
    e = el(r.label); ax.axvline(r.wl_eff, ymin=0.92, ymax=1.0, color=cols.get(e, 'gray'), lw=1.5)
for e, c in [('Ar', 'Ar I'), ('Ar II', 'Ar II'), ('Ne', 'Ne I')]:
    ax.plot([], [], color=cols[e], lw=1.5, label=f'同定した線（{c}）')
for k, w in list(BAL.items())[:3]: ax.axvline(w, color='k', ls=':', lw=0.8); ax.text(w, 1.02, k, transform=ax.get_xaxis_transform(), ha='center', fontsize=9)
ax.set(xlim=(3800, 5100), xlabel='波長 [Å]（青い側を入れた解）', ylabel='カウント [10³]')
ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('fig_comp_blue_ids.png', dpi=120)
pd.DataFrame(dict(lam_A=lam[m], data=sol['data'][m], model=sol['model'][m])).to_csv('fig_comp_blue_ids.csv', index=False)
ct.assign(element=[el(l) for l in ct.label]).to_csv('fig_comp_blue_ids_lines.csv', index=False)
print(D.round(2).to_string())
