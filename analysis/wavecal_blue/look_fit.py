import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.argv = ['x', '20231222', '4']
src = open('fit_blue.py').read().split('g = lambda x, a, m, s, c0, c1')[0]
exec(src)
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
sol = wa.fit_comp(sr, deg=4, lmin=LMIN, lmax=LMAXB, lines=LINES, init=f0, return_model=True)
x = sol['x']; lam = sol['pix2lam'](x)
fig, axs = plt.subplots(3, 1, figsize=(14, 9))
for ax, (a, b) in zip(axs, [(3800, 4450), (4450, 5100), (5100, 6000)]):
    m = (lam > a) & (lam < b)
    ax.plot(lam[m], sol['data'][m], 'k', lw=0.8, label='比較光 − 連続成分'); ax.plot(lam[m], sol['model'][m], 'r', lw=0.8, label='モデル')
    ax.plot(lam[m], sol['data'][m] - sol['model'][m] - 0.1 * sol['data'][m].max(), 'C0', lw=0.6, label='残差（下にずらす）')
    ct = sol['components']; ct = ct[(ct.wl_eff > a) & (ct.wl_eff < b) & (ct.amp > 0)]
    for _, r in ct.iterrows(): ax.axvline(r.wl_eff, color='C2' if r.kind == 'anchor' else 'C1', lw=0.5, alpha=0.6)
axs[0].legend(loc='upper right', fontsize=8); fig.tight_layout(); fig.savefig('look_fit.png', dpi=85)
base = sol['base']; print('base at blue', np.round(np.percentile(base[(sol['pix2lam'](np.arange(len(base))+500.) < 4500)], [10, 50, 90])))
