import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import minimum_filter1d, uniform_filter1d
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
NL = pd.read_csv('/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/data/nist_ArI_ArII_NeI_HgI_3600_5800.csv')
NL['wl'] = NL.obs_wl_air_A.fillna(NL.ritz_wl_air_A)
pix, lam0, C, _ = np.load('stack_20231222.npy').T
y = C - uniform_filter1d(minimum_filter1d(C, 25), 25)
fig, axs = plt.subplots(5, 1, figsize=(14, 10), sharex=True)
m = (lam0 > 3700) & (lam0 < 5900)
axs[0].plot(lam0[m], y[m], 'k', lw=0.8); axs[0].set_ylabel('comp')
for ax, el in zip(axs[1:], ['Ar I', 'Ar II', 'Ne I', 'Hg I']):
    t = NL[(NL.element == el) & NL.rel_int.notna() & NL.wl.between(3700, 5900)]
    ax.vlines(t.wl, 0, t.rel_int / t.rel_int.max(), color='C0'); ax.set_ylabel(el)
axs[-1].set_xlabel('λ0（今の解）/ NIST 波長 [Å]'); axs[0].set_xlim(3700, 5900)
for ax in axs: ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('look_ids.png', dpi=90)
