"""青い側（3700–5800 Å）の比較光の線を調べる（下調べ）。波長解は anascat_v8 と同じ wavecal_atlas.fit_comp。"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.signal import find_peaks
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
rows = []
for night in ['20220903', '20230723', '20231028', '20231222']:
    comps = sorted(glob.glob(f'{DB}/{night}/*_1dim_comp.csv'))
    if not comps: continue
    sr = pd.read_csv(comps[len(comps)//2], index_col=0).Counts
    sol = wa.fit_comp(sr)
    pix = sr.index.values.astype(float); lam = sol['pix2lam'](pix)
    C = np.mean([pd.read_csv(f, index_col=0).Counts.values for f in comps[:40]], axis=0)
    base = pd.Series(C).rolling(61, center=True, min_periods=1).median().values
    y = C - base; noise = 1.4826 * np.median(np.abs(y - np.median(y)))
    pk, _ = find_peaks(y, prominence=5 * noise, distance=3)
    print(night, len(comps), 'comp; pix', pix.min(), pix.max(), '→', lam.min().round(0), lam.max().round(0), 'Å; 雑音', round(noise, 1))
    print('  ', ', '.join(f'{lam[p]:.1f}({y[p]/noise:.0f})' for p in pk if lam[p] < 5800))
    for p in pk: rows.append(dict(night=night, pix=pix[p], lam=lam[p], snr=y[p]/noise))
    np.save(f'stack_{night}.npy', np.c_[pix, lam, C, y])
pd.DataFrame(rows).to_csv('blue_comp_peaks.csv', index=False)
