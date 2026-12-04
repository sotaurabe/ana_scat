"""比較光の赤い端（大気の吸収帯の近く）の波長解の精度を、1 本抜き（その線を波長解に使わずに位置を予測し、実際の位置と比べる）で見る。
    python loo_red.py <夜>  →  loo_red_<夜>.csv
抜く線: O2 B の近く 6871.29 / 6965.43 Å、O2 A の近く 7503.87 / 7635.11 Å（いずれも Ar I, NIST）。夜の比較光から 6 枚。"""
import sys, glob
import numpy as np, pandas as pd
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
night = sys.argv[1]
LOO = [6871.29, 6965.43, 7503.87, 7635.11]
comps = sorted(glob.glob(f'{DB}/{night}/*_1dim_comp.csv'))
rows = []
for f in comps[:: max(1, len(comps) // 6)][:6]:
    sr = pd.read_csv(f, index_col=0).Counts
    for w in LOO:
        sol = wa.fit_comp(sr, free_wl=(w,))
        ct = sol['components']; k = (ct.wl_eff - w).abs().idxmin()
        fs = ct.loc[k, 'free_shift_pix']; disp = float(np.gradient(sol['pix2lam'](np.array([ct.loc[k, 'pix'] - 1, ct.loc[k, 'pix'] + 1])))[0]) / 2 * 2
        rows.append(dict(comp=f.split('/')[-1], line=w, kind=ct.loc[k, 'kind'], free_shift_pix=fs, free_shift_A=fs * disp))
    print(f.split('/')[-1], [round(r['free_shift_A'], 2) for r in rows[-4:]], flush=True)
d = pd.DataFrame(rows); d.to_csv(f'loo_red_{night}.csv', index=False)
print(d.groupby('line').free_shift_A.agg(['median', 'std']).round(2))
