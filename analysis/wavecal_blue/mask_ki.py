"""O2 A 帯の中にある星の K I 7664.90 / 7698.96 Å（空気中。NIST ASD の値として広く使われるもの、この作業では未確認）を
隠して O2 A を当て直し、B − A の食い違いが縮むかを見る。  python mask_ki.py <夜> [並列数]  →  mask_ki_<夜>.csv
v8 と同じ測り方（telluric_corr.fit_band）で、隠す画素だけを除く。星の視線速度は ±100 km/s（±2.6 Å）程度なので、±12 Å を隠す。"""
import sys, os
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa, telluric_corr as tc
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
KI = [7664.90, 7698.96]; HALF = 12.0
night = sys.argv[1]; NJ = int(sys.argv[2]) if len(sys.argv) > 2 else 8

def one(name):
    base = os.path.join(DB, night, name.replace('_1dim.csv', ''))
    try:
        sol = wa.fit_comp(pd.read_csv(base + '_1dim_comp.csv', index_col=0).Counts)
        s = pd.read_csv(base + '_1dim.csv', index_col=0).iloc[:, 0]
        x = s.index.values.astype(float); y = s.values.astype(float); lam = sol['pix2lam'](x)
        r = dict(Name_1dim=name)
        for tag, keep in [('', np.ones(len(x), bool)), ('_maskKI', ~np.any([np.abs(lam - w) < HALF for w in KI], axis=0))]:
            for b in (['O2_B', 'O2_A'] if tag == '' else ['O2_A']):
                f = tc.fit_band(sol, x[keep], y[keep], b)
                r[f'{b}{tag}'] = f['delta_A'] if f else np.nan; r[f'{b}{tag}_err'] = f['delta_err_A'] if f else np.nan
        return r
    except Exception as e:
        return dict(Name_1dim=name, error=str(e))

if __name__ == '__main__':
    T = pd.read_csv(f'{DB}/{night}/telluric_frames.csv')
    names = T.Name_1dim.tolist()
    with Pool(NJ) as p:
        R = pd.DataFrame(p.map(one, names))
    out = T[['Name_1dim', 'Star_name', 't_mid_utc', 'O2_B_delta_A', 'O2_A_delta_A']].merge(R, on='Name_1dim')
    out.to_csv(f'mask_ki_{night}.csv', index=False)
    out['BmA'] = out.O2_B - out.O2_A; out['BmA_mask'] = out.O2_B - out.O2_A_maskKI
    print(night); print(out.groupby('Star_name')[['O2_B_delta_A', 'O2_B', 'O2_A', 'O2_A_maskKI', 'BmA', 'BmA_mask']].median().round(2).to_string())
