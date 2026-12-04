"""O2 B / O2 A の当てはめ範囲を変えて δ を測り直す。星の吸収線が帯に重なって δ を偏らせているなら、範囲を変えると
星ごとに δ が動く。装置（星の光と比較光の違い）なら範囲を変えても δ は動かない。
    python window_test.py <夜> [1 天体あたりの枚数] [並列数]  →  window_test_<夜>.csv
測り方は v8 と同じ telluric_corr.fit_band で、telluric_corr.BANDS の範囲だけを差し替える。"""
import sys, os
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import wavecal_atlas as wa, telluric_corr as tc
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
WIN = {  # 名前: (帯, 下端, 上端) [Å]
    'B_full': ('O2_B', 6820, 6960), 'B_head': ('O2_B', 6855, 6905), 'B_tail': ('O2_B', 6885, 6960),
    'A_full': ('O2_A', 7540, 7740), 'A_head': ('O2_A', 7585, 7640), 'A_tail': ('O2_A', 7620, 7700),
}
night = sys.argv[1]; NPER = int(sys.argv[2]) if len(sys.argv) > 2 else 20; NJ = int(sys.argv[3]) if len(sys.argv) > 3 else 8


def one(name):
    base = os.path.join(DB, night, name.replace('_1dim.csv', ''))
    try:
        sol = wa.fit_comp(pd.read_csv(base + '_1dim_comp.csv', index_col=0).Counts)
        s = pd.read_csv(base + '_1dim.csv', index_col=0).iloc[:, 0]
        x = s.index.values.astype(float); y = s.values.astype(float)
        r = dict(Name_1dim=name)
        orig = dict(tc.BANDS)
        for k, (band, lo, hi) in WIN.items():
            tc.BANDS[band] = (lo, hi)
            f = tc.fit_band(sol, x, y, band)
            r[k] = f['delta_A'] if f else np.nan; r[k + '_err'] = f['delta_err_A'] if f else np.nan
            tc.BANDS.clear(); tc.BANDS.update(orig)
        return r
    except Exception as e:
        return dict(Name_1dim=name, error=str(e))


if __name__ == '__main__':
    T = pd.read_csv(f'{DB}/{night}/telluric_frames.csv')
    T = T.groupby('Star_name', group_keys=False).apply(lambda g: g.iloc[np.linspace(0, len(g) - 1, min(NPER, len(g))).astype(int)])
    with Pool(NJ) as p:
        R = pd.DataFrame(p.map(one, T.Name_1dim.tolist()))
    out = T[['Name_1dim', 'Star_name', 't_mid_utc']].merge(R, on='Name_1dim')
    out.to_csv(f'window_test_{night}.csv', index=False)
    print(night); print(out.groupby('Star_name')[list(WIN)].median().round(2).to_string())
