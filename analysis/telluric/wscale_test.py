"""線の形の幅（箱の幅 W）を comp の何倍にするかで、各帯の δ と当てはまり（rel_rms）がどう変わるかを見る。"""
import sys; sys.argv = sys.argv[:1]
import os, numpy as np, pandas as pd
import measure_telluric as mt
info = pd.read_csv(os.path.join(mt.DATA, 'df_info.csv'), index_col=0)
ob = info[(info['Star_type'] == 'Object') & info['Name_1dim_comp'].notnull()]
ob = ob[[os.path.exists(os.path.join(mt.DATA, f)) for f in ob['Name_1dim']]].iloc[::20]
rows = []
for o in ob.itertuples():
    comp = pd.read_csv(os.path.join(mt.DATA, o.Name_1dim_comp), index_col=0).iloc[:, 0]
    spec = pd.read_csv(os.path.join(mt.DATA, o.Name_1dim), index_col=0).iloc[:, 0]
    sol = mt.wa.fit_comp(comp)
    for ws in [0.4, 0.6, 0.8, 1.0, 1.2]:
        for b, (lo, hi) in mt.BANDS.items():
            r = mt.fit_band(sol, spec, b, lo, hi, wscale=ws)
            rows.append(dict(frame=o.First_name, wscale=ws, band=b, delta_A=r['delta_A'], rel_rms=r['rel_rms'], depth_a=r['depth_a']))
    print(o.First_name, flush=True)
df = pd.DataFrame(rows); df.to_csv(os.path.join(mt.OUT, 'wscale_test_20230723.csv'), index=False)
print(df.groupby(['band', 'wscale'])[['delta_A', 'rel_rms', 'depth_a']].median().round(3).to_string())
