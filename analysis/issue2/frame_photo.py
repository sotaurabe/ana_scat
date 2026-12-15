"""Issue #2: 1 フレームずつ光球の吸収線で青い線の目盛りの食い違い E を測り、v8.2 の Hγ の画素の位置のずれ（局所解）と並べる。
入力: アーカイブ（SCAT_ARCHIVE_URL）の v8.2 のスペクトル、analysis/speed/warmstart/ms_line_pix_<夜>.csv（cold = v8.2、warm = 試した方式）
出力: frame_photo_<夜>.csv"""
import sys, os
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/scat_archive')
import numpy as np, pandas as pd
from scat_archive import wave_qc as W, products, storage
night = sys.argv[1]
O = os.path.dirname(os.path.abspath(__file__)) + '/'
L = pd.read_csv(f'/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/speed/warmstart/ms_line_pix_{night}.csv')
cat = products.catalog(); cat = cat[cat.night.astype(str) == night]
rows = []
for key, g in cat.groupby('star_key'):
    sp = storage.read_parquet('spectra', key, f'{night}.parquet', columns=['frame_id', 'wave_A', 'counts'])
    for fid, f in zip(g.frame_id, g.frame):
        lam, y, n = W.stacked_spectrum(sp, {fid})
        if y is None:
            continue
        r = W.measure_photo(lam, y)
        r.update(star_key=key, frame=f)
        rows.append(r)
D = pd.DataFrame(rows)
for m in ['cold', 'warm']:
    l = L[L.m == m].copy()
    l['dHg_pix'] = l.pix_Hg - l.groupby('star').pix_Hg.transform('median')
    l['dHb_pix'] = l.pix_Hb - l.groupby('star').pix_Hb.transform('median')
    D = D.merge(l[['frame', 'dHg_pix', 'dHb_pix', 'blue_rel_resid']].rename(columns=lambda c: c if c == 'frame' else f'{c}_{m}'), on='frame', how='left')
D.to_csv(O + f'frame_photo_{night}.csv', index=False)
print(D[['star_key', 'frame', 'r_red', 'r_Hg', 'E_Hg_A', 'E_Hg_err_A', 'dHg_pix_cold', 'dHg_pix_warm']].round(2).to_string())
