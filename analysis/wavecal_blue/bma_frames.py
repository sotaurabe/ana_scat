"""O2 B − O2 A（B−A）の食い違いが、フレームごとの何と一緒に動くかを調べる。
    python bma_frames.py  →  bma_frames.csv（フレームごとの B−A と候補の量）、画面に星内の相関

候補: 星のスリット上の行（row_src, 空間方向）、高度、時刻、星像の幅（1dim_sig@1500pix）、O2 B / O2 A の当てはめ誤差。
B−A は mask_ki_<夜>.csv（v8 と同じ測り方, telluric_corr.fit_band）から取る。"""
import os
import numpy as np, pandas as pd
import sys
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
from anapy_commands import mkspec_v6
from astropy.coordinates import AltAz
from astropy.time import Time

DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
HERE = os.path.dirname(os.path.abspath(__file__))
NIGHTS = ['20231028', '20231222', '20230903']
rows = []
for night in NIGHTS:
    M = pd.read_csv(os.path.join(HERE, f'mask_ki_{night}.csv'))
    T = pd.read_csv(f'{DB}/{night}/telluric_frames.csv')
    I = pd.read_csv(f'{DB}/{night}/df_info.csv')
    M = M.merge(T[['Name_1dim', 'O2_B_depth_o2', 'O2_A_depth_o2', 'O2_B_rel_rms', 'O2_A_rel_rms']], on='Name_1dim', how='left')
    M = M.merge(I[['Name_1dim', '1dim_sig@1500pix']].rename(columns={'1dim_sig@1500pix': 'sig1500'}), on='Name_1dim', how='left')
    for r in M.itertuples():
        base = f'{DB}/{night}/' + r.Name_1dim.replace('_1dim.csv', '')
        try:
            s = pd.read_csv(base + '_1dim_sky.csv', index_col=0)
        except FileNotFoundError:
            continue
        pB, pA = 1800, 2100        # O2 B（約 6890 Å）と O2 A（約 7640 Å）付近の画素。星の軌跡は傾いているので行は画素ごとに違う
        rows.append(dict(night=night, Name_1dim=r.Name_1dim, Star_name=r.Star_name, t=r.t_mid_utc,
                         O2_B=r.O2_B, O2_A=r.O2_A, O2_B_err=r.O2_B_err, O2_A_err=r.O2_A_err,
                         row_B=s.row_src.get(pB, np.nan), row_A=s.row_src.get(pA, np.nan),
                         sig1500=r.sig1500, depth_B=r.O2_B_depth_o2, depth_A=r.O2_A_depth_o2,
                         rms_B=r.O2_B_rel_rms, rms_A=r.O2_A_rel_rms))
D = pd.DataFrame(rows)
D['BmA'] = D.O2_B - D.O2_A
alt = np.full(len(D), np.nan)
for star, g in D.groupby('Star_name'):
    try:
        c = mkspec_v6._star_coord(star)
    except Exception:
        continue
    tt = Time(g.t.values.astype(str), scale='utc')
    alt[g.index] = c.transform_to(AltAz(obstime=tt, location=mkspec_v6._SCAT_LOCATION)).alt.deg
D['alt_deg'] = alt
D['hour'] = pd.to_datetime(D.t).dt.hour + pd.to_datetime(D.t).dt.minute / 60
D.to_csv(os.path.join(HERE, 'bma_frames.csv'), index=False)

# 星内（夜×星ごとに平均を引いた）相関: 疑似反復を避けるため、星ごとの平均の差は別に見る
keys = ['row_B', 'alt_deg', 'hour', 'sig1500', 'depth_B', 'depth_A', 'O2_B_err', 'O2_A_err']
G = D.groupby(['night', 'Star_name'])
W = D[['BmA', 'O2_B', 'O2_A'] + keys] - G[['BmA', 'O2_B', 'O2_A'] + keys].transform('mean')
print('フレーム数', len(D))
print('星内の相関 r（B−A, O2_B, O2_A との）')
print(pd.DataFrame({k: [W[k].corr(W[c]) for c in ['BmA', 'O2_B', 'O2_A']] for k in keys}, index=['BmA', 'O2_B', 'O2_A']).round(2).T.to_string())
S = G.agg(n=('BmA', 'size'), BmA=('BmA', 'median'), BmA_sd=('BmA', 'std'), B_sd=('O2_B', 'std'), A_sd=('O2_A', 'std'),
          Berr=('O2_B_err', 'median'), Aerr=('O2_A_err', 'median'), row=('row_B', 'median'), alt=('alt_deg', 'median'),
          sig=('sig1500', 'median'), dB=('depth_B', 'median'), dA=('depth_A', 'median'))
print(S.round(2).to_string())
print('星ごとの中央値の間の相関（夜ごとに平均を引く）')
S2 = S - S.groupby(level=0).transform('mean')
print(S2[['row', 'alt', 'sig', 'dB', 'dA']].corrwith(S2.BmA).round(2).to_string())
