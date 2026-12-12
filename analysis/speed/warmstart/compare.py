"""波長較正の出発点の方式（天体ごとの基準フレームの解から始める = warm）と、従来の方式（毎回 1 から解く = cold）の出力を比べる。
    python compare.py <cold の夜のディレクトリ> <warm の夜のディレクトリ> <出力 CSV>
フレームごとに、波長の差（全画素の最大と、Hα・Hβ・Hγ・Hδ での値）と、scat_archive の測定（中心速度・等価幅）の差を出す。"""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, '/Users/urabesouta/Desktop/lab/scat_archive')
from scat_archive import ingest

cold, warm, out = sys.argv[1:4]
LINES = {'Ha': 6562.8, 'Hb': 4861.33, 'Hg': 4340.47, 'Hd': 4101.74}
rows = []
fc, fw = ingest.build_frames(cold, 'cold')[1], ingest.build_frames(warm, 'warm')[1]
m = fc.merge(fw, on='frame', suffixes=('_c', '_w'))
for r in m.itertuples():
    a = pd.read_csv(os.path.join(cold, r.frame + '_wave.csv'), index_col=0)
    b = pd.read_csv(os.path.join(warm, r.frame + '_wave.csv'), index_col=0)
    la, lb = a.index.values.astype(float), b.index.values.astype(float)
    ca, cb = a.iloc[:, 0].values, b.iloc[:, 0].values
    # 両端の切り方（3700–7500 Å に入る画素）が 1 画素ずれることがあるので、同じ画素（カウントの並びが同じ）どうしで比べる
    sh = next((k for k in range(-3, 4) if np.array_equal(ca[max(k, 0):max(k, 0) + 500], cb[max(-k, 0):max(-k, 0) + 500], equal_nan=True)), None)
    if sh is None:
        print('そろわない:', r.frame, len(ca), len(cb), ca[:3], cb[:3]); continue
    n = min(len(la) - max(sh, 0), len(lb) - max(-sh, 0))
    la, lb = la[max(sh, 0):max(sh, 0) + n], lb[max(-sh, 0):max(-sh, 0) + n]
    row = dict(night=os.path.basename(cold.rstrip('/')), frame=r.frame, star=r.star_c, max_dlam_A=float(np.max(np.abs(lb - la))))
    for k, l0 in LINES.items():
        i = np.argmin(np.abs(la - l0))
        row[f'dlam_{k}_A'] = float(lb[i] - la[i])
        row[f'dvc_{k}_kms'] = getattr(r, f'{k}_vc_kms_w') - getattr(r, f'{k}_vc_kms_c')
        row[f'dew_{k}_A'] = getattr(r, f'{k}_ew_A_w') - getattr(r, f'{k}_ew_A_c')
        row[f'ew_err_{k}_A'] = getattr(r, f'{k}_ew_err_A_c')
        row[f'vc_err_{k}_kms'] = getattr(r, f'{k}_vc_err_kms_c') if hasattr(r, f'{k}_vc_err_kms_c') else np.nan
    rows.append(row)
d = pd.DataFrame(rows)
d.to_csv(out, index=False)
print(d.drop(columns=['night', 'frame', 'star']).abs().describe().loc[['mean', '50%', 'max']].T.round(5).to_string())
