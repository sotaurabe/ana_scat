"""anascat_v7（改善前）と anascat_v8（高速版）の出力が同じかを確かめる。

    python compare_outputs.py <v7 の夜のディレクトリ> <v8 の夜のディレクトリ> [出力 CSV]

ファイルの種類ごとに、全フレームでの最大の差（絶対値・相対値）を出す。
"""
import os, sys, glob
import numpy as np, pandas as pd

A, B = sys.argv[1], sys.argv[2]
OUT = sys.argv[3] if len(sys.argv) > 3 else None
KINDS = {'1dim': '*_1dim.csv', '1dim_comp': '*_1dim_comp.csv', '1dim_sky': '*_1dim_sky.csv', 'wave': '*_wave.csv', 'spec': '*_spec.csv'}
rows = []
for kind, pat in KINDS.items():
    fa = sorted(glob.glob(os.path.join(A, pat)))
    n, nmiss, max_abs, max_rel, idx_same = 0, 0, 0.0, 0.0, True
    for f in fa:
        g = os.path.join(B, os.path.basename(f))
        if not os.path.exists(g):
            nmiss += 1
            continue
        hdr = None if kind == 'spec' else 'infer'
        a = pd.read_csv(f, index_col=0, header=hdr); b = pd.read_csv(g, index_col=0, header=hdr)
        if a.shape != b.shape or not np.allclose(a.index.values.astype(float), b.index.values.astype(float), rtol=0, atol=1e-9):
            idx_same = False
        if a.shape != b.shape:
            continue
        va, vb = a.values.astype(float), b.values.astype(float)
        d = np.abs(va - vb)
        max_abs = max(max_abs, float(np.nanmax(d)))
        max_rel = max(max_rel, float(np.nanmax(d / np.maximum(np.abs(va), 1e-30))))
        if kind == 'wave':     # 波長の軸の差
            max_abs_lam = float(np.max(np.abs(a.index.values - b.index.values)))
            rows.append(dict(kind='wave_lambda', file=os.path.basename(f), max_abs=max_abs_lam))
        n += 1
    rows.append(dict(kind=kind, n_files=n, n_missing_in_v8=nmiss, index_same=idx_same, max_abs=max_abs, max_rel=max_rel))
df = pd.DataFrame(rows)
lam = df[df['kind'] == 'wave_lambda']
summary = df[df['kind'] != 'wave_lambda'].copy()
if len(lam):
    summary = pd.concat([summary, pd.DataFrame([dict(kind='wave_lambda_A', n_files=len(lam), max_abs=lam['max_abs'].max())])])
for f in ['telluric_night.csv']:
    if os.path.exists(os.path.join(A, f)) and os.path.exists(os.path.join(B, f)):
        a = pd.read_csv(os.path.join(A, f)).set_index('Star_name'); b = pd.read_csv(os.path.join(B, f)).set_index('Star_name')
        d = (a['delta0_A'] - b['delta0_A']).abs().max()
        summary = pd.concat([summary, pd.DataFrame([dict(kind='telluric_delta0_A', n_files=len(a), max_abs=d)])])
print(summary.to_string(index=False))
if OUT:
    summary.to_csv(OUT, index=False)
