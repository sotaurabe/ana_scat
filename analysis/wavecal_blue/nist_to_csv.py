"""NIST ASD（lines1.pl, CSV 出力, 空気中波長）の Ar I / Ar II / Ne I / Hg I を、wavecal_atlas の線リストと同じ形にする。
    python -I nist_to_csv.py nist_raw  →  script/anapy_commands/data/nist_ArI_ArII_NeI_HgI_3600_5800.csv
出典: NIST Atomic Spectra Database（Kramida et al. 2023, ver. 5.11）, 2026-12-03 に取得。rel_int は強度の数字部分（記号 h, l, * などは raw に残す）"""
import os, re, sys
import pandas as pd
src = sys.argv[1]; rows = []
for f, el in [('ArI.csv', 'Ar I'), ('ArII.csv', 'Ar II'), ('NeI.csv', 'Ne I'), ('HgI.csv', 'Hg I')]:
    t = pd.read_csv(os.path.join(src, f), dtype=str)
    clean = lambda s: re.sub(r'[="]', '', s) if isinstance(s, str) else ''
    for _, r in t.iterrows():
        o, c, i = clean(r['obs_wl_air(A)']), clean(r['ritz_wl_air(A)']), clean(r['intens'])
        m = re.match(r'\d+', i)
        rows.append(dict(element=el, obs_wl_air_A=pd.to_numeric(o, errors='coerce'), ritz_wl_air_A=pd.to_numeric(c, errors='coerce'),
                         rel_int=int(m.group()) if m else None, int_raw=i))
d = pd.DataFrame(rows).dropna(subset=['obs_wl_air_A', 'ritz_wl_air_A'], how='all')
out = '/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/data/nist_ArI_ArII_NeI_HgI_3600_5800.csv'
d.sort_values(['element', 'obs_wl_air_A']).to_csv(out, index=False)
print(d.groupby('element').agg(n=('rel_int', 'size'), with_int=('rel_int', 'count')))
for el in ['Ar I', 'Ar II', 'Ne I', 'Hg I']:
    s = d[d.element == el].dropna(subset=['rel_int']).nlargest(12, 'rel_int')
    print(el, ', '.join(f"{w:.2f}({i})" for w, i in zip(s.obs_wl_air_A.fillna(s.ritz_wl_air_A), s.int_raw)))
