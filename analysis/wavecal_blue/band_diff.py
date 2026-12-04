"""O2 B と O2 A のずれの食い違い（B − A）が、何によって変わるかを調べる。  python band_diff.py
説明変数の候補:
  ・星の色: 1 次元スペクトルのカウント比 C(3770–3870 Å) / C(7540–7740 Å)（2 次光なら、3770–3870 Å の光が O2 A の位置に重なる）
  ・吸収の深さ（エアマスの代わり）: O2_A_depth_o2
  ・星の明るさ（S/N の代わり）: C(6600–6800 Å)
出力: band_diff.csv"""
import numpy as np, pandas as pd
DB = '/Users/urabesouta/Desktop/lab/ana_scat_v8_db'
rows = []
for n in ['20230903', '20231028', '20231222']:
    T = pd.read_csv(f'{DB}/{n}/telluric_frames.csv')
    pix, lam0, C, _ = np.load(f'stack_{n if n != "20230903" else "20231028"}.npy').T
    L = pd.read_csv(f'fitblue_{n if n != "20230903" else "20231028"}_check.csv')     # 使わない（存在確認だけ）
    for r in T.itertuples():
        s = pd.read_csv(f'{DB}/{n}/{r.Name_1dim}', index_col=0).iloc[:, 0].reindex(pix.astype(int)).values
        # 波長は夜で積み重ねた比較光の今の解（赤い側）。青い側は fit_blue の補正前なので、ここでは補正後の解を使う
        rows.append(dict(night=n, star=r.Star_name, name=r.Name_1dim, t=r.t_mid_utc, B=r.O2_B_delta_A, A=r.O2_A_delta_A, H2O=r.H2O_7200_delta_A,
                         depthA=r.O2_A_depth_o2, depthB=r.O2_B_depth_o2, s_spec=s))
    print(n, len(T))
D = pd.DataFrame(rows)
# 波長: 青い側を入れた夜の解（fit_blue.py の joined）を使う
import sys; sys.path.insert(0, '/Users/urabesouta/Desktop/lab/ana_scat_improve/script')
lam_of = {}
for n in ['20231028', '20231222']:
    sys.argv = ['x', n, '5']; ns = {}
    src = open('fit_blue.py').read()
    exec(src.split('g = lambda x, a, m, s, c0, c1')[0], ns)
    exec(src.split('def joined')[1].split('for deg in degs')[0].join(['def joined', '']), ns)
    lam_of[n] = ns['joined'](ns['sr'], 5)['pix2lam'](ns['pix'])
lam_of['20230903'] = lam_of['20231028']
def band(s, lam, a, b):
    m = (lam > a) & (lam < b); return np.nanmedian(s[m])
D['blue'] = [band(s, lam_of[n], 3770, 3870) for s, n in zip(D.s_spec, D.night)]
D['red'] = [band(s, lam_of[n], 7540, 7740) for s, n in zip(D.s_spec, D.night)]
D['mid'] = [band(s, lam_of[n], 6600, 6800) for s, n in zip(D.s_spec, D.night)]
D['color'] = D.blue / D.red
D['BmA'] = D.B - D.A
D.drop(columns='s_spec').to_csv('band_diff.csv', index=False)
g = D.groupby(['night', 'star']).agg(n=('BmA', 'size'), BmA=('BmA', 'median'), color=('color', 'median'), depthA=('depthA', 'median'), mid=('mid', 'median'))
print(g.round(3).to_string())
ok = D.dropna(subset=['BmA', 'color'])
print('frame corr(B−A, color) =', round(ok.BmA.corr(ok.color), 2), ' corr(B−A, depthA) =', round(ok.BmA.corr(ok.depthA), 2), ' corr(B−A, log mid) =', round(ok.BmA.corr(np.log10(ok.mid.clip(1))), 2))
print('star-mean corr(B−A, color) =', round(g.BmA.corr(g.color), 2), ' corr(B−A, depthA) =', round(g.BmA.corr(g.depthA), 2))
