#mkspec.py

#ver 1 2021/02/22 murata
# ex)
#ver 2.0 2021/05/23 H. Kawai
#        Add making figures pert at making and fitting 1dimention(pix vs ads.sum) data

#ver 4.0 2022/06/14 S. Urabe 
#			波長較正の方法をかえた

#ver 5.0 2022/09/22 E. Goto 
#			波長較正に追記。1次フィット、Hα 付近のcomparison輝線を使用、太陽系重心補正。

#ver 6.0 2026/12/02 S. Urabe
#			波長較正（wave）を比較光全体の同時フィット（anapy_commands/wavecal_atlas.py）に置き換え。
#			NIST の Ne I / Ar I 全線・線の形（箱型⊗ガウシアン、画素積分）・各線の強度を同時に決めるので、
#			近接線（6383/6402/6416 など）のブレンドやピントずれ（線幅の変化）で中心が引っ張られない。
#			夜ごとの品質確認を wavecal_qc.csv に書く。
#ver 6.1 2026/12/03 S. Urabe
#			太陽系重心補正を定義通りに（露光中央、λ(1 + v/c)）。引いたスカイを *_1dim_sky.csv に残す。
#			大気吸収線による天体フレームの波長補正（telluric_corr.py, wave(..., telluric=) と telluric_finalize）。

import os
import astropy.io.fits as ft
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.modeling import models
# (未使用のため削除 2026/12/03) from specutils import Spectrum1D
# (未使用のため削除 2026/12/03) from specutils.fitting import fit_lines
from scipy import interpolate
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from decimal import Decimal, ROUND_HALF_UP
from astropy.coordinates import SkyCoord, EarthLocation, AltAz
from anapy_commands import wavecal_atlas
from anapy_commands import telluric_corr

_WAVECAL_PREV = {}

# ---- 太陽系重心補正（2026/12/03 Urabe）----
from astropy.time import Time
_C_KMS = 299792.458
# SCAT の位置（旧コードと同じ値）
_SCAT_LOCATION = EarthLocation.from_geodetic(lon=139.74888 * u.deg, lat=35.70839 * u.deg, height=30 * u.m)  # (2026/12/12 S.Urabe) 経度の誤記 130.74844 を直した（研究室版 mkspec_v7 と同じ）
_COORD_CACHE = {}


def _star_coord(Star_name):
	"""天体座標（ICRS）。SkyCoord.from_name はネット問い合わせなので 1 天体 1 回だけ。"""
	if Star_name not in _COORD_CACHE:
		_COORD_CACHE[Star_name] = SkyCoord.from_name(Star_name)
	return _COORD_CACHE[Star_name]


def _mid_exposure_time(name_1dim, date_time):
	"""露光中央の時刻（UTC）。露光時間は df_info.csv の 'EXP-Time(sec)' から取る。"""
	t0 = Time(str(date_time).replace('/', '-'), scale='utc')
	exp = 0.0
	try:
		df_info = pd.read_csv('df_info.csv', index_col=0)
		row = df_info[df_info['Name_1dim'] == name_1dim]
		if len(row):
			exp = float(row['EXP-Time(sec)'].iloc[0])
	except Exception:
		pass
	return t0 + exp / 2.0 * u.s


def _barycentric_vcorr(Star_name, t_mid):
	"""v_corr [km/s]: 観測した視線速度に足すと太陽系重心系の視線速度になる量（astropy の定義）。"""
	c = _star_coord(Star_name)
	return float(c.radial_velocity_correction(kind='barycentric', obstime=t_mid,
	                                          location=_SCAT_LOCATION).to(u.km / u.s).value)


def _log_barycorr(name_1dim, Star_name, t_mid, v_corr):
	row = pd.DataFrame([dict(Name_1dim=name_1dim, Star_name=Star_name, t_mid_utc=t_mid.isot,
	                         jd_mid=t_mid.jd, v_corr_kms=v_corr,
	                         dlam_ha_A=6562.8 * v_corr / _C_KMS)])
	row.to_csv('barycorr.csv', mode='a', header=not os.path.exists('barycorr.csv'), index=False)
   # 同じ夜の前のフレームの解（初期値に使って速くする）



#全体をトリミング
def trim(first_name,name_trim,x_str,x_end,y_str,y_end):
	fit_input = ft.open(first_name)
	df_fullsize = pd.DataFrame(fit_input[0].data)#fitをdf化
    #dfをトリミング
	df_trimed = df_fullsize.iloc[y_str : y_end , x_str : x_end]
    #csvで出力
	df_trimed.to_csv(name_trim) 

#ダーク、comp、flat、標準星の平均化File作成
def medn(ary_in_medn,name_median):
	df_list = [] #DataFrameのlist
	keys_list = []#何枚目かを表すlist
	for i, name_trim in enumerate(ary_in_medn):
		df_fit_i = pd.read_csv(name_trim, index_col=0)#trimしたデータ(csv)をdf化。0列目をindexにする(=ypixel)
		df_list.append(df_fit_i)
		keys_list.append(i)
    
	df_fit_concat = pd.concat(df_list, keys=keys_list)#枚数分のDataFrameを結合
	df_median_output = df_fit_concat.groupby(level=1).median()#DataFrameを区切ってから、各pixelで中央値をとる
    #csvで出力
	df_median_output.to_csv(name_median)

#comp, flat, 標準星, 目的星をdark引き
def dsub(input,name_dark,input_dark):
	df_input = pd.read_csv(input, index_col=0)
	df_input_dark = pd.read_csv(input_dark, index_col=0)#dark
	#引き算
	df_output = df_input.astype('int64') - df_input_dark.astype('int64') #整数どうしの引き算にしないとマイナスの答えがうまく返ってこない
	#csvで出力
	df_output.to_csv(name_dark)

#標準星, 目的星, compをflat割り
def fdiv(input_source,name_flat,input_flat):
	#flat準備
	df_flat = pd.read_csv(input_flat, index_col=0)#dark引きしたデータ(csv)をdf化。0列目はをindexにする(=ypixel)
	#flatを規格化
	mean = df_flat.mean().mean()
	df_flat_normalized = df_flat / mean#flat全体を平均値で割る
	#source準備
	df_source = pd.read_csv(input_source, index_col=0)#dark引きしたデータ(csv)をdf化。
    #source/flat
	df_output_f = df_source / df_flat_normalized
    #csvで出力
	df_output_f.to_csv(name_flat)

#星を1次元化+対応compを1次元化
def onedim(onedim_input,rx_index,comp_input,name_1dim,name_1dim_comp):
	#source準備
	#星を1次元化+対応compを1次元化
	print(name_1dim) #TEST
	#def onedim(onedim_input,rx_index,comp_input,name_1dim,name_1dim_comp):
	out_1loop=name_1dim.replace('.csv', '_LF1loop.png')
	out_2loop=name_1dim.replace('.csv', '_LF2loop.png')
	out_3check=name_1dim.replace('.csv', '_LF3check.png')

	#source準備
	df_1dim_input = pd.read_csv(onedim_input, index_col=0,dtype={0: int})#一次処理後のデータ(csv)をdf化。0列目をindexにする(=ypixel)
	#df_1dim_input.columns=rx_index#columnをint型にするために再設定 TEST 必要か後で再確認
	#max_countのあるindexを抜き出す
	sr_ymax_index = df_1dim_input.idxmax()
	sr_ymax_index.index = sr_ymax_index.index.astype('int')

	def func(x, a, b):
	    return a*x+b #a=inclination, b=normalization

	#fittingして統計悪いデータを除く処理をdef化
	def lnrfit(step, sr, out_png):
	    sr_step = sr[::step]
	    x = sr_step.index.values
	    y = sr_step.values#max-countのあるypixel
	    #最適化するy=f(x)の係数の初期値
	    p_init = np.array([0, np.average(y)])
	    popt, pcov = curve_fit(func, x, y, p0= p_init)
	    #5sigma以上を除いたSeriesを作成
	    x = sr.index.values
	    y = sr.values#max-countのあるypixel
	    y1=func(x, *popt)

	    plt.figure()
	    plt.scatter(x,y, color='k')
	    xfit=[x[0],x[-1]]
	    yfit=[func(x[0], *popt), func(x[-1], *popt)]
	    plt.plot(xfit, yfit, color='r', label='Estimated curve')
	    plt.title(str(popt))
	    plt.legend()
	    plt.xlabel('Horizontal pix')
	    plt.ylabel('Vertical pix')
	    plt.savefig(out_png)
	    plt.close()
	    
	    #redChi2の値で星が写っているか判断のためのredChi2の計算
	    sig = (sum( (y-y1)**2 )/len(x))**0.5
	    ary_chi_i=[]
	    for obs, ex in zip(y, y1): #カイ自乗検定の処理
	        dif=obs-ex
	        chi_i=(dif**2)/ex
	        ary_chi_i.append(chi_i)
	    chi=np.array(ary_chi_i).sum()
	    dof=len(y)-2
	    redchi=chi/dof

	    sr_out = sr.copy()
	    for yi,y1i, id in zip(sr, y1, sr.index):
	        #if yi<=y1i-3*sig or y1i+3*sig<=yi:
	        if yi<=y1i-2*sig or y1i+2*sig<=yi:  #20181127の標準星でエラー吐くので10 -> 100 @2021/11/23 H.Kawai
	            sr_out = sr_out.drop(id)
	    return sr_out, redchi, popt

	#plot,fitting1回目
	step = 100 #刻み設定
	sr_1loop, redchi, popt1=lnrfit(step, sr_ymax_index.loc[1000:2000], out_1loop)
	#df_infoに結果を書き込み
	df_info = pd.read_csv('df_info.csv', index_col=0)
	df_info.loc[df_info['Name_flat']==onedim_input,'redchi2_1dim'] = redchi
	if redchi > 100: #20181127の標準星でエラー吐くので10 -> 100 @2021/11/23 H.Kawai
	    df_info.loc[df_info['Name_flat'] == onedim_input, 'Name_1dim':] = np.nan
	    df_info.to_csv('df_info.csv')
	    return
	df_info.to_csv('df_info.csv')
	#plot,fitting2回目
	step = 1 #刻み設定
	sr_2loop, redchi, popt2=lnrfit(step, sr_1loop, out_2loop)

	#確認の作図
	sr_step = sr_ymax_index
	x = sr_step.index.values.astype(float)
	y = sr_step.values#max-countのあるypixel
	plt.figure()
	plt.scatter(x,y.astype(float), color='k')
	xfit=[x[0],x[-1]]
	yfit=[func(x[0], *popt2), func(x[-1], *popt2)]
	plt.plot(xfit, yfit, color='r', label='Estimated curve')
	plt.title(str(popt2))
	plt.legend()
	plt.xlabel('Horizontal pix')
	plt.ylabel('Vertical pix')
	plt.savefig(out_3check)
	plt.close()

	def rndoff(val, ndcml):
	    val_dcml=Decimal(str(val)).quantize(Decimal(ndcml), rounding=ROUND_HALF_UP)
	    return int(val_dcml)
	ar_ypeaks=func(x, popt2[0], popt2[1])
	sr_ypeaks=pd.Series()
	for y, id in zip(ar_ypeaks, x.astype(int)):
	    y2=rndoff(y, 0)
	    sr_ypeaks.at[id]=y2

	#星を一次元化(本番)
	n = 3 #sourceの係数
	step = 500#gaussfitの刻み
	nsig_src=5
	nsig_sky=7
	sr_source = pd.Series()
	x=sr_ypeaks.index.values
	y2=sr_ypeaks.values
	#y2=func(x, *popt2).astype(int)
	# gaussian function
	def GCF(x, A, mu, sigma, cont):
	    return A * np.exp( - (x - mu)**2 / (2 * sigma**2))+cont
	def plGF(x, yi, ymo, out):
	    plt.figure()
	    plt.scatter(x.astype(float), yi, color='k')
	    plt.plot(xfit, yfit, label="Estimated curve", color="r")
	    lab_src='Source ('+str(nsig_src)+'sigma)'
	    lab_sky='Sky ('+str(nsig_sky)+'~'+str(nsig_src)+'sigma)'
	    plt.axvline(xl_src, ls = "--", color = "b", label=lab_src)
	    plt.axvline(xh_src, ls = "--", color = "b")
	    plt.axvline(xl_sky1, ls = "--", color = "brown", label=lab_sky)
	    plt.axvline(xh_sky1, ls = "--", color = "brown")
	    plt.axvline(xl_sky2, ls = "--", color = "brown")
	    plt.axvline(xh_sky2, ls = "--", color = "brown")
	    ttl=out+': 1sigma='+str(round(s, 2))
	    plt.title(ttl)
	    plt.xlabel('Vertical axis of fits [pix]')
	    plt.ylabel('ADU')
	    plt.xlim(xl, xh)
	    plt.legend()
	    plt.savefig(out)
	    #plt.show()
	    plt.close()
	def rndoff(val, ndcml):
	    val_dcml=Decimal(str(val)).quantize(Decimal(ndcml), rounding=ROUND_HALF_UP)
	    return int(val_dcml)
	def ypixsum_src(sr, src, sky1, sky2, k):
	    src_lst=sr.loc[src[0]:src[-1]].values
	    src_sum=np.sum(src_lst)
	    sky1_lst=sr.loc[sky1[0]:sky1[-1]].values.tolist()
	    sky2_lst=sr.loc[sky2[0]:sky2[-1]].values.tolist()
	    sky_lst=sky1_lst+sky2_lst
	    sky_val=np.median(sky_lst)*len(sky_lst)
	    cts=src_sum-sky_val*k
	    return cts
	def ypixsum_sky(sr, src):
	    src_lst=sr.loc[src[0]:src[-1]].values
	    src_sum=np.sum(src_lst)
	    cts=src_sum
	    return cts

	sr_1dim_obj=pd.Series()
	sr_1dim_cmp=pd.Series()
	sky_rows=[]
	df_cmp = pd.read_csv(comp_input, index_col=0,dtype={0: int})
	#CHECK=[name_1dim] #TEST
	#水平方向へSTEPpixごとに、pix(垂直方向)をガウスfitしてSource, Skyを決定&図も出力

	#for i, xp, id in zip(range(len(df_1dim_input.columns)), y2, df_1dim_input.columns.values.astype(int)):
	i=int(step/2)
	xp=y2[i]
	id=df_1dim_input.columns.values.astype(int)[i]
	sr=df_1dim_input.iloc[:,i]
	sr_cmp=df_cmp.iloc[:,i]
	if i%step==int(step/2):
	    x=sr.index.values
	    y=sr.values
	    yp=sr[xp]
	    yave=np.median(y)
	    p_init = np.array([yp-yave, xp, 10, yave])
	    #Fittingできない荒いデータを分けておく分ける条件
	    ysig=np.std(sr.loc[xp-200:xp-100].values)
	    if yp>yave+1*ysig:
	        #print(p_init)#TEST
	        popt, pcov = curve_fit(GCF, x, y, p0= p_init)
	        res='Yes'
	    else:
	        popt=p_init
	        popt[2]=5
	        res='No'
	    s=abs(popt[2])
	    xp=popt[1]
	    if s<5:
	        s=5 #Alpy600用(IRAFで使ってた値の半分を下限として設置)
	    xl=rndoff(xp-(2*nsig_src+nsig_sky)*s, 0)
	    xh=rndoff(xp+(2*nsig_src+nsig_sky)*s, 0)
	    xfit=np.arange(xl, xh, 0.1)
	    yfit=GCF(xfit, *popt)
	    xl_src=rndoff(xp-nsig_src*s, 0)
	    xh_src=rndoff(xp+nsig_src*s, 0)
	    xl_sky1=rndoff(xp-(nsig_sky+nsig_src)*s, 0)
	    xh_sky1=rndoff(xp-(nsig_sky)*s, 0)
	    xl_sky2=rndoff(xp+(nsig_sky)*s, 0)
	    xh_sky2=rndoff(xp+(nsig_sky+nsig_src)*s, 0)
	    output_fig=name_1dim.replace('.csv', '_GF_xpix'+str(id)+'.png')
	    plGF(x, y, yfit, output_fig)

	for i, xp, id in zip(range(len(df_1dim_input.columns)), y2, df_1dim_input.columns.values.astype(int)):
	    sr=df_1dim_input.iloc[:,i]
	    sr_cmp=df_cmp.iloc[:,i]
	    if i%step==0 and i!=0:
	        x=sr.index.values
	        y=sr.values
	        yp=sr[xp]
	        yave=np.median(y)
	        p_init = np.array([yp-yave, xp, 10, yave])
	        #Fittingできない荒いデータを分けておく分ける条件
	        ysig=np.std(sr.loc[xp-200:xp-100].values)
	        if yp>yave+1*ysig:
	            popt, pcov = curve_fit(GCF, x, y, p0= p_init)
	            res='Yes'
	        else:
	            popt=p_init
	            popt[2]=5
	            res='No'
	        s=abs(popt[2])
	        xp=popt[1]
	        if s<5:
	            s=5 #Alpy600用(IRAFで使ってた値の半分を下限として設置)
	        xl=rndoff(xp-(2*nsig_src+nsig_sky)*s, 0)
	        xh=rndoff(xp+(2*nsig_src+nsig_sky)*s, 0)
	        xfit=np.arange(xl, xh, 0.1)
	        yfit=GCF(xfit, *popt)
	        xl_src=rndoff(xp-nsig_src*s, 0)
	        xh_src=rndoff(xp+nsig_src*s, 0)
	        xl_sky1=rndoff(xp-(nsig_sky+nsig_src)*s, 0)
	        xh_sky1=rndoff(xp-(nsig_sky)*s, 0)
	        xl_sky2=rndoff(xp+(nsig_sky)*s, 0)
	        xh_sky2=rndoff(xp+(nsig_sky+nsig_src)*s, 0)
	        output_fig=name_1dim.replace('.csv', '_GF_xpix'+str(id)+'.png')
	        plGF(x, y, yfit, output_fig)
	        #CHECK.append(res)
	    if i==1500:
	        df_info = pd.read_csv('df_info.csv', index_col=0)
	        df_info.loc[df_info['Name_flat']==onedim_input,'1dim_sig@1500pix'] = abs(popt[2])
	        df_info.to_csv('df_info.csv')

	    ids_src=list(range(xl_src, xh_src+1, 1))
	    ids_sky1=list(range(xl_sky1, xh_sky1+1, 1))
	    ids_sky2=list(range(xl_sky2, xh_sky2+1, 1))
	    k_skytosrc=len(ids_src) / (len(ids_sky1)+len(ids_sky2))
	    cts_obj=ypixsum_src(sr, ids_src, ids_sky1, ids_sky2, k_skytosrc)
	    cts_cmp=ypixsum_sky(sr_cmp, ids_src)
	    sr_1dim_obj.at[id]=cts_obj
	    sr_1dim_cmp.at[id]=cts_cmp
	    # (2026/12/03 Urabe) 引いているスカイを捨てずに残す（空の輝線で波長を確かめるため）
	    sky_vals=np.r_[sr.loc[ids_sky1[0]:ids_sky1[-1]].values, sr.loc[ids_sky2[0]:ids_sky2[-1]].values].astype(float)
	    sky_rows.append(dict(pix=id, Sky_median=np.median(sky_vals)*len(ids_src), Sky_mean=np.mean(sky_vals)*len(ids_src),
	                         Raw=float(np.sum(sr.loc[ids_src[0]:ids_src[-1]].values)), n_src=len(ids_src), n_sky=len(sky_vals),
	                         row_src=float(xp), row_sky1=0.5*(ids_sky1[0]+ids_sky1[-1]), row_sky2=0.5*(ids_sky2[0]+ids_sky2[-1])))
	    
	#print(CHECK)#TEST
	#csvで出力
	df_source = pd.DataFrame(sr_1dim_obj, columns=['Counts'])
	df_source.to_csv(name_1dim)
	# スカイ（Sky_median が実際に引いた量。Sky_mean は平均。Raw はスカイを引く前の星の窓の和。すべて星の窓の行数に換算）
	pd.DataFrame(sky_rows).set_index('pix').to_csv(name_1dim.replace('.csv', '_sky.csv'))

	df_mean=pd.DataFrame(sr_1dim_cmp, columns=['Counts'])
	df_mean.to_csv(name_1dim_comp)

	#print('OK: ',name_1dim) #TEST

#星を波長校正
def wave(name_1dim, name_1dim_comp, date_time, name_wave, Star_name, telluric='off'):
	"""波長較正。telluric: 大気吸収線による補正（'night' / 'frame' / 'off'。telluric_corr.py 参照）。
	'night' のときはこの関数ではファイルを書かず、戻り値を telluric_finalize() に渡すと夜で共通の補正を掛けて書く。
	戻り値: dict（観測者の系の波長・カウント・v_corr・大気吸収線の測定）"""
	print(name_wave) #TEST
	#comp準備（pandas 2 では squeeze=True が無いので 1 列目を Series にする）
	sr_mean = pd.read_csv(name_1dim_comp, index_col=0, dtype={0: int}).iloc[:, 0]

	# == (2026/12/02 Urabe) ====================
	# 比較光全体を同時フィットして波長解を求める（v5 の Step 1: 8 本 3 次式 → Step 2: Hα 付近 7 本 1 次式 を置き換え）
	try:
		# (2026/12/03) 前のフレームの解を初期値に引き継がない。引き継ぐと非負最小二乗の制約の状態まで持ち越され、
		# 本来の解（残差 0.7%）より悪い解（1.5%）に留まるフレームがあった（Hα で 0.05 Å, 大気吸収線の δ で 0.2 Å の違い）。
		# 結果が処理の順番によらないように、毎回同じ初期解から当てる。
		sol = wavecal_atlas.fit_comp(sr_mean, prev=None, return_model=True)
	except Exception as e:
		_WAVECAL_PREV.pop('sol', None)
		raise RuntimeError(f'wavecal_atlas failed for {name_1dim_comp}: {e}') from e
	_WAVECAL_PREV['sol'] = sol
	qc = sol['qc']
	flags = wavecal_atlas.qc_flags(qc)
	if flags:
		print('  [wavecal QC] ' + name_1dim_comp + ': ' + ' / '.join(flags))
	qc_row = pd.DataFrame([dict(Name_1dim_comp=name_1dim_comp, **{k: qc[k] for k in
	                            ['fwhm_A_ha', 'disp_A_ha', 'pix_ha', 'dlam_vs_init_ha', 'rel_resid', 'chi2_red',
	                             'n_anchor', 'n_anchor_ha', 'nfev', 'success']}, flags=' / '.join(flags))])
	qc_row.to_csv('wavecal_qc.csv', mode='a', header=not os.path.exists('wavecal_qc.csv'), index=False)

	#作図: Hα 付近の comp とモデル
	try:
		s_plot = sol
		lam_p = s_plot['pix2lam'](s_plot['x']); mp = (lam_p > 6250) & (lam_p < 6800)
		fig = plt.figure(figsize=(10.0, 4.5))
		plt.plot(lam_p[mp], s_plot['data'][mp], 'k.', ms=3, label='comp')
		plt.plot(lam_p[mp], s_plot['model'][mp], 'r-', lw=1, label='model')
		plt.plot(lam_p[mp], (s_plot['data'] - s_plot['model'])[mp], 'g-', lw=0.8, label='residual')
		plt.axvline(6562.8, color='k', ls=':', lw=0.8)
		plt.xlabel('Wavelength [angstrom]'); plt.ylabel('Counts')
		plt.title('FWHM(Ha) = %.1f A, QC: %s' % (qc['fwhm_A_ha'], 'OK' if not flags else 'CHECK'), fontsize=9)
		plt.legend(fontsize=8)
		fig.savefig(name_1dim_comp.replace('.csv', '_fit.png'))
		plt.close()
	except Exception:
		plt.close('all')

	#波長解の 3 次近似の係数を df_info に残す（v5 と同じ列。新しい解そのものは pix2lam）
	pp = sr_mean.index.values.astype(float)
	arr_wavefit = np.polyfit(pp, sol['pix2lam'](pp), 3)
	df_info = pd.read_csv('df_info.csv', index_col=0)
	for col, v in zip(['Func_a', 'Func_b', 'Func_c', 'Func_d'], arr_wavefit):
		df_info.loc[df_info['Name_1dim']==name_1dim, col] = v
	df_info.to_csv('df_info.csv')

	#目的星の横軸変換
	sr_source = pd.read_csv(name_1dim, index_col=0, dtype={0: int}).iloc[:, 0]
	src_x_ang = sol['pix2lam'](sr_source.index.values.astype(float))
	sr_calib = pd.Series(sr_source.values, index=src_x_ang)#波長同定後のSeries(indexがwavelength、値はcount)
# =======================================


# == (2026/12/03 Urabe) 太陽系重心補正を定義通りに ====================
	# 旧コード（2022/09/22 Goto）: PyAstronomy.helcorr の補正速度を Hα の値で Å に直して「引いて」いた。
	#   ・符号が逆（v_corr は観測速度に「足す」量）
	#   ・全波長で Hα の Å 値を一律に引いていた（本来は波長に比例）
	#   ・露光開始時刻で計算していた（本来は露光中央）
	# 定義（astropy SkyCoord.radial_velocity_correction, kind='barycentric'）:
	#   v_bary = v_obs + v_corr （+ v_obs v_corr / c）
	#   → 波長では λ_bary = λ_obs (1 + v_corr / c) をスペクトル全体に掛ける
	t_mid = _mid_exposure_time(name_1dim, date_time)
	v_corr = _barycentric_vcorr(Star_name, t_mid)   # km/s
	_log_barycorr(name_1dim, Star_name, t_mid, v_corr)
# =======================================

# == (2026/12/03 Urabe) 大気吸収線（O2 B, H2O 7200, O2 A）による天体フレームの波長補正 ====================
	# comp と星の光で波長の目盛りがずれる（夜ごとに Hα で 1〜2.4 Å）のを、星の光の中の大気吸収線で測って直す。
	# 補正は観測者の系の波長に掛け、そのあと太陽系重心補正を掛ける。
	row = dict(Name_wave=name_wave, Name_1dim=name_1dim, Star_name=Star_name, t_mid_utc=t_mid.isot, v_corr_kms=v_corr)
	if telluric in ('night', 'night_split', 'night_A', 'frame', 'trend'):
		try:
			row.update(telluric_corr.measure_frame(sol, sr_source))
		except Exception as e:
			print('  [telluric] measure failed: ' + str(e))
	res = dict(name_wave=name_wave, lam_obs=src_x_ang, counts=sr_source.values, v_corr=v_corr, row=row)
	if telluric in ('night', 'night_split', 'night_A', 'trend'):
		return res                                            # 夜の全フレームを測ってから telluric_finalize() で書く
	lam = src_x_ang
	if telluric == 'frame' and row.get('n_band', 0) >= 2 and np.isfinite(row.get('delta_ha_frame_A', np.nan)):
		lam = telluric_corr.apply(lam, row['delta_ha_frame_A'], row['slope_frame_A_per_1000A'] / 1000.0)
		row.update(applied='frame', delta_ha_applied_A=row['delta_ha_frame_A'], slope_applied_A_per_1000A=row['slope_frame_A_per_1000A'])
	else:
		row.update(applied='none', delta_ha_applied_A=0.0, slope_applied_A_per_1000A=0.0)
	_write_wave(name_wave, lam, sr_source.values, v_corr)
	return res
# =======================================


def _write_wave(name_wave, lam_obs, counts, v_corr):
	"""観測者の系の波長に太陽系重心補正 λ_bary = λ (1 + v_corr/c) を掛けて、3700〜7500 Å を書く。"""
	sr_calib = pd.Series(np.asarray(counts), index=np.asarray(lam_obs) * (1.0 + v_corr / _C_KMS))
	sr_calib = sr_calib.loc[3700:7500]
	#csvで出力
	df_calib=pd.DataFrame(sr_calib, columns=['Counts'])
	df_calib.to_csv(name_wave)


def telluric_finalize(results, telluric='night'):
	"""Phase 7 の全フレームの wave() の戻り値から、大気吸収線の記録を書き、'night' なら補正してスペクトルを書く。
	夜で共通の補正は天体ごとに求める（天体によって望遠鏡の向き・スリット上の位置が違うため）。
	'night_split'（既定）は赤い側に 'night' と同じ直線、青い側（≤ 5650 Å）に直線の Hα での値を一定で掛ける。
	'night_A' は O2 A の夜の中央値だけを傾きなしで掛ける。
	'adaptive'（ver 8.4）は天体ごとに、星の明るさと 1 枚ごとの揺れに合わせて測り方と均し方を選ぶ（telluric_corr.adaptive_solution）。
	  telluric_frames.csv … フレームごとの帯の δ と、実際に掛けた補正
	  telluric_night.csv  … 天体ごとの夜の δ(λ) = δ₀ + δ₁(λ − Hα) と誤差（夜で共通 / フレームごと）"""
	if not results:
		return
	frames = pd.DataFrame([r['row'] for r in results])
	nights = []
	trend = None
	if telluric in ('night', 'night_split', 'night_A', 'frame', 'trend', 'adaptive') and 'delta_ha_frame_A' in frames:
		trend = pd.DataFrame(index=frames.index, columns=['delta0_A', 'delta1_A_per_1000A', 'err_stat_A'], dtype=float)
		for star, g in frames.groupby('Star_name'):
			ns = telluric_corr.night_solution(g)
			ns['Star_name'] = star
			if len(g) >= 5:                                   # 夜の中の時間変化（記録用。'trend' のときは補正にも使う）
				tr, info = telluric_corr.trend_solution(g)
				trend.loc[g.index] = tr.values
				ns.update(info)
			nights.append(ns)
	nights = pd.DataFrame(nights)
	if trend is not None:
		frames['delta_ha_trend_A'] = trend['delta0_A']; frames['slope_trend_A_per_1000A'] = trend['delta1_A_per_1000A']
	adapt = None
	if telluric == 'adaptive':
		adapt = pd.DataFrame(index=frames.index, columns=['adaptive_branch', 'delta0_A', 'delta1_A_per_1000A', 'err_A', 'n_in_window'], dtype=object)
		info_by_star = {}
		for star, g in frames.groupby('Star_name'):
			order = list(pd.to_datetime(g['t_mid_utc']).sort_values().index)        # 時刻順
			a, info = telluric_corr.adaptive_solution([results[i] for i in order])
			a.index = order
			adapt.loc[order] = a.values
			info_by_star[star] = info
		frames['adaptive_branch'] = adapt['adaptive_branch']; frames['adaptive_err_A'] = adapt['err_A'].astype(float)
		frames['adaptive_n_in_window'] = adapt['n_in_window']
		recs = nights.to_dict('records')
		for ns in recs:
			ns.update(info_by_star.get(ns['Star_name'], {}))
		nights = pd.DataFrame(recs)
	if telluric in ('night', 'night_split', 'night_A', 'trend', 'adaptive'):
		sol_by_star = {r['Star_name']: r for r in nights.to_dict('records')} if len(nights) else {}
		for r, (i, fr) in zip(results, frames.iterrows()):
			ns = sol_by_star.get(fr['Star_name'])
			lam = r['lam_obs']
			if telluric == 'night_split':
				# 赤い側は 'night' と同じ直線、青い側は直線の Hα での値 δ₀ を一定で（telluric_corr.py の 'night_split' の説明を参照）
				if ns is not None and np.isfinite(ns['delta0_A']):
					d0, d1, how = ns['delta0_A'], ns['delta1_A_per_1000A'], 'night_split'
				else:
					d0, d1, how = 0.0, 0.0, 'none'
			elif telluric == 'night_A':
				# O2 A の夜の中央値だけを傾きなしで掛ける（telluric_corr.py の 'night_A' の説明を参照）
				dA = ns.get('O2_A_median_A', np.nan) if ns is not None else np.nan
				d0, d1, how = (dA, 0.0, 'night_A') if np.isfinite(dA) else (0.0, 0.0, 'none')
			elif telluric == 'adaptive':
				# 天体ごとに選んだ方法（'window' / 'frame' / 'stack'）で決めた δ₀。傾きは夜で 1 つ。青い側は night_split と同じく δ₀ を一定で
				a = adapt.loc[i]
				if a['adaptive_branch'] in ('window', 'frame', 'stack') and np.isfinite(float(a['delta0_A'])):
					d0, d1, how = float(a['delta0_A']), float(a['delta1_A_per_1000A']), 'adaptive_' + a['adaptive_branch']
				else:
					d0, d1, how = 0.0, 0.0, 'none'
			elif telluric == 'trend' and trend is not None and np.isfinite(trend.loc[i, 'delta0_A']):
				d0, d1, how = trend.loc[i, 'delta0_A'], trend.loc[i, 'delta1_A_per_1000A'], 'trend'
			elif ns is not None and np.isfinite(ns['delta0_A']):
				d0, d1, how = ns['delta0_A'], ns['delta1_A_per_1000A'], 'night'
			else:
				d0, d1, how = 0.0, 0.0, 'none'
			d_blue = d0
			if how == 'night_split' or how.startswith('adaptive_'):
				lam = telluric_corr.apply_split(lam, d0, d1 / 1000.0, d_blue)
			elif how != 'none':
				lam = telluric_corr.apply(lam, d0, d1 / 1000.0)
				d_blue = np.nan                               # 青い側も直線（'night' / 'trend'）か一定（'night_A'）
			frames.loc[i, ['applied', 'delta_ha_applied_A', 'slope_applied_A_per_1000A', 'delta_blue_applied_A']] = [how, d0, d1, d_blue]
			_write_wave(r['name_wave'], lam, r['counts'], r['v_corr'])
	else:
		for k in ['applied', 'delta_ha_applied_A', 'slope_applied_A_per_1000A']:
			frames[k] = [r['row'].get(k) for r in results]
	frames.to_csv('telluric_frames.csv', index=False)
	if len(nights):
		nights.to_csv('telluric_night.csv', index=False)
		for ns in nights.to_dict('records'):
			print('  [telluric] %s: δ(Hα) = %+.2f ± %.2f (stat) ± %.2f (extrap) Å, slope %+.2f Å/1000Å, N=%d' % (
				ns['Star_name'], ns['delta0_A'], ns['err_night_stat_A'], ns['err_extrap_sys_A'], ns['delta1_A_per_1000A'], ns['n_frames']))
			if telluric == 'night_split':
				# 赤い側は 'night' と同じ直線、青い側は直線の Hα での値 δ₀ を一定で（telluric_corr.py の 'night_split' の説明を参照）
				if ns is not None and np.isfinite(ns['delta0_A']):
					d0, d1, how = ns['delta0_A'], ns['delta1_A_per_1000A'], 'night_split'
				else:
					d0, d1, how = 0.0, 0.0, 'none'
			elif telluric == 'adaptive':
				print('  [telluric] %s: adaptive → %s（画素の雑音 %.1f %%、%d 枚ずつ当てる、帯の揺れの相関 %.2f、1 単位の δ のばらつき %.2f Å）' % (
					ns['Star_name'], ns.get('adaptive_branch'), ns.get('adaptive_noise_pct', np.nan), ns.get('adaptive_n_stack', 0),
					ns.get('adaptive_jitter_r', np.nan), ns.get('adaptive_sigma_unit_A', np.nan)))
			elif telluric == 'night_A':
				print('  [telluric] %s: 掛けた補正 = O2 A の δ %+.2f ± %.2f Å（傾きなし）' % (
					ns['Star_name'], ns.get('O2_A_median_A', np.nan), ns.get('O2_A_median_err_A', np.nan)))



#強度校正
def spec(name_wave,name_spec,sr_sensfunc,exp_time):
	#準備
	sr_calib_ob = pd.read_csv(name_wave,index_col=0,dtype={0: float}).iloc[:, 0]  # pandas 2 対応（squeeze 廃止）#波長同定後のSeries(indexがwavelength、値はcount)
	#観測データを1sあたりにしておく
	sr_calib_ob_1s = sr_calib_ob/exp_time 
	#感度曲線と観測データのindexを合わせる
	#線形補間
	x = sr_sensfunc.index
	y = sr_sensfunc
	f_interp_linear = interpolate.interp1d(x, y, kind='linear',fill_value='extrapolate')#fill_valueで感度曲線のデータ範囲の外側の補間が可能

	sr_sensfunc_forob = pd.Series()
	for i in sr_calib_ob_1s.index:
		add =  f_interp_linear(i)#object型?
		sr_sensfunc_forob.at[i] = add

	sr_sensfunc_forob = sr_sensfunc_forob.astype('float64')#addの型がobjectになっている？ので型を揃える
	#目的星スペクトルを出す。
	sr_spectrum = pd.Series()
	for i in sr_calib_ob_1s.index:
		fluxdens = sr_calib_ob_1s.at[i]*sr_sensfunc_forob.at[i]#観測データ×感度曲線
		sr_spectrum.at[i] = fluxdens    
	#csvで出力
	df_spectrum=pd.DataFrame(sr_spectrum, columns=['Fluxdens'])
	df_spectrum.to_csv(name_spec, header=None) #要修正

