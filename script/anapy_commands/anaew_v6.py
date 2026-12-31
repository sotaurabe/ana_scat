# File name: anaew_v3_3.py
# Author: H.Kawai
# ex) python ../anapy_commands/anaew_v4.py 'UX Ari' ha 3 20
# When you let anaew.py run, You must be in dir, which is included df_info.csv
# 
# V2.2: 2021/04/13
# V2_3: 2021/05/04 Calculating Flux by quadraturing with 3σ by fitted Gaus model
# V3_3: 2021/05/19 Change the width (, which is used for determing continuum line) to new width (, which
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import norm
from decimal import Decimal, ROUND_HALF_UP
import datetime
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz

import sys
def ana(star_name, line, sval, LR):


	# 1. 定義

	from colorama import Fore, Back, Style #出力は色付きで
	print(Fore.BLUE + 'Lets calc EW of {0} (line={1})'.format(star_name, line) + Style.RESET_ALL )
	#star_name='HR1099' #入力方法を要確認
	#line=str("ha") #入力方法を要確認
	gain=0.27 ## Gain Factor: 0.27e-/ADU
	wl_start=3710 #modelを作成する全体範囲の始まり
	wl_end=7490 #modelを作成する全体範囲の終わり
	wl_line_range=int(LR) #輝線領域として認識するの幅(偶数で)
	wl_line_start=int(wl_line_range/2)
	wl_line_end=int(wl_line_range/2 + 1)
	opt='_'+line+str(sval)+'sigsum'+'LR'+LR+'v4_5'
	output='df_anaew_'+star_name.replace(' ','')+opt+'.csv'
	output_model='df_anaew_'+star_name.replace(' ','')+opt+'_modelspec.csv'
	output_mogaus='df_anaew_'+star_name.replace(' ','')+opt+'_modelspec.png'

	# 2. input dataの指定
	# 今までは、all=all.listでFile内のを指定していた
	# これを、df使って確認に変更
	df_info_0= pd.read_csv('df_info.csv', index_col=0)
	ls=os.listdir()
	df_info = df_info_0.query(" Name_spec in @ls ")

	pd.set_option('display.max_rows', None)

	df_info_obj_sub=df_info.loc[df_info['Star_name']  == star_name]
	df_info_obj=df_info_obj_sub.loc[df_info_obj_sub['Name_1dim'].notnull()]
	df_anaew=df_info_obj[['Name_spec', 'Name_wave', 'EXP-Time(sec)', 'OBS-START_UTtime']].copy()
	nans = np.zeros([len(df_anaew)])
	nans[:] = np.nan
	df_anaew.insert(len(df_anaew.columns), 'Date_cen', nans)
	df_anaew.insert(len(df_anaew.columns), 'MJD_cen', nans)
	df_anaew.insert(len(df_anaew.columns), 'MJD_err', nans)
	df_anaew.insert(len(df_anaew.columns), 'Alt', nans)
	df_anaew.insert(len(df_anaew.columns), 'Status', nans)
	df_anaew.insert(len(df_anaew.columns), 'EW', nans)
	df_anaew.insert(len(df_anaew.columns), 'EW_err', nans)
	df_anaew.insert(len(df_anaew.columns), 'Flux', nans)
	df_anaew.insert(len(df_anaew.columns), 'Flux_err', nans)
	df_anaew.insert(len(df_anaew.columns), 'Cont', nans)
	df_anaew.insert(len(df_anaew.columns), 'Cont_err', nans)
	df_anaew.insert(len(df_anaew.columns), 'Wavelength_peak', nans)
	df_anaew.insert(len(df_anaew.columns), 'redChi2', nans)
	df_anaew.insert(len(df_anaew.columns), 'Model_include', nans)
	df_anaew.insert(len(df_anaew.columns), 'Name_1ang', [s.replace('spec', '1ang'+line) for s in df_anaew['Name_spec'].values] )
	df_anaew.insert(len(df_anaew.columns), 'GausF_ects_p1', nans)
	df_anaew.insert(len(df_anaew.columns), 'GausF_ects_p2', nans)
	df_anaew.insert(len(df_anaew.columns), 'GausF_ects_p3', nans)
	df_anaew.insert(len(df_anaew.columns), 'GausF_fd_p1', nans)
	df_anaew.insert(len(df_anaew.columns), 'GausF_fd_p2', nans)
	df_anaew.insert(len(df_anaew.columns), 'GausF_fd_p3', nans)

	# どのLine周りを解析するか
	if line == str("ha") :
	    line_wl=int(6563)
	elif line == str("hb") :
	    line_wl=int(4861)
	elif line == str("hc") :
	    line_wl=int(4340)
	elif line == str("hd") :
	    line_wl=int(4101)
	else:
	    print("---- linex err ! please Run 'anaew.sh ha 2>&1 | tee log.txt' ----")
	    sys.exit()

	#3. 高度と時刻の計算
	#まず、Date_cenの計算


	print('*** Ana1. Calc of Altitude and OBS_time')
	print('Try to download cord of {0}'.format(star_name))
	radec = SkyCoord.from_name(star_name)
	print('RaDec cord of {0} is {1}, {2}'.format(star_name, radec.ra.deg, radec.dec.deg))
	print('Caution: anaew.py has 2 Warning and 2 pandas_warning only at first loop')
	CAT = EarthLocation(lat=35.70839*u.deg, lon=139.74888*u.deg, height=25*u.m)  # (2026/12/12 S.Urabe) 経度の誤記 130.74844 を直した（研究室版 anaew_v7 と同じ）
	ary_date_cen=[]
	ary_mjd_cen=[]
	ary_alt=[]
	mjd_from=datetime.datetime.strptime("1858/11/17 00:00:00", '%Y/%m/%d %H:%M:%S') #NASA/xTimeで算出
	for datetime_start, expt in zip(df_anaew['OBS-START_UTtime'], df_anaew['EXP-Time(sec)']):
	    #date_cenの処理
	    dt_start=datetime.datetime.strptime(datetime_start, '%Y/%m/%d %H:%M:%S')
	    dt_cen=dt_start+datetime.timedelta(seconds=expt/2)
	    datetime_cen=dt_cen.strftime('%Y/%m/%d %H:%M:%S')
	    ary_date_cen.append(datetime_cen)
	    #MJD_cenの処理
	    del_dt=dt_cen-mjd_from
	    mjd_days=del_dt.days
	    mjd_secs=del_dt.seconds
	    mjd_cen=mjd_days+mjd_secs/86400
	    ary_mjd_cen.append(mjd_cen)
	    #Altの処理
	    time = Time(dt_cen) #UT
	    altaz = radec.transform_to(AltAz(obstime=time,location=CAT))
	    alt=float(altaz.alt.deg)
	    ary_alt.append(alt)
	df_anaew.loc[:, 'Date_cen']=ary_date_cen
	df_anaew.loc[:, 'MJD_cen']=ary_mjd_cen
	df_anaew.loc[:, 'Alt']=ary_alt
	df_anaew.loc[:, ('MJD_err')]=df_anaew['EXP-Time(sec)'].values / 2 / 86400#floatで不便になったらintに変更する
	def addf(df_inp):
		df_anaew=df_inp
		df = df_anaew[df_anaew['Date_cen'].notnull()].copy()
		df.insert(len(df.columns), 'sqm', np.nan)

		for UT, id in zip(df['Date_cen'], df.index):
		    UT_dt=datetime.datetime.strptime(UT, '%Y/%m/%d %H:%M:%S')
		    JST_dt=UT_dt+datetime.timedelta(hours=9)
		    JST_date=JST_dt.strftime('%Y%m%d')[2:]
		    JST_time=JST_dt.strftime('%H:%M:%S')
		    sqm_file=JST_date+'_sqm.txt'
		    sqm_dir='../sqm/'+sqm_file
		    if os.path.isfile(sqm_dir):
		    	res='Success to insert sqm values.'
		    	#sqm_dir='../sqm/'+sqm_file
		    	df_sqm=pd.read_csv(sqm_dir, sep='  ', names=['datetime', 'sqm', 'hoge'])
		    	dt0_str='20'+df_sqm['datetime'][0]
		    	dt0_dt=datetime.datetime.strptime(dt0_str, '%Y/%m/%d %H:%M:%S')
		    	JST_del=(JST_dt-dt0_dt).seconds
		    	for dt, sqm in zip(df_sqm['datetime'], df_sqm['sqm']):
		    		dt_str='20'+dt
		    		dt_dt=datetime.datetime.strptime(dt_str, '%Y/%m/%d %H:%M:%S')
		    		dt_del=(dt_dt-dt0_dt).seconds
		    		if (JST_del < dt_del):
		    			df.loc[id, 'sqm']=sqm
		    			break
		    else:
		    	res='Failed to insert sqm values. Lets analyze EW not by using the sqm filter in dis day.'
		    	df.loc[id, 'sqm']=np.nan
		print(Fore.BLUE + res + Style.RESET_ALL )
		return df
	df_anaew=addf(df_anaew)
	#altのグラフを追加する(急いでるのでSkip)

	#4. model作成に使用するデータのフィルタリングが必要
	# フィルター: alt > 35 and counts(6000A) > ave_counts(6000A) * 0.05?
	# ave_coiuntsを求めるために、各撮像でのEcounts(6000A)をまとめたary(ary_ects_kijun)を作成
	print('*** Ana2. Filtering good_data for making TEMPLATE spectrum')
	ary_ects_kijun=[]

	wl_start=line_wl-100 #modelの範囲_開始
	wl_end=line_wl+100 #modelの範囲_終了
	for spec, wave ,output_1ang in zip(df_anaew['Name_spec'], df_anaew['Name_wave'], df_anaew['Name_1ang']):
	    df_spec=pd.read_csv(spec, index_col=0)
	    df_wave=pd.read_csv(wave, index_col=0)
	    df_spec.columns=['FluxDensity']
	    df_wave.columns=['ElectronCounts']
	    df_wave['ElectronCounts']=df_wave['ElectronCounts']*gain
	    list_wl=list(range(wl_start, wl_end+1)) #modelの作成範囲を指定
	    ary_wl=np.array(list_wl)
	    df_1ang=pd.DataFrame(index=ary_wl)
	    def mk1ang(colum, df):
	    	ar=[]
	    	for wl in df_1ang.index:
	    		wl_1=df.index[df.index < wl][-1]
	    		wl_2=df.index[df.index > wl][0]
	    		y1=df[colum].values[df.index < wl][-1]
	    		y2=df[colum].values[df.index > wl][0]
	    		k=(y2 - y1)/(wl_2 - wl_1)
	    		y=y1+k*(wl-wl_1)
	    		ar.append(y)
	    	return ar
	    df_1ang['FluxDensity']=mk1ang('FluxDensity', df_spec)
	    df_1ang['ElectronCounts']=mk1ang('ElectronCounts', df_wave)
	    df_1ang.to_csv(output_1ang)

	    #ここまでで、Name_1angのデータ(WFE)を作成
	    #ここにAltとCountsの条件を加える
	    #kijun_index=df_1ang.index.tolist().index(wl_start+50)　#とりあえず、wl_start+50Aの光子数を基準にする
	    ects_kijun=df_1ang['ElectronCounts'].values[50]
	    ary_ects_kijun.append(ects_kijun)

	#5.1. model make
	#解析するFileの条件きめ
	ects_kijun=np.average(np.array(ary_ects_kijun))  #閾値作成
	ary_ects_kijun_bool=ary_ects_kijun > np.average(np.array(ary_ects_kijun))*0.1
	ary_alt_kijun=df_anaew['Alt'].values
	ary_alt_kijun_bool=ary_alt_kijun > 30

	print('*** Ana3. Makeing TEMPLATE spectrum')
	n=0
	#解析用のdf_anaew['Name_1ang']があるか確認
	ary_1ang=df_anaew['Name_1ang'].values
	ary_1ang_use=[s for s in ary_1ang if '1ang' in s]
	#print(df_anaew)  #TEST
	print('The number of effective data ->', len(ary_1ang_use))
	if len(ary_1ang_use)==0:
	    print('No data for making Template_Spectrum. Please check df_anaew.csv')
	    df_anaew.to_csv(output)
	    return
	df_model=pd.read_csv(df_anaew['Name_1ang'].values[0], index_col=0)
	df_model['FluxDensity']=0
	df_model['ElectronCounts']=0
	for WFE, alt, alt_bool, ects_bool, exp, id in zip(df_anaew['Name_1ang'], df_anaew['Alt'], ary_alt_kijun_bool, ary_ects_kijun_bool, df_anaew['EXP-Time(sec)'], df_anaew.index):
	    if alt_bool and ects_bool:
	        df_anaew.loc[id, 'Model_include']=True
	        df_1ang=pd.read_csv(WFE, index_col=0)
	        df_model.loc[:, 'FluxDensity']=df_model['FluxDensity']+df_1ang['FluxDensity']
	        df_model.loc[:, 'ElectronCounts']=df_model['ElectronCounts']+df_1ang['ElectronCounts']/int(exp)
	        n=n+1
	if n==0:
	    print('No data for making Template_Spectrum. Please check df_anaew.csv')
	    print('Threshold values of Template_Spectrum are [Altitude > 35] and [ects_kijun_i > ave(ects_kijun)*0.1(ects_kijun=ElectronCounts at {peak(e.g. 6563)-50}A)] ')
	    df_anaew.to_csv(output)
	    return
	df_model=df_model / n
	df_model.to_csv(output_model)

	#5.2. modelから輝線領域のピーク位置を設定(line_wl中心のwl_line_rangeの範囲の最大値をピークとする)
	print('*** Ana4. Search line_peak from TEMPLATE spectrum')
	wl_PSstart=df_model.index[0]   #Peak Search
	wl_PSend=df_model.index[-1]
	list_PSmae=list(range(wl_PSstart, line_wl-wl_line_start))
	list_PSato=list(range(line_wl+wl_line_end, wl_PSend+1))
	list_PS=list_PSmae+list_PSato
	ary_PS=np.array(list_PS)
	df_PS=df_model.drop(ary_PS)

	x_index = df_PS.index.values
	y_norm=(df_PS['ElectronCounts'].values[0] + df_PS['ElectronCounts'].values[-1])/2
	y_count = df_PS['ElectronCounts'].values - y_norm
	ycen_init=y_count[int(len(y_count)/2)]
	x=x_index
	y=y_count
	plt.figure()
	plt.scatter(x,y)
	# gaussian function
	def gaussian_func(x, A, mu, sigma):
	    return A * np.exp( - (x - mu)**2 / (2 * sigma**2))
	parameter_initial = np.array([ycen_init, line_wl, 4])
	 # estimate optimal parameter & parameter covariance
	try:
		popt, pcov = curve_fit(gaussian_func, x, y, p0=parameter_initial)
	except RuntimeError:  # (2026/12/30) 線が弱く収束しない天体は、理論値の位置と初期の幅を使う（以前はその夜の残りの天体ごと止まっていた）
		print('Template の Hα の当てはめが収束しない。理論値の位置を使う')
		popt = parameter_initial
	PEAK=Decimal(str(popt[1])).quantize(Decimal('0'), rounding=ROUND_HALF_UP)
	nSIG=Decimal(str(abs(float(popt[2])*float(sval)))).quantize(Decimal('0'), rounding=ROUND_HALF_UP)
	print('peak ->', round(popt[1], 2), PEAK)
	print('sigma * ', sval,'->', round(popt[2], 2), '*', sval, '= ', nSIG)

	# plot result
	xd = np.arange(x.min(), x.max(), 0.01)
	estimated_curve = gaussian_func(xd, popt[0], popt[1], popt[2])
	plt.plot(xd, estimated_curve, label="Estimated curve", color="r")
	plt.legend()
	plt.xlabel('Wavelength [Å]')
	plt.ylabel('ects - (ects_1st.plot + ects_last.plot)/2')
	plt.ylim(y.min()-(y.max()-y.min())*0.2, y.max()+(y.max()-y.min())*0.2)
	plt.savefig(output_mogaus)
	plt.close()


	#ループ内で使うdef処理を先に定義
	def temp_raw(colum, k, output, xc1, xc2, yc1, yc2):
		x=df_WFE.index
		y=df_WFE[colum].values
		xT=df_model[colum].drop(ary_drop).index
		#print(ary_drop) #TEST
		#print(xc1, xc2) #TEST
		if colum=='FluxDensity':
			t=1
		elif colum=='ElectronCounts':
			t=exp
		yT=df_model[colum].drop(ary_drop).values*(k/100)*t
		plt.scatter(x, y, color='k', label='Raw')
		plt.scatter(xT, yT, color='r', label='Mod. Template')
		plt.xlabel('Wavelength [Å]')
		plt.ylabel(colum)
		title=spec+' Template × '+str(k)+' ['+str(ary_pratio[0])+':'+str(ary_pratio[-1])+']'
		plt.title(title)
		yl=np.min(y)*0.9
		yh=np.max(y)*1.1
		plt.ylim(yl, yh)
		if (xc1==0):
			hoge='hoge'
		else:
			xc=[xc1, xc2]
			yc=[yc1, yc2]
			lab='Cont. line ['+str(xc1)+':'+str(xc2)+']'
			plt.plot(xc, yc, color='b', label=lab)
		plt.legend()
		plt.savefig(output)
		plt.close()

	def mkdifary(xar, yar, x1, y1, k):
		moar=[]
		for x in xar:
			i=y1+k*(x-x1)
			moar.append(i)
		ar=yar-moar
		#print('x1, y1, k: ', x1, y1, k)
		#print('mkdifary yar:', yar)
		#print('mkdifary moar:', moar)
		return np.array(ar)

	def forGF(colum,  ar_cen, n, t):
		xp=line_peak; xns=line_nsig
		id11=df_model[colum].index.tolist().index(xp-xns*(n+1))
		id12=df_model[colum].index.tolist().index(xp-xns-1)
		id21=df_model[colum].index.tolist().index(xp+xns+1)
		id22=df_model[colum].index.tolist().index(xp+xns*(n+1))
		ar1=df_WFE[colum].values[id11:id12+1]
		ar1_mo=df_model[colum].values[id11:id12+1]
		ar1_dif=ar1-ar1_mo*0.01*min_pratio*t
		ar2=df_WFE[colum].values[id21:id22+1]
		ar2_mo=df_model[colum].values[id21:id22+1]
		ar2_dif=ar2-ar2_mo*0.01*min_pratio*t
		ar_all=np.concatenate([ar1_dif, ar_cen, ar2_dif])
		ar_1p2=np.concatenate([ar1_dif, ar2_dif])
		ar_x=list(range(xp-xns*(n+1), xp+xns*(n+1)+1))
		#print(ar_cen)#TEST
		return [ar_x, ar_all, ar_1p2]

	def rndoff(val, ndcml):
	    val_dcml=Decimal(str(val)).quantize(Decimal(ndcml), rounding=ROUND_HALF_UP)
	    return int(val_dcml)

	def GF(x, y_totyu, init_pow, init_wl, init_sig, spec, label, output, n):
	    if label == 0:
	        yl='(spectrum - continuum)/1000 [ects]'
	        modv=1.0/1000
	    elif label == 1:
	        yl='(spectrum - continuum)*1e12 [erg/s/cm^2/Å]'
	        modv=1e12
	    y=y_totyu*modv
	    
	    plt.figure()
	    plt.scatter(x,y)
	    # gaussian function
	    def gaussian_func(x, A, mu, sigma):
	        return A * np.exp( - (x - mu)**2 / (2 * sigma**2))
	    init_pow_mod=init_pow*modv
	    parameter_initial = np.array([init_pow_mod, init_wl, init_sig])
	    try:
	        popt, pcov = curve_fit(gaussian_func, x, y, p0=parameter_initial)
	    except RuntimeError:  # (2026/12/30) 収束しないフレームは、山・谷が無いとき（chkGF が False）と同じ扱いにする
	        plt.close()
	        print('Gaussian の当てはめが収束しない ->', spec)
	        return [np.nan, np.nan, line_wl, 5]
		    # plot result
	    xd = np.arange(np.min(x), np.max(x), 0.01)
	    estimated_curve = gaussian_func(xd, popt[0], popt[1], popt[2])
	    sig=abs(popt[2])
	    wlf=int(round(rndoff(popt[1],0)-sig*n))
	    wll=int(round(rndoff(popt[1],0)+sig*n))
	    plt.plot(xd, estimated_curve, label="Estimated curve", color="r")
	    lab_vl=str(sval)+'sig region: ('+str(wlf)+'-'+str(wll)+')'
	    plt.axvline(wlf, ls = "--", color = "navy", label=lab_vl)
	    plt.axvline(wll, ls = "--", color = "navy")
	    plt.title(spec)
	    plt.legend()
	    plt.xlabel('Wavelength [Å]')
	    plt.ylabel(yl)
	    plt.savefig(output)
	    plt.close()
	    S_3sig=popt[0]*((2*np.pi)**0.5)*sig*(1/modv)*0.997 #3σの面積
	    return [S_3sig, popt[0], popt[1], sig, wlf, wll]

	def quad(x, y, wl, s, n): #n= 幅を何σにするかの係数
		wlf=int(round(wl-s*n))
		wll=int(round(wl+s*n))
		idf=x.index(wlf)
		idl=x.index(wll)
		ary_calc=y[idf:idl+1]
		sum=ary_calc.sum()
		return sum

	def chkGF(ave, sig, yp, n):
		#山/谷疑惑ならTrue
		res=False  # (2026/12/30) yp・ave が NaN のとき（使えるデータが無いフレーム）は、山・谷なしとする
		if yp>=ave: #輝線
			res=yp>=ave+n*sig
			#print('yp -> ', yp, ' ave+n*sig -> ', ave+n*sig)
		if yp<ave: #吸収線
			res=yp<ave-n*sig
			#print('yp -> ', yp, ' ave-n*sig -> ', ave-n*sig)
		return res

	line_peak0=int(PEAK)
	line_nsig0=abs(int(nSIG))
	#初期peak_xが大きいとエラーはくので対処
	if line_peak0>line_wl+10:
		line_peak0=line_wl+10
		print('Peak x > Theoretical value +10 => peak x = Theoretical value +10')
	if line_peak0<line_wl-10:
		line_peak0=line_wl-10
		print('Peak x < Theoretical value -10 => peak x = Theoretical value -10')
	#初期sigmaが大きいとエラーはくので対処
	if line_nsig0>15:
		line_nsig0=15
		print('Over sigma => nsigma=15(empirical value)')
	elif line_nsig0<10:
		line_nsig0=10
		print('Underestimeted sigma => nsigma=10(alpy600s limit value)')
	#本番ループ開始
	print('*** Ana5. Calculate EW from each spectrum')
	#print(wl_line_start, wl_line_end) #TEST
	for spec, wave, WFE, exp, anaew_id, ects_kijun_bool, sqm in zip(df_anaew['Name_spec'], df_anaew['Name_wave'], df_anaew['Name_1ang'], df_anaew['EXP-Time(sec)'], df_anaew.index, ary_ects_kijun_bool, df_anaew['sqm']):

		#今後使うFittng結果をint型で再定義
		line_peak=line_peak0
		line_nsig=line_nsig0
		#print(line_peak, line_nsig)#TEST
		wl_line_start=line_nsig
		wl_line_end=line_nsig+1

		#Dropする範囲をTemplateのLineのfitで求めた[peak-nSig, peak+nSIG]の範囲に指定
		list_drop=list(range(line_peak-wl_line_start, line_peak+wl_line_end)) #alpy600のFWHM=10A, 波長分解能=2-3Aなので、片側に10+3(中心波長がずれる可能性を考慮した)ずつの範囲をline領域と定義
		ary_drop=np.array(list_drop)
		#print(ary_drop) #TEST

		#6. 各スペクトルからテンプレートスペクトル(model)を引く処理
		#6.1 modelの連続成分のnormalization補正

		#WFEという変数をdf_anaew['Name_1ang']の代わりに使っていく。意味は: Wavelength, Flux-density, Electron-counts
		df_WFE=pd.read_csv(WFE, index_col=0)
		ary_WFE=df_WFE['ElectronCounts'].drop(ary_drop).values
		pratio_WFE=df_WFE['ElectronCounts'][line_peak-20]
		pratio_model=df_model['ElectronCounts'][line_peak-20]*exp
		pratio=int(100*pratio_WFE/pratio_model) #Line中心 - 20A のplotで[WFE/model]の比をとった値*100
		ary_redchi=[]
		ary_pratio=[]
		for kratio in range(70, 130, 1): #1%刻みでfitting
		    fpratio=float(pratio*(kratio/100))
		    ary_model=df_model['ElectronCounts'].drop(ary_drop).values*(fpratio/100)*exp
		    #ary_def=ary_spec - ary_model #本物スペクトルとmodelの差を取る
		    ary_chi_i=[]
		    for obs, ex in zip(ary_WFE, ary_model): #カイ自乗検定の処理
		        dif=obs-ex
		        chi_i=(dif/(obs**0.5))**2
		        ary_chi_i.append(chi_i)
		    chi=np.array(ary_chi_i).sum()
		    ary_redchi.append(chi)
		    ary_pratio.append(round(fpratio, 3)) #各loop時のpratioのリスト。後でredChi2が最小のpratioを参照するときに使う
		dof=len(ary_WFE) #red chi が必要になったら追加
		ary_redchi=np.array(ary_redchi)/dof #ary_chi = Reduced Chi Square
		if len(np.array(ary_redchi)[~np.isnan(np.array(ary_redchi))])==0:
			min_pratio=0
			min_value=np.nan
		elif len(np.array(ary_redchi)[~np.isinf(np.array(ary_redchi))])==0:
			min_pratio=0
			min_value=np.nan
		else:
			min_value = min(ary_redchi)
			min_index = ary_redchi.tolist().index(min_value) # .indexはlist型のみ使えるので途中でlistに変更
			min_pratio=ary_pratio[min_index]
		#6.1.1 良い係数で補正したTempと生Specの比較図作成
		output_ectstempfit=spec.replace('.csv', '_tempfit_ects'+opt+'.png')
		output_fluxtempfit=spec.replace('.csv', '_tempfit_flux'+opt+'.png')
		temp_raw('ElectronCounts', min_pratio, output_ectstempfit, 0, 0, 0, 0)
		temp_raw('FluxDensity', min_pratio, output_fluxtempfit, 0, 0, 0, 0)

		#6.2 ary_specと補正modelとの差分から連続成分(ects次元)の統計エラーを算出
		ary_normed_model=df_model['ElectronCounts'].drop(ary_drop).values*(0.01*min_pratio)*exp
		ary_dif=ary_WFE-ary_normed_model
		conti_ects_err=np.std(ary_dif) #明日の河合にmemo: もしかしたら中身がaryじゃなくてlistでstdできないエラーでるかも

		#7 連続成分(FluxDensity次元)の中心値とエラーの算出
		# model作成時にdropした領域の両端を結ぶ直線から、中心LineのContinuumの中心値を求める
		wl=line_peak
		wl_1=wl-wl_line_start
		wl_2=wl+wl_line_end
		conti_ects_1_index=df_model['ElectronCounts'].index.tolist().index(wl_1)
		conti_ects_1=df_model['ElectronCounts'].values[conti_ects_1_index]*(0.01*min_pratio*exp)
		conti_fd_1=df_model['FluxDensity'].values[conti_ects_1_index]*(0.01*min_pratio)
		conti_ects_2_index=df_model['ElectronCounts'].index.tolist().index(wl_2)
		conti_ects_2=df_model['ElectronCounts'].values[conti_ects_2_index]*(0.01*min_pratio*exp)
		conti_fd_2=df_model['FluxDensity'].values[conti_ects_2_index]*(0.01*min_pratio)
		#ects次元の計算
		conti_ects_k=(conti_ects_2 - conti_ects_1)/(wl_2 - wl_1)
		conti_ects=conti_ects_1+conti_ects_k*(wl-wl_1)
		conti_err_ratio=conti_ects_err/conti_ects #連続成分(ects次元)のエラー割合
		#FD次元の計算
		conti_fd_k=(conti_fd_2 - conti_fd_1)/(wl_2 - wl_1)
		conti_fd=conti_fd_1+conti_fd_k*(wl-wl_1)
		conti_fd_err=conti_fd*conti_err_ratio
		#print('Continuum : Continuum_err = {0} : {1}'.format(conti_fd, conti_fd_err))
		#print(wl_1, wl_2, wl_line_start) #TEST
		temp_raw('ElectronCounts', min_pratio, output_ectstempfit, wl_1, wl_2, conti_ects_1, conti_ects_2)
		temp_raw('FluxDensity', min_pratio, output_fluxtempfit, wl_1, wl_2, conti_fd_1, conti_fd_2)


		#8 Line成分(FD次元)の積算からFlux中心値、Line成分(ects次元)の積算からFluxの%エラーを求め、2つの情報からFlux errorを求める
		#wl_1=wl-wl_line_start #line領域の始端=区分求積の1つ目の面積値(横=1A)
		#wl_2=wl+wl_line_end #line領域の終端=区分求積の最後の面積値(横=1A)
		ary_line_ects=df_WFE['ElectronCounts'].values[conti_ects_1_index:conti_ects_2_index]
		ary_line_fd=df_WFE['FluxDensity'].values[conti_ects_1_index:conti_ects_2_index]
		ary_line_peak=ary_drop #line領域=drop領域
		#ここからの計算では、各波長で観測値-model値を行う。そのため、#7で作成したline領域のmodel値保管関数を流用
		ary_line_ects_dif=mkdifary(ary_line_peak, ary_line_ects, wl_1, conti_ects_1, conti_ects_k)
		ary_line_fd_dif=mkdifary(ary_line_peak, ary_line_fd, wl_1, conti_fd_1, conti_fd_k)


		#==========loop1(Use σ acquired from Template line)=========

		#dropしたLINE領域の両端側に対してもう一度同じ幅でデータ取る(raw-mo*0.01*min_pratio)
		#=> 同じ幅だと狭すぎるようなので、2倍の幅にしてみる。変えるにはforGFのnに代入する値を2から好きな数字へ
		[ary_gaus_wl, ary_gaus_ects, ary_gaus_cont]=forGF('ElectronCounts', ary_line_ects_dif, 2, exp)
		[ary_gaus_wl, ary_gaus_fd, ary_gaus_contfd]=forGF('FluxDensity', ary_line_fd_dif, 2, 1)

		#ガウスfit

		#ガウスfitできないもの(Spec-Temp領域のave±3σが0を含まないもの)は省く抜け道を作る
		#ectsが全体平均の0.1倍以下のdataはfit不可と判断する
		ave_ects=np.average(ary_gaus_cont)
		sig_ects=np.std(ary_gaus_cont)
		ave_fd=np.average(ary_gaus_contfd)
		sig_fd=np.std(ary_gaus_contfd)
		#if (sqm < 16): #SQM値でそもそもEWを求めない条件。これつけないとSN悪いデータでエラー吐くと思い制限したが、SQM値でのふるい落としは解析後に行いたいので解除
			#df_anaew.loc[anaew_id, ('Status')]='SQMErr'
			#print('Skip for SQM error ->', spec)
		#elif not ects_kijun_bool:
			#df_anaew.loc[anaew_id, ('Status')]='GausCalErr'
			#print('Skip for gaus calc error ->', spec)
		if (len(ary_gaus_ects)==0 or len(ary_gaus_fd)==0):
			df_anaew.loc[anaew_id, ('Status')]='GausRangeErr'
			print('Skip for gaus range error(line_nsig= '+str(line_nsig)+') ->', spec)
		else:
			output_ects=spec.replace('.csv', '_GAUSfit_ects_'+opt+'.png')
			output_flux=spec.replace('.csv', '_GAUSfit_flux_'+opt+'.png')
			init_wl=line_peak
			#init_pow=df_WFE.loc[init_wl, 'ElectronCounts']
			init_pow=np.average(df_WFE.loc[init_wl-2:init_wl+2, 'ElectronCounts'].values)
			init_pow=np.average(ary_line_ects_dif[int(len(ary_line_ects_dif)/2)-1:int(len(ary_line_ects_dif)/2)+1]) #TEST
			#GFする前にGaussianでfitできる形してるか(山/谷があるか)確認
			#確認するのは、ary_gaus_ectsでaveとsig出して以下に該当したら凸凹なしと判断; ave+abs(sig*n)>0、ave-abs(sig*n)<0
			if chkGF(ave_ects, sig_ects, init_pow, 5):
				ects_list=GF(ary_gaus_wl, ary_gaus_ects, init_pow, init_wl, 4, spec, 0, output_ects, float(sval))
			else:
				ects_list=[np.nan, np.nan, line_wl, 5]
			#init_pow=df_WFE.loc[init_wl, 'FluxDensity']
			init_pow=np.average(df_WFE.loc[init_wl-2:init_wl+2, 'FluxDensity'].values)#TEST
			init_pow=np.average(ary_line_fd_dif[int(len(ary_line_fd_dif)/2)-1:int(len(ary_line_fd_dif)/2)+1]) #TEST
			if chkGF(ave_fd, sig_fd, init_pow, 5):
				flux_list=GF(ary_gaus_wl, ary_gaus_fd, init_pow, init_wl, 4, spec, 1, output_flux, float(sval))
			else:
				flux_list=[np.nan, np.nan, line_wl, 5]

			if (abs(ects_list[3]) > 10) or (abs(flux_list[3]) > 10):
				#anaew_index=df_anaew['Name_1ang'].values.tolist().index(WFE)+df_anaew['Name_1ang'].index.values[0] #specの名前からanaewの何番目の処理をしているか特定
				df_anaew.loc[anaew_id, ('Status')]='SigmaCalErr'
				print('Skip for large sigma error ->', spec)
			else:
		#==========loop2(Use σ acquired from each data's line)=========
				line_peak=rndoff(ects_list[2], 0)
				line_nsig=rndoff(float(sval)*ects_list[3], 0)
				#print(line_peak, line_nsig)#TEST
				if line_nsig<5:
					line_nsig=int(5)
				elif line_nsig>15: #広がりすぎるとエラー吐く。とりあえず制限しておく。優位に幅が広い時にも無視してしまうので今後別の対処が必要。
					line_nsig=int(15)
				wl_line_start=line_nsig
				wl_line_end=line_nsig+1
				#print(Fore.BLUE + 'sval line_nsig : ', str(sval), str(ects_list[3]) + Style.RESET_ALL ) #TEST
				#print(Fore.BLUE + 'Start End : ', str(wl_line_start), str(wl_line_end) + Style.RESET_ALL ) #TEST
				list_drop=list(range(line_peak-wl_line_start, line_peak+wl_line_end)) #alpy600のFWHM=10A, 波長分解能=2-3Aなので、片側に10+3(中心波長がずれる可能性を考慮した)ずつの範囲をline領域と定義
				ary_drop=np.array(list_drop)

				wl=line_peak
				wl_1=wl-wl_line_start
				wl_2=wl+wl_line_end
				conti_ects_1_index=df_model['ElectronCounts'].index.tolist().index(wl_1)
				conti_ects_1=df_model['ElectronCounts'].values[conti_ects_1_index]*(0.01*min_pratio*exp)
				conti_fd_1=df_model['FluxDensity'].values[conti_ects_1_index]*(0.01*min_pratio)
				conti_ects_2_index=df_model['ElectronCounts'].index.tolist().index(wl_2)
				conti_ects_2=df_model['ElectronCounts'].values[conti_ects_2_index]*(0.01*min_pratio*exp)
				conti_fd_2=df_model['FluxDensity'].values[conti_ects_2_index]*(0.01*min_pratio)
				#ects次元の計算
				conti_ects_k=(conti_ects_2 - conti_ects_1)/(wl_2 - wl_1)
				conti_ects=conti_ects_1+conti_ects_k*(wl-wl_1)
				conti_err_ratio=conti_ects_err/conti_ects #連続成分(ects次元)のエラー割合
				#FD次元の計算
				conti_fd_k=(conti_fd_2 - conti_fd_1)/(wl_2 - wl_1)
				conti_fd=conti_fd_1+conti_fd_k*(wl-wl_1)
				conti_fd_err=conti_fd*conti_err_ratio
				#print('Continuum : Continuum_err = {0} : {1}'.format(conti_fd, conti_fd_err))
				#print(wl_1, wl_2, wl_line_start) #TEST
				temp_raw('ElectronCounts', min_pratio, output_ectstempfit, wl_1, wl_2, conti_ects_1, conti_ects_2)
				temp_raw('FluxDensity', min_pratio, output_fluxtempfit, wl_1, wl_2, conti_fd_1, conti_fd_2)


				#8 Line成分(FD次元)の積算からFlux中心値、Line成分(ects次元)の積算からFluxの%エラーを求め、2つの情報からFlux errorを求める
				#wl_1=wl-wl_line_start #line領域の始端=区分求積の1つ目の面積値(横=1A)
				#wl_2=wl+wl_line_end #line領域の終端=区分求積の最後の面積値(横=1A)
				ary_line_ects=df_WFE['ElectronCounts'].values[conti_ects_1_index:conti_ects_2_index]
				ary_line_fd=df_WFE['FluxDensity'].values[conti_ects_1_index:conti_ects_2_index]
				ary_line_peak=ary_drop #line領域=drop領域
				#ここからの計算では、各波長で観測値-model値を行う。そのため、#7で作成したline領域のmodel値保管関数を流用
				ary_line_ects_dif=mkdifary(ary_line_peak, ary_line_ects, wl_1, conti_ects_1, conti_ects_k)
				ary_line_fd_dif=mkdifary(ary_line_peak, ary_line_fd, wl_1, conti_fd_1, conti_fd_k)


				[ary_gaus_wl, ary_gaus_ects, ary_gaus_cont]=forGF('ElectronCounts', ary_line_ects_dif, 2, exp)
				[ary_gaus_wl, ary_gaus_fd, ary_gaus_contfd]=forGF('FluxDensity', ary_line_fd_dif, 2, 1)
				ave_ects=np.average(ary_gaus_cont)
				sig_ects=np.std(ary_gaus_cont)
				ave_fd=np.average(ary_gaus_contfd)
				sig_fd=np.std(ary_gaus_contfd)
				#print(len(ary_gaus_ects), len(ary_gaus_fd))
				if ((ave_ects+sig_ects*2 < 0) or (ave_ects-sig_ects*2 > 0)) or not ects_kijun_bool:
					#anaew_index=df_anaew['Name_1ang'].values.tolist().index(WFE)+df_anaew['Name_1ang'].index.values[0] #specの名前からanaewの何番目の処理をしているか特定
					df_anaew.loc[anaew_id, ('Status')]='GausCalErr'
					print('Skip for gaus calc error ->', spec)
				elif (len(ary_gaus_ects)==0 or len(ary_gaus_fd)==0):
					df_anaew.loc[anaew_id, ('Status')]='GausRangeErr'
					print('Skip for gaus range error(line_nsig= '+str(line_nsig)+') ->', spec)
				else:
					output_ects=spec.replace('.csv', '_GAUSfit_ects_'+opt+'.png')
					output_flux=spec.replace('.csv', '_GAUSfit_flux_'+opt+'.png')
					init_wl=line_peak
					#init_pow=df_WFE.loc[init_wl, 'ElectronCounts']
					init_pow=np.average(df_WFE.loc[init_wl-2:init_wl+2, 'ElectronCounts'].values)#TEST
					init_pow=np.average(ary_line_ects_dif[int(len(ary_line_ects_dif)/2)-1:int(len(ary_line_ects_dif)/2)+1]) #TEST

					if chkGF(ave_ects, sig_ects, init_pow, 5):
						ects_list=GF(ary_gaus_wl, ary_gaus_ects, init_pow, init_wl, 4, spec, 0, output_ects, float(sval))
					else:
						ects_list=[np.nan, np.nan, line_wl, 5]
					#init_pow=df_WFE.loc[init_wl, 'FluxDensity']
					init_pow=np.average(df_WFE.loc[init_wl-2:init_wl+2, 'FluxDensity'].values)#TEST
					init_pow=np.average(ary_line_fd_dif[int(len(ary_line_fd_dif)/2)-1:int(len(ary_line_fd_dif)/2)+1]) #TEST
					if chkGF(ave_fd, sig_fd, init_pow, 5):
						flux_list=GF(ary_gaus_wl, ary_gaus_fd, init_pow, init_wl, 4, spec, 1, output_flux, float(sval))
					else:
						flux_list=[np.nan, np.nan, line_wl, 5]

					#Fluxの計算
					if (abs(ects_list[3]) > 10) or (abs(flux_list[3]) > 10):
						#anaew_index=df_anaew['Name_1ang'].values.tolist().index(WFE)+df_anaew['Name_1ang'].index.values[0] #specの名前からanaewの何番目の処理をしているか特定
						df_anaew.loc[anaew_id, ('Status')]='LargeSigmaErr'
						print('Skip for large sigma error ->', spec)
					else:
						#print(ary_gaus_wl)#TEST
						#print(ary_gaus_ects)#TEST
						ects=quad(ary_gaus_wl, ary_gaus_ects, init_wl, ects_list[3], float(sval))
						flux=quad(ary_gaus_wl, ary_gaus_fd, init_wl, flux_list[3], float(sval))
						ects_err=abs(ects)**0.5
						flux_err=flux*(ects_err/ects)

						#10 EWの計算(誤差は誤差伝搬)
						ew=flux/conti_fd
						ew_err=((flux_err/conti_fd)**2+(flux*conti_fd_err/(conti_fd)**2)**2)**0.5
						print('EW : EW_err = {0} : {1} in {2}'.format(round(ew, 3), round(ew_err, 3), spec))

					#11 anaewへの出力(Statusを解析完了ならDone、未完了なら理由つけてErr_hogehoge)
						#anaew_index=df_anaew['Name_1ang'].values.tolist().index(WFE)+df_anaew['Name_1ang'].index.values[0] #specの名前からanaewの何番目の処理をしているか特定
						#df_anaew.loc.__setitem__((slice(anaew_index), ('Status')), 'Done')

						df_anaew.loc[anaew_id,'Status'] = 'Done'
						df_anaew.loc[anaew_id, ('EW')]=ew
						df_anaew.loc[anaew_id, ('EW_err')]=ew_err
						df_anaew.loc[anaew_id, ('Flux')]=flux
						df_anaew.loc[anaew_id, ('Flux_err')]=flux_err
						df_anaew.loc[anaew_id, ('Cont')]=conti_fd
						df_anaew.loc[anaew_id, ('Cont_err')]=conti_fd_err
						#df_anaew.loc[anaew_id, ('Wavelength_peak')]=line_peak
						df_anaew.loc[anaew_id, ('Wavelength_peak')]=PEAK ##20221114 urabe: line peak は not int
						df_anaew.loc[anaew_id, ('redChi2')]=min_value
						#追加 v2_1
						df_anaew.loc[anaew_id, ('GausF_ects_p1')]=ects_list[1]
						df_anaew.loc[anaew_id, ('GausF_ects_p2')]=ects_list[2]
						df_anaew.loc[anaew_id, ('GausF_ects_p3')]=ects_list[3]
						df_anaew.loc[anaew_id, ('GausF_fd_p1')]=ects_list[1]
						df_anaew.loc[anaew_id, ('GausF_fd_p2')]=ects_list[2]
						df_anaew.loc[anaew_id, ('GausF_fd_p3')]=ects_list[3]

	df_anaew.to_csv(output)
	print('Success to make {0}'.format(output))
if __name__ == "__main__":
	arg1 = sys.argv[1]
	arg2 = sys.argv[2]	
	arg3 = sys.argv[3]	
	arg4 = sys.argv[4]	
	ana(arg1, arg2, arg3, arg4)



