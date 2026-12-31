#df_info.py


import os
import sys
import datetime

def fmt_exp(e):
	"""露光時間をファイル名に使うときの文字列（3.0 → '3'、0.5 → '0.5'）。整数の露光では以前の str(int) と同じ名前になる。"""
	return f'{e:g}'


def make(obs_dir, allow_no_std=False, dark_factor=1.01):
	"""allow_no_std=True（anascat_v8 の ver 8.2 から）: 標準星が無くても止めずに df_info を作る（標準星の中央値の行を作らない）。
	較正画像が欠けて止まるときは、LACK.log に加えて、何が欠けているかを LACK.json に書く（cal_borrow.py が読む）。
	dark_factor（2026/12/30）: 同じ露光時間の dark が無いとき、露光時間の比がこれ以内の dark で代用する（mkspec_v7.build_calibrations が最も近いものを使う）。
	  既定の 1.01 は、ヘッダの露光時間が 300.001 秒のような夜（2017-10-23）のため。"""

	import pandas as pd
	import numpy as np
	from pandas import Series,DataFrame
	import os
	import astropy.io.fits as ft


	#obs_dir='raw' #今回私の環境ではrawの中にfitsが入っている
	output='df_info.csv'
	outtxt='df_info_err.csv' #File欠損でエラーした時の警告文を含めたtxt
	os.chdir(obs_dir)
	all=os.listdir()
	ary_all=np.sort(all)
	ary_all_fits= [s for s in ary_all if str(s).endswith('fit')] #文字列「fit」で終わるfileのみ抽出
	# (2026/12/12 S.Urabe) fits として読めないファイル（書き込み途中で切れたものなど）は飛ばし、BADFITS.log に名前を残す。
	# 以前は 1 枚でもあると Phase 1 ごと止まっていた
	def _readable(f):
		try:
			h = ft.getheader(f)
			return 'EXPTIME' in h and 'DATE-OBS' in h
		except Exception:
			return False
	bad = [s for s in ary_all_fits if not _readable(s)]
	if bad:
		print('読めない fits を飛ばします: ' + ', '.join(bad))
		with open('BADFITS.log', 'w') as f:
			f.write('\n'.join(bad) + '\n')
		ary_all_fits = [s for s in ary_all_fits if s not in bad]
	elif os.path.isfile('BADFITS.log'):
		os.remove('BADFITS.log')
	# (2026/12/30 S.Urabe) 光の入った dark・ランプの点いていない flat は、無いものとして扱う（cal_check.py）。BADCAL.log に名前と理由を残す
	from anapy_commands import cal_check
	badcal = {s: cal_check.problem(s, s.split('_')[0]) for s in ary_all_fits if s.split('_')[0] in ('dark', 'flat')}
	badcal = {s: w for s, w in badcal.items() if w}
	if badcal:
		print('使えない較正画像を {} 枚除きます（BADCAL.log）'.format(len(badcal)))
		with open('BADCAL.log', 'w') as f:
			f.write('\n'.join('{}: {}'.format(s, w) for s, w in badcal.items()) + '\n')
		ary_all_fits = [s for s in ary_all_fits if s not in badcal]
	elif os.path.isfile('BADCAL.log'):
		os.remove('BADCAL.log')
	num_fits=len(ary_all_fits)
	num_columns=int(20) #今回作るcolumnの数
	#全てnullのdf作成したいので、その準備
	ary_null=np.zeros((num_fits, num_columns))
	ary_null[:,:] = np.nan

	df_info=DataFrame(ary_null.reshape(num_fits, num_columns),
					columns=['First_name', 'Head_name', 'Star_name', 'Star_type', 'Status', 'EXP-Time(sec)', 'OBS-START_UTtime',
							'Name_trim', 'Name_dark', 'Name_flat', 'redchi2_1dim', 'Name_1dim', 'Name_1dim_comp', '1dim_sig@1500pix', 'Name_wave', 'Func_a', 'Func_b', 'Func_c', 'Func_d', 'Name_spec'])
	#File名の明記
	df_info['First_name']=ary_all_fits
	df_info['Status']='raw'
	df_info['Name_trim']=[s.replace('.fit', '_trim.csv') for s in ary_all_fits]
	df_info['Name_dark']=[s.replace('.fit', '_dark.csv') for s in ary_all_fits]
	df_info['Name_flat']=[s.replace('.fit', '_flat.csv') for s in ary_all_fits]
	df_info['Name_1dim']=[s.replace('.fit', '_1dim.csv') for s in ary_all_fits]
	df_info['Name_1dim_comp']=[s.replace('.fit', '_1dim_comp.csv') for s in ary_all_fits]
	df_info['1dim_sig@1500pix']=[s.replace('.fit', '_1dim.csv') for s in ary_all_fits]
	df_info['Name_wave']=[s.replace('.fit', '_wave.csv') for s in ary_all_fits]
	df_info['Name_spec']=[s.replace('.fit', '_spec.csv') for s in ary_all_fits]
	#天体名を明記するために、Rawを_でsplitして0要素目抜き出す
	ary_all_fits
	ary_hname=[]

	for i in ary_all_fits:
	    if '_' in i:
	        ary_hname.append(i.split('_')[0])
	    else:
	        ary_hname.append(i)
	#print(ary_fname)
	df_info['Head_name']=ary_hname
	#正式な天体名になるよう変換(新天体は継ぎ足していく必要あり)
	#また、目的星か標準星かも分別
	ary_all_fits
	ary_sname=[]
	ary_stype=[]
	for i in ary_all_fits:
	    i = i.lower()  # (2026/12/12 S.Urabe) ファイル名の大文字・小文字によらず判定する（研究室版 df_info_v8 と同じ。2Ori・UXAri・Betelgeuse など）
	    #標準星かそれ以外(目的星)か判断
	    if '73cet' in i:
	        ary_stype.append('Standard')
	    elif '2ori' in i:
	        ary_stype.append('Standard')
	    elif 'homam' in i:
	        ary_stype.append('Standard')
	    elif '58aql' in i:
	    	ary_stype.append('Standard')
	    elif 'dark' in i or 'comp' in i or 'flat' in i:
	        ary_stype.append(np.nan)   
	    else:
	        ary_stype.append('Object')        
	    #これ以降は、星の名前Check
	    #標準星たち
	    if '73cet' in i:
	        ary_sname.append('73Cet')
	    elif '2ori' in i:
	        ary_sname.append('2Ori')
	    elif 'homam' in i:
	        ary_sname.append('Homam')
	    elif '58aql' in i:
	    	ary_sname.append('58Aql')
	    #目的星たち
	    elif 'hr1099' in i:
	        ary_sname.append('HR1099')
	    elif 'hr21099' in i:
	        ary_sname.append('HR1099')
	    elif 'hr31099' in i:
	        ary_sname.append('HR1099')
	    elif 'v711tau' in i:
	        ary_sname.append('HR1099')
	    elif 'v0711tau' in i:
	        ary_sname.append('HR1099')
	    elif 'v0771tau' in i:
	        ary_sname.append('HR1099')	        
	    elif 'uxari' in i:
	        ary_sname.append('UX Ari')
	    elif 'ux2ari' in i:
	        ary_sname.append('UX Ari')
	    elif 'ux3ari' in i:
	        ary_sname.append('UX Ari')
	    elif 'fakeux' in i:
	    	ary_sname.append('UX Ari')
	    elif 'fakeux2' in i:
	    	ary_sname.append('UX Ari')
	    elif 'arpsc' in i:
	        ary_sname.append('AR Psc')
	    elif 'ar2psc' in i:
	        ary_sname.append('AR Psc')
	    elif 'ar3psc' in i:
	        ary_sname.append('AR Psc')
	    elif 'algol' in i:
	        ary_sname.append('Algol')
	    elif 'iipeg' in i:
	    	ary_sname.append('II Peg')
	    elif 'ii2peg' in i:
	    	ary_sname.append('II Peg')
	    elif 'ii3peg' in i:
	    	ary_sname.append('II Peg')
	    elif 'impeg' in i:
	        ary_sname.append('IM Peg')
	    elif 'im2peg' in i:
	        ary_sname.append('IM Peg')
	    elif 'im3peg' in i:
	        ary_sname.append('IM Peg')
	    elif 'vyari' in i:
	        ary_sname.append('VY Ari')
	    elif 'vy2ari' in i:
	        ary_sname.append('VY Ari')
	    elif 'vy3ari' in i:
	        ary_sname.append('VY Ari')
	    elif 'arlac' in i:
	        ary_sname.append('AR Lac')
	    elif 'ar2lac' in i:
	        ary_sname.append('AR Lac')
	    elif 'ar3lac' in i:
	        ary_sname.append('AR Lac')
	    elif 'szpsc' in i:
	        ary_sname.append('SZ Psc')
	    elif 'sz2psc' in i:
	        ary_sname.append('SZ Psc')
	    elif 'sz3psc' in i:
	        ary_sname.append('SZ Psc')
	    elif 'sigmagem' in i:
	        ary_sname.append('sig Gem')
	    elif 'hr5110' in i:
	        ary_sname.append('BH CVn')
	    elif 'hr25110' in i:
	        ary_sname.append('BH CVn')
	    elif 'hr35110' in i:
	        ary_sname.append('BH CVn')
	    elif 'hr5100' in i:
	        ary_sname.append('BH CVn')
	    elif 'v773tau' in i:
	    	ary_sname.append('V773 Tau')
	    #追加_H.Kawai@20210317
	    elif 'zetand' in i:
	    	ary_sname.append('zet And')
	    elif 'wr140' in i:
	    	ary_sname.append('WR140')
	    elif 'v1762cyg' in i:
	    	ary_sname.append('V1762 Cyg')
	    elif 'v835her' in i:
	    	ary_sname.append('V835 Her')
	    elif 'v0815her' in i:
	    	ary_sname.append('V835 Her')
	    elif 'tztri' in i:
	    	ary_sname.append('TZ Tri')
	    elif 'tzcrb' in i:
	    	ary_sname.append('TZ Crb')
	    elif 'swift' in i:
	    	ary_sname.append('SWIFT J0243.6+6124')
	    elif 'lamand' in i:
	    	ary_sname.append('lam And')
	    elif 'ktpeg' in i:
	    	ary_sname.append('KT Peg')
	    elif 'ksiuma' in i:
	    	ary_sname.append('ksi Uma')
	    elif 'ervul' in i:
	    	ary_sname.append('ER Vul')
	    elif 'bucet' in i:
	    	ary_sname.append('BU Cet')
	    elif 'bicet' in i:
	    	ary_sname.append('BI Cet')
	    elif 'asdra' in i:
	    	ary_sname.append('AS Dra')
	    elif 'aelyn' in i:
	    	ary_sname.append('AE Lyn')
	    elif '93leo' in i:
	    	ary_sname.append('93Leo')
	    elif 'adleo' in i:
	    	ary_sname.append('AD Leo')
	    elif 'ad2leo' in i:
	    	ary_sname.append('AD Leo')
	    elif 'ad3leo' in i:
	    	ary_sname.append('AD Leo')
	    elif 'ad4leo' in i:
	    	ary_sname.append('AD Leo')
	    elif 'uvcet' in i:
	    	ary_sname.append('UV Cet')

	    elif "lycma" in i:
	    	ary_sname.append("LY CMa")
	    elif "hd54786" in i:
	    	ary_sname.append("LY CMa")

	    elif "omicas" in i:
	    	ary_sname.append("Omi Cas")
	    elif "bkcam" in i:
	    	ary_sname.append("BK Cam")
	    elif "psiper" in i:
	    	ary_sname.append("Psi Per")

	    elif "betalib" in i:
	    	ary_sname.append("Beta Lib")
	    elif "batalib" in i:
	    	ary_sname.append("Beta Lib")

	    elif "eqpeg" in i:
	    	ary_sname.append("EQ Peg")

	    elif "hd251108" in i:
	    	ary_sname.append("HD 251108")
	    elif "bhvir" in i:
	    	ary_sname.append("BH Vir")
	    #追加_S.Urabe@20261212（df_info_v5_1 の yzcmi と、移管の調査で表に無かった名前。名前は Sesame で引けることを確かめた）
	    #  既にある天体の綴りの違い
	    elif "yzcmi" in i:
	    	ary_sname.append("YZ CMi")
	    elif "al3gol" in i or "al2gol" in i:
	    	ary_sname.append("Algol")
	    elif "bhcvn" in i:                          # sbhcvn も含む
	    	ary_sname.append("BH CVn")
	    elif "sig2gem" in i or "siggem" in i or "sigma2gem" in i:
	    	ary_sname.append("sig Gem")
	    elif "hr41099" in i:
	    	ary_sname.append("HR1099")
	    elif "v0773tau" in i:
	    	ary_sname.append("V773 Tau")
	    elif "v0835her" in i or "v2835her" in i:
	    	ary_sname.append("V835 Her")
	    elif "iiprg" in i:
	    	ary_sname.append("II Peg")
	    elif "imprg" in i:
	    	ary_sname.append("IM Peg")
	    elif "uxsri" in i:
	    	ary_sname.append("UX Ari")
	    elif "alrac" in i:
	    	ary_sname.append("AR Lac")
	    elif "brtalib" in i:
	    	ary_sname.append("Beta Lib")
	    elif "bu2cet" in i:
	    	ary_sname.append("BU Cet")
	    #  表に無かった天体
	    elif "gamcas" in i:                         # gamcas2 も含む
	    	ary_sname.append("gam Cas")
	    elif "iottri" in i:
	    	ary_sname.append("iot Tri")
	    elif "v0837tau" in i or "v837tau" in i:
	    	ary_sname.append("V837 Tau")
	    elif "evlac" in i:
	    	ary_sname.append("EV Lac")
	    elif "aflep" in i:
	    	ary_sname.append("AF Lep")
	    elif "dhleo" in i:
	    	ary_sname.append("DH Leo")
	    elif "11lmi" in i:
	    	ary_sname.append("11 LMi")
	    elif "eieri" in i:
	    	ary_sname.append("EI Eri")
	    elif "eperi" in i:
	    	ary_sname.append("EP Eri")
	    elif "etahya" in i or "7hya" in i:          # 7 Hya = eta Hya
	    	ary_sname.append("eta Hya")
	    elif "42peg" in i:
	    	ary_sname.append("42 Peg")
	    elif "bcpsc" in i:
	    	ary_sname.append("BC Psc")
	    elif "eopsc" in i:
	    	ary_sname.append("EO Psc")
	    elif "21crt" in i:
	    	ary_sname.append("21 Crt")
	    elif "betelgeuse" in i:
	    	ary_sname.append("Betelgeuse")
	    else:
	        ary_sname.append(np.nan)
	#目的星と判断されているが目的星ではないデータを区別する
	#New, Star_type=='Object' and Star_name=='Nan' : Star_type='Other' :
	ary_stype_new=[]
	for i, j in zip(ary_stype, np.array(ary_sname).astype(str)):
	    if i=='Object' and j=='nan':
	        ary_stype_new.append('Other')
	    else:
	        ary_stype_new.append(i)
	        
	df_info['Star_name']=ary_sname
	df_info['Star_type']=ary_stype_new
	print('Star types ->', df_info['Star_name'].unique())
	#fitsを読んで露光時間、観測時間を抽出
	ary_all_fits
	ary_exp=[] #露光時間
	ary_stt=[] #撮像スタート時間
	for i in ary_all_fits:
	    fits = ft.open(i)
	    exp = fits[0].header['EXPTIME']
	    stt_T = fits[0].header['DATE-OBS']
	    stt=stt_T.replace('T', ' ').replace('-','/')
	    ary_exp.append(float(exp)) # (2026/12/12 S.Urabe) 0.5 秒などの端数の露光に対応（研究室版 df_info_v8 と同じ）。以前は int で切り捨てていた
	    ary_stt.append(stt)
	    
	df_info['EXP-Time(sec)']=ary_exp
	df_info['OBS-START_UTtime']=ary_stt

	#comp, flat, std_star, 対応露光時間のdarkがあるかCheck
	from colorama import Fore, Back, Style #出力は色付きで
	#File_name, Star_name内の文字列から、同じ名前を1つに　統一したarray作成
	ary_head = df_info['Head_name'].unique()
	ary_stype_new = df_info['Star_type'].unique()
	#COMP, FLAT, std_Starの存在確認
	iscomp=len([i for i in ary_head if i == 'comp']) > 0
	isflat=len([i for i in ary_head if i == 'flat']) > 0
	isstandard=len([i for i in ary_stype_new if i == 'Standard']) > 0
	#今回観測した星たちの露光時間の種類
	df_undark=df_info.loc[df_info['Star_type']!='Other']
	ary_undark_exp=df_undark.loc[df_info['Head_name']!='dark']['EXP-Time(sec)'].unique( )
	
	ary_dark_exp=df_info.loc[df_info['Head_name'] .str.contains('dark')]['EXP-Time(sec)'].unique( )
	def _has_dark(e):  # (2026/12/30) 露光時間の比が dark_factor 以内の dark があれば使う
	    return any(d > 0 and e > 0 and max(e / d, d / e) <= dark_factor for d in ary_dark_exp) or e in ary_dark_exp
	ary_isdark=[]
	for i in ary_undark_exp:
	    ary_isdark.append(_has_dark(i))
	isdark=np.where(bool(False) in ary_isdark, bool(False), bool(True))
	#確認sitaStatusの報告
	#どれかがFalseならエラー吐いてスクリプト終了必要あり
	message='==File Exist Check== \n COMP: ' + str(iscomp) + ' \n FLAT: ' + str(isflat) + '  \n Standard_Star: ' + str(isstandard) + ' \n DARK: ' + str(isdark)
	print(Fore.BLUE + message + Style.RESET_ALL )
	if iscomp and isflat and isdark and (isstandard or allow_no_std):
	    print('Calibration file is OK' if isstandard else 'Calibration file is OK（標準星は無いので、波長較正までで止める）')
	    for f in ('LACK.log', 'LACK.json'): #前に走らせた時のLACK.logが残っていれば消す。
	        if os.path.isfile(f):
	            os.remove(f)
	else: #解析ErrorするのでLACK.logを作って目印を残す
		import json  # (2026/12/12 S.Urabe) 何が欠けているかを機械が読める形でも残す（cal_borrow.py が、ほかの夜から借りるのに使う）
		json.dump(dict(comp=bool(iscomp), flat=bool(isflat), standard=bool(isstandard), dark=bool(isdark),
		               dark_missing_exp=sorted(float(e) for e in ary_undark_exp if not _has_dark(e)),
		               n_object=int(sum(1 for t in ary_stype_new if t == 'Object'))), open('LACK.json', 'w'))
		print(Fore.RED + '=== CAUTION!! Calibration file is lacking ===' + Style.RESET_ALL )
		errlog = open('LACK.log','w')
		errlog.write(message)
		if isdark:
			errlog.close()
		else:
			print('undark ->', np.sort(ary_undark_exp))
			print('  dark ->', np.sort(ary_dark_exp))
			lst_undark_exp=ary_undark_exp.tolist()
			for val in ary_dark_exp:
				if val in lst_undark_exp:
					lst_undark_exp.remove(val)
			ary_undark_exp_rmd=np.array(lst_undark_exp)
			print('Lacked dark_fits is {0}'.format(ary_undark_exp_rmd))
			errlog.write('\n'+str(ary_undark_exp.tolist()))
			errlog.write('\n'+str(ary_dark_exp.tolist()))
			errlog.close()
		return

	#medianするファイル名の行を追加
	# COMPの平均化File名作成
	exp_comp=df_info.loc[df_info['Head_name']  == 'comp', 'EXP-Time(sec)'].iloc[0]
	df_comp=pd.DataFrame(np.zeros((1,num_columns)) )
	df_comp[:] = np.nan
	df_comp.columns=df_info.columns
	df_comp['Head_name']='comp_median'
	df_comp['EXP-Time(sec)']=exp_comp
	df_comp['First_name']='comp_median_' + fmt_exp(exp_comp) + 's.csv'
	# FLATの平均化File名作成
	exp_flat=df_info.loc[df_info['Head_name']  == 'flat', 'EXP-Time(sec)'].iloc[0]
	df_flat=pd.DataFrame(np.zeros((1,num_columns)) )
	df_flat[:] = np.nan
	df_flat.columns=df_info.columns
	df_flat['Head_name']='flat_median'
	df_flat['EXP-Time(sec)']=exp_flat
	df_flat['First_name']='flat_median_' + fmt_exp(exp_flat) + 's.csv'
	# 標準星の平均化File名作成
	if isstandard:  # (2026/12/12 S.Urabe) 標準星が無い夜（allow_no_std）は標準星の中央値の行を作らない
	    exp_stand=df_info.loc[df_info['Star_type']  == 'Standard', 'EXP-Time(sec)'].iloc[0]
	    name_stand=df_info.loc[df_info['Star_type']  == 'Standard', 'Star_name'].iloc[0]
	    df_stand=pd.DataFrame(np.zeros((1,num_columns)) )
	    df_stand[:] = np.nan
	    df_stand.columns=df_info.columns
	    df_stand['Head_name']='standard_median'
	    df_stand['EXP-Time(sec)']=exp_stand
	    df_stand['First_name']='standard_median_' + fmt_exp(exp_stand) + 's.csv'
	    df_stand['Star_type']='Standard_median'
	    df_stand['Star_name']=name_stand
#多分ここいじればV5対応できるはず
	    ary_stand_stt=[] #撮像スタート時間
	    stand_stt_base=datetime.datetime.strptime(df_info.loc[df_info['Star_type']  == 'Standard', 'OBS-START_UTtime'].iloc[0], "%Y/%m/%d %H:%M:%S")
	    stand_num=(df_info['Star_type']  == 'Standard').sum()
	    stand_stt_delta_median=datetime.timedelta(0)
	    for stand in df_info.loc[df_info['Star_type']  == 'Standard', 'OBS-START_UTtime'].iloc :
	    	#print(stand)
	    	stand_stt=datetime.datetime.strptime(stand, "%Y/%m/%d %H:%M:%S")
	    	#print(stand_stt)
	    	stand_stt_delta = (stand_stt - stand_stt_base)/stand_num
	    	#print(stand_stt_delta)
	    	stand_stt_delta_median = stand_stt_delta_median + stand_stt_delta

	    stand_stt_median = str(stand_stt_base + stand_stt_delta_median).replace("-","/")

	    df_stand['OBS-START_UTtime']=stand_stt_median
	else:
	    df_stand=pd.DataFrame(columns=df_info.columns)
	#Darkそれぞれの露光時間の平均化File名作成
	ary_darks_head=[]
	ary_darks_exp=[]
	ary_darks_first=[]
	df_darks=pd.DataFrame(np.zeros((len(ary_undark_exp),num_columns)) )
	df_darks[:] = np.nan
	df_darks.columns=df_info.columns
	ary_darks_exp=ary_undark_exp
	for i in ary_darks_exp:
	    ary_darks_head.append('dark_median')
	    ary_darks_first.append('dark_median_'+fmt_exp(i)+'s.csv')
	df_darks['Head_name']=ary_darks_head
	df_darks['EXP-Time(sec)']=ary_darks_exp
	df_darks['First_name']=ary_darks_first
	#addするdf作成とそれに準ずる名前作成
	df_add=pd.concat([d for d in [df_comp, df_flat, df_stand, df_darks] if len(d)])  # pandas 2 対応（2026/12/03）
	ary_add=df_add['First_name']
	df_add['Name_dark']=[s.replace('.csv', '_dark.csv') for s in ary_add]
	df_add['Name_flat']=[s.replace('.csv', '_flat.csv') for s in ary_add]
	df_add['Name_1dim']=[s.replace('.csv', '_1dim.csv') for s in ary_add]
	df_add['Name_1dim_comp']=[s.replace('.csv', '_1dim_comp.csv') for s in ary_add]
	df_add['Name_wave']=[s.replace('.csv', '_wave.csv') for s in ary_add]
	#足し合わせ
	df_info = pd.concat([df_info, df_add])  # pandas 2 対応（2026/12/03）
	#解析に出てこない余分なColumnsに該当する名前を削除
	df_info.loc[df_info['Head_name'] == 'dark', 'Name_dark':] = np.nan
	df_info.loc[df_info['Head_name'] == 'comp', 'Name_dark':] = np.nan
	df_info.loc[df_info['Head_name'] == 'flat', 'Name_dark':] = np.nan
	df_info.loc[(df_info['Head_name'] .notnull())&(df_info['Star_type'] == 'Standard'), 'Name_dark':] = np.nan
	df_info.loc[df_info['Head_name'] == 'dark_median', 'Name_dark':] = np.nan
	df_info.loc[df_info['Head_name'] == 'flat_median', 'Name_flat':] = np.nan
	df_info.loc[df_info['Head_name'] == 'comp_median', 'Name_1dim':] = np.nan
	df_info.loc[df_info['Head_name'] == 'standard_median', 'Name_spec':] = np.nan
	df_info.loc[df_info['Star_type'] == 'Other', 'Name_dark':] = np.nan
	# (2026/12/30) 名前に dark などを含む試し撮り（2016-12-21 の darktest）は、天体でも較正画像でもないので解析しない
	df_info.loc[(df_info['Status'] == 'raw') & df_info['Star_type'].isnull(), 'Name_dark':] = np.nan
	df_info.to_csv(output)
	os.chdir('..')
	print('Success to make df_info')

if __name__ == "__main__":
	arg1 = sys.argv[1]
	make(arg1)


