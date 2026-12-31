#func_standard_cal.py
#強度校正で使う補正関数をつくる

#ver 1 2021/02/12 murata
# ex)

import os
import numpy as np
import pandas as pd
from scipy import interpolate

#from df_info
df_info=pd.read_csv('df_info.csv', index_col=0)
df_std = df_info[df_info['Head_name']=='standard_median']
std_wave = df_std['Name_wave'][0]
std_name = df_std['Star_name'][0]
exp_time = df_std['EXP-Time(sec)'][0]

#mask範囲
mask_start_list = [3785,3820,3870,3927,4068,4308,4820,6516,6852,7156]
mask_stop_list = [3810,3850,3915,4000,4132,4372,4900,6596,6948,7316]

#標準星の観測データ準備
sr_calib = pd.read_csv(std_wave,index_col=0,dtype={0: float}).iloc[:, 0]  # pandas 2 対応（squeeze 廃止）#波長同定後のSeries(indexがwavelength、値はcount)
sr_calib = sr_calib.loc[3700:7500]

#mask部分をdrop
sr_calib_drop = sr_calib
for j in range(10):
    start = mask_start_list[j]
    stop = mask_stop_list[j]
    sr_calib_drop = sr_calib_drop.drop(sr_calib_drop.loc[start:stop].index)
    
#線形補間
x = sr_calib_drop.index
y = sr_calib_drop
f_interp_linear = interpolate.interp1d(x, y, kind='linear')

for j in range(10):
    start = mask_start_list[j]
    stop = mask_stop_list[j]
    for i in sr_calib.loc[start:stop].index:
        # (2026/12/30) スペクトルの端がマスクの中にあると、外側に補間の足場が無い（2021 年 10 月の青い端）。
        # その画素は感度曲線に入れず、Phase 9 の外挿に任せる
        if i < x.min() or i > x.max():
            continue
        add =  f_interp_linear(i)
        sr_calib_drop.at[i] = add

sr_calib_full = sr_calib_drop.sort_index()#連続成分のSeries(indexがwavelength、値はcount)
#1秒あたりのcountにするために露光時間でわる
sr_calib_1s_full = sr_calib_full/exp_time #値はcount/sになった

#標準星のスペクトルデータ準備
stdmodel_name = '../anapy_commands/modelfit_' + std_name + '.npy'
if not os.path.exists(stdmodel_name):  # (2026/12/03) データの場所によらず、このファイルと同じディレクトリから探す
    stdmodel_name = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'modelfit_' + std_name + '.npy')
modelfit = np.load(stdmodel_name)
func_stdmodel = np.poly1d(modelfit)#標準星の連続成分(13次関数)

#観測スペクトルのindexに合わせたSeriesをつくる
sr_model_onfit = pd.Series()
for i in sr_calib_full.index:
    model_fluxdens = func_stdmodel(i)
    sr_model_onfit.at[i] = model_fluxdens

#感度曲線Seriesをだす
sr_sensfunc = pd.Series()
for i in sr_calib_1s_full.index:
    ratio = sr_model_onfit.at[i]/sr_calib_1s_full.at[i]#本物フラックス/観測count
    sr_sensfunc.at[i] = ratio

func = sr_sensfunc

