#ana_scat.py

#ver 5.0 2022/09/22 E. Goto 
#           波長較正の方法に追記（mkspec_v5.py に対応）

#ver 5.0.1 2022/10/09 N.Nemoto
#           scat仮ディレクトリに対応 & phase11:1日積算平均化の引数の修正

#ver 5.1 2022/11/05 N.nemoto
#           標準星の太陽系重心補正に対応(修正箇所はdf_infoで平均化ファイルに時刻情報の追加)

#ver 6 2022/12/13 N.nemoto
#           エラー時に終了せず、logに記録の上スキップする機能の追加

#ver 7 2026/12/02 S. Urabe
#           波長較正を比較光全体の同時フィットに置き換え（mkspec_v6.py / wavecal_atlas.py に対応）
#           品質確認の結果は各夜のディレクトリの wavecal_qc.csv に書かれる
#ver 7.1 2026/12/03 S. Urabe
#           大気吸収線による天体フレームの波長補正（--telluric night|frame|off, 既定 night）
#           データの置き場所を --db で指定できるようにした
#
# ex) python anascat_v7.py 20230723 [--db /data/data/scat_alpy] [--telluric night]







#及びその後もスキップするように機能追加

#onedimでRuntimeError
#波長校正でもでRuntimeError
#
# ex)python ana_scat.py 20210207
import sys
import os
import pandas as pd
from anapy_commands import mkspec_v6 as mkspec
#from anapy_commands import df_info_v5_1 as df_info


#この後の処理で各fileで処理できたかの結果を書き込むLOG作成(成功)
def wlog(name):
    fle='anascat.log'
    w='Success to make '+name+'\n'
    f = open(fle, 'a')
    f.write(w)
    f.close()
#この後の処理で各fileで処理できたかの結果を書き込むLOG作成(失敗)
def wlog_f(name):
    fle='anascat.log'
    w='Failed to make '+name+'\n'
    f = open(fle, 'a')
    f.write(w)
    f.close()

#tryで分岐して失敗の処理検討中
def onedim(in_1dim, rx_index, comp, out_1dim, out_1dim_comp):
    try:
        mkspec.onedim(in_1dim, rx_index, comp, out_1dim, out_1dim_comp)
    except RuntimeError:

        wlog_f(out_1dim)
    else:
        wlog(out_1dim)
#tryで分岐して失敗の処理検討中
def wave(in_wave, in_wave_comp, date_time, out_wave, Star_name, telluric='night'):
    try:
        res = mkspec.wave(in_wave, in_wave_comp, date_time, out_wave, Star_name, telluric=telluric)
    except RuntimeError:
        wlog_f(out_wave)
        return None
    else:
        wlog(out_wave)
        return res

class _PhaseTimer:
    """各 Phase の所要時間を anascat_time.csv（夜のディレクトリ）に記録する。"""
    def __init__(self, dir_date):
        import time
        self.time = time.perf_counter; self.dir_date = dir_date; self.t0 = None; self.name = None; self.rows = []
    def start(self, name):
        self.stop()
        print('*** ' + name)
        self.name, self.t0 = name, self.time()
    def stop(self):
        if self.name is not None:
            dt = self.time() - self.t0
            self.rows.append(dict(dir_date=self.dir_date, phase=self.name, sec=round(dt, 2)))
            print('    ({:.1f} s)'.format(dt))
            self.name = None
    def write(self, path='anascat_time.csv'):
        self.stop()
        if self.rows:
            pd.DataFrame(self.rows).to_csv(path, mode='a', header=not os.path.exists(path), index=False)


def ana(dir_date, dir_DB=None, telluric='night', upto=12):

    # import os
    # import pandas as pd

    # 初期設定; 各自の解析環境の数字を入力
    if dir_DB is not None:
        pass
    elif os.path.isdir('/Users/pro-tsuboi2/'):
        dir_DB = '/Users/pro-tsuboi2/Desktop/Share/SCAT_QL' #pro-tsuboi2用
    elif os.path.isdir('/data/data/scat_alpy/'+str(dir_date)):
        dir_DB = '/data/data/scat_alpy' #maxi-tsuboi用
    elif os.path.isdir('/media/tsuboilab/2eb84b7f-a4bc-4f2f-9ccf-da871371dbe6/data/scat_alpy_kari/'+str(dir_date)):
        dir_DB = '/media/tsuboilab/2eb84b7f-a4bc-4f2f-9ccf-da871371dbe6/data/scat_alpy_kari' #maxi-tsuboi用
    #dir_DB = '/data/data/scat_alpy' #maxi-tsuboi用
    # 解析パラメータの定義
    pixx_min = 500
    pixx_max = 2749
    pixy_min = 800
    pixy_max = 1350
    #dir_date = sys.argv[1]
    rx_index = pd.RangeIndex(start=pixx_min, stop=pixx_max, step=1)


    # 0. 準備
    try:
        from colorama import Fore, Back, Style #出力は色付きで
        print(Fore.RED + '===== {0} ====='.format(dir_date) + Style.RESET_ALL )
    except ImportError:
        print('===== {0} ====='.format(dir_date))
    os.chdir(dir_DB)
    #from anapy_commands import mkspec_v6 as mkspec 

    # 1. df_infoを作成し、Fileの有無を確認
    T = _PhaseTimer(dir_date)
    T.start('Phase1: Making df_info')
    from anapy_commands import df_info_v5 as df_info
    df_info.make(dir_date)
    # df_infoが作成できず、LACK.logがあればana_scat.pyを中止する
    if os.path.isfile('LACK.log'):
        os.chdir('..')
        return
    #else:
        #os.getcwd()
        #df_info = pd.read_csv('df_info.csv', index_col=0)
    os.chdir(dir_date)
    df_info = pd.read_csv('df_info.csv', index_col=0)


        
    # 2. 全体をトリミング
    if upto < 2:
        T.write(); os.chdir('..'); return
    T.start('Phase2: Trimming All fits')
    df_trim = df_info[df_info['Status'] == 'raw']
    for in_trim, out_trim in zip(df_trim['First_name'], df_trim['Name_trim']):
        mkspec.trim(in_trim, out_trim, pixx_min, pixx_max, pixy_min, pixy_max)

    # 3. ダーク、comp、flat、標準星の平均化File作成
    if upto < 3:
        T.write(); os.chdir('..'); return
    T.start('Phase3: Making Median data')
    df_medn = df_info[df_info['Head_name'].str.contains('median')]
    for in_medn_hn, in_medn_exp, out_medn in zip(df_medn['Head_name'], df_medn['EXP-Time(sec)'], df_medn['First_name']):
        in_medn_key=in_medn_hn.split('_')[0]
        if in_medn_key == 'standard':
            df_in_medn=df_info[df_info['Star_type'] == 'Standard']
        else:
            df_in_medn_totyu=df_info[df_info['Head_name'] == in_medn_key]
            df_in_medn=df_in_medn_totyu[df_in_medn_totyu['EXP-Time(sec)'] == in_medn_exp ]
        ary_in_medn=df_in_medn['Name_trim'].values
        #print(out_medn, ary_in_medn)
        mkspec.medn(ary_in_medn, out_medn)

    # 4. comp, flat, 標準星, 目的星をdark引き
    if upto < 4:
        T.write(); os.chdir('..'); return
    T.start('Phase4: Making dark subtracted data')
    df_dsub = df_info[df_info['Name_dark'].notnull()]
    # 4-1.目的星inputは'Name_trim'から
    df_dsub_ob = df_dsub[df_dsub['Name_trim'].notnull()]
    for in_dsub, out_dsub, exp_dsub in zip(df_dsub_ob['Name_trim'], df_dsub_ob['Name_dark'], df_dsub_ob['EXP-Time(sec)'] ):
        dark='dark_median_' + str(exp_dsub) + 's.csv'
        mkspec.dsub(in_dsub, out_dsub, dark)
    # 4-2.comp,flat,stdのinputは'File_name'から
    df_dsub_medi = df_dsub[df_dsub['Head_name'].str.contains('median')]
    for in_dsub, out_dsub, exp_dsub in zip(df_dsub_medi['First_name'], df_dsub_medi['Name_dark'], df_dsub_medi['EXP-Time(sec)'] ):
        dark='dark_median_' + str(exp_dsub) + 's.csv'
        mkspec.dsub(in_dsub, out_dsub, dark)

    # 5. 標準星, 目的星, compをflat割り
    if upto < 5:
        T.write(); os.chdir('..'); return
    T.start('Phase5: Making flat divided data')
    df_fdiv = df_info[df_info['Name_flat'].notnull()]
    flat=df_info[df_info['Head_name']=='flat_median']['Name_dark'][0]
    for in_fdiv, out_fdiv in zip(df_fdiv['Name_dark'], df_fdiv['Name_flat'] ):
        mkspec.fdiv(in_fdiv, out_fdiv, flat)

    # 6. 星を1次元化+対応compを1次元化
    if upto < 6:
        T.write(); os.chdir('..'); return
    T.start('Phase6: Making 1dimention data')
    df_1dim = df_info[df_info['Name_1dim'].notnull()]
    comp=df_info[df_info['Head_name']=='comp_median']['Name_flat'][0]
    for in_1dim, out_1dim, out_1dim_comp in zip(df_1dim['Name_flat'], df_1dim['Name_1dim'], df_1dim['Name_1dim_comp']):
        #mkspec.onedim(in_1dim, rx_index, comp, out_1dim, out_1dim_comp)
        #wlog(out_1dim)
        onedim(in_1dim, rx_index, comp, out_1dim, out_1dim_comp)#上記2行の統合及びエラー対応の組み込み

    #7. 星を波長校正
    if upto < 7:
        T.write(); os.chdir('..'); return
    T.start('Phase7: Making Wavelength calibrated data')
    df_info = pd.read_csv('df_info.csv', index_col=0)
    df_wave = df_info[df_info['Name_wave'].notnull()]
    #df_wave = df_wave0[df_wave0['OBS-START_UTtime'].notnull()]
    results = []
    for in_wave, in_wave_comp, date_time, out_wave in zip(df_wave['Name_1dim'], df_wave['Name_1dim_comp'], df_wave['OBS-START_UTtime'], df_wave['Name_wave']):
        if os.path.exists(in_wave):#onedimができてないやつをスキップ
            Star_name = df_info[df_info['Name_1dim'] == in_wave]['Star_name'].values[0] #太陽系重心補正の際に天体名が必要になる&観測開始時刻が必要
            #mkspec.wave(in_wave, in_wave_comp, date_time, out_wave, Star_name)
            #wlog(out_wave)
            res = wave(in_wave, in_wave_comp, date_time, out_wave, Star_name, telluric)#上記2行の統合及びエラー対応の組み込み
            if res is not None:
                results.append(res)
    # 7-2. 大気吸収線による補正（night: 天体ごとに夜の全フレームの δ から共通の補正を求めて掛ける）
    mkspec.telluric_finalize(results, telluric)

    # 8. 標準星で関数作成
    if upto < 8:
        T.write(); os.chdir('..'); return
    T.start('Phase8: Making function for flux calibration')
    from anapy_commands import func_standard_cal #func_standard_calではdeha「def」しない
    # func_standard_cal.pyの中で読み込み標準星の探し方
    # df_info=pd.read_csv('df_info.csv', index_col=0)
    # name = df_info[df_info['Head_name']=='standard_median']['Name_wave'][0]

    # 9. 強度校正
    if upto < 9:
        T.write(); os.chdir('..'); return
    T.start('Phase9: Making flux calibrated data')
    df_spec = df_info[df_info['Name_spec'].notnull()]
    func=func_standard_cal.func
    for in_spec, out_spec, exp_time in zip(df_spec['Name_wave'], df_spec['Name_spec'], df_spec['EXP-Time(sec)']):
        if os.path.exists(in_spec):#waveができてないやつをスキップ
            mkspec.spec(in_spec, out_spec, func, exp_time)

    # 10.等価幅測定
    if upto < 10:
        T.write(); os.chdir('..'); return
    T.start('Phase10: Measuring line values(EW, Flux, Continuum)')
    from anapy_commands import anaew_v6 as anaew#エラーで存在しない奴を回避する機能追加版

    line='ha'#輝線の種類
    df_info_g = df_info[df_info['Star_type']=='Object'].groupby('Star_name')#目的星をグルーピング
    for d_gp in df_info_g:
        star_name = d_gp[0]
        if star_name=='WR140' or star_name=='SWIFT J0243.6+6124':
            print('Skip Star --> ', star_name)
        else:
            anaew.ana(star_name, line, str(3), str(20))


    # 11.1日積算平均化
    if upto < 11:
        T.write(); os.chdir('..'); return
    T.start('Phase11: ')
    import mk1day_wave_fanc as mk1day_wave
    for d_gp in df_info_g:
        star_name = str(d_gp[0])
        mk1day_wave.dayswave(dir_date,star_name)

    # 12.1日積算平均化
    if upto < 12:
        T.write(); os.chdir('..'); return
    T.start('Phase12: ')
    import mk1day_avespec_v2 as mk1day_avespec
    for d_gp in df_info_g:
        star_name = str(d_gp[0])
        mk1day_avespec.daysspec(dir_date,star_name)


    T.write()
    print('=== 解析完了 {0} ==='.format(dir_date))
    os.chdir('..')

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description='SCAT (Alpy 600) の 1 夜分を一次処理から等価幅測定まで解析する')
    ap.add_argument('dir_date', help='夜のディレクトリ名（例: 20230723）')
    ap.add_argument('--db', default=None, help='夜のディレクトリが並ぶ親ディレクトリ（省略時は既知のマシンの場所を探す）')
    ap.add_argument('--telluric', default='night', choices=['night', 'trend', 'frame', 'off'],
                    help='大気吸収線による波長補正（既定 night: 天体ごとに夜で共通の補正）')
    ap.add_argument('--upto', type=int, default=12, help='この Phase まで実行する（既定 12 = 全部）')
    a = ap.parse_args()
    ana(a.dir_date, a.db, a.telluric, a.upto)
