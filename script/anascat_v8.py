#anascat_v8.py

#ver 8 2026/12/03 S. Urabe
#           anascat_v7 と同じ結果を速く出す版（mkspec_v7.py を使う）
#           ・Phase 2〜5（trim / median / dark 引き / flat 割り）は較正用の画像だけを作り、
#             天体フレームは Phase 6 で fits から 1 次元化までメモリ上で続けて処理する（途中の CSV を書かない）
#           ・Phase 6, 7 をフレームごとに並列に実行する（--jobs）
#           ・確認用の図は --no-plots で省略できる
#           ・各 Phase の所要時間を夜のディレクトリの anascat_time.csv に記録する
#ver 8.2 2026/12/12 S. Urabe
#           研究室版 anascat_v10〜v18（H. Ogaki）から 3 件を取り込み: 観測地点の経度の誤記（anaew_v6, mkspec_v6）、
#           ファイル名の大文字・小文字によらない天体名の判定と露光時間の小数への対応（df_info_v5）。名前の表に 36 の綴りを追加
#ver 8.3 2026/12/14 S. Urabe
#           青い側（Hβ〜Hδ）の波長解が一部のフレームで局所解に落ちる問題を直す（ana_scat Issue #2）。天体ごとに候補の解を最大 4 つ作り、
#           全フレームをそれぞれから解いて、星の光球の吸収線で青い側の目盛りが赤い側と最も合う候補を採る（線が見えない星は
#           Hγ・Hβ の位置が最もそろう候補）。Phase 7。--cold-wavecal で ver 8.2 と同じ解き方。候補と選んだ理由は wavecal_blue_cands.csv
#           較正用フレームが欠けた夜も止めない: dark・flat・comp は近い夜から借り（cal_borrow.py、borrowed_cal.csv に記録）、
#           標準星が無い夜は波長較正までで止める（Phase 8〜10 を飛ばす）。--no-borrow で以前と同じく止める
#ver 8.3.1 2026/12/30 S. Urabe
#           途中で止まっていた 35 夜を直す。成功していた夜の計算は変えない:
#           ・光の入った dark・点いていない flat を除き、近い夜から借りる（cal_check.py、BADCAL.log）。借りるときはカメラが同じ夜に限る
#           ・ATIK-420 で撮った夜（2018-10-30〜11-07）の画像の範囲と波長解に対応
#           ・星が写っていないフレーム、標準星の失敗、Hα の当てはめの失敗で、夜ごと止まらない
#ver 8.3.2 2026/12/30 S. Urabe
#           青い側（Hβ〜Hδ）が 2020-02〜2022-04 のほぼ全夜で約 30 Å ずれていたのを直す（wavecal_atlas.py の MASTER_C の説明）。
#           青い解の出発点を、赤い解の外挿 ＋ 固定の補正から、Hα からの画素の距離で決まる全夜共通の曲線に変え、比較光の線が太い夜ほど
#           曲線の近くに強く縛る。Hα 側（5950 Å より赤い側）の出発点と解は変えない
#
# ex) python anascat_v8.py 20230723 [--db /data/data/scat_alpy] [--telluric night_split] [--jobs 8] [--no-plots] [--save-2d]
import sys
import os
import json
import time
# 並列に動かす子プロセスでは、numpy の行列計算を 1 スレッドにする（8 プロセス × 多スレッドで CPU を取り合うのを防ぐ）。
# 子プロセスは起動時にこの環境変数を受け継いでから numpy を読み込む。
_THREAD_VARS = ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
# (2026/12/12) 子プロセスは必ず新しく起動する（spawn）。Linux の既定の fork では、親で読み込んだ numpy の行列計算のスレッド（コア数ぶん）を
# 子がそのまま引き継ぎ、上の「1 スレッドにする」設定が効かない。maxi-tsuboi（12 コア）で 11 並列にしたら約 130 本のスレッドが
# 取り合って Phase 7 がほとんど進まなかった。Mac の既定は spawn なので、Mac での結果は変わらない。
_MP = multiprocessing.get_context('spawn')

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anapy_commands import mkspec_v7 as mkspec
from anapy_commands import mkspec_v6
from anapy_commands import telluric_corr, photo_check

# 解析パラメータ（v7 と同じ）
PIXX_MIN, PIXX_MAX, PIXY_MIN, PIXY_MAX = 500, 2749, 800, 1350


def wlog(name, ok=True):
    with open('anascat.log', 'a') as f:
        f.write(('Success to make ' if ok else 'Failed to make ') + name + '\n')


class PhaseTimer:
    """各 Phase の所要時間を記録する。"""
    def __init__(self, dir_date, jobs):
        self.dir_date, self.jobs, self.name, self.rows = dir_date, jobs, None, []

    def start(self, name):
        self.stop()
        print('*** ' + name, flush=True)
        self.name, self.t0 = name, time.perf_counter()

    def stop(self):
        if self.name is not None:
            dt = time.perf_counter() - self.t0
            self.rows.append(dict(dir_date=self.dir_date, version='v8', jobs=self.jobs, phase=self.name, sec=round(dt, 2)))
            print('    ({:.1f} s)'.format(dt), flush=True)
            self.name = None

    def write(self, path='anascat_time.csv'):
        self.stop()
        if self.rows:
            pd.DataFrame(self.rows).to_csv(path, mode='a', header=not os.path.exists(path), index=False)


# ---------------------------------------------------------------- 並列の作業（子プロセス）
_CAL = None
_OPT = None


def _init_worker(cal, opt, coords):
    global _CAL, _OPT
    _CAL, _OPT = cal, opt
    import matplotlib
    matplotlib.use('Agg')
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    for k, (ra, dec) in coords.items():           # 天体座標は親で 1 回だけ問い合わせて配る
        mkspec_v6._COORD_CACHE[k] = SkyCoord(ra * u.deg, dec * u.deg)


def _job_onedim(job):
    """1 フレーム: fits → trim → dark 引き → flat 割り → 1 次元化。"""
    name_flat, first_name, exp, name_trim, name_dark, name_1dim, name_1dim_comp = job
    try:
        if first_name is None:                     # 標準星の中央値は較正の段階で作ってある
            arr = _CAL['std_flat']
        else:
            arr = mkspec.reduce_frame(first_name, exp, _CAL, PIXX_MIN, PIXX_MAX, PIXY_MIN, PIXY_MAX,
                                      _OPT['save2d'], name_trim, name_dark, name_flat)
        r = mkspec.onedim(arr, _CAL['rows'], _CAL['cols'], _CAL['comp_flat'], name_1dim, name_1dim_comp, plots=_OPT['plots'])
    except (RuntimeError, KeyError, ValueError, IndexError) as e:
        # (2026/12/30) 星が写っていないフレームでは、星の位置の直線が画像の外に出て KeyError になる。以前は夜ごと止まっていた
        r = dict(ok=False, error='{}: {}'.format(type(e).__name__, e), redchi2_1dim=np.nan, sig1500=np.nan)
        print('  [1dim] 1 次元化できないので除く: {} （{}）'.format(name_1dim, r['error']), flush=True)
    print(name_1dim, flush=True)
    return name_flat, name_1dim, r


# (2026/12/14–15 ver 8.3) 青い側（Hβ〜Hδ）の波長解の局所解を避ける（ana_scat Issue #2）。
# 青い解は出発点によって Hγ が ~1 px、Hβ が数 px 違う答えに落ちる。残差（rel_resid）の差はわずかで、残差最小が正しいとは限らない。
# 同じ天体・同じ夜のフレームの比較光はほぼ同じ（Hα の位置のばらつき 0.01 px）なので、天体ごとに 1 つの解の「谷」にそろえ、
# どの谷にするかは星の光球の吸収線で選ぶ:
#   1. 候補: 天体ごとに時間の離れた最大 3 フレーム（最初・真ん中・最後）を 5 つの出発点から 1 から解く。成功した解のうち
#      3900–5700 Å の位置が _SAME_PX より離れたもの（別の谷）を、残差の小さい順に最大 _N_CANDS 個
#   2. 全フレームを、各候補の解から始めて解く
#   3. 候補ごとに天体の全フレームを積み重ね、光球の吸収線で E（青い窓と赤い窓の速度の差を波長に直したもの。photo_check.py）を測り、
#      まず全フレームで Hγ・Hβ の位置が最もそろう候補を選び（ばらつきが同程度なら残差の合計が小さい方）、Σ(E/誤差)² が
#      それより _PHOTO_DCHI2 以上小さい候補があれば、Σ(E/誤差)² が最小の候補に乗り換える。乗り換え先は、そろい方が最もよい候補から
#      _SPREAD_TOL 以内の候補に限る（2023-10-28 の II Peg では、光球の線でよく合う候補から始めると 36 枚中 5〜9 枚が別の谷に落ちた）。光球の線が見えない星
#      （高温の星・S/N が低い夜。積み重ねた赤い窓の r < 0.5）は、そろい方だけで選ぶ。
#      (2026-12-15) 2023-10-28 の UX Ari では最もそろう候補の E_Hγ が +1.7 Å で、光球の線で乗り換えた
# 1 の（候補フレーム × 出発点）と 2 のフレームは、天体をまたいでまとめて並列に解くので、基準フレームを解く間にほかの並列が待たない。
_BLUE_STARTS = (-4.0, -2.0, 0.0, 2.0, 4.0)
_N_CANDS = 4
_SAME_PX = 0.1     # 候補の解を同じ谷とみなす、3900–5700 Å の位置の差の最大 [px]
_SPREAD_TOL = 0.1    # 光球の線で選べるのは、Hγ・Hβ の標準偏差の和が最小の候補より、これ以内の候補だけ [px]
_PHOTO_DCHI2 = 4.0   # 光球の線の Σ(E/誤差)² がこれより小さくなる候補があれば乗り換える（約 2σ）
_MAX_STACK = 40   # E を測るときに積み重ねるフレームの最大数（時刻の等間隔に選ぶ）


def _job_blue_start(job):
    """候補作り: 1 つの候補フレームの比較光を、1 つの出発点から解く。"""
    star, cname, in_comp, sh = job
    try:
        r = mkspec.blue_start(in_comp, sh)
    except Exception as e:
        print('  [wave] blue start failed: ' + in_comp + ' ' + str(sh) + ': ' + str(e), flush=True)
        r = dict(ok=False, rel=np.inf, pix=None, red=None, blue=None)
    return dict(star=star, cand=cname, start=sh, **r)


def _job_wave(job):
    """1 フレームを波長較正する。warm: None なら 1 から解く（--cold-wavecal。ver 8.2 と同じ）。
    dict なら red（赤い解の出発点）と cands（青い解の候補 [(名前, theta・active), ...]）。"""
    in_wave, in_comp, date_time, exp, out_wave, star, warm = job
    try:
        res, _ = mkspec.wave(in_wave, in_comp, date_time, exp, out_wave, star, telluric=_OPT['telluric'], plots=_OPT['plots'],
                             prev=warm['red'] if warm else None, blue_cands=warm['cands'] if warm else None)
    except Exception as e:
        print('  [wave] failed: ' + out_wave + ': ' + str(e), flush=True)
        res = dict(name_wave=out_wave, failed=True)
    print(out_wave, flush=True)
    return res


def _choose_blue(rs):
    """同じ天体のフレームの結果 rs（それぞれ blue_alt を持つ）から、使う青い解の候補を 1 つ選ぶ。
    戻り値: (候補の名前, {候補: (Hγ・Hβ の位置の標準偏差の和 [px], 残差の合計, 成功したフレーム数)})。"""
    names = list(rs[0]['blue_alt'])
    score = {}
    for c in names:
        a = [r['blue_alt'][c] for r in rs]
        ok = [x for x in a if x['ok']]
        if not ok:
            score[c] = (np.inf, np.inf, 0); continue
        sd = 0.0                                  # 標準偏差（一部のフレームだけ別の谷に落ちる候補も見逃さない）
        if len(ok) > 1:
            for k in ('Hg', 'Hb'):
                sd += float(np.std([x['pix'][k] for x in ok]))
        score[c] = (sd, float(sum(x['rel'] for x in ok)), len(ok))
    # 成功したフレームが多い候補を優先し、その中でばらつき（0.02 px 刻みで丸める）→ 残差の合計の順に小さいもの
    best = min(names, key=lambda c: (-score[c][2], round(score[c][0] / 0.02), score[c][1]))
    return best, score


# ---------------------------------------------------------------- 本体
def ana(dir_date, dir_DB=None, telluric='night_split', upto=12, jobs=None, plots=True, save2d=False, start=1, borrow=True, warm=True):
    jobs = jobs or max(1, min(8, (os.cpu_count() or 2) - 1))
    if dir_DB is None:
        for d in ['/Users/pro-tsuboi2/Desktop/Share/SCAT_QL', '/data/data/scat_alpy',
                  '/media/tsuboilab/2eb84b7f-a4bc-4f2f-9ccf-da871371dbe6/data/scat_alpy_kari']:
            if os.path.isdir(os.path.join(d, str(dir_date))):
                dir_DB = d
                break
    dir_DB = os.path.abspath(dir_DB)
    print('===== {0} ===== (jobs={1}, plots={2}, telluric={3})'.format(dir_date, jobs, plots, telluric))
    os.chdir(dir_DB)
    T = PhaseTimer(dir_date, jobs)

    # 1. df_info を作成し、File の有無を確認（v7 と同じ）
    if start <= 1:
        T.start('Phase1: Making df_info')
        from anapy_commands import df_info_v5 as df_info_mod
        from anapy_commands import cal_borrow
        night_dir = os.path.join(dir_DB, str(dir_date))
        lack_json = os.path.join(night_dir, 'LACK.json')
        cal_borrow.clear(night_dir)
        # (2026/12/12 ver 8.2) 標準星が無くても止めない（波長較正までで止める）。dark・flat・comp が欠けていれば、
        # 目的星を撮っている夜に限って、近い夜から借りて df_info を作り直す（借りた flat・comp の露光の dark が要ることがあるので最大 3 回）。
        for _ in range(3):
            df_info_mod.make(dir_date, allow_no_std=True)
            os.chdir(dir_DB)                       # df_info_v5 は止まると夜のディレクトリにいるまま戻るので、そろえる
            if not os.path.isfile(lack_json):
                break
            with open(lack_json) as f:
                lack = json.load(f)
            if lack['n_object'] == 0 or not borrow or not cal_borrow.borrow(dir_DB, dir_date, lack):
                break
        # (2026/12/30) 借りられる dark が無ければ、その夜の露光の近い dark（2 倍以内）で代用する（2019-12-23 の 480 秒）。
        # 暗電流は小さく（600 秒と 3 秒の dark の差は ~20 ADU）、一様な差はスカイ引きで消える
        if os.path.isfile(lack_json) and borrow:
            with open(lack_json) as f:
                lack = json.load(f)
            if lack['n_object'] and lack['comp'] and lack['flat'] and lack['dark_missing_exp']:
                df_info_mod.make(dir_date, allow_no_std=True, dark_factor=2.0)
                os.chdir(dir_DB)
        # 較正画像が欠けていれば df_info_v5 は夜のディレクトリに LACK.log を書く。
        # (2026/12/12) 以前は終了コード 0 で終わっていたので、全夜を流すスクリプトが成功と区別できなかった。終了コード 3 で知らせる。
        if os.path.isfile(os.path.join(night_dir, 'LACK.log')):
            print('較正画像が欠けているので止めます: ' + os.path.join(night_dir, 'LACK.log'), flush=True)
            return 'lack'
    os.chdir(dir_date)
    try:
        _run(T, dir_date, telluric, upto, jobs, plots, save2d, start, warm)
    finally:
        T.write()
        os.chdir('..')


def _single_thread_children(jobs):
    if jobs > 1:
        for v in _THREAD_VARS:
            os.environ[v] = '1'   # 外で別の値が設定されていても 1 にする


def _phase2to6(T, df_info, upto, jobs, opt):
    # 2〜5. 較正用の画像（dark / comp / flat / 標準星の中央値, dark 引き, flat 割り）
    T.start('Phase2-5: Making calibration frames (median, dark, flat)')
    cal = mkspec.build_calibrations(df_info, PIXX_MIN, PIXX_MAX, PIXY_MIN, PIXY_MAX, save2d=opt['save2d'])
    if upto < 6:
        return
    # 6. 天体フレームを fits から 1 次元化（並列）
    T.start('Phase6: Reducing and making 1dimention data')
    df_1dim = df_info[df_info['Name_1dim'].notnull()]
    work = []
    for r in df_1dim.itertuples():
        is_median = isinstance(r.Status, float) and np.isnan(r.Status)   # 標準星の中央値の行（Status が空）
        work.append((r.Name_flat, None if is_median else r.First_name, r._6, r.Name_trim, r.Name_dark, r.Name_1dim, r.Name_1dim_comp))
    with ProcessPoolExecutor(max_workers=jobs, mp_context=_MP, initializer=_init_worker, initargs=(cal, opt, {})) as ex:
        res6 = list(ex.map(_job_onedim, work))
    for name_flat, name_1dim, r in res6:
        df_info.loc[df_info['Name_flat'] == name_flat, 'redchi2_1dim'] = r['redchi2_1dim']
        if r['ok']:
            df_info.loc[df_info['Name_flat'] == name_flat, '1dim_sig@1500pix'] = r['sig1500']
            wlog(name_1dim)
        else:
            df_info.loc[df_info['Name_flat'] == name_flat, 'Name_1dim':] = np.nan
            wlog(name_1dim, ok=False)
    df_info.to_csv('df_info.csv')


def _run(T, dir_date, telluric, upto, jobs, plots, save2d, start=1, warm=True):
    _single_thread_children(jobs)
    df_info = pd.read_csv('df_info.csv', index_col=0)
    if upto < 2:
        return

    opt = dict(plots=plots, save2d=save2d, telluric=telluric, warm=warm)
    if start <= 6:
        _phase2to6(T, df_info, upto, jobs, opt)
        if upto < 7:
            return
        df_info = pd.read_csv('df_info.csv', index_col=0)


    # 7. 波長較正 + 大気吸収線による補正（フレームごとに並列）
    if start <= 7:
        _phase7(T, df_info, jobs, opt, telluric)
    if upto < 8:
        return
    _phase8to12(T, dir_date, upto, start, plots)


def _phase7(T, df_info, jobs, opt, telluric):
    T.start('Phase7: Making Wavelength calibrated data')
    df_wave = df_info[df_info['Name_wave'].notnull()]
    todo = [(r.Name_1dim, r.Name_1dim_comp, r._7, r._6, r.Name_wave, r.Star_name)
            for r in df_wave.itertuples() if os.path.exists(r.Name_1dim)]
    coords = {}
    for star in sorted({t[5] for t in todo}):
        c = mkspec_v6._star_coord(star)
        coords[star] = (c.ra.deg, c.dec.deg)
    with ProcessPoolExecutor(max_workers=jobs, mp_context=_MP, initializer=_init_worker, initargs=({}, opt, coords)) as ex:
        if not opt.get('warm', True):
            res7 = list(ex.map(_job_wave, [t + (None,) for t in todo]))
        else:
            res7 = _phase7_cands(ex, todo)
    ok = [r for r in res7 if not r.get('failed')]
    for r in res7:
        wlog(r['name_wave'], ok=not r.get('failed'))
    for r in ok:
        for col, v in zip(['Func_a', 'Func_b', 'Func_c', 'Func_d'], r['func']):
            df_info.loc[df_info['Name_1dim'] == r['name_1dim'], col] = v
    df_info.to_csv('df_info.csv')
    for name, key in [('wavecal_qc.csv', 'qc'), ('barycorr.csv', 'bary')]:   # 夜の全フレーム分を毎回書き直す（流し直しても重複しない）
        if ok:
            pd.DataFrame([r[key] for r in ok]).to_csv(name, index=False)
    mkspec.telluric_finalize(ok, telluric)


def _photo_by_cand(rs):
    """候補ごとに、天体のフレーム（最大 _MAX_STACK 枚）を大気の補正（night_split）と太陽系重心の補正をしてから積み重ね、
    光球の吸収線の E を測る。補正は赤い解だけで決まるので、どの候補でも同じ。"""
    ns = telluric_corr.night_solution(pd.DataFrame([r['row'] for r in rs]))
    d0, d1 = (ns['delta0_A'], ns['delta1_A_per_1000A']) if np.isfinite(ns.get('delta0_A', np.nan)) else (0.0, 0.0)
    pick = [rs[i] for i in sorted({int(round(x)) for x in np.linspace(0, len(rs) - 1, min(len(rs), _MAX_STACK))})]
    out = {}
    for c in pick[0]['blue_alt']:
        sp = []
        for r in pick:
            a = r['blue_alt'][c]
            if not a['ok']:
                continue
            lam = telluric_corr.apply_split(a['lam_obs'], d0, d1 / 1000.0, d0) * (1.0 + r['v_corr'] / photo_check.C_KMS)
            sp.append((lam, r['counts']))
        y = photo_check.stack(sp)
        out[c] = photo_check.measure(y) if y is not None else {}
    return out


def _phase7_cands(ex, todo):
    """ver 8.3 の波長較正（上の _BLUE_STARTS の説明）。ex は並列のプール、todo は _phase7 のフレームの組。"""
    by_star = {}
    for i, t in enumerate(todo):
        by_star.setdefault(t[5], []).append(i)
    jobs1 = []
    for star, idx in by_star.items():
        pick = sorted({idx[0], idx[len(idx) // 2], idx[-1]})[:_N_CANDS]
        jobs1 += [(star, todo[i][4], todo[i][1], sh) for i in pick for sh in _BLUE_STARTS]
    sols, red0 = {}, {}
    for r in ex.map(_job_blue_start, jobs1):       # 成功した解をすべて集める
        if r['blue'] is not None and r['ok']:
            sols.setdefault(r['star'], []).append(r)
        if r['red'] is not None:
            red0.setdefault(r['star'], r['red'])
    warm = {}
    for star in by_star:
        cs = []
        for r in sorted(sols.get(star, []), key=lambda r: r['rel']):   # 残差の小さい順に、別の谷だけ
            if all(np.max(np.abs(r['pixgrid'] - u['pixgrid'])) > _SAME_PX for u in cs):
                cs.append(r)
        cs = cs[:_N_CANDS]
        warm[star] = dict(red=red0.get(star), cands=[('{}@{:+.0f}'.format(r['cand'].replace('_wave.csv', ''), r['start']), r['blue']) for r in cs]) if cs else None
    res7 = list(ex.map(_job_wave, [t + (warm[t[5]],) for t in todo]))
    rows, frows = [], []
    for star, idx in by_star.items():
        rs = [res7[i] for i in idx if not res7[i].get('failed') and res7[i].get('blue_alt')]
        if not rs:
            continue
        frows += [dict(Star_name=star, Name_wave=r['name_wave'], cand=c, ok=a['ok'], rel=a['rel'], **{'pix_' + k: v for k, v in a['pix'].items()})
                  for r in rs for c, a in r['blue_alt'].items()]
        best, score = _choose_blue(rs)
        how = 'spread'
        photo = _photo_by_cand(rs) if len(score) > 1 else {}
        nmax = max(v[2] for v in score.values())
        smin = min(v[0] for v in score.values() if v[2] == nmax)
        ok_c = [c for c in score if score[c][2] == nmax and score[c][0] <= smin + _SPREAD_TOL]   # そろう候補だけ
        e = {c: photo_check.chi2(photo.get(c, {})) for c in ok_c}
        e = {c: v for c, v in e.items() if np.isfinite(v[0]) and v[1] > 0}
        if best in e and len({v[1] for v in e.values()}) == 1:   # 同じ数の線が測れた候補どうしで比べる
            pb = min(e, key=lambda c: e[c][0])
            if e[best][0] - e[pb][0] > _PHOTO_DCHI2:            # そろい方で選んだ候補より、光球の線ではっきり合うときだけ乗り換える
                best, how = pb, 'photo'
            else:
                how = 'spread+photo'
        for c in score:
            m = photo.get(c, {})
            rows.append(dict(Star_name=star, cand=c, chosen=(c == best), how=how, spread_px=score[c][0], rel_sum=score[c][1], n_ok=score[c][2],
                             photo_chi2=photo_check.chi2(m)[0], **{k: m.get(k, np.nan) for k in
                             ['r_red', 'E_Hb_A', 'E_Hb_err_A', 'r_Hb', 'E_Hg_A', 'E_Hg_err_A', 'r_Hg', 'E_Hd_A', 'E_Hd_err_A', 'r_Hd']}))
        print('  [wave] {}: 青い解の候補 {} を使う（{}。{}）'.format(star, best, {'photo': '光球の吸収線で乗り換えた', 'spread+photo': 'そろい方で選び、光球の吸収線でも差が無い'}.get(how, 'そろい方で選んだ（光球の線が見えない）'),
              ', '.join('{}: ばらつき {:.3f} px{}'.format(c, score[c][0], (' E²/σ² {:.1f}'.format(photo_check.chi2(photo[c])[0]) if c in photo else ''))
                        for c in score)), flush=True)
        for r in rs:
            alt = r['blue_alt'][best]
            r['lam_obs'] = alt['lam_obs']
            r['qc'].update(blue_ok=alt['ok'], blue_rel_resid=alt['rel'], blue_cand=best, blue_cand_how=how, blue_cand_spread_px=score[best][0],
                           pix_Hd=alt['pix']['Hd'], pix_Hg=alt['pix']['Hg'], pix_Hb=alt['pix']['Hb'])
            r.pop('blue_alt')
    if rows:
        pd.DataFrame(rows).to_csv('wavecal_blue_cands.csv', index=False)   # 天体ごとの候補と、選んだ理由
        pd.DataFrame(frows).to_csv('wavecal_blue_cands_frames.csv', index=False)   # フレーム × 候補の Hδ〜Hβ が来る画素と残差
    return res7


class _NoPlot:
    """pyplot の代わり。呼ばれても何もしない（--no-plots のとき、Phase 10 の確認用の図を作らない）。"""
    def __getattr__(self, name):
        return lambda *a, **k: None


def _phase8to12(T, dir_date, upto, start, plots=True):
    # (2026/12/12 ver 8.2) 標準星が無い夜（df_info に標準星の中央値の行が無い）は、強度較正と等価幅を飛ばす。
    # 等価幅は Phase 9 の強度較正後のスペクトルを読むため。バルマー線の等価幅は scat_archive が波長較正後のスペクトルから測る。
    if not (pd.read_csv('df_info.csv', index_col=0)['Head_name'] == 'standard_median').any():
        print('標準星が無い夜なので、強度較正・等価幅（Phase 8〜10）を飛ばします', flush=True)
        return
    # (2026/12/30) 標準星はあるが、1 次元化か波長較正に失敗した夜も同じ扱いにする（以前は FileNotFoundError で止まっていた）
    d = pd.read_csv('df_info.csv', index_col=0)
    name = d.loc[d['Head_name'] == 'standard_median', 'Name_wave'].iloc[0]
    if not isinstance(name, str) or not os.path.exists(name) or len(pd.read_csv(name)) < 100:
        print('標準星の波長較正ができていないので、強度較正・等価幅（Phase 8〜10）を飛ばします', flush=True)
        return
    # 8. 標準星で関数作成（v7 と同じ）
    T.start('Phase8: Making function for flux calibration')
    from anapy_commands import func_standard_cal
    if upto < 9:
        return

    # 9. 強度校正
    T.start('Phase9: Making flux calibrated data')
    df_info = pd.read_csv('df_info.csv', index_col=0)
    df_spec = df_info[df_info['Name_spec'].notnull()]
    for in_spec, out_spec, exp_time in zip(df_spec['Name_wave'], df_spec['Name_spec'], df_spec['EXP-Time(sec)']):
        if os.path.exists(in_spec):
            mkspec.spec(in_spec, out_spec, func_standard_cal.func, exp_time)
    if upto < 10:
        return

    # 10. 等価幅測定（v7 と同じ）
    T.start('Phase10: Measuring line values(EW, Flux, Continuum)')
    from anapy_commands import anaew_v6 as anaew
    if not plots:
        # (2026/12/12) anaew_v6 の図（1 フレーム数枚の png）は Phase 10 の時間の大半を占める。数値（CSV）は図と関係なく同じ。
        anaew.plt = _NoPlot()
    df_info_g = df_info[df_info['Star_type'] == 'Object'].groupby('Star_name')
    for d_gp in df_info_g:
        star_name = d_gp[0]
        if star_name == 'WR140' or star_name == 'SWIFT J0243.6+6124':
            print('Skip Star --> ', star_name)
        else:
            try:
                anaew.ana(star_name, 'ha', str(3), str(20))
            except Exception as e:     # (2026/12/30) 1 つの天体の失敗で、残りの天体を止めない
                print('  [EW] {}: 等価幅を測れない（{}: {}）'.format(star_name, type(e).__name__, e), flush=True)
    if upto < 11:
        return

    # 11, 12. 1日積算平均化（v7 と同じ。研究室のマシンにある mk1day_* を使う）
    T.start('Phase11: ')
    import mk1day_wave_fanc as mk1day_wave
    for d_gp in df_info_g:
        mk1day_wave.dayswave(dir_date, str(d_gp[0]))
    T.start('Phase12: ')
    import mk1day_avespec_v2 as mk1day_avespec
    for d_gp in df_info_g:
        mk1day_avespec.daysspec(dir_date, str(d_gp[0]))
    print('=== 解析完了 {0} ==='.format(dir_date))


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description='SCAT (Alpy 600) の 1 夜分を一次処理から等価幅測定まで解析する（高速版）')
    ap.add_argument('dir_date', help='夜のディレクトリ名（例: 20230723）')
    ap.add_argument('--db', default=None, help='夜のディレクトリが並ぶ親ディレクトリ（省略時は既知のマシンの場所を探す）')
    ap.add_argument('--telluric', default='night_split', choices=['night_split', 'night', 'night_A', 'trend', 'frame', 'off'], help='大気吸収線による波長補正（既定 night_split: 赤い側は 3 帯の直線、青い側は直線の Hα での値を一定で）')
    ap.add_argument('--upto', type=int, default=12, help='この Phase まで実行する（既定 12 = 全部）')
    ap.add_argument('--jobs', type=int, default=None, help='並列に処理するプロセスの数（既定: CPU 数 − 1, 最大 8）')
    ap.add_argument('--no-plots', dest='plots', action='store_false', help='確認用の図（1 フレーム 9 枚）を作らない')
    ap.add_argument('--save-2d', action='store_true', help='v7 と同じく trim / dark / flat の 2 次元 CSV も書く')
    ap.add_argument('--cold-wavecal', dest='warm', action='store_false', help='波長較正をすべてのフレームで 1 つの出発点から 1 から解く（ver 8.2 と同じ。青い解の候補をそろえない）')
    ap.add_argument('--no-borrow', dest='borrow', action='store_false', help='較正用フレーム（dark・flat・comp）が欠けていても、ほかの夜から借りない（以前と同じく止める）')
    ap.add_argument('--start', type=int, default=1, choices=[1, 6, 7],
                    help='この Phase から始める（例: 7 = 既にある 1 次元スペクトルから波長較正をやり直す）')
    a = ap.parse_args()
    if ana(a.dir_date, a.db, a.telluric, a.upto, a.jobs, a.plots, a.save_2d, a.start, a.borrow, a.warm) == 'lack':
        sys.exit(3)
