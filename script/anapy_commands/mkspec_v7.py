#mkspec_v7.py

#ver 7.0 2026/12/03 S. Urabe
#			mkspec_v6 と同じ結果を速く出す版（処理の中身・数値は v6 と同じ。test は analysis/speed/compare_v6_v7.py）
#			・2 次元画像（trim / dark 引き / flat 割り）を CSV に書いて読み直さず、メモリ上で続けて処理する
#			  （v6 は 1 フレームあたり 10 MB 前後の CSV を 3 回書いて 3 回読んでいた）。save2d=True で v6 と同じ CSV も書ける
#			・1 次元化（onedim）の列ごとの pandas の処理を numpy の配列演算にした
#			・df_info.csv を 1 フレームごとに読み書きせず、結果を返して呼び出し側でまとめて書く
#			・フレームごとの処理（trim〜onedim、wave）を並列に実行できる（anascat_v8.py の --jobs）
#			・確認用の図（1 フレーム 9 枚）は plots=False で省略できる
#			・強度校正（spec）の要素ごとのループを配列演算にした

import os
from decimal import Decimal, ROUND_HALF_UP

import numpy as np
import pandas as pd
import astropy.io.fits as ft
from scipy import interpolate
from scipy.optimize import curve_fit

from anapy_commands import wavecal_atlas
from anapy_commands import telluric_corr
from anapy_commands import cal_check
from anapy_commands.mkspec_v6 import (_barycentric_vcorr, _C_KMS, _write_wave, telluric_finalize)  # noqa: F401
from astropy.time import Time
from astropy import units as u


# ---------------------------------------------------------------- 2 次元（Phase 2〜5）
def trim_fits(first_name, x_str, x_end, y_str, y_end):
	"""fits を読み、v6 の trim と同じ範囲を切り出す。戻り値: (配列, 行のラベル, 列のラベル)。
	v6 は CSV に書いて読み直していたので、値は整数（int64）になる。"""
	with ft.open(first_name) as h:
		cam = cal_check.CAMERAS.get(h[0].data.shape)
		if cam is not None and cam['x'] is not None:      # (2026/12/30) 別のカメラ（ATIK-420）: 範囲とラベルのずれを置き換える
			(x_str, x_end), (y_str, y_end) = cam['x'], cam['y']
		else:
			cam = dict(dx=0, dy=0)
		a = np.asarray(h[0].data)[y_str:y_end, x_str:x_end]
	y_str += cam['dy']; x_str += cam['dx']
	if np.issubdtype(a.dtype, np.integer):
		a = a.astype(np.int64)
	else:
		a = a.astype(np.float64)
	return a, np.arange(y_str, y_str + a.shape[0]), np.arange(x_str, x_str + a.shape[1])


def _save2d(arr, rows, cols, name):
	pd.DataFrame(arr, index=rows, columns=cols).to_csv(name)


def build_calibrations(df_info, x_str, x_end, y_str, y_end, save2d=False):
	"""v6 の Phase 2〜5 のうち、較正用の画像（dark / comp / flat / 標準星の中央値）を作る。
	戻り値 cal: dict
	  'dark'[exp]      … dark の中央値（float）
	  'flat_norm'      … dark を引いた flat の中央値を全体の平均で割ったもの
	  'comp_flat'      … dark 引き・flat 割りした comp の中央値（onedim で comp を切り出す画像）
	  'std_flat'       … 同じく標準星の中央値（あれば）
	  'rows', 'cols'   … 行・列のラベル"""
	trims = {}

	def trim(name):
		if name not in trims:
			a, rows, cols = trim_fits(name, x_str, x_end, y_str, y_end)
			trims[name] = a
			cal['rows'], cal['cols'] = rows, cols
			if save2d:
				_save2d(a, rows, cols, name.replace('.fit', '_trim.csv'))
		return trims[name]

	cal = {'dark': {}}
	med = {}
	df_medn = df_info[df_info['Head_name'].str.contains('median')]
	for hn, exp, out in zip(df_medn['Head_name'], df_medn['EXP-Time(sec)'], df_medn['First_name']):
		key = hn.split('_')[0]
		if key == 'standard':
			src = df_info[df_info['Star_type'] == 'Standard']
		else:
			g = df_info[df_info['Head_name'] == key]
			src = g[g['EXP-Time(sec)'] == exp]
			if key == 'dark' and len(src) == 0 and len(g):    # (2026/12/30) 同じ露光の dark が無い: 露光の最も近い dark で代用（df_info_v5 の dark_factor）
				near = min(g['EXP-Time(sec)'].unique(), key=lambda e: abs(np.log(max(e, 1e-3) / exp)))
				src = g[g['EXP-Time(sec)'] == near]
				print('  [dark] {0:g} 秒の dark が無いので、{1:g} 秒の dark で代用'.format(exp, near), flush=True)
		names = src['First_name'].values
		if len(names) == 0:
			continue
		# v6: CSV（整数）を pandas で groupby(level=1).median() → 画素ごとの中央値（float）
		m = np.median(np.stack([trim(n) for n in names]), axis=0)
		med[out] = m
		if save2d:
			_save2d(m, cal['rows'], cal['cols'], out)
		if key == 'dark':
			cal['dark'][exp] = m
	# v6 Phase 4: dark 引きは int64 どうしの引き算（中央値の .5 は切り捨てられる。v6 と同じにする）
	def dsub(a, exp):
		return a.astype(np.int64) - cal['dark'][exp].astype(np.int64)
	flat_row = df_info[df_info['Head_name'] == 'flat_median'].iloc[0]
	flat = dsub(med[flat_row['First_name']], flat_row['EXP-Time(sec)'])
	if save2d:
		_save2d(flat, cal['rows'], cal['cols'], flat_row['Name_dark'])
	cal['flat_norm'] = flat / flat.mean(axis=0).mean()        # v6: df_flat.mean().mean()（列ごとの平均の平均）
	for key, tag in [('comp_median', 'comp_flat'), ('standard_median', 'std_flat')]:
		r = df_info[df_info['Head_name'] == key]
		if len(r) == 0 or r['First_name'].iloc[0] not in med:
			continue
		r = r.iloc[0]
		d = dsub(med[r['First_name']], r['EXP-Time(sec)'])
		cal[tag] = d / cal['flat_norm']
		if save2d:
			_save2d(d, cal['rows'], cal['cols'], r['Name_dark'])
			_save2d(cal[tag], cal['rows'], cal['cols'], r['Name_flat'])
	return cal


def reduce_frame(first_name, exp, cal, x_str, x_end, y_str, y_end, save2d=False, name_trim=None, name_dark=None, name_flat=None):
	"""1 フレームを trim → dark 引き → flat 割り（v6 の Phase 2, 4, 5 と同じ計算）。"""
	a, rows, cols = trim_fits(first_name, x_str, x_end, y_str, y_end)
	d = a.astype(np.int64) - cal['dark'][exp].astype(np.int64)
	f = d / cal['flat_norm']
	if save2d:
		_save2d(a, rows, cols, name_trim); _save2d(d, rows, cols, name_dark); _save2d(f, rows, cols, name_flat)
	return f


# ---------------------------------------------------------------- 1 次元化（Phase 6）
def _func(x, a, b):
	return a * x + b


def _gcf(x, A, mu, sigma, cont):
	return A * np.exp(- (x - mu) ** 2 / (2 * sigma ** 2)) + cont


def _rndoff(val, ndcml='0'):
	return int(Decimal(str(val)).quantize(Decimal(ndcml), rounding=ROUND_HALF_UP))


def _lnrfit(step, sr, out_png, plots):
	"""v6 の lnrfit と同じ（直線を当て、2σ の外れを除く。redChi2 で星が写っているかを判定）。"""
	sr_step = sr[::step]
	x = sr_step.index.values; y = sr_step.values
	popt, pcov = curve_fit(_func, x, y, p0=np.array([0, np.average(y)]))
	x = sr.index.values; y = sr.values
	y1 = _func(x, *popt)
	if plots:
		_plot_lnr(x, y, popt, out_png)
	sig = (sum((y - y1) ** 2) / len(x)) ** 0.5
	chi = np.array([((o - e) ** 2) / e for o, e in zip(y, y1)]).sum()
	redchi = chi / (len(y) - 2)
	keep = ~((y <= y1 - 2 * sig) | (y1 + 2 * sig <= y))
	return sr[keep], redchi, popt


def _plot_lnr(x, y, popt, out_png):
	import matplotlib
	matplotlib.use('Agg')
	import matplotlib.pyplot as plt
	plt.figure()
	plt.scatter(x, np.asarray(y, float), color='k')
	plt.plot([x[0], x[-1]], [_func(x[0], *popt), _func(x[-1], *popt)], color='r', label='Estimated curve')
	plt.title(str(popt)); plt.legend(); plt.xlabel('Horizontal pix'); plt.ylabel('Vertical pix')
	plt.savefig(out_png); plt.close()


def _gauss_window(sr, xp, nsig_src, nsig_sky):
	"""v6 と同じ: 縦方向の断面にガウシアンを当て、星の窓とスカイの窓を決める。"""
	x = sr.index.values; y = sr.values
	yp = sr[xp]; yave = np.median(y)
	p_init = np.array([yp - yave, xp, 10, yave])
	ysig = np.std(sr.loc[xp - 200:xp - 100].values)
	if yp > yave + 1 * ysig:
		popt, pcov = curve_fit(_gcf, x, y, p0=p_init)
	else:
		popt = p_init; popt[2] = 5
	s = abs(popt[2]); xp = popt[1]
	if s < 5:
		s = 5  # Alpy600用(IRAFで使ってた値の半分を下限として設置)
	w = dict(popt=popt, s=s, xp=xp,
	         xl=_rndoff(xp - (2 * nsig_src + nsig_sky) * s), xh=_rndoff(xp + (2 * nsig_src + nsig_sky) * s),
	         xl_src=_rndoff(xp - nsig_src * s), xh_src=_rndoff(xp + nsig_src * s),
	         xl_sky1=_rndoff(xp - (nsig_sky + nsig_src) * s), xh_sky1=_rndoff(xp - nsig_sky * s),
	         xl_sky2=_rndoff(xp + nsig_sky * s), xh_sky2=_rndoff(xp + (nsig_sky + nsig_src) * s))
	return w


def _plot_gf(sr, w, nsig_src, nsig_sky, out):
	import matplotlib
	matplotlib.use('Agg')
	import matplotlib.pyplot as plt
	xfit = np.arange(w['xl'], w['xh'], 0.1); yfit = _gcf(xfit, *w['popt'])
	plt.figure()
	plt.scatter(sr.index.values.astype(float), sr.values, color='k')
	plt.plot(xfit, yfit, label='Estimated curve', color='r')
	plt.axvline(w['xl_src'], ls='--', color='b', label='Source (' + str(nsig_src) + 'sigma)'); plt.axvline(w['xh_src'], ls='--', color='b')
	plt.axvline(w['xl_sky1'], ls='--', color='brown', label='Sky (' + str(nsig_sky) + '~' + str(nsig_src) + 'sigma)')
	for k in ['xh_sky1', 'xl_sky2', 'xh_sky2']:
		plt.axvline(w[k], ls='--', color='brown')
	plt.title(out + ': 1sigma=' + str(round(w['s'], 2))); plt.xlabel('Vertical axis of fits [pix]'); plt.ylabel('ADU')
	plt.xlim(w['xl'], w['xh']); plt.legend(); plt.savefig(out); plt.close()


def onedim(arr, rows, cols, comp, name_1dim, name_1dim_comp, plots=True):
	"""星を 1 次元化 + 同じ窓で comp を 1 次元化（v6 の onedim と同じ結果）。
	arr, comp: flat 割り後の 2 次元配列（行 = 縦の画素, 列 = 横の画素）。rows, cols はそのラベル。
	戻り値: dict(ok, redchi2_1dim, sig1500)。ok=False は星が写っていない（v6 で df_info の Name_1dim 以降を消していた場合）。"""
	R = len(rows); y0 = int(rows[0])
	# 各列で最大の行（v6: df.idxmax()）
	sr_ymax = pd.Series(rows[np.nanargmax(arr, axis=0)], index=cols.astype(int))
	sr_1loop, redchi, popt1 = _lnrfit(100, sr_ymax.loc[1000:2000], name_1dim.replace('.csv', '_LF1loop.png'), plots)
	if redchi > 100:  # 20181127の標準星でエラー吐くので10 -> 100 @2021/11/23 H.Kawai
		return dict(ok=False, redchi2_1dim=redchi, sig1500=np.nan)
	sr_2loop, _, popt2 = _lnrfit(1, sr_1loop, name_1dim.replace('.csv', '_LF2loop.png'), plots)
	x = cols.astype(float)
	if plots:
		_plot_lnr(x, sr_ymax.values, popt2, name_1dim.replace('.csv', '_LF3check.png'))
	y2 = np.array([_rndoff(v) for v in _func(x, popt2[0], popt2[1])])

	nsig_src, nsig_sky, step = 5, 7, 500
	C = len(cols)

	def col_series(i):
		return pd.Series(arr[:, i], index=rows)

	# 窓を決める列: 最初は i = step/2、そのあと i = 500, 1000, ...（v6 と同じ）
	fit_cols = [int(step / 2)] + [i for i in range(step, C, step)]
	wins = {}
	for i in fit_cols:
		sr = col_series(i)
		wins[i] = _gauss_window(sr, int(y2[i]), nsig_src, nsig_sky)
		if plots:
			_plot_gf(sr, wins[i], nsig_src, nsig_sky, name_1dim.replace('.csv', '_GF_xpix' + str(int(cols[i])) + '.png'))
	sig1500 = abs(wins[1500]['popt'][2]) if 1500 in wins else np.nan

	counts = np.empty(C); counts_cmp = np.empty(C); sky_rows = []
	starts = [0] + [i for i in range(step, C, step)]
	for bi, c0 in enumerate(starts):
		c1 = starts[bi + 1] if bi + 1 < len(starts) else C
		w = wins[int(step / 2)] if c0 == 0 else wins[c0]
		ids_src = list(range(w['xl_src'], w['xh_src'] + 1)); ids_s1 = list(range(w['xl_sky1'], w['xh_sky1'] + 1)); ids_s2 = list(range(w['xl_sky2'], w['xh_sky2'] + 1))

		def rsl(a, b):  # ラベル a〜b（両端を含む, v6 の sr.loc[a:b]）を行の位置に
			return slice(min(max(a - y0, 0), R), min(max(b - y0 + 1, 0), R))
		# 列ごとの和は、v6 と同じく 1 列ずつ連続な配列で足す（足す順番まで同じにして結果を一致させる）
		src = np.ascontiguousarray(arr[rsl(ids_src[0], ids_src[-1]), c0:c1].T)
		sky = np.ascontiguousarray(np.concatenate([arr[rsl(ids_s1[0], ids_s1[-1]), c0:c1], arr[rsl(ids_s2[0], ids_s2[-1]), c0:c1]], axis=0).T)
		cmp_ = np.ascontiguousarray(comp[rsl(ids_src[0], ids_src[-1]), c0:c1].T)
		k = len(ids_src) / (len(ids_s1) + len(ids_s2))
		src_sum = np.array([np.sum(r) for r in src])
		sky_med = np.median(sky, axis=1)
		counts[c0:c1] = src_sum - (sky_med * sky.shape[1]) * k
		counts_cmp[c0:c1] = np.array([np.sum(r) for r in cmp_])
		sky_mean = np.array([np.mean(r) for r in sky])
		for j in range(c1 - c0):
			i = c0 + j
			xp = w['xp'] if i in wins and i != int(step / 2) else float(y2[i])
			sky_rows.append(dict(pix=int(cols[i]), Sky_median=sky_med[j] * len(ids_src), Sky_mean=sky_mean[j] * len(ids_src),
			                     Raw=float(src_sum[j]), n_src=len(ids_src), n_sky=sky.shape[1],
			                     row_src=float(xp), row_sky1=0.5 * (ids_s1[0] + ids_s1[-1]), row_sky2=0.5 * (ids_s2[0] + ids_s2[-1])))
	idx = cols.astype(int)
	pd.DataFrame({'Counts': counts}, index=idx).to_csv(name_1dim)
	pd.DataFrame(sky_rows).set_index('pix').to_csv(name_1dim.replace('.csv', '_sky.csv'))
	pd.DataFrame({'Counts': counts_cmp}, index=idx).to_csv(name_1dim_comp)
	return dict(ok=True, redchi2_1dim=redchi, sig1500=sig1500)


# ---------------------------------------------------------------- 波長較正（Phase 7）
_BALMER_BLUE = {'Hd': 4101.74, 'Hg': 4340.47, 'Hb': 4861.33}


def _balmer_pix(pix2lam, pix):
	"""Hδ・Hγ・Hβ（静止波長）が来る画素の位置。青い解の候補を比べるのに使う。"""
	w = pix2lam(pix); o = np.argsort(w)
	return {k: float(np.interp(l, w[o], pix[o])) for k, l in _BALMER_BLUE.items()}


_BLUE_GRID = np.arange(3900.0, 5701.0, 100.0)


def _grid_pix(pix2lam, pix):
	"""3900–5700 Å（100 Å 刻み）が来る画素。候補の解が同じ谷か（形まで同じか）を比べるのに使う。"""
	w = pix2lam(pix); o = np.argsort(w)
	return np.interp(_BLUE_GRID, w[o], pix[o])


def blue_start(name_1dim_comp, start, prev_red=None):
	"""青い解を 1 つの出発点（初期解を 5850 Å より青い側で start [Å] ずらす）から 1 から解く。
	Phase 7 の候補作り（天体ごとの候補フレーム × 出発点を並列に解く）に使う。戻り値: 残差・成否・Hδ〜Hβ が来る画素・赤い解と青い解の theta・active。"""
	sr_mean = pd.read_csv(name_1dim_comp, index_col=0, dtype={0: int}).iloc[:, 0]
	sol = wavecal_atlas.fit_comp(sr_mean, prev=prev_red, return_model=True)
	j = wavecal_atlas.fit_comp_joined(sr_mean, red=sol, starts=(start,))
	return dict(ok=j['blue_ok'], rel=(j['blue_qc']['rel_resid'] if j['blue_qc'] else np.inf),
	            pix=_balmer_pix(j['pix2lam'], sr_mean.index.values.astype(float)),
	            pixgrid=_grid_pix(j['pix2lam'], sr_mean.index.values.astype(float)),
	            red=dict(theta=sol['theta'], active=sol['active']),
	            blue=(dict(theta=j['blue']['theta'], active=j['blue']['active']) if j['blue'] is not None else None))

def wave(name_1dim, name_1dim_comp, date_time, exp_time, name_wave, Star_name, telluric='night_split', prev=None, plots=True, prev_blue=None, blue_starts=(0.0,), blue_cands=None):
	"""v6 の wave と同じ計算。df_info.csv は読み書きせず、記録する値を返す。
	戻り値: (res, sol)。res は telluric_finalize に渡す dict（func: 波長解の 3 次近似、qc: 品質確認の行、bary: 太陽系重心補正の行）。
	blue_cands: [(名前, 青い解の theta・active), ...]。与えると、青い解を候補ごとにその解から始めて解き、
	  res['blue_alt'][名前] に波長（lam_obs）・残差・Hδ〜Hβ が来る画素を入れる（どれを使うかは anascat_v8 の Phase 7 が天体ごとに決める）。
	  lam_obs は最初の候補の解にしておく。"""
	sr_mean = pd.read_csv(name_1dim_comp, index_col=0, dtype={0: int}).iloc[:, 0]
	sol = wavecal_atlas.fit_comp(sr_mean, prev=prev, return_model=True)
	qc = sol['qc']; flags = wavecal_atlas.qc_flags(qc)
	if flags:
		print('  [wavecal QC] ' + name_1dim_comp + ': ' + ' / '.join(flags))
	qc_row = dict(Name_1dim_comp=name_1dim_comp, **{k: qc[k] for k in ['fwhm_A_ha', 'disp_A_ha', 'pix_ha', 'dlam_vs_init_ha', 'rel_resid',
	                                                                     'chi2_red', 'n_anchor', 'n_anchor_ha', 'nfev', 'success']}, flags=' / '.join(flags))
	if plots:
		_plot_comp_fit(sol, qc, flags, name_1dim_comp.replace('.csv', '_fit.png'))
	pp = sr_mean.index.values.astype(float)
	func = np.polyfit(pp, sol['pix2lam'](pp), 3)
	sr_source = pd.read_csv(name_1dim, index_col=0, dtype={0: int}).iloc[:, 0]
	# (2026-12-05) 青い側（Hβ・Hγ・Hδ）は comp の青い線で別に当てた解を使う。5850 Å より赤い側（Hα）は sol と同じ。
	src_pix = sr_source.index.values.astype(float)
	blue_alt = None
	if blue_cands:
		blue_alt = {}
		for cname, cwarm in blue_cands:
			j = wavecal_atlas.fit_comp_joined(sr_mean, red=sol, prev=cwarm)
			blue_alt[cname] = dict(lam_obs=j['pix2lam'](src_pix), ok=j['blue_ok'], rel=(j['blue_qc']['rel_resid'] if j['blue_qc'] else np.nan),
			                       pix=_balmer_pix(j['pix2lam'], src_pix))
			if cname == blue_cands[0][0]:
				joined = j
	else:
		joined = wavecal_atlas.fit_comp_joined(sr_mean, red=sol, prev=prev_blue, starts=blue_starts)
	qc_row.update(blue_ok=joined['blue_ok'], blue_rel_resid=(joined['blue_qc']['rel_resid'] if joined['blue_qc'] else np.nan))
	if not joined['blue_ok']:
		print('  [wavecal QC] ' + name_1dim_comp + ': 青い側の解が失敗（青い側は全夜共通の曲線を使う）')
	lam_obs = joined['pix2lam'](src_pix)
	t_mid = Time(str(date_time).replace('/', '-'), scale='utc') + float(exp_time) / 2.0 * u.s
	v_corr = _barycentric_vcorr(Star_name, t_mid)
	bary = dict(Name_1dim=name_1dim, Star_name=Star_name, t_mid_utc=t_mid.isot, jd_mid=t_mid.jd, v_corr_kms=v_corr, dlam_ha_A=6562.8 * v_corr / _C_KMS)
	row = dict(Name_wave=name_wave, Name_1dim=name_1dim, Star_name=Star_name, t_mid_utc=t_mid.isot, v_corr_kms=v_corr)
	if telluric in ('night', 'night_split', 'night_A', 'frame', 'trend'):
		try:
			row.update(telluric_corr.measure_frame(sol, sr_source))
		except Exception as e:
			print('  [telluric] measure failed: ' + str(e))
	res = dict(name_wave=name_wave, name_1dim=name_1dim, lam_obs=lam_obs, counts=sr_source.values, v_corr=v_corr, row=row,
	           func=func, qc=qc_row, bary=bary, blue_alt=blue_alt,
	           warm=dict(red=dict(theta=sol['theta'], active=sol['active']),   # 同じ天体のほかのフレームの出発点に使う（anascat_v8 の Phase 7）
	                     blue=(dict(theta=joined['blue']['theta'], active=joined['blue']['active']) if joined['blue'] is not None else None)))
	if telluric in ('night', 'night_split', 'night_A', 'trend'):
		return res, sol
	lam = lam_obs
	if telluric == 'frame' and row.get('n_band', 0) >= 2 and np.isfinite(row.get('delta_ha_frame_A', np.nan)):
		lam = telluric_corr.apply(lam, row['delta_ha_frame_A'], row['slope_frame_A_per_1000A'] / 1000.0)
		row.update(applied='frame', delta_ha_applied_A=row['delta_ha_frame_A'], slope_applied_A_per_1000A=row['slope_frame_A_per_1000A'])
	else:
		row.update(applied='none', delta_ha_applied_A=0.0, slope_applied_A_per_1000A=0.0)
	_write_wave(name_wave, lam, sr_source.values, v_corr)
	return res, sol


def _plot_comp_fit(sol, qc, flags, out):
	import matplotlib
	matplotlib.use('Agg')
	import matplotlib.pyplot as plt
	try:
		lam_p = sol['pix2lam'](sol['x']); mp = (lam_p > 6250) & (lam_p < 6800)
		fig = plt.figure(figsize=(10.0, 4.5))
		plt.plot(lam_p[mp], sol['data'][mp], 'k.', ms=3, label='comp')
		plt.plot(lam_p[mp], sol['model'][mp], 'r-', lw=1, label='model')
		plt.plot(lam_p[mp], (sol['data'] - sol['model'])[mp], 'g-', lw=0.8, label='residual')
		plt.axvline(6562.8, color='k', ls=':', lw=0.8)
		plt.xlabel('Wavelength [angstrom]'); plt.ylabel('Counts')
		plt.title('FWHM(Ha) = %.1f A, QC: %s' % (qc['fwhm_A_ha'], 'OK' if not flags else 'CHECK'), fontsize=9)
		plt.legend(fontsize=8); fig.savefig(out); plt.close()
	except Exception:
		plt.close('all')


# ---------------------------------------------------------------- 強度校正（Phase 9）
def spec(name_wave, name_spec, sr_sensfunc, exp_time):
	"""v6 と同じ（感度曲線を線形補間・外挿して掛ける）。要素ごとのループを配列演算にした。"""
	sr = pd.read_csv(name_wave, index_col=0, dtype={0: float}).iloc[:, 0] / exp_time
	f = interpolate.interp1d(sr_sensfunc.index, sr_sensfunc, kind='linear', fill_value='extrapolate')
	sens = np.asarray(f(sr.index.values), dtype='float64')
	out = pd.DataFrame({'Fluxdens': sr.values * sens}, index=sr.index)
	out.to_csv(name_spec, header=None)
