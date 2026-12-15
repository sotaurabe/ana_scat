"""Confluence「波長較正の精度改善③Hα以外のバルマー線」（https://skart.atlassian.net/wiki/x/CwBeBQ, pageId 90046475）の本文 HTML を作る。

    python ../wavecal_blue/make_figs9.py schematic / result   # 図と CSV（wavecal_blue/ に出る）
    python build_page.py copy                                  # 載せる図と CSV を figs/ に写す
    python ../confluence_common/upload_figs.py 90046475 figs media_ids.json <図の名前> ...   # 添付 → media_ids.json
    python build_page.py                                       # → confluence_page.html
"""
import json, os, sys, html, shutil
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(HERE), 'wavecal_blue')
FIGS = os.path.join(HERE, 'figs')
PAGE = '90046475'
SHOWN = ['fig_balmer_error_before_after', 'fig_delta_split_schematic', 'fig_comp_blue_ids',
         'fig_slope_photo_vs_telluric', 'fig_balmer_dv_candidates']
if len(sys.argv) > 1 and sys.argv[1] == 'copy':
    os.makedirs(FIGS, exist_ok=True)
    for n in SHOWN:
        for ext in ['.png', '.csv']:
            if os.path.exists(os.path.join(SRC, n + ext)):
                shutil.copy(os.path.join(SRC, n + ext), FIGS)
    print('copied', len(os.listdir(FIGS)))
    sys.exit()

MEDIA = json.load(open(os.path.join(HERE, 'media_ids.json')))
MATHBLOCK_KEY = 'bfbdad9b-f287-4c31-8a85-b5eef1afb341/6064f27e-077e-440b-a00f-5b743eff0f92/static/mathblock'
C = 299792.458


def mblock(tex):
    p = json.dumps({"guestParams": {"alignment": "center", "latex": tex}, "macroParams": {"body": {"value": tex}}}, ensure_ascii=False)
    return (f'<div data-type="extension" data-extension-key="{MATHBLOCK_KEY}" data-extension-type="com.atlassian.ecosystem" '
            f'data-layout="default" data-parameters="{html.escape(p, quote=True)}">LaTeX Math Block</div>')


N = [0]


def fig(name, caption, width=760):
    N[0] += 1
    fid, col = MEDIA[name + '.png']
    return (f'<figure data-type="media-single" data-layout="center" data-width="{width}" data-width-type="pixel">'
            f'<div data-type="media" data-media-type="file" data-id="{fid}" data-collection="{col}" data-alt="{name}.png"></div>'
            f'</figure><p><strong>図 {N[0]}.</strong> {caption}</p>')


def table(head, rows):
    return ('<table><thead><tr>' + ''.join(f'<th>{h}</th>' for h in head) + '</tr></thead><tbody>' +
            ''.join('<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>' for r in rows) + '</tbody></table>')


R = pd.read_csv(os.path.join(SRC, 'fig_balmer_error_before_after.csv'), dtype={'night': str})
blue = R[R.line != 'Hα']
old_max = blue[blue.output == '旧'].dlam_A.abs().max()
new_med = blue[blue.output == '新'].dlam_A.abs().median(); new_max = blue[blue.output == '新'].dlam_A.abs().max()
newv_med = blue[blue.output == '新'].dv_kms.abs().median()
S = pd.read_csv(os.path.join(SRC, 'fig_slope_photo_vs_telluric.csv'), dtype={'night': str})
E = pd.read_csv(os.path.join(SRC, 'blue_offset_eval.csv'), dtype={'night': str})
cand_med = E.groupby('cand').dv_kms.apply(lambda s: s.abs().median())

P = []
A = P.append
A('<div data-type="panel-success"><p><strong>結論</strong></p><ul>'
  f'<li>Hβ・Hγ・Hδ の線の位置の誤差は、<strong>最大 {old_max:.0f} Å（従来の v8）→ 中央値 {new_med:.1f} Å（最大 {new_max:.1f} Å）</strong>に減った'
  f'（標準星 4 夜。Hα と同じ速度を仮定した位置との差。速度にすると中央値 {newv_med:.0f} km/s）。</li>'
  '<li><strong>Hα の波長は変えていない</strong>（5850 Å より赤い側は、従来の解析と全フレームで同じ値）。</li>'
  '<li>方法: comp の青い側の弱い線で青い側の波長解を別に作り、大気吸収線による補正は青い側だけ傾きなしの一定値にした（解析の既定 <code>--telluric night_split</code>）。</li>'
  '</ul></div>')
A(fig('fig_balmer_error_before_after',
      '標準星の Balmer 線の位置の誤差 Δλ。白抜きの四角が従来の v8 の出力（2023-10-28, 2023-12-22）、塗りの丸が新しい出力（4 夜）。色は観測夜（標準星は 2022-09-03 が 58 Aql、ほかの 3 夜は 2 Ori）。'
      '従来は青い線ほど大きく青い側にずれていた（Hδ で数十 Å）が、新しい出力ではどの夜も 0 の近くにそろう。'
      '同じ夜の線は横に少しずらして描いた。', 680))

A('<h2>記号</h2>')
A(table(['記号', '意味', '単位'], [
    ['λ<sub>comp</sub>', 'comp（比較光）で較正した波長', 'Å'],
    ['δ(λ)', '波長 λ で掛ける補正。「comp で較正した波長 − 正しい波長」。補正後の波長は λ<sub>comp</sub> − δ(λ<sub>comp</sub>)', 'Å'],
    ['δ<sub>0</sub>', '大気吸収帯（O₂ B 6890 Å・H₂O 7250 Å・O₂ A 7640 Å）で測った δ を直線で当てたときの、Hα（6562.8 Å）での値', 'Å'],
    ['δ<sub>1</sub>', '同じ直線の傾き', 'Å / 1000 Å'],
    ['Δλ', '標準星の Balmer 線の、測った中心 − Hα と同じ速度なら来るはずの位置', 'Å'],
    ['Δv', 'Δλ を速度に直したもの（Δv = c Δλ / λ）', 'km/s'],
]))

A('<h2>1. 何が問題だったか</h2>')
A('<ul><li><strong>comp の波長解の外挿</strong>: 波長解は 5750–7800 Å の comp の線だけで決めていて、Hβ より青い側は外挿だった。'
  '標準星の Balmer 線で Hβ −16 Å、Hγ −39 Å、Hδ −54 Å ずれていた（2023-12-22）。</li>'
  '<li><strong>大気吸収線による補正の外挿</strong>: 補正 δ(λ) を 3 つの吸収帯（6890–7640 Å）を通る直線で決め、全波長に外挿していた。'
  '直線の傾き δ<sub>1</sub> は星によって −3〜+1 Å/1000 Å あり、Hβ では補正が 2〜5 Å 変わる。</li></ul>')

A('<h2>2. どう直したか</h2>')
A('<h3>2-1. 青い側の波長解</h3>')
A('<p>comp には青い側にも弱い Ar I・Ar II・Ne I の線がある（赤い側の 1/10〜1/100 の強さ）。'
  'これらの NIST の波長（Kramida et al. 2023, NIST ASD）を並べたモデルを 3800–6000 Å に当てて、青い側の波長解を別に作り、5650–5850 Å で赤い側の解になめらかにつないだ。'
  '5850 Å より赤い側は従来の解のままである。</p>')
A(fig('fig_comp_blue_ids', 'comp の青い側（黒）と、NIST の線を並べたモデル（赤）。上の縦線が使った線。Hβ・Hγ・Hδ の近くにも線があり、外挿でなく内挿で波長が決まる。'))
A('<h3>2-2. 大気吸収線による補正の掛け方</h3>')
A('<p>赤い側（Hα を含む）は従来どおり直線を掛け、青い側は直線の Hα での値 δ<sub>0</sub> を一定で掛ける。'
  '間の 5650–5850 Å は重み w(λ) でつなぐ。w は 5650 Å で 0、5850 Å で 1 になる 3 次式で、u は 5650–5850 Å の中での位置（0〜1）を表す。</p>')
A(mblock(r'\delta(\lambda) = \bigl(1 - w(\lambda)\bigr)\,\delta_0 + w(\lambda)\,\bigl[\delta_0 + \delta_1(\lambda - 6562.8\,\mathrm{\AA})\bigr],\quad '
         r'w(\lambda) = 3u^2 - 2u^3,\; u = \mathrm{clip}\!\left(\frac{\lambda - 5650\,\mathrm{\AA}}{200\,\mathrm{\AA}}, 0, 1\right)'))
A(fig('fig_delta_split_schematic', '補正 δ(λ) の形（2023-12-22 の σ Gem）。黒い点が大気吸収帯で測った δ。'
      '従来（灰色の破線）は直線を青い側へ伸ばしていたので Hβ で 6.3 Å を掛けていた。新しい方法（赤）では Hβ・Hγ・Hδ に δ₀ = 2.5 Å を掛ける。'
      'Hα での値はどちらも同じ。'))

A('<h2>3. なぜこの掛け方にしたか</h2>')
A(f'<p><strong>赤い側の傾きは本物</strong>: 星の光球の吸収線（5930–7560 Å の 5 領域）で、PHOENIX の合成スペクトル（Husser et al. 2013, Teff 4600 K）との比較から視線速度を測り、'
  '領域の波長に対する傾きを求めた。これは星ごとに、大気吸収帯 O₂ B と O₂ A の差から出る傾きとほぼ一致した。'
  '傾きは装置の目盛りの違いとして星の光に実在するので、<strong>Hα では直線の補正を続ける</strong>。</p>')
A(fig('fig_slope_photo_vs_telluric', '星ごとの目盛りの傾き。横軸は大気吸収帯（O₂ B と O₂ A の δ の差 ÷ 750 Å）、縦軸は光球の吸収線から。灰色の線が一致。'
      'UX Ari（2023-12-22）は大気吸収帯の測定誤差が大きい（1 枚 2〜3 Å）。', 620))
A(f'<p><strong>青い側には傾きが続かない</strong>: 高温の標準星では、どの Balmer 線も同じ速度を持つはずである。'
  'Hα を直線で補正した速度を基準に、青い側の補正の 4 つの候補を比べた。'
  f'直線をそのまま外挿すると Hα との差の中央値が {cand_med["line"]:.0f} km/s、補正なしで {cand_med["none"]:.0f} km/s、'
  f'O₂ A の値を一定で掛けると {cand_med["O2A"]:.0f} km/s、<strong>δ₀ を一定で掛けると {cand_med["line_Ha"]:.0f} km/s</strong> で、δ₀ が最もそろった。</p>')
A(fig('fig_balmer_dv_candidates', '青い側の補正の候補ごとの、Balmer 線の速度 − Hα の速度（標準星 3 夜）。'
      '右端の「直線をそのまま外挿」が従来の方法で、青い線ほど大きくずれる。'))

A('<h2>4. 結果（標準星）</h2>')
rows = []
for (n, k), g in blue.groupby(['night', 'line'], sort=False):
    o = g[g.output == '旧']; w = g[g.output == '新'].iloc[0]
    rows.append([n, k, f'{o.dlam_A.iloc[0]:+.1f}' if len(o) else '—', f'{w.dlam_A:+.1f}', f'{w.dv_kms:+.0f}'])
A(table(['観測夜', '線', 'Δλ 従来 [Å]', 'Δλ 新 [Å]', 'Δv 新 [km/s]'], rows))
A('<p>Δλ, Δv は、その夜の標準星の Hα の速度を基準にした値。Hα 自身の補正は従来と同じ。'
  '2022-09-03 と 2023-07-23 の従来の出力は v8 より前の版で作られたもので、Hδ が別の線を拾っている疑いがあるため比較に使わない（—）。</p>')

A('<h2>5. 残る限界</h2><ul>'
  f'<li>新しい出力でも、Hβ・Hγ・Hδ と Hα の位置の差は最大 {new_max:.1f} Å（約 {blue[blue.output == "新"].dv_kms.abs().max():.0f} km/s）残る。夜ごとに向きが違い、comp の青い側の線が弱いことによる波長解の誤差と、補正の一定値の誤差によると考えられる。'
  '青い側の線どうしの速度の比較は、この程度の精度で行う必要がある。</li>'
  '<li>青い側の補正の選び方は、標準星 3 夜分（各 1 枚）で決めた。標準星の無い夜にも同じ方法を使う。</li>'
  '<li>O₂ B と O₂ A の δ の差が星ごとに違う原因（星の向きで変わる光の通り道の違いと推測）は分かっていない。</li>'
  '<li>波長較正（Phase 7）の処理時間が約 3 倍になった（2023-12-22 で 124 s → 398 s）。</li></ul>')

A('<details><summary>掲載から外した図と理由</summary>' + table(['図', '理由'], [
    ['fig_bma_by_star', 'O₂ B と O₂ A の食い違いの星ごとの値。原因の切り分けの途中経過で、このページの結論（Balmer 線の較正）には直接使わない'],
    ['fig_comp_resid_red / fig_comp_line_tilt / fig_bma_window / fig_inject_bma', '食い違いの原因の候補（comp の誤差、線の傾き、当てはめ範囲、星の吸収線）を外した記録。どれも原因ではなかった'],
    ['fig_balmer_new_vs_old', '2023-12-22 だけの新出力の速度。図 1 と内容が重なる'],
    ['fig_corr_night_vs_nightA', 'O₂ A だけで補正する案（night_A）との比較。図 4 の結果で Hα には不適と分かった'],
]) + '</details>')

A('<h2>再現方法</h2><ul>'
  '<li>コード: <code>sotaurabe/ana_scat</code> のブランチ <code>wavecal-blue-night-split</code>（commit 717444e）。'
  '<code>script/anapy_commands/wavecal_atlas.py</code>（<code>fit_comp_joined</code>）、<code>telluric_corr.py</code>（<code>delta_split</code>）</li>'
  '<li>解析: <code>python anascat_v8.py &lt;夜&gt; --telluric night_split</code>（既定）</li>'
  '<li>図と CSV: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/confluence_balmer/figs/</code>'
  '（作成は <code>analysis/wavecal_blue/make_figs9.py</code>, <code>make_figs8.py</code>, <code>make_figs2.py</code>）</li>'
  '<li>検証のスクリプト: <code>analysis/wavecal_blue/</code> の <code>fit_blue.py</code>, <code>rv_slope.py</code>, <code>blue_offset_eval.py</code>, <code>inject.py</code> ほか</li>'
  '<li>このページの本文: <code>analysis/confluence_balmer/build_page.py</code></li></ul>')

open(os.path.join(HERE, 'confluence_page.html'), 'w').write(''.join(P))
print(len(''.join(P)))
