"""Confluence「波長較正の精度改善②object」（https://skart.atlassian.net/wiki/x/UQBIBQ）の本文 HTML を作る。

    python illustrations.py                 # 原因のイラスト
    python make_figs.py <夜のディレクトリの親>  # 図と CSV（anascat_v8.py の出力から）
    python ../confluence_common/upload_figs.py 88604753 figs media_ids.json <図の名前> ...
    python build_page.py                    # → confluence_page.html
"""
import json, os, html
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MEDIA = json.load(open(os.path.join(HERE, 'media_ids.json')))
MATHBLOCK_KEY = 'bfbdad9b-f287-4c31-8a85-b5eef1afb341/6064f27e-077e-440b-a00f-5b743eff0f92/static/mathblock'
FIGS = os.path.join(HERE, 'figs')
C = 299792.458; HA = 6562.8


def mblock(tex):
    p = json.dumps({"guestParams": {"alignment": "center", "latex": tex}, "macroParams": {"body": {"value": tex}}}, ensure_ascii=False)
    return (f'<div data-type="extension" data-extension-key="{MATHBLOCK_KEY}" data-extension-type="com.atlassian.ecosystem" '
            f'data-layout="default" data-parameters="{html.escape(p, quote=True)}">LaTeX Math Block</div>')


N = [0]


def fig(name, claim, width=760):
    N[0] += 1
    fid, col = MEDIA[name + '.png']
    return (f'<figure data-type="media-single" data-layout="center" data-width="{width}" data-width-type="pixel">'
            f'<div data-type="media" data-media-type="file" data-id="{fid}" data-collection="{col}" data-alt="{name}.png"></div>'
            f'</figure><p><strong>図 {N[0]}.</strong> {claim}</p>')


S = pd.read_csv(os.path.join(FIGS, 'fig_summary_offset.csv')).set_index('night')
E = pd.read_csv(os.path.join(FIGS, 'fig_error_budget.csv'))
D = pd.read_csv(os.path.join(FIGS, 'fig_delta_vs_wavelength.csv'))
a23, a22 = S.loc[20230723], S.loc[20220903]
line = D[D['band'] == 'line_at_Ha'].set_index('night')

P = []
A = P.append

A('<div data-type="panel-success"><p><strong>結論</strong></p><ul>'
  f'<li>comp だけで波長を較正した天体のスペクトルは、Hα で <strong>{a23.delta0_A:+.2f} Å（{a23.delta0_kms:.0f} km/s, 2023-07-23）</strong>、'
  f'<strong>{a22.delta0_A:+.2f} Å（{a22.delta0_kms:.0f} km/s, 2022-09-03）</strong>ずれていた。</li>'
  '<li>星の光に写る大気の吸収線（O₂ B 帯・H₂O 帯・O₂ A 帯）でずれを測り、パイプラインで自動的に補正するようにした（<code>anascat_v8.py --telluric night</code>）。</li>'
  f'<li>補正したあとに残る不確かさは <strong>±{a23.err_total_kms:.0f} km/s（2023-07-23）、±{a22.err_total_kms:.0f} km/s（2022-09-03）</strong>。'
  'そのうち夜の中の時間変化が 7〜10 km/s を占める。</li>'
  '</ul></div>')
A(fig('fig_summary_offset',
      'Hα での波長のずれ（速度に換算）。濃い棒が comp だけで較正したときのずれ（＝補正する量）、斜線の棒が補正したあとに残る不確かさ。'
      'ずれは補正する量に比べて 1 桁小さくなった。', 620))

A('<p>このページで使う記号は次のとおり。</p>')
A('<table><thead><tr><th>記号</th><th>意味</th><th>単位</th></tr></thead><tbody>'
  '<tr><td>λ<sub>comp</sub></td><td>comp（Ne/Ar ランプ）だけで較正した波長</td><td>Å</td></tr>'
  '<tr><td>δ(λ)</td><td>波長のずれ ＝ λ<sub>comp</sub> − 正しい波長。正なら赤い側にずれている</td><td>Å</td></tr>'
  '<tr><td>δ₀</td><td>Hα（6562.8 Å）での δ</td><td>Å</td></tr>'
  '<tr><td>δ₁</td><td>δ の波長に対する傾き（1000 Å あたり）</td><td>Å / 1000 Å</td></tr>'
  '<tr><td>v<sub>corr</sub></td><td>太陽系重心補正の速度（astropy, 露光中央）</td><td>km/s</td></tr>'
  '</tbody></table>')
A('<p>Hα では 1 Å が約 46 km/s に当たる。</p>')

# 1
A('<h2>1. 課題: comp の目盛りが、天体の光にはそのまま当てはまらない</h2>')
A('<p>comp は夜ごとにまとめて撮った 1 組（10 枚の中央値）だけで、その夜のすべての天体フレームの波長はこの comp で決めている。'
  '前のページ（波長較正の精度改善）で comp の中の目盛りは正しくなったが、<strong>天体の光が検出器に落ちる位置が comp と同じとは限らない</strong>。'
  '主な原因は次の 2 つである。</p>')
A(fig('fig_cause_flexure',
      '望遠鏡の姿勢によるたわみ。分光器は望遠鏡の後ろにぶら下がっているので、望遠鏡の向きが変わると重力のかかり方が変わり、'
      '分光器の中の部品がわずかに動く。comp を撮ったとき（①）と天体を撮ったとき（②）で姿勢が違うと、'
      '同じ波長の光でも検出器の上で Δx だけずれた位置に落ちる。comp の目盛りで読むと、天体の波長がまるごとずれて見える。'
      '温度の変化でも同じことが起きる。'))
A(fig('fig_cause_slit',
      'スリットの中での星の位置。comp のランプはスリット全体を一様に照らすので、線の形は箱型で、その中心はスリットの中央になる。'
      '星はスリットより大きくぼやけた像で、スリットを通るのはその一部だけ。星がスリットの中央にあれば線の中心は comp と同じだが（破線）、'
      '端に寄ると線の中心がずれ、波長がずれて見える（実線）。スリットの幅の向きは、検出器の上では波長の向きになる。'))
A('<p>どちらの原因でも、天体の光の中に「正しい波長が分かっている目印」があれば、ずれを直接測って直せる。</p>')

# 2
A('<h2>2. どの程度ずれていたか</h2>')
A('<p>大気の酸素と水蒸気は、地上に届く前の星の光に吸収線を付ける。この吸収線の波長は実験室で精密に分かっていて（HITRAN2020, Gordon et al. 2022）、'
  'しかも星の光と同じ経路を通る。SCAT の波長範囲では O₂ B 帯（6890 Å 付近）、H₂O 帯（7250 Å 付近）、O₂ A 帯（7640 Å 付近）が使える。'
  'それぞれの帯で δ を測ると、次の図のようになった。</p>')
A(fig('fig_delta_vs_wavelength',
      '帯ごとの δ（夜の全フレームの中央値）と、それを通る直線。白抜きの菱形が直線で Hα へ外挿した値。'
      'ずれは夜ごとに違い（2022-09-03 の方が 1.6 Å 大きい）、どちらの夜も波長に対して約 −2 Å / 1000 Å の傾きを持つ。'
      'つまり「全体がずれる」だけでなく「目盛りの間隔が 0.2% 違う」。'))
A('<table><thead><tr><th>夜</th><th>天体</th><th>フレーム数</th><th>δ₀（Hα）</th><th>δ₁</th><th>速度に換算</th></tr></thead><tbody>'
  + ''.join(f'<tr><td>{lab}</td><td>{star}</td><td>{int(S.loc[n].n_frames)}</td><td>{line.loc[n].median_delta_A:+.2f} Å</td>'
            f'<td>{line.loc[n].slope_A_per_1000A:+.2f} Å / 1000 Å</td><td>{S.loc[n].delta0_kms:.0f} km/s</td></tr>'
            for n, lab, star in [(20230723, '2023-07-23', 'IM Peg'), (20220903, '2022-09-03', 'II Peg')])
  + '</tbody></table>')
A('<p>Hα より青い側には使える強い大気吸収帯が無いので、Hα の値は外挿になる。'
  '外挿の確からしさは 4 章で評価する（直線と 2 次式の差、空の Hg 輝線での確かめ）。</p>')

# 3
A('<h2>3. どのように補正するか</h2>')
A('<p><strong>(1) 帯ごとに δ を測る。</strong>大気の透過率のモデルを、comp で決めた線の形で画素に積分し、δ だけずらして星のスペクトルに当てる。</p>')
A(mblock(r'F(x) = C(x)\,\frac{\int T_{\mathrm{O_2}}(\lambda)^{a_1}\,T_{\mathrm{H_2O}}(\lambda)^{a_2}\,P(x \mid \lambda + \delta)\,d\lambda}{\int P(x \mid \lambda + \delta)\,d\lambda}'))
A('<p>F(x) は画素 x でのモデルのカウント、C(x) は連続光（画素の 2 次式）、T<sub>O₂</sub> と T<sub>H₂O</sub> は酸素と水蒸気の透過率、'
  'a<sub>1</sub> と a<sub>2</sub> は吸収の深さの倍率（エアマスと水蒸気量の違いを吸収する）、P(x | λ) は波長 λ の光が画素 x に落とすカウント（comp で決めた線の形）。'
  'δ, a<sub>1</sub>, a<sub>2</sub> は格子で探し、C は線形に解く。</p>')
A(fig('fig_method_band_fit',
      'O₂ B 帯での当てはめの例（2022-09-03 の 1 フレーム）。灰色の線（ずれ 0 のモデル）は吸収の位置が星のスペクトルより青い側にあり、'
      '赤い線（δ だけずらしたモデル）はよく合う。帯の縁の急な落ち込みの位置で δ が決まる。'))
A('<p><strong>(2) 3 帯の δ を直線で結んで、波長ごとのずれにする。</strong></p>')
A(mblock(r'\delta(\lambda) = \delta_0 + \delta_1\,(\lambda - 6562.8\,\text{\AA})'))
A('<p><strong>(3) 波長を直す。</strong>観測者の系の波長から δ を引き、そのあと太陽系重心補正を掛ける。</p>')
A(mblock(r'\lambda_{\mathrm{bary}} = \bigl(\lambda_{\mathrm{comp}} - \delta(\lambda_{\mathrm{comp}})\bigr)\left(1 + \frac{v_{\mathrm{corr}}}{c}\right)'))
A('<p>1 枚のフレームだけで測ると δ₀ の雑音が ±0.4 Å（±17〜22 km/s）あるので、既定では<strong>夜の全フレームの中央値</strong>で 1 本の直線を引き、'
  'その天体の全フレームに同じ補正を掛ける。パイプラインでは次のように選べる。</p>')
A('<table><thead><tr><th>オプション</th><th>補正のしかた</th><th>使いどころ</th></tr></thead><tbody>'
  '<tr><td><code>--telluric night</code>（既定）</td><td>天体ごとに、夜の全フレームの中央値で 1 本の直線</td><td>通常の解析</td></tr>'
  '<tr><td><code>--telluric trend</code></td><td>帯ごとの δ を時刻の 1 次式で当て、各フレームの時刻での値で直線</td><td>夜の中でずれが動く場合（4 章）</td></tr>'
  '<tr><td><code>--telluric frame</code></td><td>フレームごとに 3 帯で直線</td><td>確認用（雑音が大きい）</td></tr>'
  '<tr><td><code>--telluric off</code></td><td>補正しない（測定と記録だけ）</td><td>従来との比較</td></tr>'
  '</tbody></table>')
A('<p>測った値は夜のディレクトリの <code>telluric_frames.csv</code>（フレームごと）と <code>telluric_night.csv</code>（天体ごとの δ₀, δ₁ と誤差）に残る。</p>')

# 4
A('<h2>4. 評価</h2>')
A('<h3>4.1 夜の中でずれは動くか</h3>')
A(fig('fig_frames_delta_time',
      'フレームごとの δ₀（2023-07-23, IM Peg 111 枚）。赤線が夜で共通の値、破線が時刻の 1 次式。'
      'フレームごとのばらつき（±0.43 Å）は 1 枚の雑音（±0.38 Å）とほぼ同じだが、夜の始めから終わりへ '
      '+0.27 ± 0.06 Å / 時 の変化が見える（4.5σ）。night で補正すると、夜の端で最大 ±0.28 Å（±13 km/s）の差が残る。'))
A('<p>この変化は帯によって向きが逆（O₂ B 帯 +0.12、O₂ A 帯 −0.18 Å / 時）で、目盛りの傾きも夜の中で変わっている。'
  'この夜は天体の高度も 30° から 55° へ一様に上がっているので、<strong>分光器の温度変化・たわみによる本当の変化か、'
  '吸収の深さに依存する測定の偏りかは、この 1 夜では区別できない</strong>。'
  '2022-09-03（0.7 時間）では有意な変化は見えなかった（+0.99 ± 0.53 Å / 時）。'
  'フレアの前後で速度を比べるときは、<code>night</code> と <code>trend</code> の両方で結果が変わらないことを確かめる。</p>')

A('<h3>4.2 補正したあとに残る不確かさ</h3>')
A(fig('fig_error_budget',
      'Hα での不確かさの内訳（速度に換算）。1 枚だけで測ると雑音が最も大きいが、夜で平均すると 2〜5 km/s に下がる。'
      '平均したあとに残る主な項目は、Hα への外挿の形と夜の中の変化で、どちらも 7〜10 km/s。'))
rows = []
for it in E['item'].unique():
    g = E[E['item'] == it].set_index('night')
    kind = '夜で共通' if g['kind'].iloc[0] == 'night' else 'フレームごと'
    v = [f"{g.loc[n, 'err_kms']:.0f}" if pd.notna(g.loc[n, 'err_kms']) else '–' for n in [20230723, 20220903]]
    rows.append(f'<tr><td>{it}</td><td>{v[0]}</td><td>{v[1]}</td><td>{kind}</td></tr>')
A('<table><thead><tr><th>項目</th><th>2023-07-23 [km/s]</th><th>2022-09-03 [km/s]</th><th>性質</th></tr></thead><tbody>' + ''.join(rows) +
  f'<tr><td><strong>補正後に残る不確かさ（夜で平均したあとの項目の二乗和）</strong></td><td><strong>{a23.err_total_kms:.0f}</strong></td>'
  f'<td><strong>{a22.err_total_kms:.0f}</strong></td><td></td></tr></tbody></table>')
A('<p>「夜で共通」の項目は、同じ夜のフレームどうしの比較（静穏時に対するフレア中の速度など）には効かない。'
  '相対的な速度に効くのは「フレームごと」の項目だけである。'
  '「comp の線の形の解の違い」は、comp の当てはめで残差の大きさが違う 2 つの解（0.7% と 1.2%）が出るフレームどうしで、'
  'δ₀ の平均がどれだけ違うかから見積もった（2023-07-23 は 1 種類の解だけだったので見積もれない）。</p>')

A('<h3>4.3 独立な確かめ</h3>')
A(fig('fig_check_sky_hg',
      'スカイを引く前の空の光に写る街明かりの水銀（Hg）輝線（◇）と、大気吸収帯（●）のずれ。'
      '2 夜の差は Hg 線で +1.7 Å、大気吸収帯の Hα で +1.4 Å とおおむね一致し、夜ごとに変わるずれは空の光と星の光で共通とみてよい。'
      'ただし Hg 線は comp の線が無い波長（5850 Å より青い側）にあるため、絶対値の確かめにはまだ使えない。'))
A(fig('fig_check_rv_regions_20230723',
      '星の光球の吸収線で測った視線速度を、波長の領域ごとに並べたもの（2023-07-23, PHOENIX の合成スペクトル Husser et al. 2013 と比較）。'
      '補正前（灰）は波長とともに下がり、大気吸収線で測った目盛りの違いと同じ向き。'
      'ただし領域ごとのばらつきが ±40 km/s と大きく、補正が正しいかをこの方法で決着させることはできなかった。'))
A('<table><thead><tr><th>確かめ</th><th>結果</th></tr></thead><tbody>'
  '<tr><td>吸収線が星自身のものでないか（星の吸収線がほとんど無い高温星 2 Ori で同じ測定）</td><td>同じ夜の IM Peg と同じく O₂ B 帯で正、O₂ A 帯で負の δ が測れた → 測っているのは大気の吸収</td></tr>'
  '<tr><td>大気の気圧の違い（Paranal と SCAT のモデル）</td><td>δ の差は 0.06 Å 未満 → 無視できる</td></tr>'
  '<tr><td>空の Hg 輝線（図 8）</td><td>夜ごとの差は一致。絶対値は comp の範囲外のため未確認</td></tr>'
  '<tr><td>光球線の視線速度（図 9）</td><td>向きは合うが、精度が足りず決着せず</td></tr>'
  '</tbody></table>')

# 5
A('<h2>5. 残る課題</h2><ul>'
  '<li><strong>Hα での絶対値の確かめ</strong>: 視線速度が精密に分かっている標準星を comp と一緒に撮れば、補正後の速度を直接確かめられる。</li>'
  '<li><strong>夜の中の変化の原因</strong>: 天体の前後に comp を撮れば、分光器そのもののずれ（たわみ・温度）と大気吸収線で測ったずれを比べられる。</li>'
  '<li><strong>Hα より青い側の目印</strong>: comp を長く露光して Ne 5400 Å などを写せば、空の Hg 輝線を青い側の目印に使える。</li>'
  '</ul>')

A('<details><summary>再現方法（スクリプトとファイル）</summary><ul>'
  '<li>補正の本体: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/telluric_corr.py</code>'
  '（透過率 <code>data/telluric_lbl_scat.npz</code>: HITRAN2020 からの line-by-line 計算, <code>analysis/telluric/model/make_lbl.py</code>）</li>'
  '<li>組み込み先: <code>script/anapy_commands/mkspec_v6.py</code>（<code>wave()</code>, <code>telluric_finalize()</code>）、'
  '<code>script/anapy_commands/mkspec_v7.py</code>、<code>script/anascat_v8.py --telluric night|trend|frame|off</code></li>'
  '<li>設計と検証の記録: <code>analysis/telluric/LOGIC.md</code>（9〜14 章）</li>'
  '<li>このページの図と CSV: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/confluence_object/figs/</code>'
  '（<code>illustrations.py</code>, <code>make_figs.py</code>。入力は <code>anascat_v8.py</code> の出力: 2022-09-03 は一次処理から、'
  '2023-07-23 は既存の 1 次元スペクトルから <code>--start 7</code> で作成）</li>'
  '<li>図 8: <code>analysis/skyline/plot_sky_vs_telluric.py</code>、図 9: <code>analysis/telluric/rv_check.py</code>, <code>plot_rv_check.py</code></li>'
  '<li>注: comp の当てはめで前のフレームの解を初期値に引き継いでいた不具合を直した結果、2022-09-03 の δ₀ は以前の解析の +2.38 Å から '
  f'{a22.delta0_A:+.2f} Å に変わった（LOGIC.md 14 章）。図 8・図 9 は修正前の解析で作ったもの（2023-07-23 の δ₀ はほぼ同じ）。</li>'
  '</ul></details>')

open(os.path.join(HERE, 'confluence_page.html'), 'w').write('\n'.join(P))
print('wrote confluence_page.html', sum(len(p) for p in P))
