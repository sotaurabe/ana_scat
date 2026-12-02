"""Confluence「波長較正の精度改善」（https://skart.atlassian.net/wiki/x/L4BIBQ）の本文 HTML を作る。

    python make_figs.py      # 図と CSV
    python upload_figs.py    # 添付 → media_ids.json
    python build_page.py     # → confluence_page.html
"""
import json, os, html

HERE = os.path.dirname(os.path.abspath(__file__))
MEDIA = json.load(open(os.path.join(HERE, 'media_ids.json')))
MATHBLOCK_KEY = 'bfbdad9b-f287-4c31-8a85-b5eef1afb341/6064f27e-077e-440b-a00f-5b743eff0f92/static/mathblock'
C = 299792.458
HA = 6562.79


def kms(a):
    return a / HA * C


def mblock(tex):
    p = json.dumps({"guestParams": {"alignment": "center", "latex": tex},
                    "macroParams": {"body": {"value": tex}}}, ensure_ascii=False)
    return (f'<div data-type="extension" data-extension-key="{MATHBLOCK_KEY}" '
            f'data-extension-type="com.atlassian.ecosystem" data-layout="default" '
            f'data-parameters="{html.escape(p, quote=True)}">LaTeX Math Block</div>')


N = [0]


def fig(name, claim, width=760):
    N[0] += 1
    fid, col = MEDIA[name + '.png']
    return (f'<figure data-type="media-single" data-layout="center" data-width="{width}" data-width-type="pixel">'
            f'<div data-type="media" data-media-type="file" data-id="{fid}" data-collection="{col}" data-alt="{name}.png"></div>'
            f'</figure><p><strong>図 {N[0]}.</strong> {claim}</p>')


P = []
A = P.append

A('<div data-type="panel-success"><p><strong>結論</strong></p><ul>'
  f'<li>Hα での波長のずれは <strong>+1.76 Å → +0.44 Å</strong>（2023-07-23）、<strong>+1.70 Å → −0.21 Å</strong>（2022-09-03）に減った。'
  f'速度にすると約 {kms(1.76):.0f} km/s → {kms(0.44):.0f} / {kms(-0.21):.0f} km/s。</li>'
  '<li>フレームによって Hα が約 1.7 Å 飛ぶ現象（112 枚中 13 枚）が無くなった。</li>'
  '<li>残るずれは比較光（comp）の中で測ったもので、天体の運動ではなく装置側の誤差。天体フレームでの補正は次の課題（大気吸収線を使う）。</li>'
  '</ul></div>')
A(fig('fig_summary_ha_offset',
      'Hα での波長のずれ（夜ごとの中央値）。灰が修正前、赤が修正後。'
      'ずれは「較正後の波長 − 正しい波長」で、正しい波長には comp ランプに微量に含まれる水素の Hα 線（6562.79 Å, NIST）を使った。'
      'この線は波長較正には使っていないので、独立な答え合わせになる。', 560))

A('<p>このページでの「ずれ」は、すべて <strong>較正後の波長 − 正しい波長</strong>（Å）を指す。正なら赤い側にずれている。'
  'Hα では 1 Å が約 46 km/s に当たる。</p>')

# 1
A('<h2>1. 課題</h2>')
A('<p>従来の処理（<code>mkspec_v5.py</code>）は、Hα 付近の 7 本の comp の線それぞれに ±15 Å の窓でガウシアンを当て、'
  'その中心を線の位置として 1 次式で波長を決めていた。'
  'ところが <strong>6402 Å の窓には 6383 Å の線も入っていて、ガウシアンの中心が 2 本の間の谷（6393 Å）に落ちる</strong>。'
  'この 1 本の誤りが 1 次式全体を引っ張っていた。</p>')
A(fig('fig_issue_6402_window',
      '6402 Å 付近の comp（黒）。黄色が 6402 Å 用の窓、赤線がガウシアンの中心。中心が線の上ではなく谷に来ている。'
      '横軸は従来の粗い較正（Step 1）での波長。'))

# 2
A('<h2>2. どの程度ずれていたか</h2>')
A('<p>comp の 25 本の線について、従来の較正で付けた波長と NIST の波長を比べた。'
  'Hα の近く（6400–6530 Å）で +1.5〜+3 Å、離れた波長では最大 12.7 Å ずれていた。'
  '波長の目盛りの間隔（分散）そのものが約 1.5% 違っていたためである。</p>')
A(fig('fig_offset_old',
      '修正前の、comp の各線でのずれ（2023-07-23）。Hα をはさんで右下がりに大きくずれている。'))
A('<p>さらに、6402 Å のガウシアンがたまたま正しい線に乗るフレームでは Hα が約 1.7 Å 飛ぶ。'
  'フレームごとの Hα のずれは 4 章の図 6 に示す。</p>')

# 3
A('<h2>3. どのように修正したか</h2>')
A('<p>線を 1 本ずつ測るのをやめ、<strong>近くの線もすべて NIST の位置に並べたモデルを、comp 全体（5750–7800 Å）に一度に当てる</strong>方法に変えた。'
  'モデルは次の式で表す。</p>')
A(mblock(r'\mathrm{comp}(x) = \sum_k A_k \, P\bigl(x - X(\lambda_k)\bigr)'))
A('<p>ここで x は画素の番号、λ<sub>k</sub> は k 番目の線の NIST の波長（Kramida et al. 2023）、'
  'X(λ) は波長を画素に直す関数（これが求めたい波長解）、A<sub>k</sub> は k 番目の線の強さ、P は 1 本の線の形（装置で広がった線の形）である。</p>')
A('<ul>'
  '<li><strong>位置:</strong> 線の位置は NIST の波長に固定し、動かすのは波長解 X(λ) だけ。すべての線が同じ X(λ) で一緒に動く。</li>'
  '<li><strong>強さ:</strong> 各線の強さ A<sub>k</sub> は、そのフレームの comp から同時に求める（実測）。'
  '同じ元素で 4.5 Å 以内に並ぶ線は、強さの比を NIST の値に固定して 1 本にまとめる。</li>'
  '<li><strong>形:</strong> 線の幅（FWHM ≈ 11 Å）と形は、波長によってゆっくり変わるとして同時に求める。</li>'
  '<li><strong>使わない線:</strong> Ne と Ar が 4.5 Å 以内で重なる組や、NIST に強度の無い組は、強さだけ当てて位置の情報には使わない。</li>'
  '</ul>')
A(fig('fig_method_model_ha',
      '図 2 と同じ 6383/6402 Å 付近を新方式で当てたもの。黒が comp、青が 1 本ずつの線（点線がその NIST の位置）、赤がその和。'
      '6402 Å の右裾にある 6410/6416 Å の弱い線も一緒に入れるので、6383 Å や裾の線に引っ張られない。'))

# 4
A('<h2>4. 修正前と修正後の比較</h2>')
A(fig('fig_resid_before_after',
      'comp の各線でのずれ（灰: 修正前、赤: 修正後）。修正後は、その線を抜いて決めた波長解で測っている（その線自身には合わせていない）。'
      '波長全体でずれがほぼ 0 にそろった。'))
A(fig('fig_lamp_ha_before_after',
      'フレームごとの Hα のずれ（2023-07-23, IM Peg 112 枚）。修正前は約 +1.76 Å に加えて 13 枚が 0 Å 付近へ飛んでいたが、'
      '修正後は全フレームが +0.44 Å のまわりにそろう（ばらつき 0.06 Å）。'))
A('<table><thead><tr><th></th><th>修正前</th><th>修正後</th></tr></thead><tbody>'
  f'<tr><td>Hα のずれ（2023-07-23）</td><td>+1.76 Å（{kms(1.757):.0f} km/s）</td><td>+0.44 Å（{kms(0.436):.0f} km/s）</td></tr>'
  f'<tr><td>Hα のずれ（2022-09-03）</td><td>+1.70 Å（{kms(1.696):.0f} km/s）</td><td>−0.21 Å（{kms(-0.212):.0f} km/s）</td></tr>'
  '<tr><td>フレームによる飛び</td><td>13 / 112 枚で約 1.7 Å</td><td>なし</td></tr>'
  '<tr><td>comp の線のずれ（RMS, 25 本）</td><td>7.4 Å</td><td>1.1 Å（中央値 0.37 Å）</td></tr>'
  '<tr><td>処理時間（1 フレーム）</td><td>0.1 秒</td><td>0.8 秒</td></tr>'
  '</tbody></table>')
A('<p><strong>残るずれ（+0.44 / −0.21 Å）について:</strong> comp はランプだけを撮った画像なので、ここで測った Hα は星ではなくランプの水素線である。'
  'したがってこのずれは連星の公転やフレアの運動ではなく、波長較正の誤差。'
  'Hα の近くに位置の基準に使える Ne/Ar 線が少ないことが原因と考えている。'
  '天体フレームでは、さらに comp と天体の撮影時の装置の状態の違いも加わるため、天体フレーム中の大気吸収線で直接ずれを測って補正する方法を次に検討する。</p>')

# 5
A('<h2>5. あわせて直したこと: 太陽系重心補正</h2>')
A('<ul>'
  '<li>補正の向きが逆だった（補正速度を引いていた）。astropy の定義どおり、観測した速度に補正速度 v<sub>corr</sub> を<strong>足す</strong>向きにした。</li>'
  '<li>Hα での量を全波長に一律で引いていたのを、波長に比例するずらし方に直した。</li>'
  '<li>露光開始時刻ではなく露光中央の時刻で計算するようにした。</li>'
  '</ul>')
A(mblock(r'\lambda_{\mathrm{bary}} = \lambda_{\mathrm{obs}} \left( 1 + \frac{v_{\mathrm{corr}}}{c} \right)'))
A('<p>λ<sub>obs</sub> は観測された波長、λ<sub>bary</sub> は太陽系重心から見た波長、'
  'v<sub>corr</sub> は astropy の <code>SkyCoord.radial_velocity_correction(kind=\'barycentric\')</code> が返す補正速度、c は光速。'
  f'2023-07-23 の IM Peg では v<sub>corr</sub> = +21.45 km/s で、従来は Hα で 2 × 21.45 ≈ 43 km/s（0.94 Å）逆にずらしていたことになる。</p>')

# 再現
A('<details><summary>再現方法（スクリプトとファイル）</summary>'
  '<ul>'
  '<li>新しい波長較正: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anapy_commands/wavecal_atlas.py</code></li>'
  '<li>組み込み先: <code>script/anapy_commands/mkspec_v6.py</code>（<code>wave()</code>）、<code>script/anascat_v7.py</code></li>'
  '<li>線リスト: <code>script/anapy_commands/data/nist_NeI_ArI_5600_8000.csv</code>（NIST ASD, Kramida et al. 2023）</li>'
  '<li>検証: <code>analysis/wavecal_v2/validate.py</code>、<code>analysis/wavecal_v2/test_mkspec_v6.py</code></li>'
  '<li>このページの図と CSV: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/confluence_wavecal/figs/</code>（<code>make_figs.py</code> で作成）</li>'
  '<li>修正前の処理の詳しい説明: 「ana_scat.pyの仕組み」の図 5・図 6</li>'
  '</ul></details>')

open(os.path.join(HERE, 'confluence_page.html'), 'w').write('\n'.join(P))
print('wrote confluence_page.html', sum(len(p) for p in P))
