"""Confluence「ana_scat.pyの仕組み」の本文 HTML を組み立てる。

図は figs/ の PNG。media_ids.json（{ファイル名: [fileId, collection]}）があれば
<figure> で埋め込み、無ければ「添付待ち」の仮置きにする。

    python build_confluence_html.py  →  confluence_page.html
"""
import json, os, html

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, 'figs')
MEDIA = {}
if os.path.exists(os.path.join(HERE, 'media_ids.json')):
    MEDIA = json.load(open(os.path.join(HERE, 'media_ids.json')))

MATHBLOCK_KEY = 'bfbdad9b-f287-4c31-8a85-b5eef1afb341/6064f27e-077e-440b-a00f-5b743eff0f92/static/mathblock'


def mblock(tex):
    p = json.dumps({"guestParams": {"alignment": "center", "latex": tex},
                    "macroParams": {"body": {"value": tex}}}, ensure_ascii=False)
    return (f'<div data-type="extension" data-extension-key="{MATHBLOCK_KEY}" '
            f'data-extension-type="com.atlassian.ecosystem" data-layout="default" '
            f'data-parameters="{html.escape(p, quote=True)}">LaTeX Math Block</div>')


def minline(tex):
    p = json.dumps({"macroParams": {"body": {"value": tex}}}, ensure_ascii=False)
    return (f'<span data-type="inline-extension" data-extension-key="mathinline" '
            f'data-extension-type="com.atlassian.confluence.macro.core" '
            f'data-parameters="{html.escape(p, quote=True)}"></span>')


FIGNO = [0]


def fig(name, content, claim, width=900):
    FIGNO[0] += 1
    n = FIGNO[0]
    png = name + '.png'
    if png in MEDIA:
        fid, col = MEDIA[png]
        img = (f'<figure data-type="media-single" data-layout="center" data-width="{width}" data-width-type="pixel">'
               f'<div data-type="media" data-media-type="file" data-id="{fid}" data-collection="{col}" data-alt="{png}"></div>'
               f'</figure>')
    else:
        img = f'<div data-type="panel-note"><p>（図 {n} の画像は添付待ち: <code>{png}</code>）</p></div>'
    tbl = ('<table><thead><tr><th>パネル</th><th>内容</th><th>この図で主張したいこと</th></tr></thead>'
           f'<tbody><tr><td>図 {n}</td><td>{content}</td><td>{claim}</td></tr></tbody></table>')
    return f'<p><strong>図 {n}.</strong> <code>{png}</code></p>' + img + tbl


C = 299792.458
parts = []
A = parts.append

# ------------------------------------------------------------------ 結論
A('<div data-type="panel-success">'
  '<p><strong>結論</strong>（2023-07-23 IM Peg 111 フレームで検証）</p>'
  '<ul>'
  '<li><strong>波長較正: Hα で −86 km/s（−1.87 Å）の系統誤差</strong>が 111 枚中 101 枚に出ている。'
  '原因は Step 2 の参照線 6402 Å のフィット窓に、隣の 6383 Å 線が入り込むこと。この 1 本を外すだけで誤差は −12 km/s になる（図 8）。</li>'
  '<li><strong>太陽系重心補正の向きが逆の可能性が高い（要確認）。</strong>本当なら誤差は −2 v<sub>corr</sub> で、季節により最大 ±60 km/s（図 10）。</li>'
  '<li><strong>処理速度:</strong> 1 夜 約 10 分（手元 Mac で実測）。そのうち約半分は、フレームごとに天体座標をネットで問い合わせる待ち時間。残りは主に PNG の描画と、2 次元画像の CSV 読み書き（図 11, 12）。</li>'
  '</ul></div>')

A('<div data-type="extension" data-extension-key="toc" data-extension-type="com.atlassian.confluence.macro.core" '
  'data-parameters=\'{"macroParams":{"maxLevel":{"value":"2"}},"macroMetadata":{"schemaVersion":{"value":"1"},"title":"Table of Contents"}}\'></div>')

# ------------------------------------------------------------------ 俯瞰
A('<h2>1. 全体像: ana_scat は 12 段階のパイプライン</h2>')
A('<p><code>anascat_v6.py</code>（コメント上の名前は <code>ana_scat.py</code>）は観測日のディレクトリ名を引数に取り、'
  '生 FITS から等価幅（EW）までを順に作る。処理本体は <code>anapy_commands/mkspec_v5.py</code> に、'
  'ファイルの対応表は <code>df_info_v5.py</code> に、等価幅は <code>anaew_v6.py</code> にある。'
  '各段の入出力はすべて CSV ファイルで受け渡し、どのファイルを処理するかは <code>df_info.csv</code> の列で管理している。</p>')
A(fig('fig_pipeline_flow',
      'P1〜P12 の処理の順序と内容。色はデータの形（管理表・2 次元画像・1 次元スペクトル）を表す。',
      '波長較正（P7）は 1 次元化（P6）の直後にあり、星と同じ開口で取り出した比較光（comp）を使う。'
      'P7 の誤差は、その後の強度較正・等価幅・速度のすべてに引き継がれる。', 1100))

A('<h3>記号の一覧</h3>')
A('<table><thead><tr><th>記号</th><th>意味</th><th>単位</th></tr></thead><tbody>'
  '<tr><td>x</td><td>検出器の分散方向（波長方向）のピクセル位置</td><td>pix</td></tr>'
  '<tr><td>y</td><td>検出器の空間方向（スリット方向）のピクセル位置</td><td>pix</td></tr>'
  '<tr><td>I(x, y)</td><td>ダーク減算・フラット割り後の 2 次元画像のカウント</td><td>ADU</td></tr>'
  '<tr><td>y<sub>c</sub>(x)</td><td>星のスペクトルの軌跡（各 x で明るさが最大の y を直線で近似したもの）</td><td>pix</td></tr>'
  '<tr><td>σ<sub>y</sub></td><td>星の空間方向の断面をガウシアンで近似したときの幅（標準偏差）</td><td>pix</td></tr>'
  '<tr><td>C(x)</td><td>1 次元化した星のカウント（空を差し引いたもの）</td><td>ADU</td></tr>'
  '<tr><td>λ<sub>1</sub>(x)</td><td>Step 1（8 本の線・3 次式）で求めた波長</td><td>Å</td></tr>'
  '<tr><td>λ<sub>2</sub>(x)</td><td>Step 2（Hα 近傍 7 本・1 次式）で補正した波長（重心補正の前）</td><td>Å</td></tr>'
  '<tr><td>λ<sub>NIST</sub></td><td>NIST 原子スペクトルデータベースの空気中波長（文献値）</td><td>Å</td></tr>'
  '<tr><td>v<sub>corr</sub></td><td>太陽系重心補正速度。観測された視線速度に<strong>足す</strong>と太陽系重心系の速度になる量（astropy の定義）</td><td>km/s</td></tr>'
  '<tr><td>c</td><td>光速 299792.458</td><td>km/s</td></tr>'
  '<tr><td>Δv</td><td>波長の誤差 Δλ を Hα（6562.8 Å）での速度に直したもの: Δv = c Δλ / 6562.8 Å。1 Å ≈ 45.7 km/s</td><td>km/s</td></tr>'
  '</tbody></table>')

# ------------------------------------------------------------------ 各段の表
A('<h2>2. 各段の処理内容</h2>')
rows = [
    ('P1', 'df_info_v5.make', 'FITS ファイル名から天体名・種別（標準星/目的星/較正）を判定し、ヘッダから露光時間と観測開始時刻を読む。'
     'comp・flat・標準星・露光時間ごとの dark がそろっているか確認し、足りなければ LACK.log を出して中止する。中間ファイル名の列もここで全部作る。'),
    ('P2', 'mkspec.trim', '全 FITS（生データ）を x 500–2749, y 800–1350 に切り出して <code>_trim.csv</code> に書く。'),
    ('P3', 'mkspec.medn', 'dark（露光時間ごと）・comp・flat・標準星を、ピクセルごとの中央値で 1 枚にする。'),
    ('P4', 'mkspec.dsub', '星・comp・flat・標準星から同じ露光時間の dark_median を引く（<code>_dark.csv</code>）。'),
    ('P5', 'mkspec.fdiv', 'flat_median をその全体平均で割って規格化し、それで割る（<code>_flat.csv</code>）。'),
    ('P6', 'mkspec.onedim', '星の軌跡 y<sub>c</sub>(x) を直線で求め、断面のガウシアン幅 σ<sub>y</sub> から開口を決めて 1 次元化する（式 1）。'
     '同じ開口で comp_median も足し合わせ、星ごとの 1 次元 comp（<code>_1dim_comp.csv</code>）を作る。軌跡の直線フィットの換算カイ二乗が 100 を超えたフレームは捨てる。'),
    ('P7', 'mkspec.wave', '1 次元 comp から波長を決め（Step 1, 2）、太陽系重心補正をかけて 3700–7500 Å を <code>_wave.csv</code> に書く。3 節で詳しく見る。'),
    ('P8', 'func_standard_cal', '標準星の観測（counts/s）とモデル（13 次多項式, <code>modelfit_*.npy</code>）の比で感度関数を作る。吸収線の 10 区間はマスクして線形補間する。'),
    ('P9', 'mkspec.spec', '星の counts/s に感度関数を掛けてフラックス密度にする（<code>_spec.csv</code>）。'),
    ('P10', 'anaew_v6.ana', '天体ごとに Hα ±100 Å を 1 Å 刻みに補間し、テンプレートを作って EW・フラックスを測る。高度は astropy で計算。'),
    ('P11, P12', 'mk1day_wave_fanc, mk1day_avespec_v2', '1 日分の積算・平均化。<strong>このリポジトリにはモジュールが無く、中身は確認できていない。</strong>'),
]
A('<table><thead><tr><th>段</th><th>関数</th><th>処理内容</th></tr></thead><tbody>' +
  ''.join(f'<tr><td>{a}</td><td><code>{b}</code></td><td>{c}</td></tr>' for a, b, c in rows) + '</tbody></table>')

A('<h3>2.1 1 次元化（P6）</h3>')
A('<p>各 x で、星の開口（軌跡から ±5σ<sub>y</sub>）のカウントを足し、空の開口（7〜12σ<sub>y</sub>、両側）の中央値に星の開口の画素数 N<sub>src</sub> を掛けたものを引く。'
  'σ<sub>y</sub> は 500 pix ごとにガウシアンを当て直して更新し、5 pix を下限にする。</p>')
A(mblock(r'C(x) = \sum_{|y - y_c(x)| \le 5\sigma_y} I(x,y) \; - \; N_{\mathrm{src}} \cdot \operatorname*{median}_{7\sigma_y \le |y - y_c(x)| \le 12\sigma_y} I(x,y) \qquad (1)'))
A(fig('fig_2d_frame_trace',
      'impeg_60s_021（2023-07-23）のフラット割り後の 2 次元画像。青線が軌跡の直線フィット、破線が星（±5σ<sub>y</sub>）と空（7〜12σ<sub>y</sub>）の開口。',
      '軌跡は 1 本の直線で近似され、開口はその直線に沿った固定幅の帯になる。comp もこの帯で足し合わせるので、星ごとに少しずつ違う 1 次元 comp ができる。', 1000))
A(fig('fig_aperture_profile',
      '同じフレームの x = 1500 pix での空間方向の断面と、ガウシアンフィット、星と空の開口。',
      '星の開口 ±5σ<sub>y</sub> は断面の裾まで十分に含む。空の開口は星の光から十分離れている。', 800))

# ------------------------------------------------------------------ 波長較正
A('<h2>3. 波長較正（P7）の中身</h2>')
A('<p>波長較正は 3 段に分かれる。どれも、星と同じ開口で取り出した 1 次元 comp（Ne/Ar ランプ）を使う。'
  '<strong>comp は 1 夜に 1 回しか撮っておらず</strong>（2023-07-23 は 13:42 UT）、その中央値画像を全フレームで共有している。'
  'フレームごとの解の違いは、開口の位置が違うことだけから生じる。</p>')
A('<h3>Step 1: 強い 8 本で 3 次式</h3>')
A('<p>1 次元 comp の x = 1300–2300 pix の範囲で、明るい順に 8 本のピークを拾う（拾うたびに ±12 pix を除外）。'
  'それを x の小さい順に並べ、固定の波長表 5852, 6965, 7067, 7272, 7383, 7503, 7635, 7723 Å を<strong>順番どおりに</strong>割り当てる。'
  '各ピークの中心を ±12 pix のガウシアンで求め、3 次式を当てる。</p>')
A(mblock(r'\lambda_1(x) = \sum_{k=0}^{3} a_k\, x^k \qquad (2)'))
A(fig('fig_comp_step1_peaks',
      '1 次元 comp（impeg_60s_021）と、探索範囲（黄）、拾った 8 本（赤線）と割り当てた波長。',
      '8 本は 5852 Å の 1 本と 6965 Å 以上の 7 本で、<strong>その間の 5900–6950 Å（Hα を含む）には 1 本も無い。</strong>'
      'Hα での波長は 3 次式の内挿で決まっている。また線の同定は「明るい順」だけに頼っており、ランプの明るさの比が変わると割り当てがずれる。', 1000))
A('<h3>Step 2: Hα 近傍の 7 本で 1 次補正</h3>')
A('<p>Step 1 の波長軸の上で、6334.43, 6402.25, 6506.53, 6598.95, 6677.28, 6717.04, 6752.83 Å の ±15 Å の窓にガウシアンを当てて中心を求める。'
  'その中心を文献値に合わせる 1 次式を求めて、Step 1 の波長に重ねる。</p>')
A(mblock(r'\lambda_2(x) = b_1\, \lambda_1(x) + b_0 \qquad (3)'))
A(fig('fig_comp_step2_windows',
      'Step 1 の波長軸で見た 1 次元 comp（6250–6800 Å, 対数軸）。黄が ±15 Å のフィット窓、赤線がガウシアンの中心、緑点線が NIST の線位置。',
      '6402 Å の窓には 6383 Å の線も入っていて、ガウシアンの中心が<strong>2 本の間の谷（6393 Å）</strong>に落ちている。他の 6 本は線の上に乗っている。', 1000))
A('<h3>Step 3: 太陽系重心補正</h3>')
A('<p>天体名から <code>SkyCoord.from_name</code>（ネット問い合わせ）で座標を取り、<code>PyAstronomy.pyasl.helcorr</code> で補正速度 v<sub>corr</sub> を計算する。'
  'コードは、それを Hα の波長で Å に直して<strong>引いている</strong>（式 4）。'
  '一方、v<sub>corr</sub> を「観測速度に足す量」とする定義（astropy）に従うと、正しくは式 5 のように<strong>足す</strong>。</p>')
A(mblock(r'\lambda_{\mathrm{out}} = \lambda_2 - \frac{v_{\mathrm{corr}}}{c}\, 6562.8\,\text{\AA} \qquad (4)\quad\text{（現行のコード）}'))
A(mblock(r'\lambda_{\mathrm{bary}} = \lambda_2 \left( 1 + \frac{v_{\mathrm{corr}}}{c} \right) \qquad (5)\quad\text{（astropy の定義に従う場合）}'))
A('<p>式 4 では、補正量を全波長で Hα の値に固定している点も式 5 と違う（4000 Å では v<sub>corr</sub> の約 40% ずれる）。</p>')

# ------------------------------------------------------------------ 精度検証
A('<h2>4. 波長較正の精度を実データで検証</h2>')
A('<p>検証の方法: mkspec_v5.wave() を重心補正の手前まで同じ手順で再現し（<code>wavecal_repro.py</code>）、既存の <code>_wave.csv</code> と比べた。'
  '111 枚すべてで、差は波長によらない一定値（−0.468 Å, ばらつき 0.001 Å 以下）になった。この一定値は重心補正の分なので、再現は正しい。'
  'そのうえで、Step 1・2 で使っていない線も含め、comp に写っている Ne I / Ar I の <strong>28 本</strong>の中心をピクセル空間で測り、'
  'NIST の文献値と比べた。</p>')
A(fig('fig_wavecal_residuals_vs_nist',
      'comp の 28 本について、残差 λ<sub>NIST</sub> − λ（較正後）。灰: Step 1 のみ、赤: Step 1+2（現行の出力）、青: 参考として 28 本すべてに 3 次式を当てた場合（その線を除いてフィットした leave-one-out 残差）。黄帯は Step 2 の範囲、赤破線は Hα。右軸は Hα での速度換算。',
      '<strong>現行の出力は Hα 付近で約 −1.9 Å（−86 km/s）ずれ、Step 2 の範囲の外では最大 8 Å ずれる。</strong>'
      'Step 2 は Step 1 より悪くしている。同じ comp でも、全部の線を使えば Hα 付近の残差は 0.36 Å（17 km/s）まで下がる。', 1000))
A('<table><thead><tr><th>範囲</th><th>線の数</th><th>Step 1 のみ</th><th>Step 1+2（現行）</th><th>参考: 28 本で 3 次（LOO）</th></tr></thead><tbody>'
  '<tr><td>6300–6800 Å（Hα 近傍）</td><td>10</td><td>1.52 Å（69 km/s）</td><td>2.86 Å（131 km/s）</td><td>0.36 Å（17 km/s）</td></tr>'
  '<tr><td>5800–7800 Å（全体）</td><td>28</td><td>1.36 Å（62 km/s）</td><td>5.47 Å（250 km/s）</td><td>0.68 Å（31 km/s）</td></tr>'
  '</tbody></table><p style="font-size: 14px">表の値は残差の RMS。括弧内は Hα での速度換算。数値は <code>figs/wavecal_residual_rms.csv</code>。</p>')
A(fig('fig_step2_resid_all_frames',
      '全 111 フレームについて、Step 2 の 1 次フィットの各参照線での残差。黒線は中央値。',
      '残差はフレームによらず同じ値に固まっていて、ノイズではなく<strong>手法の系統誤差</strong>である。'
      'ただし 10 枚だけ 6402 Å のフィットが成功して残差が 0 付近になり、解が 2 通りに分かれている。', 850))
A(fig('fig_ha_error_per_frame',
      '各フレームの Hα（6562.8 Å）での波長誤差を、UT に対してプロットしたもの（重心補正の前）。'
      '誤差は、そのフレームの comp で測った 6300–6800 Å の線の残差を Hα に内挿して求めた。'
      '赤丸: 現行で 6402 Å のフィットが失敗したフレーム、赤の白抜き: 成功したフレーム、青: 6402 Å を参照線から外した場合の試算。',
      '現行の出力では、<strong>Hα の波長がフレームによって約 75 km/s 飛ぶ</strong>（−86 km/s が 101 枚、−9 km/s が 10 枚）。'
      '飛ぶかどうかは開口のわずかな違いで決まり、観測時刻とは関係ない。6402 Å を外すと全フレームが −12 ± 5 km/s にそろう。', 1000))
A('<div data-type="panel-warning"><p><strong>V<sub>cen</sub>（輝線の中心速度）への影響:</strong> '
  '1 夜の中で、10 枚だけ速度が約 +75 km/s ずれた点が混じる。等価幅は ±数 Å の波長ずれでは変わりにくいが、'
  '中心速度や翼の速度を時系列で見る解析では、見かけの変動になりうる。</p></div>')
A(fig('fig_telluric_drift',
      '大気の O<sub>2</sub> B 帯（6855–6935 Å）を各フレームで相互相関し、夜の中央値からの位置ずれを km/s で示したもの（水色: 各フレーム、青: 10 枚ごとの中央値と誤差）。赤線が comp を撮った時刻。',
      'comp は 1 回しか撮っていないが、2 時間の間に装置のたわみなどによるドリフトは<strong>±16 km/s 以内</strong>で、目立つ傾向は無い'
      '（1 枚あたりの測定ばらつきは 22 km/s）。今の誤差の主因はドリフトではなく、Step 2 の手法そのものである。', 950))
A(fig('fig_barycentric_sign',
      '現行の重心補正（式 4）が逆向きだった場合の速度誤差 −2 v<sub>corr</sub> を、SCAT の位置で 2023 年の 1 年分計算したもの'
      '（緑: IM Peg、青: HR 1099、赤: UX Ari）。星印は実データ（IM Peg, 2023-07-23）で、既存の出力に入っている補正量と、astropy の補正量（式 5）の差。',
      '既存の出力に入っている補正量は −0.468 Å。これは astropy の v<sub>corr</sub> = +21.4 km/s と<strong>大きさが一致し、符号だけが逆</strong>。'
      '符号が逆なら、誤差は −2 v<sub>corr</sub> で、天体と季節により <strong>−60〜+60 km/s</strong> の範囲で変わる。夜ごとの速度の比較にそのまま効く。', 950))
A('<div data-type="panel-note"><p><strong>符号の判断の根拠と確度:</strong> astropy の <code>radial_velocity_correction</code> は「観測速度に足す量」と定義されている。'
  'PyAstronomy の helcorr の説明文には符号の定義が書かれていない（同じページの baryCorr は「正なら地球が星に近づく向き」）。'
  '実データの補正量は astropy の値と大きさが 0.001 Å の精度で一致しているので、helcorr も同じ符号の値を返していると考えられる。'
  'その値を引いているので逆向きである、と判断した。'
  '<strong>確定させるには、視線速度の標準星を 1 夜解析するか、Step 2 を直したうえで O<sub>2</sub> B 帯の絶対位置を確かめる必要がある。</strong></p></div>')

# ------------------------------------------------------------------ 速度
A('<h2>5. 処理速度</h2>')
A('<p><code>time_phases.py</code> で mkspec_v5 の各関数を 1 フレームずつ（コードは改変せず）実行して時間を測り、2023-07-23 の枚数を掛けて 1 夜分にした。'
  'P10 は <code>anaew_v6.ana</code> を 1 夜分そのまま走らせ、cProfile で内訳を取った。'
  '計測したのは手元の Mac（SSD）なので、研究室の解析機（HDD・ネットワーク越しのディスク）ではディスク読み書きの分がもっと大きくなるはず。'
  'P11, P12 はモジュールが無いので測っていない。</p>')
A(fig('fig_runtime_per_night',
      '1 夜（IM Peg 111 フレーム）あたりの処理時間の内訳。赤は改善の効果が大きいもの。',
      '合計 約 10 分のうち、<strong>天体座標のネット問い合わせが 4.9 分（47%）</strong>。同じ天体なのにフレームごとに問い合わせている。'
      '次が 1 次元化（PNG を 1 フレーム 8 枚）1.9 分と、等価幅測定 1.3 分（うち 87% が PNG の描画）。', 900))
A(fig('fig_disk_usage',
      'sample_data/20230723 の 1 夜分の容量の内訳。',
      '1 夜 5.6 GB のうち、<strong>2 次元画像を CSV で書いた中間ファイル（_trim, _dark, _flat）が 3.9 GB</strong> で、生 FITS（1.6 GB）の 2.5 倍ある。'
      '浮動小数を文字で書くので重く、読み書きのたびに文字列の解析が入る。', 800))

# ------------------------------------------------------------------ その他
A('<h2>6. コードを読んで分かったその他の点</h2>')
A('<ul>'
  '<li><strong>Step 1 の波長表が整数に切り捨て</strong>になっている（例: 5852.488 → 5852, 7383.980 → 7383）。8 本の平均で −0.62 Å の偏りになる。</li>'
  '<li>Step 2 の 6677.28 Å は Ar I の線（NIST の相対強度 100）。実際に見えているのは 1 Å 隣の Ne I 6678.276 Å（同 5000）との混ざりで、ほぼ Ne の位置にある。この線だけで約 1 Å の偏りになる。</li>'
  '<li><code>df_info.csv</code> の <code>Func_a</code>, <code>Func_b</code> には「1 次関数の係数」とコメントがあるが、実際には Step 1 の 3 次式の 3 次と 2 次の係数が入っている。Step 2 の係数は保存されていない。</li>'
  '<li>コメントには「1 次で fit」とあるが、Step 1 は 3 次式。</li>'
  '<li>Step 2 のガウシアンは初期値が振幅 1000・連続成分 1000 に固定されている（実データの振幅は 4000〜15000）。コード中の <code>df3</code> は作られるが使われていない。</li>'
  '<li><strong>sample_data/20220903 の <code>_wave.csv</code> は Step 1 だけの結果と一致</strong>し、Step 2 と重心補正が入っていない（差は 10<sup>−7</sup> Å）。古い版（mkspec_v4 相当）で作った出力と考えられる。夜によって、較正の手順が違うデータが混ざっている。</li>'
  '<li>2023-07-23 の解析には、2023-03-10 の標準星（2 Ori）と、2023-03〜05 の dark が使われている。波長には影響しないが、強度較正の前提として注意が要る。</li>'
  '<li>PyAstronomy の helcorr の経度は東が正（PyAstronomy の説明文）。コードは東経 130.748° をそのまま渡しているので、ここは正しい。</li>'
  '<li>速度面: <code>onedim</code> と <code>spec</code> は 1 画素ずつ <code>pd.Series.at</code> で値を足しており、<code>df_info.csv</code> をフレームごとに読み書きし直している。</li>'
  '</ul>')

A('<h2>7. 改善の方向（次の作業の候補）</h2>')
A('<table><thead><tr><th>対象</th><th>案</th><th>期待される効果（本ページの検証から）</th></tr></thead><tbody>'
  '<tr><td>波長: Step 2</td><td>6402 Å を外す、または 6383/6402 を 2 本同時にフィットする。参照波長は NIST の値（小数まで）を使う</td><td>Hα 誤差 −86 → −12 km/s、フレーム間の飛びが無くなる（図 8）</td></tr>'
  '<tr><td>波長: 全体</td><td>「明るい順に 8 本」をやめ、線リストとの相互相関で同定し、28 本程度で 1 本の多項式を当てる</td><td>Hα 近傍の残差 RMS 0.36 Å（17 km/s）が目安（図 6 の青）</td></tr>'
  '<tr><td>重心補正</td><td>符号を確認し、λ に比例する形（式 5）にする</td><td>夜ごとに最大 ±60 km/s の誤差を除く（図 10）</td></tr>'
  '<tr><td>ドリフト</td><td>comp を観測の前後に撮る。大気の O<sub>2</sub> 帯でゼロ点を確認する</td><td>今は ±16 km/s 以内（図 9）なので優先度は低い</td></tr>'
  '<tr><td>速度</td><td>天体座標を 1 回だけ取って使い回す（または df_info に持たせる）</td><td>約 5 分 → ほぼ 0</td></tr>'
  '<tr><td>速度</td><td>診断用 PNG を必要なときだけ出す。中間の 2 次元画像は FITS/npy で持つか、メモリ上で受け渡す</td><td>約 3 分の短縮、ディスク 3.9 GB/夜の削減</td></tr>'
  '<tr><td>速度</td><td>1 画素ずつのループを numpy でまとめて計算する。フレームを並列に処理する</td><td>残りの数分をさらに短縮</td></tr>'
  '</tbody></table>')

# ------------------------------------------------------------------ 再現
A('<h2>8. 再現方法</h2>')
A('<ul>'
  '<li>スクリプト: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/overview/</code>'
  '<ul><li><code>wavecal_repro.py</code> … mkspec_v5.wave() の Step 1, 2 の再現</li>'
  '<li><code>make_overview_figs.py</code> … 本ページの図と CSV をすべて作る（<code>python make_overview_figs.py</code>）</li>'
  '<li><code>time_phases.py</code> … 各関数の 1 フレームの処理時間（<code>runtime_per_frame.csv</code>）</li>'
  '<li><code>upload_figs.py</code> … 図をこのページに添付（環境変数 CONFLUENCE_EMAIL / CONFLUENCE_API_TOKEN を使用）</li>'
  '<li><code>build_confluence_html.py</code> … 本ページの本文</li></ul></li>'
  '<li>図と CSV: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/overview/figs/</code>（図と同じ名前の <code>.csv</code>）</li>'
  '<li>対象のコード: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anascat_v6.py</code>, <code>script/anapy_commands/mkspec_v5.py</code>, <code>df_info_v5.py</code>, <code>func_standard_cal.py</code>, <code>anaew_v6.py</code></li>'
  '<li>データ: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/sample_data/20230723</code>（IM Peg）, <code>20220903</code>（II Peg）</li>'
  '<li>実行環境: Python 3.13, pandas 2.3.3, astropy 7.1.1。手元に無い specutils（import のみで未使用）と PyAstronomy は空のスタブで代用し、pandas 2 で廃止された <code>read_csv(squeeze=True)</code> だけ互換の処理を当てた。</li>'
  '</ul>')

A('<h2>9. 文献値と出典</h2>')
A('<table><thead><tr><th>値</th><th>用途</th><th>出典</th></tr></thead><tbody>'
  '<tr><td>Ne I / Ar I の空気中波長（28 本）</td><td>図 5, 6, 8 の基準</td><td>NIST Atomic Spectra Database（Kramida et al. 2023）。2026-12-02 に Ne I・Ar I の表で値を確認</td></tr>'
  '<tr><td>v<sub>corr</sub>（重心補正速度）</td><td>図 10</td><td>astropy <code>SkyCoord.radial_velocity_correction</code>（Astropy Collaboration 2022）。SCAT の位置はコード中の値（東経 130.74844°, 北緯 35.70839°, 30 m）</td></tr>'
  '<tr><td>helcorr の仕様（経度は東が正、符号の定義は記載なし）</td><td>3 節 Step 3</td><td>PyAstronomy の説明文（Czesla et al. 2019, ASCL:1906.010）</td></tr>'
  '<tr><td>IM Peg の座標 RA 343.2594°, Dec +16.8412°</td><td>図 10</td><td>CDS Sesame。anaew_v6 の実行時に <code>SkyCoord.from_name</code> で取得した値（図 10 の計算ではこれを 0.1″ 単位に丸めた値を使用）</td></tr>'
  '<tr><td>HR 1099, UX Ari の座標</td><td>図 10 の曲線</td><td>概略値で、一次文献は確認していない（v<sub>corr</sub> の計算には 1′ 程度の精度で十分）</td></tr>'
  '<tr><td>Hα 6562.8 Å</td><td>速度換算</td><td>コード中の値をそのまま使用</td></tr>'
  '</tbody></table>')

A('<details><summary>掲載から外したパネルとその理由</summary>'
  '<ul>'
  '<li><strong>O<sub>2</sub> A 帯（7594 Å）でのドリフト</strong>（<code>fig_telluric_drift.csv</code> の初版に含めていた）: '
  'A 帯は Step 2 の範囲の外で、波長解が外挿になる。相互相関も ±500 km/s の外れ値が多く、ドリフトの主張を支えられないため外した。</li>'
  '<li><strong>Step 1 の pix→λ の 3 次式そのもの</strong>: ほぼ直線（分散 2.43 Å/pix）で、図から読み取れる情報が無い。精度は図 6 で示した。</li>'
  '<li><strong>処理時間のライブラリ別内訳</strong>: P10 の 87% が描画であることは図 11 のラベルと本文で十分なので、別の図にしなかった。</li>'
  '</ul></details>')

out = ''.join(parts)
open(os.path.join(HERE, 'confluence_page.html'), 'w').write(out)
print(len(out), 'chars; figures:', FIGNO[0], '; embedded:', len(MEDIA))
