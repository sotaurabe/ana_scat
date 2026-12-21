"""Confluence「大気吸収線のずれδの決め方」（page 97452038）を書く（2026-12-21）。

    set -a && source ~/.zshenv && set +a     # CONFLUENCE_EMAIL, CONFLUENCE_API_TOKEN
    python build_confluence.py
- draw.io の図: ページにある draw.io マクロの添付（.drawio と .drawio.png）を、telluric_adaptive_flow.drawio(.png) の中身で新しい版にする
- 図: analysis/telluric/out/ と このディレクトリの PNG・CSV を添付して埋め込む
"""
import os, re, json, html, requests

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.abspath(os.path.join(HERE, '..', 'out'))
BASE = 'https://skart.atlassian.net/wiki'
AUTH = (os.environ['CONFLUENCE_EMAIL'], os.environ['CONFLUENCE_API_TOKEN'])
PAGE = 97452038
TPL = open(os.path.join(HERE, 'math_block_template.xml')).read()
REPO = '/Users/urabesouta/Desktop/lab/ana_scat_improve'


def attach(path, name=None, mime=None):
    name = name or os.path.basename(path)
    mime = mime or ('image/png' if name.endswith('.png') else 'application/vnd.jgraph.mxfile' if name.endswith('.drawio') else 'text/csv')
    with open(path, 'rb') as f:
        r = requests.put(f'{BASE}/rest/api/content/{PAGE}/child/attachment', auth=AUTH, headers={'X-Atlassian-Token': 'nocheck'},
                         files={'file': (name, f, mime)}, data={'minorEdit': 'true'})
    r.raise_for_status()
    return name


def fig(name, width=680, d=OUTD):
    attach(os.path.join(d, name + '.png'))
    if os.path.exists(os.path.join(d, name + '.csv')):
        attach(os.path.join(d, name + '.csv'))
    return (f'<ac:image ac:align="center" ac:layout="center" ac:custom-width="true" ac:alt="{name}" ac:width="{width}">'
            f'<ri:attachment ri:filename="{name}.png" /></ac:image>')


def math(tex):
    old = re.search(r'<ac:adf-parameter key="latex">(.*?)</ac:adf-parameter>', TPL, re.S).group(1)
    return TPL.replace(old, html.escape(tex, quote=False))


def table(head, rows):
    return ('<table data-layout="default"><tbody><tr>' + ''.join(f'<th><p>{h}</p></th>' for h in head) + '</tr>'
            + ''.join('<tr>' + ''.join(f'<td><p>{c}</p></td>' for c in r) + '</tr>' for r in rows) + '</tbody></table>')


def claim(rows):
    return table(['図', '内容', 'この図で主張したいこと'], rows)


def panel(kind, inner):
    return (f'<ac:adf-extension><ac:adf-node type="panel"><ac:adf-attribute key="panel-type">{kind}</ac:adf-attribute>'
            f'<ac:adf-content>{inner}</ac:adf-content></ac:adf-node></ac:adf-extension>')


def expand(title, inner):
    return (f'<ac:structured-macro ac:name="expand"><ac:parameter ac:name="title">{title}</ac:parameter>'
            f'<ac:rich-text-body>{inner}</ac:rich-text-body></ac:structured-macro>')


def cap(n, text):
    return f'<p><strong>図 {n}.</strong> {text}</p>'


cur = requests.get(f'{BASE}/api/v2/pages/{PAGE}?body-format=storage', auth=AUTH).json()
old = cur['body']['storage']['value']

# --- draw.io: 既存のマクロが指す添付を新しい版にし、表示の大きさと版を合わせる
m = re.search(r'<ac:adf-parameter key="diagram-name">(.*?)</ac:adf-parameter>', old)
dname = html.unescape(m.group(1))
attach(os.path.join(HERE, 'telluric_adaptive_flow.drawio'), dname)
attach(os.path.join(HERE, 'telluric_adaptive_flow.drawio.png'), dname + '.png')
rev = int(re.search(r'<ac:adf-parameter key="revision" type="integer">(\d+)</ac:adf-parameter>', old).group(1)) + 1
drawio = re.search(r'<ac:adf-extension>.*?static/drawio.*?</ac:adf-extension>', old, re.S).group(0)
drawio = re.sub(r'(<ac:adf-parameter key="revision" type="integer">)\d+', rf'\g<1>{rev}', drawio)
drawio = re.sub(r'(<ac:adf-parameter key="width" type="integer">)\d+', r'\g<1>1166', drawio)
drawio = re.sub(r'(<ac:adf-parameter key="height" type="integer">)\d+', r'\g<1>1631', drawio)

C = 299792.458
B = []
B.append(panel('success',
    '<p><strong>結論</strong>: 天体フレームの波長のずれ δ は、星の明るさと露光時間で精度が 10 倍以上違う。'
    'そこで ana_scat ver 8.4 の <code>--telluric adaptive</code> は天体ごとに、'
    '<strong>暗ければ足してから測る（画素の雑音 &gt; 5 %）／3 帯が 1 枚ごとにそろって揺れれば 1 枚ごとに引く（相関 ≥ 0.5）／それ以外は 30 分の窓で均す</strong> を自動で選ぶ。</p>'
    '<p>2 夜 10 天体で流すと、明るい 3 天体は「均す」、露光 10 s の σ Gem は「1 枚ごと」、暗い 6 天体は「足してから」に分かれた。'
    'δ を均す窓は Hα の時間分解能とは別に選べるので、<strong>均しても Hα の時間分解能は落ちない</strong>（Hα の速度の誤差の上乗せは 1 分の分解能で 1 %、30 分で 25 %）。</p>'))
B.append('<h2>全体の流れ（draw.io）</h2>'
         '<p>左の列が処理の流れ、右の黄色の付箋が「なぜその処理・閾値なのか」。下の節で 1 つずつ、根拠の図と一緒に説明する。</p>')
B.append(drawio)
B.append(expand('draw.io の図が表示されないとき（同じ図の PNG）', fig('telluric_adaptive_flow.drawio', 900, HERE)))

B.append('<h2>用語と記号</h2>'
         '<p>このページで使う言葉と記号を先にまとめる。読み手は分光の前提知識が無いものとして書く。</p>' +
         table(['記号・用語', '意味', '単位'], [
             ['波長のずれ δ', '天体フレームで「comp（較正ランプ）で決めた波長」から「本当の波長」を引いたもの。δ &gt; 0 なら赤い側にずれている', 'Å'],
             ['comp', '波長の目盛りを決めるために撮るネオン・アルゴンのランプの光。星とは別の時刻・別の光の通り道で撮るので、星の光とは少しずれる', '—'],
             ['大気吸収帯', '星の光が地球の大気を通るときに O<sub>2</sub> や H<sub>2</sub>O に吸われてできる谷。O<sub>2</sub> B（6890 Å）・H<sub>2</sub>O（7250 Å）・O<sub>2</sub> A（7640 Å）の 3 本を使う', '—'],
             ['δ<sub>0</sub>', 'Hα（6562.8 Å）の位置でのずれ', 'Å'],
             ['δ<sub>1</sub>', 'ずれの波長に対する傾き（波長が 1000 Å 違うとずれが何 Å 違うか）', 'Å / 1000 Å'],
             ['o', '1 枚（または足した 1 本）のずれが、夜の直線 δ<sub>0</sub> + δ<sub>1</sub>(λ − Hα) からどれだけ離れているか（Hα での値）', 'Å'],
             ['画素の雑音', '大気吸収帯の中の 1 画素のカウントが、フレームごとにどれだけぶれるか。連続光（吸収の無いところの明るさ）に対する %', '%'],
             ['N', '時間で隣り合うフレームを何枚足すか', '枚'],
             ['帯の揺れの相関 r', '隣り合うフレームの δ の差が、3 本の帯どうしでどれだけ同じ向きに動くか（3 組の相関係数の平均）。雑音なら ≈ 0、本物のずれなら ≈ 1', '—'],
             ['τ<sub>δ</sub>', 'δ を均す窓の幅', '分'],
             ['Δt', 'Hα の時系列の時間分解能（何分ずつ束ねて見るか）', '分'],
         ]))

B.append('<h2>0. なぜ大気の吸収線で直すのか</h2>'
         '<p>分光器の波長の目盛り（画素の番号 → 波長）は comp で決める。しかし星の光は comp と同じ道を通らない。'
         '望遠鏡の姿勢で分光器の部品がわずかにたわむ、スリット（光を通す細い溝）の中で星の位置がずれる、といった理由で、'
         '星のスペクトルは comp の目盛りに対して 1〜2 Å（Hα で 50〜100 km/s）ずれる。</p>'
         '<p>大気の吸収線は、星の光が望遠鏡に入る直前に地球の大気で付く。だから星がどんな速度で動いていても、吸収線の位置は動かない。'
         '正しい波長は実験室の測定から分かっている（HITRAN2020; Gordon et al. 2022）。つまり<strong>星の光そのものに写り込んだ目盛り</strong>で、'
         'その位置のずれを測れば、星の光が comp の目盛りからどれだけずれたかが分かる。</p>')

B.append('<h2>1〜3. 暗い星は足してから測る（閾値 5 %）</h2>'
         '<p><strong>何をする</strong>: 天体ごとに、時間で隣り合うフレームのスペクトルを連続光で割って差を取り、帯の中の画素の雑音を出す。'
         '差を取ると、星のスペクトルの形やモデルの合わなさ（毎フレーム同じ）は消え、フレームごとに変わる雑音だけが残る。'
         'この雑音が 5 % を超えたら、雑音が 5 % 以下になる枚数 N ずつ足してから δ を当てはめる。</p>' + math(r'N = \left\lceil \left(\frac{\text{画素の雑音}}{5\,\%}\right)^{2} \right\rceil') +
         '<p>N 枚足すと雑音は 1/√N になる（光の粒の数の揺らぎは √ で増えるので、割合では 1/√N で減る）ので、この N で 5 % に届く。</p>'
         '<p><strong>当てはめ</strong>とは、大気の透過率のモデル（HITRAN から計算）を、comp で決めた装置の線の形でぼかし、少しずつずらして、'
         '観測された帯の谷と最もよく合うずらし量 δ を探すこと。SCAT の分解能（Hα で約 500 km/s）では個々の吸収線は分かれず、帯全体がなまった 1 つの谷に見えるので、谷の形ごと合わせる。</p>' +
         fig('fig_delta_fail_vs_noise', 640) + cap(1, '11 組（4 夜）で、帯の中の画素の雑音と、3 帯がそろわない（当てはめが崩れる）フレームの割合。点線が 5 %。') +
         fig('fig_delta_a_vs_noise', 700) + cap(2, '同じ 11 組で、画素の雑音と、1 枚の δ(Hα) の雑音 a（隣り合うフレームの差から実測）。破線は a = 0.17 Å × 画素の雑音 [%]。白抜きは当てはめが崩れる組。') +
         claim([['図 1', '画素の雑音と、当てはめが崩れるフレームの割合', '5 % 以下の 8 組は 0〜7 % しか崩れないが、15 % で 28 %、28 % で 48 %、670 % でほぼ全部崩れる。5 % がその境目'],
                ['図 2', '画素の雑音と 1 枚の δ の雑音', '当てはめが成り立つ範囲では、δ の雑音は画素の雑音にほぼ比例する。だから画素の雑音を 5 % まで下げれば δ の精度も予測どおりに上がる。露光 10 s の σ Gem だけ線より上（下の 5a 節）']]))

B.append('<h2>4. 傾きは夜で 1 つにし、1 枚ごとには Hα でのずれ o だけを決める</h2>'
         '<p><strong>何をする</strong>: 夜の全フレームの、帯ごとの δ の中央値を通る直線を引く。</p>' +
         math(r'\delta(\lambda) = \delta_0 + \delta_1\,(\lambda - 6562.8\,\mathrm{\AA})') +
         '<p>各フレーム（または足した 1 本）では、3 帯それぞれの δ から直線の値を引き、誤差の重みで平均したものを、そのフレームのずれ o とする。</p>' +
         math(r'o = \frac{\sum_b w_b\,\bigl[\delta_b - \delta_0 - \delta_1(\lambda_b - 6562.8\,\mathrm{\AA})\bigr]}{\sum_b w_b},\qquad w_b = \frac{1}{\sigma_b^{2}}') +
         '<p>ここで b は帯（O<sub>2</sub> B・H<sub>2</sub>O・O<sub>2</sub> A）、λ<sub>b</sub> は帯の中心の波長、δ<sub>b</sub> と σ<sub>b</sub> はその帯で当てはめた δ とその誤差。</p>'
         '<p><strong>なぜ</strong>: Hα（6563 Å）は 3 帯（6890〜7640 Å）の外にある。1 枚ごとに直線を引いて Hα まで延ばすと、延ばした分だけ誤差が広がる（図 3）。'
         '傾き δ<sub>1</sub> は、星の光球の吸収線でも同じ値が出た本物の量で（ver 8.2 の検証）、1 夜の中ではほとんど変わらないので、夜で 1 つに決めて構わない。</p>' +
         fig('fig_delta_extrap_20230723', 640) + cap(3, '2023-07-23 IM Peg の 1 枚で、3 帯の δ（黒、誤差は 1 枚の典型値）を通る直線の 1σ の幅。灰色の帯が 3 帯の範囲、点線が Hα。') +
         claim([['図 3', '1 枚の 3 帯から引いた直線の不確かさを、波長ごとに描いたもの', '帯の中では ±0.15 Å なのに、Hα では ±0.38 Å に広がる（2.6 倍）。1 枚ごとに傾きまで決めると、Hα の補正が雑音だらけになる']]))

B.append('<h2>5a. 3 帯が 1 枚ごとにそろって揺れるなら、1 枚ごとに引く（閾値 0.5）</h2>'
         '<p><strong>何をする</strong>: 1 枚ずつ測れた天体（11 枚以上）で、隣り合うフレームの δ の差を帯ごとに出し、3 本の帯どうしの相関を見る。平均が 0.5 以上なら、各フレームの o をそのまま引く。</p>'
         '<p><strong>なぜ</strong>: 雑音は帯ごとに独立なので、差の相関は 0 に近い。一方、スリットの中で星の位置が 1 枚ごとに揺れると、スペクトル全体が同じだけずれるので 3 帯がそろって動く（相関 ≈ 1）。'
         'この本物の揺れは均すと消えてしまい、Hα には残る。露光 10 s の σ Gem で相関 0.74（共通の揺れ 0.40 Å ≈ 18 km/s）、ほかの 7 組は −0.06〜0.11 だったので、その間の 0.5 に置いた。</p>' +
         fig('fig_tradeoff_jitter_sigGem', 480) + cap(4, '露光 10 s の σ Gem（2023-12-22, 126 枚）で、隣り合うフレームの δ(Hα) の差（横）と、Hα の中心速度の差（縦）。実線は直線の当てはめ、点線は傾き 1。') +
         claim([['図 4', 'δ の 1 枚ごとの揺れと、Hα の速度の 1 枚ごとの揺れ', '両者は一緒に動く（相関 0.48）。δ の揺れが Hα にも本当に乗っているので、1 枚ごとの δ を引くと Hα の揺れが 43 → 38 km/s に減る']]))

B.append('<h2>5b. それ以外は 30 分の窓で均す</h2>'
         '<p><strong>何をする</strong>: 各フレームの時刻の前後 ±15 分にある o を平均する（中央値から 4σ を外れるものは除く）。</p>'
         '<p><strong>なぜ 30 分</strong>: 窓が短いと雑音が残り、長すぎると夜の中の本物のゆっくりした変化（例: 2023-07-23 で 0.27 Å/h）を取りこぼす。'
         'どちらが効くかを、「各フレームの δ を、そのフレームを除いた前後の窓の平均で予測したときの誤差（一つ抜き予測の誤差）」で調べた（図 5）。</p>' +
         fig('fig_tradeoff_loo', 700) + cap(5, '6 組で、窓の幅 τ<sub>δ</sub> と一つ抜き予測の誤差（組ごとに最小値で割った値）。灰色が 20〜40 分。凡例の括弧は露光時間と観測の長さ。') +
         '<p><strong>Hα の時間分解能は落ちない</strong>: δ は装置と大気で決まる量で、星の変化とは関係ない。だから δ を均す窓 τ<sub>δ</sub> と、Hα を何分ずつ束ねて見るか Δt は別々に選べる。'
         'Δt で束ねた Hα の中心速度の誤差は次のように分けられる。σ<sub>Hα</sub> は 1 枚の Hα の中心速度の雑音、t<sub>exp</sub> は露光時間、σ<sub>δ</sub>(τ<sub>δ</sub>) は窓 τ<sub>δ</sub> で均した δ の誤差（速度に換算）。</p>' +
         math(r'\sigma_{\mathrm{tot}}(\Delta t)^2 = \sigma_{\mathrm{H\alpha}}^2\,\frac{t_{\mathrm{exp}}}{\Delta t} + \sigma_\delta(\tau_\delta)^2') +
         fig('fig_tradeoff_total_20230723', 700) + cap(6, '2023-07-23 IM Peg（露光 60 s）で、Hα の時間分解能 Δt と Hα の中心速度の誤差。1 枚の雑音は Hα が 25.9 km/s、δ が 19.3 km/s。') +
         claim([['図 5', '窓の幅と、各フレームの δ を前後から予測した誤差', 'どの組も 10〜20 分までは広げるほど良くなり、20〜40 分で最小。2 時間続いた夜（2023-07-23）では 40 分より広げると取りこぼしで悪くなる。だから 30 分'],
                ['図 6', 'Hα の時間分解能ごとの、Hα の速度の誤差（δ の誤差込み）', '窓を max(Δt, 30 分) にすると（紫）、Δt = 1 分でも Hα だけの雑音（点線）の 1.01 倍、30 分以上でも 1.25 倍。夜で 1 つの値（灰、今の既定）は夜の中の変化を取りこぼして約 10 km/s で下げ止まる']]))

B.append('<h2>6. 波長を直す</h2>'
         '<p>5850 Å より赤い側（Hα を含む）は、直線にずれ o を足した δ<sub>0</sub> + o + δ<sub>1</sub>(λ − 6562.8 Å) を引く。'
         '5650 Å より青い側（Hβ〜Hδ）は、Hα での値 δ<sub>0</sub> + o を一定で引く。その間はなめらかにつなぐ。'
         '青い側を一定にするのは ver 8.2 から同じで、赤い側の傾きをそのまま延ばすと、高温の標準星のバルマー線で Hβ〜Hδ の速度が Hα と 60〜320 km/s ずれ、一定にすると 40〜75 km/s でそろったため。そのあと太陽系重心補正を掛ける。</p>')

B.append('<h2>7. 誤差は実測のばらつきから付ける</h2>'
         '<p><strong>何をする</strong>: 誤差 = o の隣り合う差から出したばらつき（1 単位あたり）÷ √（窓の中の単位の数）。</p>'
         '<p><strong>なぜ</strong>: 当てはめから出る誤差は、モデルと観測の合わなさ（全フレームで同じ形）を雑音とみなしてしまうので、積算しても下がらない（図 7 の青）。実際のばらつき（赤）は 1/√N で下がる。</p>' +
         fig('fig_delta_allan_20230723', 640) + cap(7, '2023-07-23 IM Peg（111 枚）で、積算時間と δ(Hα) のばらつき。赤: N 枚足してから当てた δ の、隣り合うグループの差から出したばらつき。□: 1 枚ずつの δ を N 枚で平均した値のばらつき。青: 当てはめの誤差。') +
         fig('fig_delta_allan_norm', 720) + cap(8, '11 組で、N 枚まとめたときの δ のばらつきを、1 枚の雑音 a で割った値。破線が 1/√N。') +
         claim([['図 7', '積算時間ごとの、実際のばらつきと当てはめの誤差', '実際のばらつきは 16 分で 0.10 Å まで下がるが、当てはめの誤差は 0.2 Å で下げ止まり、約 2 倍に出る。誤差は実測から付けるべき'],
                ['図 8', '11 組の、積算枚数とばらつき', '当てはめが成り立つ組はどれも 8〜16 枚まで 1/√N で減る。δ の 1 枚ごとのぶれは雑音で、足すか均せば減る（足すのと 1 枚ずつ当てて平均するのとで同じ結果）']]))

# 実データでの結果
B.append('<h2>実際の夜で流した結果（2023-12-22, 2023-10-28）</h2>'
         '<p>ver 8.4 の Phase 7 を <code>--telluric adaptive</code> で 2 夜に流した。天体ごとの判定が下の地図で、代表の 3 天体の時系列が図 10〜12。</p>' +
         fig('fig_adaptive_map', 720, HERE) + cap(9, '天体ごとの判定。横: 帯の画素の雑音（破線 5 %）、縦: 3 帯の δ の揺れの相関（点線 0.5）。色が選ばれた方法。四角は 11 枚未満で相関を計算できない天体（縦の位置は便宜上）。') +
         claim([['図 9', '10 天体の判定の地図', '画素の雑音と揺れの相関の 2 つだけで、3 つの方法にきれいに分かれる。境目の近くにいる天体は無く、判定は閾値の細かい値に左右されない']]))
import pandas as pd
R = pd.read_csv(os.path.join(HERE, 'fig_adaptive_map.csv'))
BN = {'window': '30 分の窓で均す', 'frame': '1 枚ごとに引く', 'stack': '足してから測る'}
B.append(table(['夜', '天体', '枚数', '画素の雑音 [%]', '揺れの相関', '足した枚数 N', '選ばれた方法', '掛けた δ(Hα) の中央値 [Å]', '夜で 1 つの値（night_split）[Å]', '誤差の中央値 [Å]'],
               [[r.night, r.star, r.n_frames, f'{r.noise_pct:.1f}', '—' if pd.isna(r.jitter_r_used) else f'{r.jitter_r_used:.2f}', r.n_stack, BN[r.branch],
                 f'{r.delta0_applied_median_A:+.2f}', f'{r.delta0_night_split_A:+.2f}', f'{r.err_applied_median_A:.2f}'] for r in R.itertuples()]))
for n, (tag, txt) in enumerate([('20231222_sigGem', '1 枚ごとに引く例: σ Gem（露光 10 s）。灰が 1 枚ずつ当てた δ(Hα)、紫が掛けた値（帯は誤差）、破線が夜で 1 つの値。'),
                                ('20231222_IIPeg', '30 分の窓で均す例: II Peg（露光 60 s）。夜の始めから終わりへ 0.9 → 0.6 Å とゆっくり変わる。'),
                                ('20231222_UXAri', '足してから測る例: UX Ari（2023-12-22、画素の雑音 32 %）。41 枚ずつ足して 3 本にしてから測った。')], start=10):
    B.append(fig(f'fig_adaptive_{tag}', 700, HERE) + cap(n, txt))
B.append(claim([['図 10', 'σ Gem の 1 枚ごとの δ と掛けた値', '1 枚ごとの揺れ（±0.4 Å）をそのまま引く。均すと、この本物の揺れが Hα に残る'],
                ['図 11', 'II Peg の 1 枚ごとの δ と掛けた値', '1 枚ずつの値は ±0.5 Å ばらつくが均され、夜の中のゆっくりした変化（約 0.3 Å）は追える。夜で 1 つの値（破線）では夜の始めで 0.2 Å ずれる'],
                ['図 12', 'UX Ari の 1 枚ごとの δ と掛けた値', '1 枚では ±5 Å もぶれて当てはめが崩れるが、足してからなら 0.6 Å の精度で測れる。1 枚ずつの値の中央値（破線、−0.6 Å）は、足してから測った値（約 −1.6 Å）と 1 Å 違い、崩れた当てはめに引きずられている可能性がある']]))

B.append('<h2>確かめていないこと</h2><ul>'
         '<li>5 %・0.5・30 分の 3 つの閾値は、4 夜 11 組から読み取った経験的な値。夜や天体を増やすと動く可能性がある。</li>'
         '<li>露光 3 s の実データ（Algol）では試していない。σ Gem（10 s）と同じく「1 枚ごと」に分かれると予想している。</li>'
         '<li>Hα の中心速度まで使って効果を確かめたのは IM Peg（2023-07-23）と σ Gem（2023-12-22）だけ。ほかの組は Hα が弱く中心を当てられていない。</li>'
         '<li>UX Ari（2023-12-22）で足してから測った値と夜で 1 つの値が 1 Å 違う件は、どちらが正しいかを独立に確かめていない。</li>'
         '<li>既定のモードは <code>night_split</code> のまま。<code>adaptive</code> を既定にするかは未定。</li></ul>')

B.append(expand('掲載から外した図と理由',
    table(['ファイル', '内容', '外した理由'], [
        ['fig_delta_resid_split_20230723.png', '当てはめの残差を、全フレームで共通の形とフレームごとの部分に分けた大きさ', '図 7（当てはめの誤差が下げ止まる）と同じことを別の形で見せているだけ'],
        ['fig_delta_allan_all.png', '11 組のばらつきを積算時間に対してそのまま描いたもの', '図 8（1 枚の雑音で割ったもの）の方が 1/√N との比較が一目で分かる。内容は重複'],
        ['fig_delta_tau_star_full.png', '組ごとの「それ以上足しても得をしない時間」τ* と下げ止まりの大きさ', '長い積算では差の数が 2〜5 個しかなく、ほとんどの組で τ* が決まらなかった（統計的に成り立たない）'],
    ])))

B.append('<h2>再現方法</h2>' + table(['何を', 'スクリプト', '出力（ローカル）'], [
    ['新しいモードの本体', f'{REPO}/script/anapy_commands/telluric_corr.py（adaptive_solution）、mkspec_v6.py（telluric_finalize）、mkspec_v7.py（wave）', '夜のディレクトリの telluric_frames.csv / telluric_night.csv'],
    ['流し方', 'python anascat_v8.py &lt;夜&gt; --db &lt;DB&gt; --start 7 --telluric adaptive', '同上'],
    ['図 1〜3, 7, 8', f'{REPO}/analysis/telluric/stack_test.py（夜・天体ごとの測定）, stack_figs.py, stack_all_figs.py', f'{REPO}/analysis/telluric/out/fig_delta_*.png / .csv'],
    ['図 4〜6', f'{REPO}/analysis/telluric/tradeoff_figs.py', f'{REPO}/analysis/telluric/out/fig_tradeoff_*.png / .csv'],
    ['図 9〜12', f'{REPO}/analysis/telluric/flow/adaptive_result_figs.py &lt;夜のディレクトリ&gt; ...', f'{REPO}/analysis/telluric/flow/fig_adaptive_*.png / .csv'],
    ['流れ図（draw.io）', f'{REPO}/analysis/telluric/flow/make_flow_drawio.py', f'{REPO}/analysis/telluric/flow/telluric_adaptive_flow.drawio（.png は draw.io で書き出し）'],
    ['このページ', f'{REPO}/analysis/telluric/flow/build_confluence.py', '—'],
]) + '<p>使ったデータ: /Users/urabesouta/Desktop/lab/ana_scat_v8_db/20231222, 20231028（Phase 7 を流し直したもの）、ana_scat_improve/sample_data/20230723, 20220903、ana_scat_alpy/20231228。</p>')

body = ''.join(B)
r = requests.put(f'{BASE}/api/v2/pages/{PAGE}', auth=AUTH, json=dict(
    id=str(PAGE), status='current', title=cur['title'], body=dict(representation='storage', value=body),
    version=dict(number=cur['version']['number'] + 1, message='ver 8.4 --telluric adaptive の流れと根拠')))
if r.status_code >= 300:
    print(r.status_code, r.text[:2000])
r.raise_for_status()
print('version', r.json()['version']['number'])
