"""Confluence「スクリプトの処理速度改善」(pageId 88604724) の本文 HTML を作る。 python build_page.py → confluence_page.html"""
import json, os
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
PAGE = '88604724'
M = json.load(open(os.path.join(HERE, 'media_ids.json')))
ph = pd.read_csv(os.path.join(HERE, 'figs', 'fig_speed_phase_bars.csv'))
sc = pd.read_csv(os.path.join(HERE, 'time_v8_scaling_20220903.csv'))
rl = pd.read_csv(os.path.join(HERE, 'realtime_latency.csv'))
pj = pd.read_csv(os.path.join(HERE, 'figs', 'fig_speed_projection.csv'))
cmp_ = pd.read_csv(os.path.join(HERE, 'compare_20220903.csv')).set_index('kind')
T0, T1, T2 = ph.total_real.round(0).astype(int)
FIGDIR = '/Users/urabesouta/Desktop/lab/ana_scat_improve/analysis/speed/figs/'


def fig(name, n, cap, w=760):
    fid, col = M[name + '.png']
    return (f'<figure data-type="media-single" data-layout="center" data-width="{w}" data-width-type="pixel">'
            f'<div data-type="media" data-media-type="file" data-id="{fid}" data-collection="{col}" data-alt="{name}.png"></div>'
            f'</figure><p><strong>図 {n}.</strong> {cap}</p>\n')


def table(head, rows):
    h = ''.join(f'<th>{x}</th>' for x in head)
    b = ''.join('<tr>' + ''.join(f'<td>{x}</td>' for x in r) + '</tr>' for r in rows)
    return f'<table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>\n'


j = sc[sc.plots == True].set_index('jobs')
lat_med, lat_max = rl.total.median(), rl.total.max()
H = []
H.append(f'''<div data-type="panel-success"><p><strong>結論</strong></p><ul>
<li>1 夜（2022-09-03, fits 98 枚・スペクトル 21 本）の解析が <strong>{T0} s → {T2} s</strong>（3.1 倍速）になった。波長較正の不具合を直したことで遅くなった分（{T1} s）と比べると 4.5 倍速。結果は従来と同じ（波長の差 0.002 Å 以下）。</li>
<li>途中で書き出すファイルが <strong>1 夜 1.1 GB → 20 MB</strong> になった。</li>
<li>観測中に 1 フレームが届いてから波長較正と大気吸収線の補正まで終わる時間は <strong>中央値 {lat_med:.1f} s・最大 {lat_max:.0f} s</strong> で、露光時間 120 s より十分短い。<strong>リアルタイム解析は処理時間の面では可能</strong>。</li>
</ul></div>
''')
H.append(fig('fig_speed_phase_bars', 1,
             f'1 夜の処理時間の内訳（Phase 1–10）。上が改善前、中が波長較正の不具合（前のフレームの解を初期値に引き継いでいた）を直しただけのもの、下が今回の改善後（<code>anascat_v8.py</code>, 8 並列）。'
             f'改善前は 2 次元画像の書き出しと読み込み（Phase 2–6, 水色・青）が半分を占めていた。改善後に残る主な時間は波長較正（Phase 7, 赤）と等価幅の測定（Phase 10, 灰）。', 900))

H.append('<h2>1. なぜ速くするか</h2><ul>'
         '<li><strong>全データの解析し直し</strong>: 今回の波長較正の改善と大気吸収線による補正を反映するには、10 天体・約 10 年分のデータを最初から流し直す必要がある。</li>'
         '<li><strong>リアルタイム解析</strong>: 観測中にスペクトルがすぐに出れば、Hα の強まりや速度の変化からフレアの兆候をその場でつかめる（追加の観測や他の望遠鏡への連絡に間に合う）。</li></ul>\n')

H.append('<h2>2. どこが遅かったか</h2>'
         '<p>改善前（<code>anascat_v7.py</code>）の時間を Phase ごとに測った（図 1 上）。遅い部分は次の 3 つだった。</p>' +
         table(['Phase', '時間（改善前）', '遅い理由'], [
             ['2–5 較正画像・trim・dark・flat', '32 s', '天体フレームも含め、2 次元画像を処理のたびに CSV（1 枚 約 10 MB）に書き出し、次の Phase で読み直していた'],
             ['6 1 次元化', '23 s', '2 次元 CSV の読み込み、行ごとの Python のループ、確認用の図（1 フレーム 9 枚）'],
             ['7 波長較正', '36 s → 83 s', '1 フレームずつ順番に処理。comp の当てはめ（スペクトル全体のモデル）が重い。不具合修正（下の注）で 1 フレームあたりの計算が増えた'],
         ]) +
         '<p><strong>注（不具合修正の代償）:</strong> comp の当てはめで前のフレームの解を初期値に引き継いでいたため、一部のフレームで悪い解に落ちていた（残差 0.7% のはずが 1.2%）。'
         'フレームごとに最初から解くように直すと解は正しくなるが、Phase 7 が 36 s → 83 s に増えた（図 1 中）。今回の高速化は、この増えた分も含めて取り戻すことを目標にした。</p>\n')

H.append('<h2>3. 何を変えたか</h2>' +
         table(['変更', '対象', '効果（2022-09-03）'], [
             ['天体フレームは fits → trim → dark 引き → flat 割り → 1 次元化 をメモリ上で続けて処理し、2 次元 CSV を書かない（<code>--save-2d</code> で従来どおり書ける）', 'Phase 2–6', '55 s → 9 s（1 プロセスでも）'],
             ['1 次元化の行ごとのループを numpy の配列計算に置き換え', 'Phase 6', '上に含む'],
             ['フレームごとの処理（Phase 6, 7）を複数のプロセスで並列に実行（<code>--jobs</code>）。各プロセスの行列計算は 1 スレッドにして CPU の取り合いを防ぐ', 'Phase 6, 7', 'Phase 7: 84 s → 17 s（8 並列）'],
             ['comp の当てはめの行列（ほとんどが 0）を疎行列で持つ', 'Phase 7', '1.6 倍速'],
             ['大気吸収線の当てはめで、線の形を前もって表にしておく', 'Phase 7', '1 フレーム 3.6 s → 0.5 s'],
             ['確認用の図を省略できるようにした（<code>--no-plots</code>）', 'Phase 6, 7', '1 夜 0.5 s 程度（効果は小さい）'],
             ['Phase ごとの時間を <code>anascat_time.csv</code> に記録', '全体', '次の改善の手がかり'],
         ]) +
         '<p>新しい版は <code>script/anascat_v8.py</code>（中身は <code>anapy_commands/mkspec_v7.py</code>）。従来の <code>anascat_v7.py</code> もそのまま使える。</p>\n')

H.append('<h2>4. 評価</h2><h3>4.1 結果は変わらないか</h3>'
         '<p>同じ夜を、不具合修正後の v7 と v8 で処理して出力を比べた（<code>compare_outputs.py</code>）。差は計算機の丸め誤差の大きさで、解析結果としては同じ。</p>' +
         table(['出力', '比べたファイル数', '最大の差'], [
             ['1 次元スペクトル（星・comp・空）', '21 × 3', f'相対 {cmp_.loc["1dim_sky", "max_rel"]:.0e} 以下'],
             ['波長（太陽系重心補正後）', '21', f'{cmp_.loc["wave_lambda_A", "max_abs"]:.3f} Å（0.1 km/s）'],
             ['フラックス較正後のスペクトル', '20', f'相対 {cmp_.loc["spec", "max_rel"]:.0e}'],
             ['大気吸収線の補正量 δ₀（Hα での波長のずれ）', '2 天体', f'{cmp_.loc["telluric_delta0_A", "max_abs"]:.0e} Å'],
         ]))
H.append('<h3>4.2 並列数を増やすとどこまで速くなるか</h3>')
H.append(fig('fig_speed_jobs_scaling', 2,
             f'並列数（<code>--jobs</code>）と 1 夜の処理時間（Apple M5 Pro, 15 コア）。1 並列でも {j.loc[1, "total"]:.0f} s で改善前と同じくらい（不具合修正の分を 2 次元処理の短縮で取り戻した）。'
             f'8 並列で {j.loc[8, "total"]:.0f} s になり、それ以上は速くならない。残りは並列にしていない Phase 10（7 s）と、Phase 7 で最も時間の掛かるフレーム（最大 13 s）で決まっている。既定は「CPU 数 − 1、最大 8」。', 640))
H.append('<h3>4.3 ディスク容量</h3>')
H.append(fig('fig_speed_disk', 3,
             '1 夜のディレクトリの容量。改善前は生データ（fits）と同じくらいの量（1.1 GB）の 2 次元 CSV を書いていた。改善後は 1 次元スペクトルと確認用の図だけで 20 MB（図なしで 12 MB）。10 年分を流し直しても、ディスクが中間ファイルで埋まらない。', 700))
H.append('<h3>4.4 リアルタイム解析に間に合うか</h3>')
H.append(fig('fig_speed_realtime_latency', 4,
             f'観測中に 1 フレーム（露光 120 s）が届いてから、波長較正と大気吸収線のずれ δ の測定まで終わる時間（2022-09-03 の最初の 10 フレーム、1 プロセス）。dark / flat / comp の較正画像は夜の始めに 1 回だけ作る（{rl.calibration_once_s.iloc[0]:.1f} s）。'
             f'fits の読み込みから 1 次元化までは 0.05 s で、時間のほとんどは comp の波長解（1.5〜13 s）。最も遅いフレームでも露光時間の 1/9 なので、次のフレームが届く前に処理が終わる。', 760))
H.append('<p>ただし、今あるのは「1 フレームずつ処理できる関数」と時間の計測（<code>realtime_latency.py</code>）までで、観測中にフォルダを見張って新しい fits を自動で処理する仕組みはまだ無い。'
         'また、大気吸収線の補正は夜の全フレームの平均を使うので、観測中は 1 枚ごとの値（雑音 ±0.4 Å）か、それまでのフレームの平均を使うことになる。</p>\n')
H.append('<h3>4.5 全データの解析し直しに掛かる時間</h3>')
H.append(fig('fig_speed_projection', 5,
             '全データを最初から解析し直す時間の見積もり。<strong>仮定</strong>: 10 天体 × 10 年 × 1 天体あたり年 30 夜 = 3000 夜、1 夜 30 スペクトル（計 9 万本）。2022-09-03 で測った 1 スペクトルあたりの時間（図 1 の合計 ÷ 21 本）を掛けた。'
             f'改善前の {pj.hours_all.iloc[0]:.0f} 時間（不具合修正後は {pj.hours_all.iloc[1]:.0f} 時間）が、<strong>{pj.hours_all.iloc[2]:.0f} 時間（1.6 日）</strong>になる。夜の数とスペクトルの数は仮の値なので、実際の数が分かれば比例で読み替えられる。', 720))

H.append('<h2>5. 残る課題</h2><ul>'
         '<li><strong>comp の波長解（Phase 7）</strong>: 当てはめの微分を差分で数値的に求めているため、フレームによって 1.5〜13 s 掛かる。微分を式で与えれば数倍速くなる見込み。</li>'
         '<li><strong>等価幅の測定（Phase 10, <code>anaew_v6</code>）</strong>: 7 s 掛かり、今回は手を付けていない。8 並列にしたあとの全体（31 s）の 1/4 を占める。</li>'
         '<li><strong>リアルタイム解析の仕組み</strong>: 新しい fits を見張って 1 フレームずつ処理し、Hα の等価幅と速度をその場で表示する仕組みを作る。</li>'
         '<li><strong>実データでの全体の見積もり</strong>: 実際の夜の数とフレームの数を数えて、図 5 の仮定を置き換える。</li></ul>\n')

H.append('<h2>使い方</h2>'
         '<p>従来の <code>anascat_v7.py</code> と同じく、夜のディレクトリ名を渡す。</p>'
         '<pre><code>cd script\npython anascat_v8.py 20230723                       # 全部（Phase 1–12）、既定の並列数\npython anascat_v8.py 20230723 --jobs 8 --no-plots   # 8 並列、確認用の図なし（全データを流し直すとき）\npython anascat_v8.py 20230723 --db /path/to/scat_alpy --upto 10\npython anascat_v8.py 20230723 --start 7             # 1 次元化まで済んでいる夜を Phase 7 から</code></pre>' +
         table(['オプション', '意味'], [
             ['<code>--db</code>', '夜のディレクトリが並ぶ親ディレクトリ'],
             ['<code>--jobs N</code>', '並列に処理するプロセスの数（既定: CPU 数 − 1、最大 8）'],
             ['<code>--no-plots</code>', '確認用の図を作らない'],
             ['<code>--save-2d</code>', 'v7 と同じく 2 次元 CSV も書く（確認用）'],
             ['<code>--telluric night|trend|frame|off</code>', '大気吸収線による波長補正（既定 night）'],
             ['<code>--upto N</code> / <code>--start 1|6|7</code>', 'Phase N まで実行 / 途中の Phase から実行'],
         ]))

H.append('<details><summary>再現方法（スクリプトとファイル）</summary><ul>'
         '<li>パイプライン: <code>/Users/urabesouta/Desktop/lab/ana_scat_improve/script/anascat_v8.py</code>, <code>script/anapy_commands/mkspec_v7.py</code>, <code>wavecal_atlas.py</code>, <code>telluric_corr.py</code></li>'
         '<li>時間の計測: 各夜のディレクトリの <code>anascat_time.csv</code>。改善前後の比較は <code>analysis/speed/time_v7_v8_20220903.csv</code>、並列数ごとは <code>analysis/speed/time_v8_scaling_20220903.csv</code>（<code>--upto 10</code>）</li>'
         '<li>出力の比較: <code>analysis/speed/compare_outputs.py</code> → <code>compare_20220903.csv</code></li>'
         '<li>リアルタイムの遅れ: <code>analysis/speed/realtime_latency.py &lt;夜のディレクトリ&gt;</code> → <code>realtime_latency.csv</code></li>'
         f'<li>図と CSV: <code>{FIGDIR}</code>（<code>analysis/speed/make_figs.py</code>）</li>'
         '<li>計測した計算機: Apple M5 Pro（15 コア）, Python 3.13, numpy 2.3, pandas 2.3, scipy 1.16</li></ul></details>')

open(os.path.join(HERE, 'confluence_page.html'), 'w').write(''.join(H))
print(len(''.join(H)))
