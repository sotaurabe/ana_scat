"""大気吸収線による波長の補正（--telluric adaptive, ver 8.4）の流れを draw.io の図（.drawio）にする（2026-12-21）。

    python make_flow_drawio.py      → telluric_adaptive_flow.drawio
左の列が処理の流れ、右の列（黄色）が「なぜその処理・閾値なのか」。PNG は draw.io で書き出す。
"""
import os
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))
cells, eid = [], [100]


def nid():
    eid[0] += 1
    return f'n{eid[0]}'


def box(x, y, w, h, html, style):
    i = nid()
    cells.append(f'<mxCell id="{i}" value="{escape(html, {chr(34): "&quot;"})}" style="{style}" vertex="1" parent="1">'
                 f'<mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" as="geometry"/></mxCell>')
    return i


def edge(a, b, label='', style='', pts=None):
    i = nid()
    geo = '<mxGeometry relative="1" as="geometry">'
    if pts:
        geo += '<Array as="points">' + ''.join(f'<mxPoint x="{px}" y="{py}"/>' for px, py in pts) + '</Array>'
    geo += '</mxGeometry>'
    cells.append(f'<mxCell id="{i}" value="{escape(label)}" style="edgeStyle=orthogonalEdgeStyle;rounded=1;html=1;endArrow=block;'
                 f'strokeWidth=2;fontSize=13;fontStyle=1;labelBackgroundColor=#ffffff;{style}" edge="1" parent="1" source="{a}" target="{b}">'
                 f'{geo}</mxCell>')


F = 'fontFamily=Hiragino Sans;'
PROC = F + 'rounded=1;whiteSpace=wrap;html=1;fillColor=#dae8fc;strokeColor=#6c8ebf;fontSize=13;align=left;spacingLeft=8;spacingRight=8;'
DEC = F + 'rhombus;whiteSpace=wrap;html=1;fillColor=#fff2cc;strokeColor=#d6b656;fontSize=13;'
TERM = F + 'rounded=1;arcSize=50;whiteSpace=wrap;html=1;fillColor=#f5f5f5;strokeColor=#666666;fontSize=13;'
OUTS = F + 'shape=document;whiteSpace=wrap;html=1;boundedLbl=1;fillColor=#d5e8d4;strokeColor=#82b366;fontSize=13;align=left;spacingLeft=8;'
WHY = F + 'shape=note;size=14;whiteSpace=wrap;html=1;fillColor=#fffbe6;strokeColor=#bfa94a;fontSize=12;align=left;verticalAlign=top;spacingLeft=6;spacingRight=6;spacingTop=4;'
BR = F + 'rounded=1;whiteSpace=wrap;html=1;fontSize=13;align=left;spacingLeft=8;spacingRight=8;'
TITLE = F + 'text;html=1;fontSize=20;fontStyle=1;align=left;'
LINK = 'endArrow=none;dashed=1;strokeWidth=1;strokeColor=#bfa94a;'

X, W = 40, 470          # 流れの列
WX, WW = 600, 560       # 「なぜ」の列
box(X, 10, 1120, 40, '大気吸収線で波長のずれ δ を測って直す流れ（ana_scat ver 8.4, --telluric adaptive）', TITLE)

s0 = box(X + 85, 70, 300, 56, '<b>入力</b>：天体フレームの 1 次元スペクトル<br>と、comp で決めた波長解（Phase 7）', TERM)

s1 = box(X, 160, W, 96, '<b>① 物差しを用意する</b><br>星の光に地球の大気が付けた吸収帯 3 本<br>（O<sub>2</sub> B 6890 Å・H<sub>2</sub>O 7250 Å・O<sub>2</sub> A 7640 Å）'
         'の位置で、波長のずれ δ を測る', PROC)
w1 = box(WX, 160, WW, 96, '<b>なぜ？</b> 大気の吸収線は望遠鏡のすぐ上で付くので、星が動いていても動かない。'
         '正しい波長は実験で分かっている（HITRAN; Gordon et al. 2022）。だから「星の光そのものに写った目盛り」になる。'
         'comp（ランプ）は星と別の時刻・別の光の通り道なので、星の光とは少しずれる。', WHY)

s2 = box(X, 290, W, 80, '<b>② 天体ごとに、帯の中の画素の雑音を測る</b><br>時間で隣り合うフレームのスペクトルの差から、1 枚の雑音（連続光の %）を出す', PROC)
w2 = box(WX, 290, WW, 80, '<b>なぜ？</b> 星の明るさ・露光時間・空の状態で、1 枚の S/N は 100 倍以上違う（4 夜で 1.3 %〜670 %）。'
         '差を取るので、星のスペクトルの形やモデルの合わなさは消え、純粋な雑音だけが残る。', WHY)

d1 = box(X + 105, 400, 260, 130, '雑音 ≤ 5 % ？', DEC)
w3 = box(WX, 400, WW, 130, '<b>なぜ 5 %？</b> 11 組で、雑音が 5 % 以下なら 3 帯がそろわない（当てはめが崩れる）フレームは 0〜7 %。'
         '15 % で 28 %、28 % で 48 %、670 % でほぼ全部。<br><b>崩れる前に足す</b>：N 枚足すと雑音は 1/√N になるので、'
         'N =（雑音 / 5 %）<sup>2</sup> 枚で 5 % に届く。', WHY)

s3 = box(X + 310, 560, 190, 80, '<b>②′ 足す</b><br>時間で隣り合う N 枚を足して 1 本にしてから測る', BR + 'fillColor=#f8cecc;strokeColor=#b85450;')

s4 = box(X, 680, W, 96, '<b>③ 帯ごとに δ を当てはめる</b><br>大気の透過率のモデルを、comp で決めた装置の線の形でぼかし、'
         '少しずつずらして観測と最もよく合うずれ δ を探す（1 枚ずつ、または足した 1 本ずつ）', PROC)
w4 = box(WX, 680, WW, 96, '<b>なぜモデルで当てる？</b> SCAT の分解能（Hα で約 500 km/s）では個々の吸収線は分かれず、'
         '帯全体がなまった 1 つの谷に見える。谷の形をモデルで再現し、その位置のずれを測るのが最も精度がよい。', WHY)

s5 = box(X, 810, W, 110, '<b>④ 夜の直線と、1 枚ごとのずれ o を分ける</b><br>夜の全フレームの帯ごとの中央値から直線 δ(λ) = δ<sub>0</sub> + δ<sub>1</sub>(λ − Hα) を引く（傾き δ<sub>1</sub> は夜で 1 つ）。'
         '各フレームは、その直線からのずれ o を 3 帯の重み付き平均で求める', PROC)
w5 = box(WX, 810, WW, 110, '<b>なぜ傾きを夜で固定？</b> Hα（6563 Å）は 3 帯（6890〜7640 Å）の外にある。1 枚ごとに直線を引いて Hα まで延ばすと、'
         '誤差が帯の平均の 2.6 倍（1 枚 0.15 → 0.38 Å）に広がる。傾き自体は星の光球の吸収線でも確かめた本物の量で、夜の中ではほとんど変わらない。', WHY)

d2 = box(X + 105, 950, 260, 140, '3 帯のずれが<br>1 枚ごとに<br>そろって動く？<br>（相関 ≥ 0.5）', DEC)
w6 = box(WX, 950, WW, 140, '<b>見分け方</b>：隣り合うフレームの δ の差が、3 帯で同じ向きに動くかを相関で見る。雑音なら帯ごとにばらばら（相関 ≈ 0）、'
         'スペクトル全体が本当にずれたならそろう（≈ 1）。<br><b>なぜ 0.5？</b> 露光 10 s の σ Gem は 0.74（共通の揺れ 0.40 Å ≈ 18 km/s）、ほかの 7 組は −0.06〜0.11 で、その間に置いた。'
         '1 枚ずつ測った天体で 11 枚以上あるときだけ判定する。', WHY)

s6a = box(X - 20, 1130, 230, 110, '<b>⑤a 1 枚ごとに引く</b>（frame）<br>そのフレームのずれ o をそのまま使う', BR + 'fillColor=#e1d5e7;strokeColor=#9673a6;')
s6b = box(X + 250, 1130, 240, 110, '<b>⑤b 30 分の窓で均す</b>（window / stack）<br>前後 ±15 分の o を平均（4σ を外れるものは除く）', BR + 'fillColor=#e1d5e7;strokeColor=#9673a6;')
w7 = box(WX, 1120, WW, 140, '<b>なぜ 1 枚ごと？</b> 短い露光では、スリットの中の星の位置が 1 枚ごとに揺れ、そのずれは Hα にも乗る（σ Gem で Hα 速度と相関 0.48。'
         '引くと Hα の揺れが 43 → 38 km/s）。<br><b>なぜ 30 分？</b> 窓が短いと雑音が残り、長いと夜の中の本物のゆっくりした変化を取りこぼす。'
         '各フレームを前後で予測した誤差は 6 組とも 20〜40 分で最小。δ は装置と大気の量なので、均しても Hα の時間分解能は落ちない。', WHY)

s7 = box(X, 1290, W, 96, '<b>⑥ 波長を直す</b><br>赤い側（≥ 5850 Å）: λ − [δ<sub>0</sub> + o + δ<sub>1</sub>(λ − Hα)]<br>青い側（≤ 5650 Å、Hβ〜Hδ）: λ − (δ<sub>0</sub> + o)（一定）、間はなめらかにつなぐ', PROC)
w8 = box(WX, 1290, WW, 96, '<b>なぜ青い側は一定？</b> 赤い側の傾きは青い側へは続かない。高温の標準星のバルマー線で、直線をそのまま延ばすと Hβ〜Hδ が Hα と '
         '60〜320 km/s ずれ、一定で掛けると 40〜75 km/s でそろった（ver 8.2 から同じ）。', WHY)

s8 = box(X, 1420, W, 80, '<b>⑦ 誤差を付ける</b><br>δ の実測のばらつき（隣り合う差）÷ √（窓の中の枚数）', PROC)
w9 = box(WX, 1420, WW, 80, '<b>なぜ実測？</b> 当てはめから出る誤差は、モデルの合わなさ（全フレーム共通）を含むので、積算しても 0.2 Å で下げ止まり、'
         '実際のばらつき（16 分で 0.10 Å）の約 2 倍に出る。', WHY)

s9 = box(X + 35, 1530, 400, 86, '<b>出力</b>：太陽系重心補正をかけたスペクトル（*_wave.csv）<br>telluric_frames.csv（フレームごとの δ・選んだ方法・誤差）<br>telluric_night.csv（天体ごとの判定: adaptive_*）', OUTS)

edge(s0, s1); edge(s1, s2); edge(s2, d1)
edge(d1, s4, 'はい（1 枚ずつ）', 'labelPosition=left;align=right;')
edge(d1, s3, 'いいえ（暗い）', 'exitX=1;exitY=0.5;entryX=0.5;entryY=0;', pts=[(X + 380, 465)])
edge(s3, s4, '', 'exitX=0.5;exitY=1;entryX=0.83;entryY=0;')
edge(s4, s5); edge(s5, d2)
edge(d2, s6a, 'はい', 'exitX=0;exitY=0.5;entryX=0.5;entryY=0;')
edge(d2, s6b, 'いいえ', 'exitX=1;exitY=0.5;entryX=0.5;entryY=0;')
edge(s6a, s7, '', 'entryX=0.25;entryY=0;'); edge(s6b, s7, '', 'entryX=0.75;entryY=0;')
edge(s7, s8); edge(s8, s9)
for a, b in [(s1, w1), (s2, w2), (d1, w3), (s4, w4), (s5, w5), (d2, w6), (s6b, w7), (s7, w8), (s8, w9)]:
    edge(a, b, '', LINK + 'exitX=1;exitY=0.5;entryX=0;entryY=0.5;')

xml = ('<mxfile host="ana_scat"><diagram id="telluric-adaptive" name="adaptive">'
       '<mxGraphModel dx="1200" dy="1700" grid="1" gridSize="10" guides="1" tooltips="1" connect="1" arrows="1" fold="1" page="1" '
       'pageScale="1" pageWidth="1200" pageHeight="1660" math="0" shadow="0"><root><mxCell id="0"/><mxCell id="1" parent="0"/>'
       + ''.join(cells) + '</root></mxGraphModel></diagram></mxfile>')
out = os.path.join(HERE, 'telluric_adaptive_flow.drawio')
open(out, 'w').write(xml)
print(out)
