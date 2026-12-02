"""README 用: anascat_v8.py の処理の流れ（1 パネル）。 python docs/make_pipeline_fig.py"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs', 'fig_pipeline_v8.png')

C = {'tab': '#d9d9d9', '2d': '#c6dbef', '1d': '#c7e9c0', 'wl': '#f4b6b6', 'out': '#f0f0f0'}
BOX = [  # (列, 行, 色, タイトル, 本文)
    (0, 0, 'tab', 'Phase 1  観測の一覧', 'fits ヘッダ → df_info.csv\n（天体名・露光時間・種類）'),
    (1, 0, '2d', 'Phase 2–5  較正用の画像', 'dark / flat / comp を\nピクセルごとの中央値で 1 回だけ作る'),
    (2, 0, '2d', 'Phase 6  1 次元化  [並列]', 'fits → trim → dark 引き → flat 割り\n→ 軌跡に沿って星・空・comp を和\n（メモリ上で続けて処理）'),
    (2, 1, 'wl', 'Phase 7  波長較正  [並列]', 'comp: NIST の Ne/Ar 線の一覧で\nスペクトル全体を当てはめ\n＋ 太陽系重心補正'),
    (1, 1, 'wl', 'Phase 7  大気吸収線の補正', 'O₂ B / H₂O / O₂ A 帯で δ を測り\n夜で平均した直線 δ(λ) を引く\n（--telluric night）'),
    (0, 1, '1d', 'Phase 8–9  フラックス較正', '標準星 / モデル → 感度関数\n→ フラックス密度'),
    (0, 2, '1d', 'Phase 10  Hα の測定', '等価幅・フラックス・連続光\n（anaew_v6）'),
    (1, 2, 'out', '出力', 'wave / spec CSV, wavecal_qc.csv,\ntelluric_night.csv, anascat_time.csv'),
]
W, H, DX, DY = 3.3, 1.55, 3.75, 2.05
fig, ax = plt.subplots(figsize=(11.5, 6.6))
pos = {}
for c, r, k, t, b in BOX:
    x, y = c * DX, -r * DY
    ax.add_patch(FancyBboxPatch((x, y), W, H, boxstyle='round,pad=0.03,rounding_size=0.08',
                                fc=C[k], ec='#636363', lw=1))
    ax.text(x + 0.15, y + H - 0.22, t, fontsize=11.5, weight='bold', va='top')
    ax.text(x + 0.15, y + H - 0.62, b, fontsize=9.5, va='top', linespacing=1.45)
    pos[t] = (x, y)
def arrow(a, b, side):
    (xa, ya), (xb, yb) = pos[a], pos[b]
    if side == 'h':
        s, e = (xa + W, ya + H / 2) if xb > xa else (xa, ya + H / 2), (xb, yb + H / 2) if xb > xa else (xb + W, yb + H / 2)
    else:
        s, e = (xa + W / 2, ya), (xb + W / 2, yb + H)
    ax.annotate('', e, s, arrowprops=dict(arrowstyle='-|>', color='k', lw=1.3))
t = [b[3] for b in BOX]
arrow(t[0], t[1], 'h'); arrow(t[1], t[2], 'h'); arrow(t[2], t[3], 'v'); arrow(t[3], t[4], 'h')
arrow(t[4], t[5], 'h'); arrow(t[5], t[6], 'v'); arrow(t[6], t[7], 'h')
ax.set_xlim(-0.2, 2 * DX + W + 0.2); ax.set_ylim(-2 * DY - 0.15, H + 0.2); ax.axis('off')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc=C[k], ec='#636363', label=l) for k, l in
                   [('tab', '管理表'), ('2d', '2 次元画像'), ('wl', '波長（今回の改善の中心）'), ('1d', '1 次元スペクトル'), ('out', '出力')]],
          loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=5, frameon=False, fontsize=10)
fig.savefig(OUT, dpi=120, bbox_inches='tight'); print(OUT)
