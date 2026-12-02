"""天体フレームの波長がずれる 2 つの原因を、イラストで示す（1 図 1 パネル）。

  fig_cause_flexure.png  … 望遠鏡の姿勢によるたわみ（comp を撮ったときとの差）
  fig_cause_slit.png     … スリットの中での星の位置
数値は説明用の模式（実際の大きさは本文に書く）。
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, Polygon, FancyBboxPatch
from scipy.special import erf

plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 12
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs'); os.makedirs(OUT, exist_ok=True)
C_COMP, C_STAR = '#2ca02c', '#d62728'


def telescope(ax, x0, y0, ang_deg, col, label):
    """架台と鏡筒、鏡筒の後ろの分光器を描く（ang_deg: 鏡筒の高度）。"""
    a = np.deg2rad(ang_deg)
    ax.add_patch(Polygon([[x0 - 0.5, y0 - 1.25], [x0 + 0.5, y0 - 1.25], [x0 + 0.12, y0], [x0 - 0.12, y0]], color='0.75', zorder=1))
    L, W = 2.4, 0.55
    d = np.array([np.cos(a), np.sin(a)]); n = np.array([-np.sin(a), np.cos(a)])
    p0 = np.array([x0, y0]) - 0.7 * d
    tube = [p0 - n * W / 2, p0 + n * W / 2, p0 + n * W / 2 + d * L, p0 - n * W / 2 + d * L]
    ax.add_patch(Polygon(tube, color='0.35', zorder=2))
    # 分光器（鏡筒の後ろにぶら下がる箱）と、重さで曲がる向き
    q = p0
    box = [q - n * 0.38, q + n * 0.38, q + n * 0.38 - d * 0.75, q - n * 0.38 - d * 0.75]
    ax.add_patch(Polygon(box, color=col, alpha=0.85, zorder=3))
    ax.text(*(q - d * 0.38 + n * 0.0), '分光器', ha='center', va='center', fontsize=10, color='white', zorder=4,
            rotation=ang_deg - 90 if ang_deg < 85 else 0)
    ax.text(x0, y0 - 1.85, label, ha='center', va='top', fontsize=12)
    return q - d * 0.75


def fig_flexure():
    fig, ax = plt.subplots(figsize=(9.6, 6.4))
    ax.set_xlim(0, 12); ax.set_ylim(-4.6, 4.2); ax.axis('off')
    # 上段: 望遠鏡の姿勢
    telescope(ax, 2.6, 1.6, 88, C_COMP, '① comp を撮ったとき\n（例: 天頂付近）')
    tip = telescope(ax, 8.6, 1.6, 35, C_STAR, '② 天体を撮ったとき\n（例: 低い高度）')
    ax.add_patch(FancyArrowPatch(tip + np.array([-0.1, 0.0]), tip + np.array([-0.1, -0.6]), arrowstyle='-|>', mutation_scale=18, color='k', lw=1.6))
    ax.text(tip[0] - 0.3, tip[1] - 0.3, '重力で\nたわむ', fontsize=10, va='center', ha='right')
    # 下段: 検出器の上の線の位置
    y_det = -3.2
    ax.add_patch(Rectangle((0.6, y_det - 0.55), 10.8, 1.1, facecolor='0.95', edgecolor='k', lw=1))
    ax.text(0.6, y_det + 0.75, '検出器（横 = 波長の向き）', fontsize=11, va='bottom')
    xs = np.array([2.0, 3.6, 5.9, 8.1, 10.2])
    for x in xs:
        ax.plot([x, x], [y_det - 0.5, y_det + 0.5], color=C_COMP, lw=4, alpha=0.9, solid_capstyle='butt')
        ax.plot([x + 0.32, x + 0.32], [y_det - 0.5, y_det + 0.5], color=C_STAR, lw=2.2, ls=(0, (3, 1.5)))
    x = xs[2]
    ax.add_patch(FancyArrowPatch((x, y_det - 0.8), (x + 0.32, y_det - 0.8), arrowstyle='<|-|>', mutation_scale=12, color='k'))
    ax.text(x + 0.16, y_det - 0.95, 'ずれ Δx', ha='center', va='top', fontsize=11)
    ax.plot([], [], color=C_COMP, lw=4, label='comp の線の位置（①で決めた目盛り）')
    ax.plot([], [], color=C_STAR, lw=2.2, ls=(0, (3, 1.5)), label='天体の光が実際に落ちる位置（②）')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=1, frameon=False, fontsize=11)
    fig.savefig(os.path.join(OUT, 'fig_cause_flexure.png'), dpi=120, bbox_inches='tight'); plt.close(fig)


def box_profile(x, mu, W, s):
    return 0.5 * (erf((x - mu + W / 2) / (np.sqrt(2) * s)) - erf((x - mu - W / 2) / (np.sqrt(2) * s)))


def fig_slit():
    fig, ax = plt.subplots(figsize=(9.6, 5.6))
    ax.set_xlim(0, 12); ax.set_ylim(-0.6, 6.4); ax.axis('off')
    # 左: スリット（縦長）と光の当たり方
    for k, (xc, title, star_dx) in enumerate([(1.6, 'comp（ランプ）', None), (4.4, '星（中央）', 0.0), (7.2, '星（端に寄った）', 0.22)]):
        y0 = 3.2
        ax.add_patch(Rectangle((xc - 0.45, y0 - 2.6), 0.9, 5.2, facecolor='0.15', edgecolor='k'))       # スリットの外（反射面）
        ax.add_patch(Rectangle((xc - 0.12, y0 - 2.6), 0.24, 5.2, facecolor='white', edgecolor='k', lw=0.8))  # スリット（23 μm）
        if star_dx is None:
            ax.add_patch(Rectangle((xc - 0.12, y0 - 2.6), 0.24, 5.2, facecolor=C_COMP, alpha=0.6))
        else:
            ax.add_patch(Circle((xc + star_dx, y0), 0.36, color=C_STAR, alpha=0.18))      # 星の像（スリットの外は反射されて入らない）
            t = np.linspace(0, 2 * np.pi, 200)
            px = np.clip(xc + star_dx + 0.36 * np.cos(t), xc - 0.12, xc + 0.12); py = y0 + 0.36 * np.sin(t)
            ax.add_patch(Polygon(np.c_[px, py], color=C_STAR, alpha=0.95))                # スリットを通る部分
        ax.plot([xc, xc], [y0 - 2.75, y0 - 2.6], color='k', lw=0.8)
        ax.text(xc, y0 + 2.75, title, ha='center', va='bottom', fontsize=11)
    ax.add_patch(FancyArrowPatch((0.9, 0.2), (8.2, 0.2), arrowstyle='-|>', mutation_scale=14, color='0.3'))
    ax.text(4.55, 0.05, 'スリットの幅の向き ＝ 検出器の上では波長の向き', ha='center', va='top', fontsize=10, color='0.3')
    # 右: 検出器の上の 1 本の線の形
    axp = fig.add_axes([0.73, 0.2, 0.25, 0.62])
    x = np.linspace(-6, 6, 600)
    axp.plot(x, box_profile(x, 0.0, 4.6, 0.6), color=C_COMP, lw=2.2)
    axp.plot(x, 0.95 * np.exp(-0.5 * (x / 1.3) ** 2), color=C_STAR, lw=1.6, ls='--')
    axp.plot(x, 0.95 * np.exp(-0.5 * ((x - 1.5) / 1.3) ** 2), color=C_STAR, lw=2.2)
    axp.axvline(0, color='k', lw=0.6, ls=':')
    axp.set_xlabel('検出器の画素（波長の向き）'); axp.set_yticks([]); axp.set_ylim(0, 1.15)
    axp.set_title('1 本の線の形', fontsize=11)
    ax.plot([], [], color=C_COMP, lw=2.2, label='comp: スリット全体を照らす → 箱型、中心はスリットの中央')
    ax.plot([], [], color=C_STAR, lw=1.6, ls='--', label='星（中央）: 中心は comp と同じ')
    ax.plot([], [], color=C_STAR, lw=2.2, label='星（端に寄った）: 中心がずれる → 波長がずれて見える')
    ax.legend(loc='upper center', bbox_to_anchor=(0.62, -0.02), ncol=1, frameon=False, fontsize=11)
    fig.savefig(os.path.join(OUT, 'fig_cause_slit.png'), dpi=120, bbox_inches='tight'); plt.close(fig)


if __name__ == '__main__':
    fig_flexure(); fig_slit()
