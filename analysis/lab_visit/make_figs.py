"""研究室（maxi-tsuboi）でやる作業の流れ（fig_lab_steps）と、自宅から maxi-tsuboi へつなぐ方法の比較（fig_remote_access）。"""
import pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams['font.family'] = ['Hiragino Sans', 'DejaVu Sans']; plt.rcParams['axes.unicode_minus'] = False
S = pd.DataFrame([
    ('1. ターミナルの準備（環境を有効にする）', 2, '必須'),
    ('2. 解析と自動の送信が終わっているか確かめる', 5, '確認'),
    ('3. コードを最新にする（git pull）', 2, '必須'),
    ('4. GCS の品質の記録を取ってくる', 2, '必須'),
    ('5. Hα の波長決定精度を全夜で記録する', 15, '必須'),
    ('6. 記録を GCS に上げる', 5, '必須'),
    ('7. 自宅から入れるようにする（Tailscale）', 30, '必須'),
    ('8. 研究室にいるうちに、別の回線から入れるか確かめる', 10, '必須'),
    ('9. ver 8.3 で全夜の Phase 7〜10 を流し始める（終わるのは約 1 日後）', 15, '必須'),
    ('10. PHAST の分光を解析して COA に取り込む', 25, 'PHAST'),
], columns=['step', 'min', 'kind'])
S.to_csv('fig_lab_steps.csv', index=False)
fig, ax = plt.subplots(figsize=(8.6, 4.5))
y = range(len(S))[::-1]
c = S.kind.map({'必須': '#1f77b4', '確認': '#aaaaaa', 'PHAST': '#9467bd'})   # PHAST は COA の機器の色
ax.barh(list(y), S['min'], color=c)
ax.set_yticks(list(y)); ax.set_yticklabels(S.step, fontsize=9)
ax.set_xlabel('時間の目安 [分]')
for yy, m in zip(y, S['min']):
    ax.text(m + 0.5, yy, f'{m} 分', va='center', fontsize=8)
ax.set_xlim(0, 36)
fig.tight_layout(); fig.savefig('fig_lab_steps.png', dpi=120)

fig, ax = plt.subplots(figsize=(9, 4.6)); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 6)
def box(x, y, w, h, t, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.05', fc=col, ec='#555'))
    ax.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=9)
box(0.2, 2.5, 1.8, 1.0, '自宅の Mac', '#e8f0fb'); box(8.0, 2.5, 1.8, 1.0, 'maxi-tsuboi\n（大学の中）', '#e8f0fb')
box(3.6, 4.6, 2.8, 0.9, '(A) 大学の VPN', '#dff0d8'); box(3.6, 2.55, 2.8, 0.9, '(B) Tailscale の中継', '#fcf8e3')
box(3.6, 0.5, 2.8, 0.9, '(C) GCP の小さい VM\n（逆向きの SSH トンネル）', '#f2dede')
kw = dict(arrowstyle='->', color='#555', lw=1.2)
for yy in (5.05, 3.0, 0.95):
    ax.annotate('', xy=(3.55, yy), xytext=(2.05, 3.0), arrowprops=kw)
    ax.annotate('', xy=(7.95, 3.0), xytext=(6.45, yy), arrowprops=dict(kw, arrowstyle='<-' if yy < 5 else '->'))
fig.tight_layout(); fig.savefig('fig_remote_access.png', dpi=120)
pd.DataFrame([('A', '大学の VPN', 'Mac → VPN → maxi-tsuboi', '大学が用意していれば'), ('B', 'Tailscale', '両方から外へつなぐ（maxi-tsuboi に入口を開けない）', '研究室で導入'),
              ('C', 'GCP VM の逆トンネル', 'maxi-tsuboi から VM へつなぎ続ける', '研究室と GCP で設定')],
             columns=['案', '方法', 'つなぎ方', '準備']).to_csv('fig_remote_access.csv', index=False)
