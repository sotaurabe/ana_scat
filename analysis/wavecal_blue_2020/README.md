# 2020〜22 年の青い側（Hβ〜Hδ）の波長のずれ（ver 8.3.2）

- `std_all.npz`（リポジトリには入れない）: 738 夜の標準星と比較光の 1 次元スペクトル。maxi-tsuboi の `logs/fix35/gather_std.py` で作る
- `truth.py` → `truth.csv`: 標準星の Balmer 線が来る画素
- `master.py` → `red.csv`: 赤い側の線が来る画素と、「Hα からの画素の距離 → 波長」の共通の曲線
- `check_starts.py`: 出発点の新旧の比較
- `tune_prior.py`: 曲線への縛りの強さ（ベンチマークの 9 夜は使わない）
