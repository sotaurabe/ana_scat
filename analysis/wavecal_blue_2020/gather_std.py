# 夜ごとの標準星の 1 次元スペクトルと比較光を 1 つの npz にまとめる
import glob,os,numpy as np,pandas as pd,re
from concurrent.futures import ThreadPoolExecutor
W=os.environ['W']
def g(d):
    n=os.path.basename(d); a=sorted(glob.glob(d+'/standard_median_*_1dim.csv')); 
    if not a or not os.path.exists(a[0].replace('_1dim','_1dim_comp')): return None
    s=pd.read_csv(a[0],index_col=0).iloc[:,0]; c=pd.read_csv(a[0].replace('_1dim','_1dim_comp'),index_col=0).iloc[:,0]
    return (n,s.index.values,s.values,c.values) if len(c)==len(s) else None
with ThreadPoolExecutor(8) as ex: R=[r for r in ex.map(g,sorted(glob.glob(W+'/[0-9]'+'[0-9]'*7))) if r]
L=2249; R=[r for r in R if len(r[1])==L]
np.savez_compressed(W+'/logs/fix35/std_all.npz',night=[r[0] for r in R],pix=R[0][1],std=np.array([r[2] for r in R],'f4'),comp=np.array([r[3] for r in R],'f4')); print(len(R))
