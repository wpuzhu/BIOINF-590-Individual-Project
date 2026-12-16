"""python tissue.py brain ; expects the matched R real runner output including work/."""
import sys,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import rankdata,spearmanr
root=Path(sys.argv[1])
genes=json.loads((root/'gene_panel.json').read_text())
ref=set(pd.read_csv(root/'marker_ranks.csv').gene)
assert len(genes)==256 and len(ref)==11
rows=[]
for case in sorted((root/'cases').glob('dlpfc_*')):
 d=root/'work'/case.name/'SPARK-X'
 e=pd.read_csv(d/'exposure.csv').exposure.to_numpy()
 y=pd.read_csv(d/'counts.csv',index_col=0).to_numpy()
 assert y.shape==(256,500)
 rho=np.array([spearmanr(v,e).statistic for v in y])
 def score(m):return pd.read_csv(case/(m+'.csv')).score.to_numpy()
 a,b,c=map(score,['SPARK-X','SPARK-X_covariate','Log_Moran_exposure'])
 for name,s in [('raw',a),('adjusted',b),('log',c),('adjusted_log',rankdata(b)+rankdata(c)),('all',rankdata(a)+rankdata(b)+rankdata(c))]:
  order=np.lexsort((genes,-s))
  hits=[sum(genes[i] in ref for i in order[:k]) for k in (20,50)]
  rows.append([case.name,name,*hits,np.nanmedian(abs(rho[order[:50]]))])
df=pd.DataFrame(rows,columns='section method hits20 hits50 median_abs_raw_depth_rho50'.split())
assert len(df)==30
df.to_csv('tissue.csv',index=False,float_format='%.6g')
print(df.groupby('method').agg({'hits20':'sum','hits50':'sum','median_abs_raw_depth_rho50':'mean'}))
