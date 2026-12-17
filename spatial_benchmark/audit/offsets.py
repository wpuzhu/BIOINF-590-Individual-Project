import pandas as pd,numpy as np,sys,json
from pathlib import Path
from sklearn.metrics import average_precision_score
root=Path(sys.argv[1])
sys.path[:0]=[str(root),str(root/'scripts')]
from run_svg_optimization import simulate
from stbench.methods import knn_weights,morans_i
rows=[]
for j in range(36):
 z,Y,e,lab=simulate(34000+j,1 if j%2 else .25,j%4>=2,False)
 W=knn_weights(z);truth=lab!='null'
 for kind,y in [('internal',Y),('shuffled_null',Y.copy()),('shared_shuffle',Y.copy())]:
  if kind!='internal':
   rng=np.random.default_rng(88+j)
   if kind=="shared_shuffle":y[:,:200]=Y[rng.permutation(len(Y)),:200]
   else:
    for g in range(200):y[:,g]=rng.permutation(y[:,g])
  for tag,d in [('flat',np.ones(len(e))),('generator',e),('total',y.sum(1))]:
   mu=d[:,None]*y.sum(0)/d.sum()
   phi=np.maximum(1e-6,((y-mu)**2-mu).sum(0)/np.maximum(1e-12,(mu**2).sum(0)))
   r=(y-mu)/np.sqrt(mu+phi*mu**2+1e-10)
   for m,x in [('log',np.log1p(1e4*y/(d[:,None]*y.sum()/d.sum()))),('residual',r)]:
    score=morans_i(x,W)[0]
    rows.append([j,kind,tag,m,average_precision_score(truth,score),score[~truth].mean()])
a=pd.DataFrame(rows,columns='seed design exposure method AP null_I'.split())
a.to_csv('offset_trials.csv',index=False)
print(a.groupby(['design','exposure','method']).mean().round(3))
for suffix in ['','_constant']:
 p=root/'results'/('external_moran_ablation'+suffix)
 c=pd.read_csv(p/'calling.csv');r=pd.read_csv(p/'ranking.csv')
 if not suffix:meta=json.load(open(p/'design.json'))['input_files']
 assert meta==json.load(open(p/'design.json'))['input_files']
 print(suffix,r.groupby('method').ap.mean(),c[~c.all_null].groupby('method').realized_fdp.mean(),c[c.all_null].groupby('method').calls.apply(lambda x:(x>0).sum()))
