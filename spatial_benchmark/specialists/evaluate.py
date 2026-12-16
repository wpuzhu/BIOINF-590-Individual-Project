from pathlib import Path
import numpy as np,pandas as pd,json,sys
from itertools import combinations
from sklearn.metrics import average_precision_score
brain,waves=map(Path,sys.argv[1:3])
methods=['Moran','Geary','Trend','Fourier','Scan','Hotspot']
types=['gradient','layer','patch','wave','ring']
def ranks(d):
 return d[methods].rank(pct=True).to_numpy()
def fusion(a,idx):
 s=a[:,list(idx)]
 return .7*s.max(1)+.3*s.mean(1)
def hits(score,k,tie):
 return np.argsort(np.argsort(-score[tie],kind='stable'))[np.argsort(tie)]<k
def tie(n,seed):return np.random.default_rng(9700+seed).permutation(n)
def load(key):return pd.read_csv('exact/'+key+'.csv',keep_default_na=False)
# Select on 18 development panels only; prioritize coverage of weakest shape.
dev=[load('sim'+str(i)) for i in range(18)]
def objective(idx):
 vals=[]
 for j,d in enumerate(dev):
  h=hits(fusion(ranks(d),idx),40,tie(len(d),j))
  vals.append([h[d.label==p].mean() for p in types])
 m=np.mean(vals,0)
 return dict(zip(types,m),utility=.75*m.mean()+.25*m.min())
pool=[(i,) for i in range(6)]+list(combinations(range(6),2))
scores={idx:objective(idx) for idx in pool}
base=max(pool[:6],key=lambda i:scores[i]['utility'])
best=max(pool[6:],key=lambda i:scores[i]['utility'])
selected=best if scores[best]['utility']>=scores[base]['utility']+.01 else base
def name(idx):return '+'.join(methods[i] for i in idx)
print('base',name(base),'selected',name(selected))
pd.DataFrame({name(i):v for i,v in scores.items()}).T.to_csv('development.csv',float_format='%.6f')
panel=json.loads((brain/'gene_panel.json').read_text())
ref=set(pd.read_csv(brain/'marker_ranks.csv').gene)
rows=[];genes=[]
keys=['sim'+str(i) for i in range(18,48)]+sorted(f.stem for f in Path('exact').glob('periodic*.csv'))+sorted(f.stem for f in Path('exact').glob('dlpfc*.csv'))
assert len(keys)==40
for j,key in enumerate(keys):
 d=load(key);a=ranks(d);n=len(d)
 data=dict(zip(methods,a.T))
 data.update(Selected=fusion(a,selected),All=fusion(a,range(6)),Mean=a.mean(1))
 real=key.startswith('dlpfc');sim=key.startswith('sim')
 if not sim:
  for m in ('SPARK-X','SPARK-X_covariate'):
   q=pd.read_csv((brain if real else waves)/'cases'/key/(m+'.csv'))
   assert np.array_equal(q.gene,np.arange(n))
   data[m]=q.score.values
 truth=np.isin(panel,list(ref)) if real else (d.label!='null').values
 order=tie(n,800 if real else j+18)
 if real:
  for i,g in enumerate(panel):
   genes.append(dict(section=key,gene=g,marker=truth[i],**{m:1+int((v>v[i]).sum()) for m,v in data.items()}))
 for k in ([20,50] if real else [40]):
  baseline=hits(data[methods[base[0]]],k,order)
  for m,v in data.items():
   h=hits(v,k,order)
   row=dict(case=key,group=['native','shuffle','stress'][j%3] if sim else ('tissue' if real else 'periodic'),method=m,k=k,hits=sum(truth&h),gained=sum(h&truth&~baseline),lost=sum(baseline&truth&~h))
   if not real:
    row.update(AP=average_precision_score(truth,v),FDP40=1-row['hits']/40)
    for p in d.label.unique():
     if p!='null':row[p]=h[d.label==p].mean()
   rows.append(row)
r=pd.DataFrame(rows)
r.to_csv('evaluation.csv',index=False,float_format='%.6g')
pd.DataFrame(genes).to_csv('gene_ranks.csv',index=False)
u=r[r.case.str.startswith('sim')]
print(u.groupby('method')[['AP','hits','gained','lost']+types].mean().round(3).to_string())
print(r[r.group=='tissue'].groupby(['method','k']).hits.sum().unstack())
print(r[r.group=='periodic'].groupby('method')[['AP','periodic']].mean())
