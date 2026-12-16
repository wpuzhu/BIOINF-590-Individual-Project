"""Run python abcd.py [brain] from a writable directory. Python 3.11+, numpy pandas scipy sklearn."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata,false_discovery_control,spearmanr
from scipy.spatial.distance import cdist
from sklearn.metrics import average_precision_score as AP
x,y=np.indices((10,10)).reshape(2,-1)/9
xy=np.c_[x,y]
def center(v):return (v-v.mean())/v.std()
def bump(a,b):return np.exp(-((x-a)**2+(y-b)**2)/.035)
def exposure(v,h):
 e=np.exp(h*v);return e/e.mean()
def basis(z):
 d=cdist(z,z);np.fill_diagonal(d,np.inf)
 return d.argsort(axis=1,kind='stable')[:,:6],np.linalg.qr(z-z.mean(0))[0]
ix,Q=basis(xy)
def scores(Y,e):
 m=Y.sum(-1,keepdims=True)*e/e.sum()
 r=(Y-m)/np.sqrt(m+1e-12)
 den=(r*r).sum(-1)+1e-12
 return np.stack([sum((r*r[...,j]).sum(-1) for j in ix.T)/6/den,((r@Q)**2).sum(-1)/den])
def test(Y,e,seed):
 rng=np.random.default_rng(seed)
 obs=scores(Y,e)
 exceed=np.zeros_like(obs)
 for n in [50]*9+[49]:
  sim=rng.multinomial(Y.sum(1),e/e.sum(),size=(n,len(Y)))
  exceed+=(scores(sim,e)>=obs[:,None]-1e-12).sum(1)
 return (exceed+1)/500
def acat(p):
 t=np.tan(np.pi*(.5-np.clip(p,.00001,.99999)))
 return .5-np.arctan(t.mean(0))/np.pi
rows=[]
weights=[]
def run(seed,exp,setting,Y,e,truth,learn=False):
 p=test(Y,e,seed+30000)
 if learn:
  weights.append([AP(truth,-a) for a in p]);return
 methods={'local':p[0],'trend':p[1]}
 if exp=='D':
  raw=test(Y,np.ones(100),seed+30000)[0]
  ranks=rankdata(-p,axis=1)
  methods.update(raw=raw,compatible=acat(p),mixed=acat([*p,raw]),duplicate=acat([*p,p[0]]),
    rank=-ranks.mean(0),weighted=-np.average(ranks,axis=0,weights=w),naive=-rankdata(-np.vstack([p,raw]),axis=1).mean(0))
 for name,a in methods.items():
  hit=false_discovery_control(a)<=.1 if a.min()>=0 else None
  rows.append([exp,setting,seed,name,AP(truth,-a) if truth.any() else None,
    None if hit is None else (hit&~truth).sum()/max(hit.sum(),1),
    None if hit is None or not truth.any() else hit[truth].mean(),
    None if hit is None else hit.sum()])
def panel(seed):
 rng=np.random.default_rng(seed)
 rate=rng.uniform(1,5,(40,1))
 t=np.arange(40)<8
 global_=np.array([center(x*np.cos(i)+y*np.sin(i)) for i in range(8)])
 local=np.array([center(bump(*rng.uniform(.2,.8,2))) for i in range(8)])
 def draw(e,shape=None):
  mu=rate*e
  if shape is not None:
   mult=np.exp(.32*shape);mu[t]*=mult/mult.mean(1,keepdims=True)
  return np.random.default_rng(seed+9000).poisson(mu)
 g=center(x);l=center(bump(.3,.65));e=exposure(g,.7)
 mix=np.vstack([global_[:4],local[4:]])
 if seed<200:
  run(seed,'D','train',draw(e,mix),e,t,True);return
 Y=draw(e,mix)
 run(seed,'D','test',Y,e,t)
 for kind,v in [('shuffled',rng.permutation(g)),('gradient',g),('patch',l)]:
  for h in [0,.25,.5,1,2]:
   if h==0 and kind!='gradient':continue
   E=exposure(v,h);z=draw(E)
   run(seed,'A',f'{kind if h else "flat"}:{h}:raw',z,np.ones(100),~np.ones(40,bool))
   if h:run(seed,'A',f'{kind}:{h}:oracle',z,E,np.zeros(40,bool))
 for name,f in [('oracle',e),('random',e*np.exp(.35*rng.normal(size=100))),('smooth',e*np.exp(.35*center(y))),('panel_total',Y.sum(0)),('wrong_link',e**.6)]:
  run(seed,'B',name,Y,f,t)
 for a,v in [('global',g),('local',l)]:
  E=exposure(v,.7)
  for b,s in [('global',global_),('local',local)]:
   z=draw(E,s)
   for k,f in [('known',E),('proxy',E**.6)]:run(seed,'C',a+'-'+b+'-'+k,z,f,t)
for i in range(100,106):panel(i)
w=np.mean(weights,0);print(w/w.sum(),flush=True)
for i in range(200,212):
 panel(i);print(i,flush=True)
df=pd.DataFrame(rows,columns='experiment setting seed method AP FDP recall calls'.split())
assert len(df)==12*(2*(25+5+8)+9)
df.to_csv('replicates.csv',index=False,float_format='%.7g')
df.groupby(['experiment','setting','method'])[['AP','FDP','recall','calls']].mean().to_csv('means.csv',float_format='%.5g')
