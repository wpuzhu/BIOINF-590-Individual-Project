from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score
from safe import detect
def shapes():
 out=[]
 for j in range(36):
  rng=np.random.default_rng(49000+j)
  z=rng.uniform(0,1,(500,2));x,y=z.T
  e=np.exp(2*(x-.5)+rng.normal(0,.25,len(z)));e/=e.mean()
  rates=rng.uniform(.4,3,8);sizes=rng.uniform(2,15,8)
  order=rng.permutation(256);lab=np.repeat(['gradient','layer','patch','wave','ring','axis'],8).tolist()+['null']*208
  signal=[]
  for i in range(8):
   t=rng.uniform(0,np.pi);u=x*np.cos(t)+y*np.sin(t)
   d=np.hypot(x-rng.uniform(.25,.75),y-rng.uniform(.25,.75))
   f=[2,4,6][j%3];phase=rng.uniform(0,6)
   signal.append([u,(u>np.median(u)).astype(float),np.exp(-d*d/.025),np.sin(2*np.pi*f*u+phase),np.exp(-((d-.2)/.055)**2),np.sin(2*np.pi*f*x+phase)])
  h=np.asarray(signal).transpose(2,1,0).reshape(len(z),48)
  h-=np.average(h,axis=0,weights=e);h/=np.sqrt(np.average(h*h,axis=0,weights=e))
  for strength in [.12,.24]:
   mod=1+strength*h
   assert mod.min()>0 and np.allclose(e@mod,e.sum())
   mu=e[:,None]*np.tile(rates,32);mu[:,:48]*=mod
   size=np.tile(sizes,32)
   Y=np.random.default_rng(81000+j).negative_binomial(size,size/(size+mu))
   a=detect(Y[:,order],z,e);label=np.array(lab)[order]
   for m in a:
    hit=rankdata(-a[m],method='ordinal')<=48
    out.append(dict(seed=j,strength=strength,frequency=f,method=m,AP=average_precision_score(label!='null',a[m]),**{l:hit[label==l].sum() for l in set(lab)}))
 pd.DataFrame(out).to_csv('pattern_trials.csv',index=False)
if __name__=='__main__':shapes()
