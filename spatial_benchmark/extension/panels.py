import numpy as np,pandas as pd
from pathlib import Path
def shapes():
 out=[]
 for j in range(6):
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
  for strength in [.24]:
   mod=1+strength*h
   assert mod.min()>0 and np.allclose(e@mod,e.sum())
   mu=e[:,None]*np.tile(rates,32);mu[:,:48]*=mod
   size=np.tile(sizes,32)
   Y=np.random.default_rng(81000+j).negative_binomial(size,size/(size+mu))
   label=np.array(lab)[order]
   save('sim'+str(j),Y[:,order],z,e,label)
   if j<2:
    for deg in [11.25,45]:
     t=np.deg2rad(deg)
     save('rot'+str(j)+'_'+str(deg),Y[:,order],z@np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]]),e,label)

def save(key,y,z,e,label):
 p=Path('inputs')/key;p.mkdir(exist_ok=True,parents=True)
 np.savez(p/'a.npz',y=y,z=z,e=e,label=label)
 pd.DataFrame(y.T).to_csv(p/'counts.csv')
 pd.DataFrame(z,columns=['x','y']).to_csv(p/'coords.csv',index=False)
 pd.DataFrame({'exposure':e}).to_csv(p/'exposure.csv',index=False)
if __name__=='__main__':shapes()
