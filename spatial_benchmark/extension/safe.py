"""Run with OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python matched.py brain waves"""
from pathlib import Path
import numpy as np,pandas as pd,sys,json
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from scipy.ndimage import gaussian_filter
import hotspot,anndata

def read(d):
 p=d/'SPARK-X'
 return (pd.read_csv(p/'counts.csv',index_col=0).values.T.astype(int),
 pd.read_csv(p/'coords.csv').values,pd.read_csv(p/'exposure.csv').values.ravel())
def detect(Y,z,e):
 n=len(e);mu=e[:,None]*Y.sum(0)/e.sum()
 phi=np.maximum(0,((Y-mu)**2-mu).sum(0)/np.maximum((mu**2).sum(0),1e-9))
 r=(Y-mu)/np.sqrt(mu+phi*mu**2+1e-9)
 r/=np.linalg.norm(r,axis=0)+1e-10
 D=cdist(z,z);np.fill_diagonal(D,np.inf)
 ix=D.argsort()[:,:6];avg=r[ix].mean(1)
 def proj(X):
  q=np.linalg.qr(X-X.mean(0))[0]
  return ((q.T@r)**2).sum(0)
 freq=np.arange(2,9)
 u=2*np.pi*z[:,:,None]*freq
 h=np.concatenate([np.sin(u),np.cos(u)],axis=1)
 wave=np.maximum.reduce([proj(h[:,:,i]) for i in range(len(freq))])
 # Max standardized local sum over circles of two sizes
 scan=np.maximum.reduce([np.abs(r[D.argsort()[:,:k]].sum(1)).max(0)/np.sqrt(k) for k in (10,40)])
 keep=Y.sum(0)>0
 ad=anndata.AnnData(Y[:,keep],obs=pd.DataFrame({'depth':e},index=list(map(str,range(n)))))
 ad.obsm['spatial']=z
 model=hotspot.Hotspot(ad,model='danb',latent_obsm_key='spatial',umi_counts_obs_key='depth')
 model.create_knn_graph(weighted_graph=False,n_neighbors=6,approx_neighbors=False)
 hs=np.zeros(Y.shape[1])-1e6
 hs[keep]=model.compute_autocorrelations(jobs=1).reindex(ad.var_names).Z
 out=pd.DataFrame(dict(Moran=(r*avg).sum(0),Geary=-((r[:,None]-r[ix])**2).sum((0,1)),Trend=proj(z),Fourier=wave,Scan=scan,Hotspot=hs))
 out.loc[~keep]=-1e6
 assert np.isfinite(out).all().all()
 return out
