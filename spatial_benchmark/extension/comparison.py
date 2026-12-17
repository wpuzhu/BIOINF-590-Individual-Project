from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.stats import rankdata
from scipy.spatial.distance import cdist
from safe import detect
from panels import save

def specialists(y,z,e):
    mu=e[:,None]*y.sum(0)/e.sum()
    v=(y-mu)/np.sqrt(e[:,None])
    v/=np.linalg.norm(v,axis=0)+1e-10
    angles=np.arange(12)*np.pi/12
    u=z@np.array([np.cos(angles),np.sin(angles)])
    phase=(u[:,:,None]*np.arange(2,7.1,.5)*2*np.pi).reshape(len(e),-1)
    X=np.stack([np.sin(phase),np.cos(phase)],axis=2)
    Q=np.linalg.qr((X-X.mean(0)).transpose(1,0,2))[0]
    wave=((Q.transpose(0,2,1).reshape(-1,len(e))@v)**2).reshape(-1,2,y.shape[1]).sum(1).max(0)
    phi=np.maximum(0,((y-mu)**2-mu).sum(0)/np.maximum((mu**2).sum(0),1e-9))
    r=(y-mu)/np.sqrt(mu+phi*mu**2+1e-9)
    r/=np.linalg.norm(r,axis=0)+1e-10
    x,b=z.T
    X=np.c_[z,x*x,x*b,b*b]
    quad=((np.linalg.qr(X-X.mean(0))[0].T@r)**2).sum(0)
    D=cdist(z,z);np.fill_diagonal(D,np.inf)
    ix=D.argsort()[:,:80]
    local=r[ix].cumsum(1)
    multi=np.maximum.reduce([abs(local[:,k-1]).max(0)/np.sqrt(k) for k in (5,10,20,40,80)])
    return pd.DataFrame(dict(Wave=wave,Quadratic=quad,MultiScan=multi))

def score(y,z,e):
    return pd.concat([pd.concat([detect(b,z,e),specialists(b,z,e)],axis=1)
                for b in np.array_split(y,int(np.ceil(y.shape[1]/256)),axis=1)],ignore_index=True)

def tissue():
    Path('scores').mkdir(exist_ok=True)
    for path in sorted(Path('brain/work').glob('dlpfc*')):
        d=path/'SPARK-X'
        y=pd.read_csv(d/'counts.csv',index_col=0).values.T
        z=pd.read_csv(d/'coords.csv').values
        e=pd.read_csv(d/'exposure.csv').values.ravel()
        lab=np.isin(json.load(open('brain/gene_panel.json')),pd.read_csv('brain/marker_ranks.csv').gene)
        assert lab.sum()==11
        save(path.name,y,z,e,lab)
    for p in sorted(Path('inputs').glob('*/a.npz')):
        a=np.load(p)
        out=p.with_name('py.csv')
        if not out.exists():
            score(a['y'],a['z'],a['e']).to_csv(out,index=False)
    for s in ['11','12','A1','B1','C1','D1']:
        out=Path('scores')/(s+'.csv')
        if out.exists():continue
        if s.isnumeric():
            a=pd.read_csv(s+'expr',sep='\t',index_col=0).T
            z=pd.read_csv(s+'location',sep='\t',index_col=0).loc[a.index,['x','y']].values
            markers='Mbp Ppp3ca Pcp4 Gad1 Gabra1 Doc2g Cck Nrsn1 Kctd12'.split()
        else:
            a=pd.read_csv(s+'.tsv.gz',sep='\t',index_col=0)
            p=pd.read_csv(s+'_selection.tsv',sep='\t').query('selected==1')
            p.index=p.x.astype(int).astype(str)+'x'+p.y.astype(int).astype(str)
            a=a.loc[a.index.intersection(p.index)]
            z=p.loc[a.index,['new_x','new_y']].values
            markers='EPCAM KRT18 PECAM1 VWF COL1A1 PDGFRA CD68 CSF1R CD3D CD3E'.split()
        Y=a.to_numpy();e=Y.sum(1)
        keep=(Y>0).mean(0)>=.05
        z=(z-z.min(0))/np.ptp(z,axis=0).max()
        result=score(Y[:,keep],z,e)
        result['reference']=a.columns[keep].isin(markers)
        result.to_csv(out,index=False)
        print(s,result.shape,flush=True)
if __name__=='__main__':tissue()
