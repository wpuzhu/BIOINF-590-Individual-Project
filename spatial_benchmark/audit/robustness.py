"""Run in audit/ after tissue_check.py. Each bootstrap samples whole seed pairs."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from stbench.methods import knn_weights,morans_i

def interval(x):
    x=np.asarray(x)
    b=np.random.default_rng(901).choice(x,(5000,len(x))).mean(1)
    return [len(x),x.mean(),*np.quantile(b,[.025,.975])]

def paired():
    a=pd.read_csv('offset_trials.csv').query("design=='internal'")
    a['depth']=np.where(a.seed%2,1,.25)
    a['stress']=a.seed%4>=2
    p=a.pivot(index=['seed','depth','stress'],columns=['exposure','method'],values='AP')
    assert p.shape==(36,6) and p.notna().all().all()
    out=[]
    for e in ['generator','total','flat']:
        diff=p[e].residual-p[e].log
        for (depth,stress),d in diff.groupby(level=['depth','stress']):
            out.append([e,depth,stress,*interval(d)])
    pd.DataFrame(out,columns='exposure depth stress n delta lo hi'.split()).to_csv('paired.csv',index=False,float_format='%.5f')


def independent():
    # Fixed truth and baseline abundance within each seed. No shared signal genes in controls.
    rows=[]
    for seed in range(32):
        rng=np.random.default_rng(62000+seed)
        z=rng.random((360,2))
        W=knn_weights(z)
        q=rng.uniform(.4,3,240)
        truth=np.arange(240)<40
        u=z[:,0,None]*np.cos(np.arange(40))+z[:,1,None]*np.sin(np.arange(40))
        base=np.tile(q,(len(z),1))
        base[:,:40]*=np.exp(.60*np.sin(4*np.pi*u))
        e=np.exp(2.8*(z[:,0]-.5))
        for name,s in [('flat',np.ones(len(z))),('random',rng.permutation(e)),('spatial',e)]:
            s=s/s.mean()
            ctrl=rng.poisson(100*s)
            assert ctrl.min()>0
            for family in ['Poisson','lognormal']:
                mu=base*s[:,None]
                if family=='lognormal':
                    mu=mu*np.exp(rng.normal(-.245,.7,mu.shape))
                y=rng.poisson(mu)
                for tag,d in [('true',s),('total',y.sum(1)),('control',ctrl),('flat',np.ones(len(z)))]:
                    d=d/d.mean()
                    m=d[:,None]*y.mean(0)
                    phi=np.maximum(1e-6,((y-m)**2-m).sum(0)/(m*m).sum(0))
                    x=np.log1p(1e4*y/(d[:,None]*y.sum(1).mean()))
                    r=(y-m)/np.sqrt(m+phi*m*m+1e-10)
                    ap=[average_precision_score(truth,morans_i(v,W)[0]) for v in [x,r]]
                    rows.append([seed,name,family,tag,*ap,ap[1]-ap[0]])
    a=pd.DataFrame(rows,columns='seed map family exposure log residual delta'.split())
    a.to_csv('independent_trials.csv',index=False,float_format='%.6f')
    out=[]
    for k,g in a.groupby(['map','family','exposure']):
        assert len(g)==32
        out.append([*k,g.log.mean(),g.residual.mean(),*interval(g.delta)])
    pd.DataFrame(out,columns='map family exposure log residual n delta lo hi'.split()).to_csv('independent.csv',index=False,float_format='%.5f')


def rotate():
    rows=[]
    for seed in range(36):
        rng=np.random.default_rng(74000+seed)
        z=rng.random((500,2))
        e=np.exp(2*(z[:,0]-.5))
        q=rng.uniform(.4,3,256)
        theta=np.r_[np.zeros(16),rng.uniform(0,np.pi,16)]
        wave=z@np.array([np.cos(theta),np.sin(theta)])
        f=[2,4,6][seed%3]
        mu=e[:,None]*q
        mu[:,:32]*=1+.34*np.sin(2*np.pi*f*wave+rng.uniform(0,2*np.pi,32))
        y=rng.negative_binomial(6,6/(6+mu))
        m=e[:,None]*y.sum(0)/e.sum()
        phi=np.maximum(0,((y-m)**2-m).sum(0)/(m*m).sum(0))
        r=(y-m)/np.sqrt(m+phi*m*m+1e-9)
        r/=np.linalg.norm(r,axis=0)+1e-10
        truth=np.arange(256)<32
        for deg in [0,11.25,22.5,45]:
            t=np.deg2rad(deg)
            zz=z@np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
            # Pure rigid rotation: no rescaling, no regenerated counts.
            for method,n in [('axis',1),('expanded',4)]:
                score=np.zeros(256)
                for angle in np.arange(n)*np.pi/(2*n):
                    a=zz@np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
                    for freq in range(2,9):
                        b=2*np.pi*freq*a
                        h=np.c_[np.sin(b),np.cos(b)]
                        Q=np.linalg.qr(h-h.mean(0))[0]
                        score=np.maximum(score,((Q.T@r)**2).sum(0))
                rank=rankdata(-score)
                for k in [16,32,64]:
                    rows.append([seed,deg,method,k,average_precision_score(truth,score),
                                 (rank[:16]<=k).mean(),(rank[16:32]<=k).mean(),(rank[32:]<=k).sum()])
    a=pd.DataFrame(rows,columns='seed degrees basis budget AP aligned random null_hits'.split())
    assert (a.aligned*16+a.random*16+a.null_hits==a.budget).all()
    a.to_csv('rotation_trials.csv',index=False,float_format='%.6f')
    b=a.groupby(['degrees','basis','budget'])[['AP','aligned','random','null_hits']].mean()
    b.to_csv('rotation.csv',float_format='%.5f')
    print(b.xs(32,level=2))
    assert np.allclose(b.drop(11.25,level=0).xs('expanded',level=1).AP,b.loc[(0,'expanded',32),'AP'])

def budgets():
    a=pd.read_csv('tissue_markers.csv',dtype={'section':str})
    a['tissue']=np.where(a.section.isin(['11','12']),'bulb','breast')
    assert not a.duplicated(['section','marker','method']).any()
    a=a.dropna(subset=['fraction'])
    assert a.groupby(['section','marker']).method.nunique().eq(6).all()
    for k in [1,5,10]:
        a['top'+str(k)]=a.fraction<=k/100
    b=a.groupby(['tissue','section','method']).agg(n=('rank','size'),top1=('top1','sum'),top5=('top5','sum'),top10=('top10','sum'),win=('matched_win','mean'))
    b.to_csv('budgets.csv',float_format='%.5f')
    print(b.groupby(['tissue','method']).sum().drop(columns='win'))
    d=a.query("tissue=='breast'").pivot(index=['section','marker'],columns='method',values='top10').astype(int)
    print((d.Hotspot-d.Moran).groupby(level=0).sum())

def pathology():
    rows=[]
    for s in ['A1','B1','C1','D1']:
        a=pd.read_csv(s+'.tsv.gz',sep='\t',index_col=0)
        p=pd.read_csv(s+'_selection.tsv',sep='\t').query('selected==1')
        p.index=p.x.astype(int).astype(str)+'x'+p.y.astype(int).astype(str)
        a=a.loc[a.index.intersection(p.index)]
        z=p.loc[a.index,['new_x','new_y']].values
        ann=pd.read_csv(s+'_labeled_coordinates.tsv',sep='\t')
        dis,ids=cKDTree(z).query(ann[['x','y']].values)
        ok=dis<.1
        assert len(set(ids[ok]))==ok.sum()
        e=a.sum(axis=1).to_numpy()
        for g in 'EPCAM KRT18 PECAM1 VWF COL1A1 PDGFRA CD68 CSF1R CD3D CD3E'.split():
            if g not in a: continue
            v=a[g].to_numpy()
            reg=[]
            for label in ['invasive cancer','connective tissue']:
                ix=ids[ok&(ann.label==label)]
                assert len(ix)>0
                reg.append([len(ix),1e4*v[ix].sum()/e[ix].sum(),1e4*np.mean(v[ix]/e[ix]),np.mean(v[ix]>0)])
            m,n=np.array(reg)
            rows.append([s,g,len(a),int(ok.sum()),int(m[0]),int(n[0]),*(m-n)[1:]])
    a=pd.DataFrame(rows,columns='section gene spots matched invasive connective pooled equal detection'.split())
    prev=pd.read_csv('regions.csv')
    assert np.allclose(a.pooled,prev['invasive cancer']-prev['connective tissue'])
    a.to_csv('regional_contrasts.csv',index=False,float_format='%.6f')
    print(a.groupby('gene')[['pooled','equal','detection']].agg(lambda v:(v>0).sum()))
    print(a.query("gene=='EPCAM'").to_string(index=False))

if __name__=='__main__':
    paired()
    independent()
    rotate()
    budgets()
    pathology()
