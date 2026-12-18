"""Run from extension/, with inputs prepared by comparison.py."""
import sys, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import anndata
from scipy import sparse
from sklearn.metrics import average_precision_score
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent))
from comparison import score
bases=['Hotspot','Moran','Geary']
spec=['Trend','Quadratic','Scan','MultiScan','Fourier','Wave']
rows=[]
def evaluate(section,draw,depth,y,z,e,label,budgets,seed):
    assert np.isfinite(y).all() and (y>=0).all() and (e>0).all()
    idx=np.random.default_rng(seed+590).permutation(len(label))
    y=y[:,idx].astype(float)
    truth=label[idx].astype(bool)
    for exposure,offset in [('library',e),('constant',np.full(len(e),e.mean()))]:
        x=score(y,z,offset.astype(float))
        empty=np.ptp(y,axis=0)==0
        x.loc[empty,:]=-1e6
        assert np.isfinite(x.values).all()
        p=x.rank(pct=True)
        def order(a): return np.argsort(-np.asarray(a),kind='stable')
        for m in bases+spec:
            base=order(p[m])
            ap=average_precision_score(truth,x[m])
            for k in budgets:
                core=base[:k]
                def record(s,rule,hit,r):
                    assert len(set(hit))==k
                    add=np.setdiff1d(hit,core)
                    lost=np.setdiff1d(core,hit)
                    gain=truth[add].sum()
                    loss=truth[lost].sum()
                    rows.append([section,draw,depth,exposure,len(idx),empty.sum(),truth.sum(),k,m,s,rule,r,
                                 truth[core].sum(),truth[hit].sum(),len(add),gain,loss,gain-loss,ap])
                record('-', 'single',core,0)
                if m not in bases: continue
                for s in spec:
                    v=p[[m,s]].values
                    record(s,'full',order(.7*v.max(1)+.3*v.mean(1))[:k],0)
                    eligible=base[:len(idx)//2]
                    r=round(k/8)
                    top=eligible[order(p[s].values[eligible])[:r]]
                    record(s,'reserve',np.r_[top,base[~np.isin(base,top)]][:k],r)

def cortex():
    paths=sorted(Path('inputs').glob('dlpfc_*/a.npz'))
    assert len(paths)==6
    for i,path in enumerate(paths):
        a=np.load(path)
        y=a['y']
        assert np.array_equal(y,pd.read_csv(path.with_name('counts.csv'),index_col=0).values.T)
        for j in range(11):
            sample=y if not j else pd.read_csv(path.with_name(f'srt{j}.csv'),index_col=0).values.T
            evaluate(path.parent.name,j,1,sample,a['z'],a['e'].ravel(),a['label'],[20,50],i)

def external(root):
    design=json.loads((out/'design.json').read_text())
    for name,meta in design['input_files'].items():
        path=root/name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==meta['sha256']
        seed=meta['seed']
        rng=np.random.default_rng(seed)
        a=anndata.read_h5ad(path)
        mat=a.layers['counts']
        total=np.asarray(mat.sum(1)).ravel()
        spots=np.sort(rng.choice(np.flatnonzero(total>0),1000,replace=False))
        xy=np.asarray(a.obsm['spatial'])[spots].astype(float)
        z=(xy-xy.min(0))/np.ptp(xy,axis=0).max()
        lab=a.var.spatial_var.astype(float).to_numpy()
        groups=a.var.groupby('gene',sort=True).indices
        null,pos=[],[]
        for i,g in enumerate(rng.permutation(sorted(groups))):
            ids=groups[g]
            null.append(ids[lab[ids]==0].item())
            pos.append(ids[np.isclose(lab[ids],design['positive_strengths'][i%4])].item())
        cols=np.array(null+pos)
        m=mat[spots][:,cols]
        y=m.toarray() if sparse.issparse(m) else m
        assert np.array_equal(y,np.rint(y)) and len(null)==meta['null_features']
        for depth in [1,.25]:
            sample=y if depth==1 else rng.binomial(y.astype(int),depth)
            evaluate(name[:2],0,depth,sample,z,total[spots]*depth,lab[cols]>0,
                     [int(len(cols)*q) for q in [.1,.2,.4]],seed)

columns='section draw depth exposure genes constant_genes positives K baseline specialist rule slots baseline_hits hits replaced gained lost net baseline_AP'.split()
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='cortex': cortex()
    else: external(Path(sys.argv[2]))
    pd.DataFrame(rows,columns=columns).to_csv(out/(mode+'.csv'),index=False)
