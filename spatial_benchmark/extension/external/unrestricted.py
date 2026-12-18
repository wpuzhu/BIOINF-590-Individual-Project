"""Run from extension/: python external/unrestricted.py cortex OR scDesign3 <directory>."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
import bench

out=bench.out
rows=[]
def evaluate(section,draw,depth,y,z,e,label,budgets,seed):
    idx=np.random.default_rng(seed+590).permutation(len(label))
    truth=label[idx].astype(bool)
    y=y[:,idx].astype(float)
    assert (np.ptp(y,axis=0)>0).all()
    for exposure,offset in [('library',e),('constant',np.full(len(e),e.mean()))]:
        scores=bench.score(y,z,offset.astype(float))
        assert np.isfinite(scores.values).all()
        compare(section,draw,depth,exposure,scores,truth,budgets)

def compare(section,draw,depth,exposure,scores,truth,budgets):
    for m in bench.bases:
        base=np.argsort(-scores[m].values,kind='stable')
        for s in bench.spec:
            # Preserve baseline order for tied specialist scores in both rules.
            nomination=base[np.argsort(-scores[s].values[base],kind='stable')]
            half=set(base[:len(base)//2])
            restricted=[i for i in nomination if i in half]
            for k in budgets:
                core=set(base[:k])
                for fraction in (.05,.1,.125,.2,.25,.3,.4,.5):
                    r=round(k*fraction)
                    def select(order):
                        top=set(order[:r])
                        return top.union([i for i in base if i not in top][:k-r])
                    old=select(restricted)
                    new=select(nomination)
                    def hits(ids): return int(truth[list(ids)].sum())
                    assert len(new)==len(old)==k and new-old==new-half
                    rows.append([section,draw,depth,exposure,len(scores),k,m,s,fraction,r,hits(core),
                        hits(old-core),hits(core-old),hits(old)-hits(core),len(new-core),
                        hits(new-core),hits(core-new),hits(new)-hits(core),len(new-old),
                        hits(new-old),hits(old-new),hits(new)-hits(old)])

def panels():
    for path in sorted(Path('inputs').glob('sim*/py.csv')):
        lab=np.load(path.with_name('a.npz'))['label']
        compare(path.parent.name,0,1,'original',pd.read_csv(path),lab!='null',[48])
    for path in sorted(Path('scores').glob('*.csv')):
        x=pd.read_csv(path)
        truth=x.pop('reference').values
        compare('tissue_'+path.stem,0,1,'original',x,truth,[len(x)*q//100 for q in [1,5,10]])

keys='section draw depth exposure genes K baseline specialist fraction'.split()
metrics='slots baseline_hits restricted_gain restricted_loss restricted_net replaced gained lost net lower_entries lower_hits displaced_vs_restricted change'.split()
if __name__=='__main__':
    mode=sys.argv[1]
    bench.evaluate=evaluate
    if mode=='cortex': bench.cortex()
    elif mode=='panels': panels()
    elif mode=='scDesign3': bench.external(Path(sys.argv[2]))
    else: raise ValueError(mode)
    d=pd.DataFrame(rows,columns=keys+metrics)
    d.to_csv(out/(mode+'_free.csv'),index=False)
