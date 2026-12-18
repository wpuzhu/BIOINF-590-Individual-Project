"""Aggregate individual percentile ranks, then apply the same two-input rules."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import sys
root=Path(__file__).resolve().parent
bases=['Geary','Moran','Hotspot']
spec=['Trend','Quadratic','Scan','MultiScan','Fourier','Wave']
rows=[]
def run(source,section,draw,depth,exposure,x,truth,budgets):
    n=len(x)
    p=x[bases+spec].rank(pct=True)
    assert np.isfinite(p.values).all()
    def order(v): return np.argsort(-v,kind='stable')
    for b in bases:
        v=p[b].values
        base=order(v)
        pos=np.argsort(base)
        for m in range(1,5):
            for subset in combinations(spec,m):
                # Rank units keep the block on a common scale and ties exact.
                s=p[subset[0]].values if m==1 else rankdata(np.rint(p[list(subset)].values*(2*n)).sum(1))/n
                full=order(.7*np.maximum(s,v)+.3*((s+v)/2))
                nominees=base[order(s[base])]
                restricted=nominees[pos[nominees]<n//2]
                for budget,k in budgets:
                    r=round(k/8)
                    def record(rule,hit):
                        assert len(hit)==k
                        entrants=hit[pos[hit]>=k]
                        gain=int(truth[entrants].sum())
                        start=int(truth[base[:k]].sum())
                        net=int(truth[hit].sum())-start
                        rows.append([source,section,draw,depth,exposure,budget,k,b,m,'+'.join(subset),rule,start,len(entrants),gain,gain-net,net])
                    record('full',full[:k])
                    for rule,seq in [('restricted',restricted),('open',nominees)]:
                        top=seq[:r]
                        keep=np.ones(k,dtype=bool)
                        keep[pos[top][pos[top]<k]]=False
                        record(rule,np.concatenate([top,base[:k][keep][:k-r]]))
mode=sys.argv[1]
if mode=='panels':
    for f in sorted(Path('inputs').glob('sim*/py.csv')):
        run('NB',f.parent.name,0,1,'original',pd.read_csv(f),np.load(f.with_name('a.npz'))['label']!='null',[('48',48)])
    for f in sorted(Path('scores').glob('*.csv')):
        x=pd.read_csv(f)
        run('Bulb' if f.stem.isnumeric() else 'Breast',f.stem,0,1,'original',x,x.pop('reference').values,[(str(q)+'%',len(x)*q//100) for q in (1,5,10)])
else:
    for f in sorted((root/'cache').glob('*.csv')):
        section,draw,depth,exposure=f.stem.split('-')
        cortex=section.startswith('dlpfc')
        if (mode=='cortex')!=cortex: continue
        source=('SRTsim' if int(draw) else 'DLPFC') if cortex else 'scDesign3'
        x=pd.read_csv(f,float_precision='round_trip')
        budgets=[('20',20),('50',50)] if cortex else [(str(q)+'%',len(x)*q//100) for q in (10,20,40)]
        run(source,section,int(draw),float(depth),exposure,x,x.pop('reference').values,budgets)
assert len(rows)==dict(panels=24,cortex=264,scDesign3=48)[mode]*168*3
pd.DataFrame(rows,columns='source section draw depth exposure budget k baseline size specialist rule baseline_hits replacements gained lost net'.split()).to_csv(root/(mode+'.csv.gz'),index=False)
