import numpy as np,pandas as pd,scipy
for k in ['arange','array','argsort','zeros_like']:
    setattr(scipy,k,getattr(np,k))
import SpatialDE,NaiveDE
pd.Series.ravel=lambda self:self.to_numpy().ravel()

def gp(y,z,e):
    data=pd.DataFrame(y)
    info=pd.DataFrame({'depth':e})
    norm=NaiveDE.stabilize(data.T)
    reg=NaiveDE.regress_out(info,norm,'np.log(depth)').T
    fit=SpatialDE.run(z,reg)
    return fit.groupby('g').LLR.max().reindex(data.columns).to_numpy()
from pathlib import Path
if __name__=='__main__':
    for p in sorted(Path('inputs').glob('*/a.npz'),reverse=True):
        out=p.with_name('gp.csv')
        if out.exists(): continue
        a=np.load(p)
        v=gp(a['y'],a['z'],a['e'])
        assert np.isfinite(v).all()
        pd.DataFrame({'SpatialDE':v}).to_csv(out,index=False)
        print(p,flush=True)
