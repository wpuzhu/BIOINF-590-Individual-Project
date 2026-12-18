"""Cache scores only; run from extension/ with the existing benchmark inputs."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'external'))
import bench
def save(section,draw,depth,y,z,e,label,budgets,seed):
    idx=np.random.default_rng(seed+590).permutation(len(label))
    for exposure,off in [('library',e),('constant',np.full(len(e),e.mean()))]:
        x=bench.score(y[:,idx].astype(float),z,off.astype(float))
        assert np.isfinite(x.values).all() and (np.ptp(y,axis=0)>0).all()
        x['reference']=label[idx].astype(bool)
        x.to_csv(root/'cache'/f'{section}-{draw}-{depth}-{exposure}.csv',index=False)
if __name__=='__main__':
    (root/'cache').mkdir(exist_ok=True)
    bench.evaluate=save
    if sys.argv[1]=='cortex': bench.cortex()
    else: bench.external(Path(sys.argv[1]))
