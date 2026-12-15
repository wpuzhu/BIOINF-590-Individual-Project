"""Descriptive depth-dispersion audit; biological structure can contribute to estimates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from stbench.real.io import get_counts
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'spatial_benchmark/results/r_official_benchmark/real_depth_dispersion'
OUT.mkdir(parents=True,exist_ok=True)
rows=[]
for sample in ['151507','151508','151669','151670','151673','151674']:
    a=ad.read_h5ad(ROOT/'data_cache'/f'DLPFC_{sample}.h5ad')
    x,genes,source=get_counts(a)
    e=np.asarray(x.sum(1)).ravel().astype(float)
    keep=np.asarray((x>0).sum(0)).ravel()/len(e)>=.05
    genes=np.asarray(genes)[keep]
    x=x[:,keep].toarray() if sparse.issparse(x) else x[:,keep]
    assert np.all(x==np.floor(x))
    mu=e[:,None]*(x.sum(0)/e.sum())
    shallow=e<=np.median(e)
    phis=[]; floors=[]
    for mask in [shallow,~shallow]:
        raw=((x[mask]-mu[mask])**2-mu[mask]).sum(0)/np.maximum((mu[mask]**2).sum(0),1e-12)
        phis.append(np.maximum(raw,1e-6));floors.append(raw<=1e-6)
    frame=pd.DataFrame({'gene':genes,'phi_shallow':phis[0],'phi_deep':phis[1],
                        'ratio':phis[0]/phis[1], 'shallow_floor':floors[0],'deep_floor':floors[1]})
    frame.to_csv(OUT/f'{sample}.csv',index=False)
    ratio=frame.loc[~(frame.shallow_floor|frame.deep_floor),'ratio']
    rows.append(dict(sample=sample,n_spots=len(e),n_genes=len(genes),n_unclipped=len(ratio),
                     median_ratio=ratio.median(),q10=ratio.quantile(.1),q90=ratio.quantile(.9),
                     outside_2fold=((ratio<.5)|(ratio>2)).mean(),outside_8fold=((ratio<.125)|(ratio>8)).mean(),
                     floor_fraction=(frame.shallow_floor|frame.deep_floor).mean()))
    print(sample, rows[-1],flush=True)
pd.DataFrame(rows).to_csv(OUT/'summary.csv',index=False)
