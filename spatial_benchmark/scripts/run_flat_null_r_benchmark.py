"""Exchangeable flat-depth null: distinguish estimand mismatch from test miscalibration."""
import argparse
from pathlib import Path
import numpy as np
from run_r_official_benchmark import run_case,aggregate
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,required=True);ap.add_argument('--rscript',required=True)
ap.add_argument('--seed-start',type=int,default=14000);ap.add_argument('--seeds',type=int,default=4)
ap.add_argument('--methods',default='SPARK-X,nnSVG,Official Hotspot,Moran 1 strata refit,Log Moran')
a=ap.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
a.seed=70000;a.threads=1;a.draws=999
for seed in range(a.seed_start,a.seed_start+a.seeds):
    for n in [100,400]:
        rng=np.random.default_rng(seed)
        xy=np.indices((20,20)).reshape(2,-1).T/19
        if n<400:xy=xy[rng.choice(400,n,replace=False)]
        e=np.ones(n);rate=np.exp(rng.uniform(-1.5,2,240));size=np.exp(rng.uniform(np.log(2),np.log(30),240))
        counts=rng.negative_binomial(size,size/(size+e[:,None]*rate))
        info=dict(seed=seed,n_requested=n,depth=1.,stress=False,all_null=True,family='flat_exposure_null')
        run_case(f'flat_s{seed}_n{n}',counts,xy,e,np.full(240,'null'),info,a)
aggregate(a.out)
