"""Held-out periodic-pattern extension; no tuning using benchmark outcomes."""
import argparse
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from run_svg_optimization import simulate
from run_r_official_benchmark import run_case,aggregate

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,required=True);ap.add_argument('--rscript',required=True)
ap.add_argument('--seed-start',type=int,default=13000);ap.add_argument('--seeds',type=int,default=4)
a=ap.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
a.methods='SPARK-X,SPARK-X covariate,SPARK-X single covariate,nnSVG,nnSVG k20,Official Hotspot,Moran 1 strata refit,Log Moran'
a.seed=70000;a.threads=1;a.draws=999
for seed in range(a.seed_start,a.seed_start+a.seeds):
    xy,counts,exposure,labels=simulate(seed,1.,False,False)
    rng=np.random.default_rng(seed+90000)
    for j in range(10):
        freq=(2,4,8)[j%3];phase=rng.uniform(0,2*np.pi)
        shape=np.sin(2*np.pi*freq*xy[:,0]+phase)
        mu=exposure*np.exp(rng.uniform(.5,1.5)+rng.uniform(.55,1.3)*shape)
        size=10
        counts[:,230+j]=rng.negative_binomial(size,size/(size+mu))
        labels[230+j]='periodic'
    info=dict(seed=seed,n_requested=400,depth=1.,stress=False,all_null=False,family='periodic_extension')
    run_case(f'periodic_s{seed}',counts,xy,exposure,labels,info,a)
aggregate(a.out)
