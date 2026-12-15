"""Paired null benchmark: smooth mean-model error versus dispersion stratification.

All counts and truth are fixed within a seed. Only the supplied exposure proxy changes.
This tests robustness to a wrong nuisance model, not type-I error under the fitted null.
"""
import argparse
from pathlib import Path
import numpy as np
from run_svg_optimization import simulate
from run_r_official_benchmark import run_case,aggregate
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,required=True);ap.add_argument('--rscript',required=True)
ap.add_argument('--seed-start',type=int,default=15000);ap.add_argument('--seeds',type=int,default=4)
a=ap.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
a.seed=70000;a.threads=1;a.draws=999
a.methods='SPARK-X covariate,Official Hotspot,Moran 1 strata fixed,Moran 1 strata refit,Moran 2 strata refit'
for seed in range(a.seed_start,a.seed_start+a.seeds):
    xy,counts,true_exposure,labels=simulate(seed,1.,False,True)
    for epsilon in [0.,.15,.30,.60]:
        proxy=true_exposure*np.exp(epsilon*(2*xy[:,0]-1))
        info=dict(seed=seed,n_requested=400,depth=1.,stress=False,all_null=True,
                  epsilon=epsilon,proxy_max_min_multiplicative_bias=float(np.exp(2*epsilon)),family='exposure_error')
        run_case(f'exposure_s{seed}_eps{epsilon}',counts,xy,proxy,labels,info,a)
aggregate(a.out)
