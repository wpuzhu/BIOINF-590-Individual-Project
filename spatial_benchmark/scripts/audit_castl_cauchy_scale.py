"""Isolate Cauchy scaling using valid uniform p-values; upstream core is unchanged.

This checks raw combined-p calibration, not a blanket statement about final BY FDR.
"""
import argparse,importlib.util,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import cauchy
ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--source',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('castl_core',a.source);core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
rows=[]
for seed in range(16000,16004):
    rng=np.random.default_rng(seed);n=100000
    for dependence in ['independent','identical']:
        p=rng.uniform(size=(n,3)) if dependence=='independent' else np.repeat(rng.uniform(size=(n,1)),3,axis=1)
        frames=[pd.DataFrame({'gene':np.arange(n),'pvalue':p[:,j]}) for j in range(3)]
        official=core.pval_agg(frames).set_index('gene').loc[np.arange(n)].combined_p_value.to_numpy()
        corrected=cauchy.sf(np.tan(np.pi*(.5-p)).mean(1))
        rows.append(dict(seed=seed,dependence=dependence,draws=n,
                         official_fraction_le_005=float((official<=.05).mean()),
                         unit_scale_fraction_le_005=float((corrected<=.05).mean()),
                         theoretical_official_fraction=float(.5-np.arctan(np.tan(np.pi*(.5-.05))/3)/np.pi)))
        print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(a.out/'cauchy_scale_uniform_controls.csv',index=False)
