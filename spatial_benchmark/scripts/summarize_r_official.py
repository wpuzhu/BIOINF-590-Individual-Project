"""Summarize matched trials with seed-clustered uncertainty, never gene-as-replicate CIs."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def interval(values):
    x=np.asarray(values);rng=np.random.default_rng(304590)
    boot=x[rng.integers(0,len(x),(10000,len(x)))].mean(1)
    return x.mean(),*np.quantile(boot,[.025,.975])

def main():
    ap=argparse.ArgumentParser();ap.add_argument('out',type=Path);a=ap.parse_args();out=a.out
    cal=pd.read_csv(out/'calibration.csv');rank=pd.read_csv(out/'ranking.csv')
    rows=[]
    endpoints=[('ap',rank),('bh_recall',cal[~cal.all_null]),
               ('bh_false_discovery_proportion',cal[~cal.all_null]),
               ('null_fraction_at_005',cal),('any_false_call',cal[cal.all_null].assign(any_false_call=lambda f:(f.bh_calls>0).astype(float)))]
    for metric,frame in endpoints:
        for method,df in frame.groupby('method'):
            vals=df.groupby('seed')[metric].mean()
            mean,lo,hi=interval(vals)
            rows.append(dict(method=method,metric=metric,mean=mean,lower=lo,upper=hi,
                             independent_seeds=len(vals),cases=len(df)))
    summary=pd.DataFrame(rows);summary.to_csv(out/'summary.csv',index=False)
    cal.groupby(['method','n_requested','depth','stress','all_null']).mean(numeric_only=True).to_csv(out/'sensitivity.csv')
    paired=[]
    for metric,frame in [('ap',rank),('bh_recall',cal[~cal.all_null]),('null_fraction_at_005',cal)]:
        seed=frame.groupby(['seed','method'])[metric].mean().unstack()
        base='Moran 1 strata refit'
        if base in seed:
            for method in seed:
                if method==base:continue
                vals=(seed[method]-seed[base]).dropna();m,lo,hi=interval(vals)
                paired.append(dict(method=method,reference=base,metric=metric,difference=m,lower=lo,upper=hi,seeds=len(vals)))
    pd.DataFrame(paired).to_csv(out/'paired_differences.csv',index=False)
    fig,axs=plt.subplots(1,3,figsize=(15,5),layout='constrained')
    order=summary.method.unique()
    for ax,metric,title in zip(axs,['ap','bh_recall','bh_false_discovery_proportion'],['Average precision','Recall at BH q≤0.10','Realized FDP at BH q≤0.10']):
        f=summary[summary.metric==metric].set_index('method').reindex(order)
        ax.errorbar(f['mean'],np.arange(len(f)),xerr=[f['mean']-f.lower,f.upper-f['mean']],fmt='o',capsize=3)
        ax.set_yticks(range(len(f)),order if ax==axs[0] else []);ax.set_title(title);ax.set_xlim(-.02,1.02);ax.grid(axis='x',alpha=.25)
        if metric.endswith('proportion'):ax.axvline(.1,color='red',ls='--')
    fig.suptitle('Matched benchmark; 95% seed-cluster bootstrap intervals (few seeds: exploratory)')
    fig.savefig(out/'benchmark.png',dpi=160);plt.close(fig)
    print(summary.to_string(index=False))
if __name__=='__main__':main()
