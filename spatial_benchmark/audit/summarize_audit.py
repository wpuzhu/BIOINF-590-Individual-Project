import pandas as pd,numpy as np
d=pd.read_csv('tissue_markers.csv')
d['top10']=d.fraction.le(.1)
d.groupby(['section','method']).agg(eligible=('rank','count'),top10=('top10','sum'),mean_win=('matched_win','mean'),spots=('spots','first'),genes=('genes','first')).to_csv('tissue_summary.csv')
a=pd.read_csv('regions.csv')
a['higher']=a['invasive cancer']>a['connective tissue']
a.groupby('gene').agg(sections=('higher','size'),higher_in_invasive=('higher','sum')).to_csv('region_summary.csv')
a=pd.read_csv('pattern_trials.csv')
cols=['gradient','layer','patch','ring','wave','axis']
assert (a[cols+['null']].sum(axis=1)==48).all()
assert len(a)==432 and not a.duplicated(['seed','method','strength']).any()
(a.groupby(['strength','method'])[cols].mean()/8).to_csv('pattern_summary.csv')
x=a.query("method=='Fourier' and strength==0.24")
delta=(x.axis-x.wave)/8
print(delta.mean(),np.quantile(np.random.default_rng(1).choice(delta,(5000,len(x))).mean(1),[.025,.975]))
