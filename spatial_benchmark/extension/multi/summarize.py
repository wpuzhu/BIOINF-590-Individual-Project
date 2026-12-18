"""Aggregate trials and audit equivalence to the original 1+1 results."""
from pathlib import Path
import pandas as pd
import sys
root=Path(__file__).resolve().parent
data=pd.concat([pd.read_csv(root/(m+'.csv.gz'),dtype={'budget':str}) for m in sys.argv[1:]])
env=['source','exposure','depth','budget']
keys=env+['rule','baseline','size','specialist']
vals=['baseline_hits','replacements','gained','lost','net']
d=data.groupby(keys+['draw'])[vals].sum().groupby(keys).mean().round(4).reset_index()
assert (d.net==(d.gained-d.lost).round(4)).all()
assert (d.groupby(env+['rule']).size()==168).all()
ext=root.parent/'external'
t=pd.read_csv(ext/'totals.csv').rename(columns={'K':'budget'}).replace({'Measured':'DLPFC'})
u=pd.read_csv(ext/'unrestricted.csv')
join=env+['baseline','specialist']
for rule,ref in [('open',u),('restricted',u.rename(columns={'restricted_gain':'g','restricted_loss':'l'}).assign(gained=lambda a:a.g,lost=lambda a:a.l)),('full',t.query("rule=='full'"))]:
    sample=d[(d.rule==rule)&(d['size']==1)]
    a=sample.merge(ref,on=join,suffixes=('','_old'),validate='1:1')
    assert len(a)==(len(sample) if rule!='full' else sample.source.isin(['SRTsim','DLPFC','scDesign3']).sum())
    for col in ['baseline_hits','gained','lost']:
        assert (a[col]==a[col+'_old']).all(),(rule,col,a.loc[a[col]!=a[col+'_old']].head())
    print(rule,len(a),'matched')
base=env+['rule','baseline']
single=d[d['size']==1].set_index(base+['specialist']).net.to_dict()
d['vs_best_member']=[round(r.net-max(single[tuple(getattr(r,k) for k in base)+(s,)] for s in r.specialist.split('+')),4) for r in d.itertuples()]
d['vs_best_single']= (d.net-d.groupby(base).net.transform(lambda v:v[d.loc[v.index,'size']==1].max())).round(4)
d['vs_best_generalist']=(d.baseline_hits+d.net-d.groupby(env).baseline_hits.transform('max')).round(4)
d.to_csv(root/'all.csv',index=False)
s=d.groupby(env+['rule','size']).agg(n=('net','size'),mean=('net','mean'),better=('net',lambda z:(z>0).sum()),ties=('net',lambda z:(z==0).sum()),worse=('net',lambda z:(z<0).sum()),beat_members=('vs_best_member',lambda z:(z>0).sum()),beat_best_pair=('vs_best_single',lambda z:(z>0).sum()),beat_best_baseline=('vs_best_generalist',lambda z:(z>0).sum()),maximum=('net','max')).round(3)
s.to_csv(root/'summary.csv')
# Select on NB only. Use fewer replacements then alphabetical order to break ties.
sel=['rule','baseline','size']
w=d.query("source=='NB'").sort_values(['net','replacements','specialist'],ascending=[False,True,True]).drop_duplicates(sel)
target=d.merge(w[sel+['specialist']],on=sel+['specialist'])
one=target[target['size']==1][base+['net']].rename(columns={'net':'pair_net'})
target=target.merge(one,on=base)
target['vs_NB_selected_pair']=(target.net-target.pair_net).round(3)
target.to_csv(root/'transfer.csv',index=False)
