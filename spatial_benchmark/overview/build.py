"""Rebuild study tables from saved summaries, without rerunning the detectors."""
from pathlib import Path
import pandas as pd
import sys
out=Path(__file__).resolve().parent
ext=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent/'extension'
external=ext/'external'
d=pd.read_csv(external/'unrestricted.csv')
t=pd.read_csv(external/'totals.csv').rename(columns={'K':'budget'}).replace({'source':{'Measured':'DLPFC'}})
key=['source','depth','exposure','budget','baseline','specialist']
assert len(d)==27*18 and not d.duplicated(key).any()
assert (d.net.round(5)==(d.gained-d.lost).round(5)).all()
assert (d.change.round(5)==(d.net-d.restricted_net).round(5)).all()
a=d.merge(t.query("rule=='reserve'"),on=key,suffixes=('','_check'),validate='one_to_one')
assert len(a)==20*18
for v,w in [('baseline_hits','baseline_hits_check'),('restricted_gain','gained_check'),('restricted_loss','lost_check')]:
    assert a[v].equals(a[w])
full=t.query("rule=='full'")[key+['gained','lost','net']].rename(columns=lambda c:'full_'+c if c in ('gained','lost','net') else c)
x=d.merge(full,on=key,how='left',validate='one_to_one')
x=x[key+['baseline_hits','full_gained','full_lost','full_net','restricted_gain','restricted_loss','restricted_net','gained','lost','net','change','lower_entries','lower_hits']]
x=x.rename(columns={'gained':'open_gain','lost':'open_loss','net':'open_net','change':'open_minus_restricted'})
x.to_csv(out/'pairs.csv',index=False)
rows=[]
for k,g in x.groupby(key[:4]):
    assert len(g)==18
    for name in ['full_net','restricted_net','open_net','open_minus_restricted']:
        v=g[name].dropna()
        if len(v):
            assert len(v)==18
            rows.append([*k,name,(v>0).sum(),(v==0).sum(),(v<0).sum()])
summary=pd.DataFrame(rows,columns=key[:4]+['comparison','better','tied','worse'])
summary.to_csv(out/'overview.csv',index=False)
print(summary.query("depth==1 and exposure!='constant' and budget in ['20','20%','48','5%']").to_string(index=False))
