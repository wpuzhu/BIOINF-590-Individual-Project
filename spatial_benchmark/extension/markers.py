import pandas as pd,numpy as np
for s in ['A1','B1','C1','D1']:
    a=pd.read_csv(s+'.tsv.gz',sep='\t',index_col=0)
    p=pd.read_csv(s+'_selection.tsv',sep='\t').query('selected==1')
    p.index=p.x.astype(int).astype(str)+'x'+p.y.astype(int).astype(str)
    a=a.loc[a.index.intersection(p.index)]
    names=a.columns[(a>0).mean(0)>=.05]
    x=pd.read_csv('scores/'+s+'.csv')
    assert len(x)==len(names)
    for m in ['Hotspot','Moran','Geary']:
        order=x[m].rank(ascending=False).values.argsort(kind='stable')
        eligible=order[:len(x)//2];k=len(x)//100
        added=eligible[np.argsort(-x.Wave.values[eligible],kind='stable')[:round(k/8)]]
        print(s,m,names[np.setdiff1d(added,order[:k])[x.reference.values[np.setdiff1d(added,order[:k])]]].tolist())
