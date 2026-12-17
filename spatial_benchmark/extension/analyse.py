import pandas as pd,numpy as np
from pathlib import Path
from sklearn.metrics import average_precision_score
from scipy.stats import spearmanr
methods=['Hotspot','Moran','Geary','SPARKadj','SPARK','SpatialDE','nnSVG']
special=['Trend','Quadratic','Scan','MultiScan','Fourier','Wave']
shapes=['gradient','layer','patch','ring','wave','axis']
results=[];perf=[];rotation=[]
def read(d):
    return pd.concat([pd.read_csv(d/k) for k in ['py.csv','spark.csv','gp.csv','nn.csv'] ],axis=1)
def assess(x,truth,group,section,k):
    assert len(x)==len(truth) and np.isfinite(x.values).all()
    ranks=x.rank(ascending=False)
    for m in x:
        order=ranks[m].values.argsort(kind='stable')
        core=order[:k]
        for s in ['None']+(special if m in methods else []):
            if s=='None': hit=core
            else:
                eligible=order[:len(x)//2]
                top=eligible[np.argsort(ranks[s].values[eligible],kind='stable')[:round(k/8)]]
                hit=np.r_[top,order[~np.isin(order,top)]][:k]
            assert len(set(hit))==k
            add=np.setdiff1d(hit,core);loss=np.setdiff1d(core,hit)
            delta=truth[hit].sum()-truth[core].sum()
            assert delta==truth[add].sum()-truth[loss].sum()
            # Expected gain if the same number of entrants were drawn uniformly
            # from the eligible non-core pool, displacing the same baseline tail.
            pool=order[k:len(x)//2]
            rand=len(add)*truth[pool].mean()-truth[loss].sum()
            results.append([group,section,k,m,s,len(x),truth.sum(),truth[core].sum(),truth[hit].sum(),len(add),truth[add].sum(),truth[loss].sum(),delta,rand])
def pattern(x,lab,key,design):
    for m in x:
        v=x[m].values
        ix=np.argsort(-v,kind='stable')[:48]
        perf.append([design,key,m,average_precision_score(lab!='null',v),*[np.sum(lab[ix]==p)/8 for p in shapes]])
for d in sorted(Path('inputs').glob('sim*')):
    a=np.load(d/'a.npz');lab=a['label'];x=read(d)
    pattern(x,lab,d.name,'original')
    pattern(pd.read_csv(d/'repeat.csv'),lab,d.name,'SRTsim')
    assess(x,lab!='null','simulation',d.name,48)
    for r in Path('inputs').glob('rot'+d.name[-1]+'_*'):
        t=read(r)
        for m in x.columns.intersection(t.columns):
            v=x[m].values;b=t[m].values
            rotation.append([d.name,r.name.split('_')[1],m,spearmanr(v,b).statistic,len(set(np.argsort(-v)[:48])&set(np.argsort(-b)[:48])),average_precision_score(lab!='null',b)-average_precision_score(lab!='null',v)])
for d in sorted(Path('inputs').glob('dlpfc*')):
    for k in [20,50]:assess(read(d),np.load(d/'a.npz')['label'],'cortex',d.name,k)
for p in sorted(Path('scores').glob('*.csv')):
    x=pd.read_csv(p)
    truth=x.pop('reference').values
    for q in [1,5,10]:assess(x,truth,'bulb' if p.stem.isnumeric() else 'breast',p.stem,len(x)*q//100)
df=pd.DataFrame(results,columns='group section k base specialist genes eligible baseline hits changes gains losses delta random_expected'.split())
df['budget']=np.where(df.group.isin(['bulb','breast']),np.rint(df.k*100/df.genes),df.k).astype(int)
df.to_csv('sections.csv',index=False,float_format='%.5f')
tot=df.groupby(['group','budget','base','specialist'])[['eligible','baseline','hits','changes','gains','losses','delta','random_expected']].sum()
tot.to_csv('reserves.csv',float_format='%.5f')
for key in [('cortex',20),('cortex',50),('bulb',5),('breast',5),('simulation',48)]:
    print(key,tot.loc[key].delta.unstack().dropna().to_string())
p=pd.DataFrame(perf,columns=['design','panel','method','AP']+shapes)
p.to_csv('pattern_runs.csv',index=False,float_format='%.6f')
b=p.groupby(['design','method'])[['AP']+shapes].mean()
b['mean']=b[shapes].mean(axis=1);b['worst']=b[shapes].min(axis=1)
b.to_csv('patterns.csv',float_format='%.5f')
print(b.round(3))
r=pd.DataFrame(rotation,columns='panel angle method spearman retained AP_change'.split())
r.to_csv('rotations.csv',index=False,float_format='%.6f')
print(r.groupby('method')[['spearman','retained','AP_change']].mean().round(3))
