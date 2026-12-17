from itertools import combinations
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from scipy.stats import rankdata
names=['Moran','Geary','Trend','Fourier','Scan','Hotspot']
shapes=['gradient','layer','patch','wave','ring']
panels=[]
for j in range(48):
    a=pd.read_csv('exact/sim%d.csv'%j,keep_default_na=False)
    tie=np.random.default_rng(9700+j).permutation(len(a))
    panels.append((a[names].rank(pct=True).values[tie],np.array([a.label.values[tie]==p for p in shapes])))
out=[]
for pair in [(i,) for i in range(6)]+list(combinations(range(6),2)):
    name='+'.join(names[i] for i in pair)
    for alpha in np.arange(11)/10:
        recalls=[]
        for a,t in panels:
            x=a[:,pair]
            s=alpha*x.max(1)+(1-alpha)*x.mean(1)
            recalls.append(t[:,np.argsort(-s,kind='stable')[:40]].mean(1)*5)
        for split,b in [('development',recalls[:18]),('test',recalls[18:])]:
            v=np.mean(b,axis=0)
            for w in sorted(set(np.arange(11)/10)|{.75}):
                out.append([name,split,alpha,w,*v,w*v.mean()+(1-w)*v.min()])
df=pd.DataFrame(out,columns=['model','split','max_weight','mean_weight',*shapes,'utility'])
def select(split,a,w):
    return df[(df.split==split)&(df.max_weight==a)&(df.mean_weight==w)].set_index('model')
ref=pd.read_csv('development.csv',index_col=0)
assert np.allclose(ref.utility,select('development',.7,.75).loc[ref.index].utility,atol=1e-6)
df.query('mean_weight==.75').to_csv('fusion.csv',index=False,float_format='%.6f')
df.query('max_weight==.7').to_csv('utility.csv',index=False,float_format='%.6f')
summary=[]
for (a,w),g in df.query("split=='development'").groupby(['max_weight','mean_weight']):
    single=g.iloc[:6].sort_values('utility',ascending=False).iloc[0]
    pair=g.iloc[6:].sort_values('utility',ascending=False).iloc[0]
    gap=pair.utility-single.utility
    pick=pair.model if gap>=.01 else single.model
    test=select('test',a,w)
    summary.append([a,w,single.model,pair.model,gap,pick,test.loc[pick,'utility']-test.loc[single.model,'utility']])
s=pd.DataFrame(summary,columns='alpha w singleton pair dev_gap selected test_gain'.split())
s.to_csv('selection.csv',index=False,float_format='%.6f')
print(s.query('alpha==.7').round(4).to_string(index=False))
fig,axs=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
for ax,key,other,lab in zip(axs,['w','alpha'],['alpha==.7','w==.75'],['Weight on mean recall (vs worst shape)','Weight on max score (vs mean score)']):
    u=s.query(other)
    ax.plot(u[key],u.dev_gap,'o-',label='Best pair minus best single (development)')
    ax.plot(u[key],u.test_gain,'s-',label='Selected minus single (test)')
    ax.axhline(.01,color='grey',ls='--',label='Adoption margin')
    ax.axhline(0,color='black',lw=.6)
    ax.set(xlabel=lab,ylabel='Utility difference')
    ax.legend(fontsize=8)
fig.savefig('weights.svg')
fig.savefig('weights.png',dpi=160)
fig.savefig('weights.pdf')
