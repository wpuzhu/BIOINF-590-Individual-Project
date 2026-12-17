"""Direct top-40 recovery, using the historical split and tie order."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

names = ['Moran','Geary','Trend','Fourier','Scan','Hotspot']
patterns = ['gradient','layer','patch','wave','ring']
panels = []
for j in range(48):
    a = pd.read_csv(f'exact/sim{j}.csv', keep_default_na=False)
    tie = np.random.default_rng(9700+j).permutation(len(a))
    y = np.array([a.label.values[tie] == p for p in patterns])
    assert len(a)==256 and (y.sum(1)==8).all()
    panels.append((a[names].rank(pct=True).values[tie], y))

models = [(i,) for i in range(6)] + list(combinations(range(6),2))
def top(x, model, alpha):
    v = x[:,model]
    score = alpha*v.max(1)+(1-alpha)*v.mean(1) if len(model)>1 else v[:,0]
    return np.argsort(-score,kind='stable')[:40]

# Choose a single reference once, without inspecting the test panels.
dev = [sum(y[:,top(x,(i,),0)].sum() for x,y in panels[:18]) for i in range(6)]
ref = int(np.argmax(dev))
print(dict(zip(names,dev)), 'Reference:', names[ref])
rows = []
rng = np.random.default_rng(590)
samples = rng.integers(0,30,(10000,30))
for model in models:
    for alpha in ([0] if len(model)==1 else np.arange(11)/10):
        counts, gains, losses = [], [], []
        for x,y in panels:
            ix = top(x,model,alpha)
            base = top(x,(ref,),0)
            counts.append(y[:,ix].sum(1))
            gains.append(y[:,np.setdiff1d(ix,base)].sum())
            losses.append(y[:,np.setdiff1d(base,ix)].sum())
        hits = np.array(counts).sum(1)
        diff = np.subtract(gains,losses)[18:]
        assert np.array_equal(diff,hits[18:]-[y[:,top(x,(ref,),0)].sum() for x,y in panels[18:]])
        limits = np.quantile(diff[samples].mean(1),[.025,.975])
        rates = np.mean(counts[18:],axis=0)/8
        rows.append(['+'.join(names[i] for i in model), alpha if len(model)>1 else np.nan,
                     hits[:18].mean(), hits[18:].mean(), *rates, rates.min(),
                     sum(gains[18:]),sum(losses[18:]),diff.mean(),*limits,
                     (diff>0).sum(),(diff==0).sum(),(diff<0).sum()])
df = pd.DataFrame(rows,columns=['model','alpha','development_hits','test_hits',*patterns,
    'min_recall','gains','losses','change','lower','upper','wins','ties','defeats'])
df.to_csv('recovery.csv',index=False,float_format='%.6f')
show = df[df.alpha.isna() | (df.alpha==.7)].sort_values('test_hits',ascending=False)
print(show.head(9).round(3).to_string(index=False))
lines = []
for r in show.itertuples():
    vals = [r.model, f'{r.development_hits:.2f}', f'{r.test_hits:.2f}']
    vals += [f'{100*getattr(r,p):.1f}' for p in patterns]
    vals += [f'{100*r.min_recall:.1f}']
    lines.append(' & '.join(vals)+r' \\')
Path('recovery.tex').write_text('\n'.join(lines)+'\n')
fig,ax = plt.subplots(figsize=(8.3,3.25),layout='constrained')
for label,color in zip(['Moran+Geary','Moran+Trend','Moran+Scan','Moran+Fourier'],
                        ['#09695e','#ad4c12','#3b68ac','#794e90']):
    f = df[df.model==label]
    ax.plot(f.alpha,f.test_hits,'o-',ms=3.5,label=label.replace('+',' + '),color=color)
ax.axhline(df.loc[df.model==names[ref],'test_hits'].iloc[0],color='#242424',ls='--',label=names[ref]+' alone')
ax.set(xticks=np.arange(11)/10,xlabel='Weight on the higher percentile (0 = average, 1 = maximum)',
       ylabel='True SVGs in the top 40\n(mean per test panel)')
ax.spines[['right','top']].set_visible(False)
ax.grid(axis='y',alpha=.22)
ax.legend(loc='center left',bbox_to_anchor=(1,0.5),frameon=False)
fig.savefig('recovery.pdf')
fig.savefig('recovery.svg')

# Compare both strategies on identical test genes, baselines, and budgets.
rows = []
for b in (0,1,5):
    for s in (2,3,4):
        for mode in ('full','reserve'):
            entries = []
            for x,y in panels[18:]:
                order = np.argsort(-x[:,b],kind='stable')
                core = order[:40]
                if mode=='full':
                    ix = top(x,(b,s),.7)
                else:
                    pool = order[:128]
                    nominations = pool[np.argsort(-x[pool,s],kind='stable')[:5]]
                    ix = np.r_[nominations,order[~np.isin(order,nominations)]][:40]
                assert len(np.unique(ix))==40
                add = np.setdiff1d(ix,core)
                drop = np.setdiff1d(core,ix)
                entries.append([len(add),y[:,add].sum(),y[:,drop].sum(),
                                y[:,ix].sum(),*(y[:,ix].sum(1)-y[:,core].sum(1))])
            n,g,l,h,*delta = np.sum(entries,axis=0)
            assert sum(delta)==g-l
            rows.append([names[b],names[s],mode,n,g,l,g-l,h,*delta])
matched = pd.DataFrame(rows,columns=['base','specialist','strategy','replacements',
    'gains','losses','net','hits',*patterns])
matched.to_csv('strategies.csv',index=False)
print(matched.to_string(index=False))
