import pandas as pd,numpy as np
import matplotlib.pyplot as plt
s=pd.read_csv('replicates.csv')
t=pd.read_csv('tissue.csv')
fig,axs=plt.subplots(2,2,figsize=(12,8),layout='constrained')
a,b,c,d=axs.flat
colors=['#086788','#bf4e30','#558b45','#7656a5']
for j,(name,mode) in enumerate([('gradient','raw'),('shuffled','raw'),('gradient','oracle'),('patch','oracle')]):
 z=s.query("experiment=='A' and method=='local'")
 vals=[z[z.setting==f'{name}:{h}:{mode}'].FDP.mean() for h in [.25,.5,1,2]]
 a.plot([.25,.5,1,2],vals,'o-',label=name+' / '+mode,color=colors[j])
a.set(xlabel='Log exposure strength',ylabel='Fraction with any call',title='A   Constant rates · local test')
a.legend(fontsize=8)
for ax,ex,names,title in [(b,'B',['oracle','random','smooth','panel_total','wrong_link'],'B   Same counts, different depth estimates'),(c,'C',['global-global','global-local','local-global','local-local'],'C   Exposure scale / signal scale')]:
 for j,mode in enumerate(['known','proxy'] if ex=='C' else ['local','trend']):
  for i,name in enumerate(names):
   u=s[(s.experiment==ex)&(s.setting==(name+'-'+mode if ex=='C' else name))&(s.method==('local' if ex=='C' else mode))]
   ax.scatter(i+.2*j+np.linspace(-.05,.05,len(u)),u.FDP,color=colors[j],alpha=.35,s=12)
   ax.scatter(i+.2*j,u.FDP.mean(),color=colors[j],marker='_',s=180,label=mode if i==0 else None)
 ax.set_xticks(np.arange(len(names))+.1,names,rotation=16,fontsize=9)
 ax.set(title=title,ylabel='FDP by seed');ax.legend(fontsize=8)
for i,m in enumerate(['local','trend','compatible','mixed','duplicate','rank','weighted','naive']):
 v=s[(s.experiment=='D')&(s.method==m)].AP
 d.scatter(i+np.linspace(-.12,.12,len(v)),v,color=colors[0],alpha=.5,s=14)
 d.scatter(i,v.mean(),color=colors[1],marker='_',s=180)
d.set_xticks(range(8),['local','trend','Cauchy','+ raw','+ copy','rank','weighted','naive'],rotation=24,fontsize=9)
d.set(title='D   Ranking on unseen seeds',ylabel='Average precision')
for ax in axs.flat:
 ax.spines[['right','top']].set_visible(False)
 ax.set_ylim(-.04,1.06)
 ax.grid(axis='y',alpha=.15)
fig.savefig('panels.png')
fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
names=['raw','adjusted','log','adjusted_log','all']
for ax,k in zip(axes,[20,50]):
 p=t.pivot(index='section',columns='method',values='hits'+str(k))[names]
 for i,row in enumerate(p.values):
  ax.plot(range(5),row,'o-',alpha=.5,color=colors[i//2],lw=1)
 ax.plot(range(5),p.mean(),'o-',color='#111827',lw=2.3)
 ax.set_xticks(range(5),['Raw','Adjusted','Log','Adj + Log','All'],rotation=20)
 ax.set(title=f'Top {k} · {list(map(int,p.sum()))}',ylabel='Markers recovered (of 11)',ylim=(4,11.5))
 ax.spines[['top','right']].set_visible(False)
fig.suptitle('DLPFC  |  Color = donor, black = section mean, totals above')
fig.savefig('brain.png')
