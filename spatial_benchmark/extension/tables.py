import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from pathlib import Path
p=pd.read_csv('patterns.csv')
cols=['AP','gradient','layer','patch','ring','wave','axis','mean','worst']
names={'SPARK':'SPARK-X raw','SPARKadj':'SPARK-X adjusted','Wave':'Directional','MultiScan':'Multi-scan'}
def tex(f,data,fmt):
    rows=[]
    for i,row in data.iterrows():
        vals=[names.get(i,i)]+[func(v) for func,v in zip(fmt,row)]
        rows.append(' & '.join(vals)+r' \\')
    Path(f+'.tex').write_text('\n'.join(rows)+'\n')
num=lambda v:f'{v:.3f}'
perc=lambda v:f'{100*v:.1f}'
inte=lambda v:str(int(v))
orig=p[p.design=='original'].set_index('method')[cols].sort_values('mean',ascending=False)
tex('shapes',orig,[num]+[perc]*8)
r=pd.read_csv('rotations.csv').groupby('method').agg(rho=('spearman','mean'),top=('retained','mean'),change=('AP_change','mean'))
tex('turns',r,[num,lambda v:f'{v:.2f}',num])
d=pd.read_csv('utility.csv').query('mean_weight==.75')
tex('candidates',d.pivot(index='model',columns='split',values='utility').sort_values('development',ascending=False),[num,num])
a=pd.read_csv('reserves.csv',keep_default_na=False)
a['key']=a.group+a.budget.astype(str)
single=a[a.specialist=='None'].pivot(index='base',columns='key',values='baseline')
tex('singles',single[['cortex20','cortex50','bulb1','bulb5','bulb10','breast1','breast5','breast10']],[lambda v:'--' if np.isnan(v) else inte(v)]*8)
plt.rcParams.update({'font.size':9,'svg.fonttype':'none'})
s=['Trend','Quadratic','Scan','MultiScan','Fourier','Wave']
fig,axs=plt.subplots(2,2,figsize=(10,6.3),layout='constrained')
for ax,(key,title) in zip(axs.flat,[('cortex50','Cortex: top 50'),('bulb5','Olfactory bulb: top 5%'),('breast1','Breast: top 1%'),('breast10','Breast: top 10%')]):
    v=a.query("key==@key and specialist!='None'").pivot(index='base',columns='specialist',values='delta')[s]
    ax.imshow(v,cmap='RdBu',vmin=-3,vmax=3,aspect='auto')
    for (i,j),n in np.ndenumerate(v.values):
        ax.text(j,i,('%+d'%n if n else '0'),ha='center',va='center',color='white' if abs(n)>=2 else '#24374b')
    ax.set_xticks(range(6),['Linear','Quad.','Scan','Multi','Axis','Dir.'])
    ax.set_yticks(range(len(v)),[names.get(i,i) for i in v.index])
    ax.set_title(title,loc='left',fontweight='bold')
fig.savefig('tissue.png',dpi=175)
fig.savefig('tissue.pdf')
fig.savefig('tissue.svg')
