# Exploratory followup: locked after inspecting the initial 30 test cases.
from matched import *
from sklearn.metrics import average_precision_score
from scipy.stats import rankdata
rows=[];audit=[]
for idx,d in enumerate(ds+sorted((waves/'work').glob('periodic_*'))+[None]*60):
 if d is None:
  j=idx-10
  _,z,e=read(ds[(j//3)%6])
  Y,e,lab=simulate(12000+j,z,e,no_wave=j>=30)
  key="fresh"+str(j)
  a=detect(Y,z,e)
  truth=lab!='null'
 elif idx<6:
  key=d.name;Y,z,e=read(d);a=pd.read_csv('exact/'+key+'.csv')
  lab=np.asarray(json.loads((brain/'gene_panel.json').read_text()))
  truth=np.isin(lab,pd.read_csv(brain/'marker_ranks.csv').gene)
 else:
  key=d.name;Y,z,e=read(d);a=pd.read_csv('exact/'+key+'.csv',keep_default_na=False)
  lab=a.label.values;truth=lab!='null'
 # Directional Fourier bank, 12 orientations, 11 frequencies. Only extreme ranks can lift a gene.
 r=Y-e[:,None]*Y.sum(0)/e.sum()
 r/=np.sqrt(e[:,None]);r/=np.linalg.norm(r,axis=0)+1e-10
 angles=np.arange(12)*np.pi/12
 phase=(z@np.array([np.cos(angles),np.sin(angles)]))[:,:,None]*np.arange(2,7.1,.5)*2*np.pi
 phase=phase.reshape(len(e),-1)
 X=np.stack([np.sin(phase),np.cos(phase)],axis=2)
 Q=np.linalg.qr((X-X.mean(0)).transpose(1,0,2))[0]
 energy=((Q.transpose(0,2,1).reshape(-1,len(e))@r)**2).reshape(-1,2,len(lab)).sum(1).max(0)
 def rank(x):return rankdata(-np.asarray(x))
 base=rank(a.Hotspot);wave=rank(energy)
 # 5 reserved slots at k=40; specialist also needs top-half baseline support
 for k in ([20,50] if idx<6 else [40]):
  core=set(base.argsort()[:k]);nslot=round(k/8)
  reserve=[i for i in wave.argsort() if base[i]<=len(base)/2][:nslot]
  hybrid=set((reserve+[i for i in base.argsort() if i not in reserve])[:k])
  for m,h in [('Hotspot',core),('Wave',set(wave.argsort()[:k])),('Reserve',hybrid),('Mean',set(np.argsort(-a[['Moran','Geary','Trend','Fourier','Scan','Hotspot']].rank().mean(axis=1).values)[:k]))]:
   mask=np.isin(np.arange(len(base)),list(h))
   rows.append(dict(case=key,group='brain' if idx<6 else 'grid' if idx<10 else 'no_wave' if j>=30 else ['native','shuffle','stress'][j%3],method=m,k=k,hits=truth[mask].sum(),wave_hits=sum(mask&(lab=='wave')) if idx>=10 else sum(mask&(lab=='periodic')),gained=sum(truth[list(h-core)]),lost=sum(truth[list(core-h)])))
  for i in hybrid^core:audit.append((key,k,lab[i],i,base[i],wave[i],i in hybrid,truth[i]))
pd.DataFrame(rows).to_csv('reserve.csv',index=False)
pd.DataFrame(audit,columns='case k gene_or_shape index hotspot_rank wave_rank added reference'.split()).to_csv('changes.csv',index=False)
