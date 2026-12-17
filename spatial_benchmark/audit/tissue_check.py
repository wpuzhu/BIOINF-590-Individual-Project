from safe import detect
import pandas as pd,numpy as np
from scipy.stats import rankdata
from scipy.spatial import cKDTree
rows=[];regions=[]
for s in ['11','12','A1','B1','C1','D1']:
 if s.isnumeric():
  a=pd.read_csv(s+'expr',sep='\t',index_col=0).T
  z=pd.read_csv(s+'location',sep='\t',index_col=0).loc[a.index,['x','y']].values
  markers='Mbp Ppp3ca Pcp4 Gad1 Gabra1 Doc2g Cck Nrsn1 Kctd12'.split()
 else:
  a=pd.read_csv(s+'.tsv.gz',sep='\t',index_col=0)
  p=pd.read_csv(s+'_selection.tsv',sep='\t').query('selected==1')
  p.index=p.x.astype(int).astype(str)+'x'+p.y.astype(int).astype(str)
  a=a.loc[a.index.intersection(p.index)]
  z=p.loc[a.index,['new_x','new_y']].values
  markers='EPCAM KRT18 PECAM1 VWF COL1A1 PDGFRA CD68 CSF1R CD3D CD3E'.split()
 Y=a.to_numpy();e=Y.sum(1)
 assert e.min()>0 and a.columns.is_unique
 if not s.isnumeric():
  ann=pd.read_csv(s+'_labeled_coordinates.tsv',sep='\t')
  dis,ids=cKDTree(z).query(ann[['x','y']].values)
  ok=dis<.1
  assert len(set(ids[ok]))==ok.sum()
  for m in markers:
   if m not in a:continue
   row=dict(section=s,gene=m,matched=int(ok.sum()))
   for l in ['invasive cancer','connective tissue']:
    ix=ids[ok&(ann.label==l)]
    row[l+'_n']=len(ix)
    row[l]=1e4*a[m].values[ix].sum()/e[ix].sum() if len(ix) else np.nan
   regions.append(row)
 keep=(Y>0).mean(0)>=.05
 genes=a.columns[keep];Y=Y[:,keep]
 z=(z-z.min(0))/np.ptp(z,axis=0).max()
 print(s,Y.shape,flush=True)
 scores=pd.concat([detect(Y[:,i:i+350],z,e) for i in range(0,Y.shape[1],350)],ignore_index=True)
 for m in scores:
  r=rankdata(-scores[m])
  for g in markers:
   row=dict(section=s,method=m,spots=len(e),genes=len(r),marker=g)
   if g in genes:
    i=genes.get_loc(g);row.update(rank=r[i],fraction=r[i]/len(r))
    det=(Y>0).mean(0);ab=Y.mean(0)
    dist=(rankdata(det)-rankdata(det)[i])**2+(rankdata(ab)-rankdata(ab)[i])**2
    bg=np.argsort(np.where(genes.isin(markers),np.inf,dist))[:50]
    row['matched_win']=np.mean(r[bg]>r[i])
   rows.append(row)
 pd.DataFrame(rows).to_csv('tissue_markers.csv',index=False)
pd.DataFrame(regions).to_csv('regions.csv',index=False)
