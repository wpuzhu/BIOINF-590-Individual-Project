"""Real-data ranking agreement and pre-existing marker recovery; no real-data FDR claim."""
import argparse,json,itertools,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[2]
ap=argparse.ArgumentParser();ap.add_argument('out',type=Path);a=ap.parse_args();out=a.out
panel=json.loads((out/'gene_panel.json').read_text())
reference=json.loads((ROOT/'spatial_benchmark/configs/dlpfc_marker_reference_expanded.json').read_text())['expanded_external_exploratory']['genes']
tables={};markers=[];calls=[];ties=[]
tie_key=np.array([int(hashlib.sha256(g.encode()).hexdigest()[:16],16) for g in panel],dtype=np.uint64)
def order_scores(score):return np.lexsort((tie_key,-np.asarray(score)))
for case in sorted((out/'cases').glob('dlpfc_*')):
    sample=case.name.split('_')[1]; tables[sample]={}
    prior=pd.read_csv(ROOT/f'spatial_benchmark/results/refit_donor_audit/ranks_{sample}.csv').set_index('gene')
    for method,col in [('Previous residual Moran','refit_moran'),('Previous log Moran','log_moran')]:
        # Full-section historical ranks are not matched to a 500-spot subset.
        # Keep them in the report's historical table, not this matched panel.
        if len(panel)==5913 and set(panel)<=set(prior.index):tables[sample][method]=prior.loc[panel,col].to_numpy()
    for path in case.glob('*.csv'):
        if path.name in ['ranking.csv','calibration.csv']:continue
        frame=pd.read_csv(path)
        if 'score' not in frame:continue
        name=path.stem.replace('_',' ')
        assert len(frame)==len(panel)
        tables[sample][name]=frame.score.to_numpy()
        if 'qvalue_BH' in frame:
            calls.append(dict(sample=sample,method=name,bh_calls=int((frame.qvalue_BH<=.1).sum()),genes=len(panel)))
    for method,score in tables[sample].items():
        order=order_scores(score)
        ranks=pd.Series(np.empty(len(panel)),index=panel)
        ranks.iloc[order]=np.arange(1,len(panel)+1)
        marker_mask=np.array([g in reference for g in panel])
        for k in [20,50,100]:
            cutoff=score[order[k-1]];above=score>cutoff;tied=score==cutoff
            available=k-int(above.sum());a0=int((marker_mask&above).sum());b0=int((marker_mask&tied).sum())
            ties.append(dict(sample=sample,method=method,k=k,tie_size=int(tied.sum()),
                             marker_hits_min=a0+max(0,available-int(tied.sum())+b0),
                             marker_hits_max=a0+min(available,b0),
                             score_unique=len(np.unique(score))))
        for gene in reference:
            if gene in ranks:
                markers.append(dict(sample=sample,method=method,gene=gene,rank=ranks[gene],top20=ranks[gene]<=20,top50=ranks[gene]<=50,top100=ranks[gene]<=100))
rows=[]
donors={'151507':1,'151508':1,'151669':2,'151670':2,'151673':3,'151674':3}
for left,right in itertools.combinations(tables,2):
    for method in set(tables[left])&set(tables[right]):
        x,y=tables[left][method],tables[right][method]
        for k in [20,50,100]:
            # Stable tie-breaking uses the fixed gene-panel order in all sections.
            i=set(order_scores(x)[:k]);j=set(order_scores(y)[:k])
            rows.append(dict(left=left,right=right,method=method,same_donor=donors[left]==donors[right],k=k,overlap=len(i&j),spearman=spearmanr(x,y).statistic))
pd.DataFrame(rows).to_csv(out/'cross_section_agreement.csv',index=False)
pd.DataFrame(markers).to_csv(out/'marker_ranks.csv',index=False)
pd.DataFrame(calls).to_csv(out/'discovery_counts.csv',index=False)
pd.DataFrame(ties).to_csv(out/'cutoff_ties.csv',index=False)
if rows:pd.DataFrame(rows).groupby(['method','same_donor','k']).mean(numeric_only=True).to_csv(out/'agreement_summary.csv')
if markers:pd.DataFrame(markers).groupby('method')[['top20','top50','top100']].sum().to_csv(out/'marker_summary.csv')
print('Panel',len(panel),'sections',len(tables))
