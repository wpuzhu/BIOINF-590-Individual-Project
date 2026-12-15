"""Run pinned official Castl core functions on completed matched method outputs.

Core is loaded directly to avoid unrelated plotting/scanpy/R enrichment imports.
This runs rank_agg and pval_agg, not the artificial-negative Stabl or QS modes.
"""
import argparse,hashlib,importlib.util,json,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from run_svg_optimization import evaluate
from stbench.methods import bh
from statsmodels.stats.multitest import multipletests

COMMIT='32310aea350be40da4752cd6aeca3365228c70be'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path);ap.add_argument('--source',type=Path,required=True)
    a=ap.parse_args()
    spec=importlib.util.spec_from_file_location('castl_official_core',a.source)
    core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
    manifest=json.loads((a.out.parent/'software.json').read_text())
    assert hashlib.sha256(a.source.read_bytes()).hexdigest()==manifest['Castl_core_sha256']
    rows=[]
    constituents={'raw':['SPARK-X','nnSVG','Official Hotspot'],
                  'adjusted':['SPARK-X covariate','nnSVG','Official Hotspot']}
    for case in sorted((a.out/'cases').iterdir()):
        if not case.is_dir():continue
        info=json.loads((case/'inputs.json').read_text())
        info={k:v for k,v in info.items() if k in ['seed','n_requested','depth','stress','all_null','sample']}
        for arm,methods in constituents.items():
            paths=[case/(m.replace(' ','_')+'.csv') for m in methods]
            if not all(p.exists() for p in paths):continue
            dfs=[pd.read_csv(p) for p in paths]
            genes=dfs[0].gene.to_list()
            rank=core.rank_agg(dfs,rank_col='score',ascending=False).set_index('gene').loc[genes]
            agg=core.pval_agg(dfs,pvalue_col='pvalue',alpha=.1).set_index('gene').loc[genes]
            label=dfs[0].label.to_numpy()
            # The official default BY decisions are retained. Common-BH is separate.
            name=f'Castl pval {arm}'
            output=pd.DataFrame({'gene':genes,'label':label,'score':-np.log10(np.maximum(agg.combined_p_value,1e-300)),
                                 'pvalue':agg.combined_p_value.to_numpy(),'qvalue_BY':agg.adjusted_p_value.to_numpy(),
                                 'qvalue_BH':bh(agg.combined_p_value.to_numpy()),
                                 'official_BY_call':agg.pred.to_numpy()})
            output.to_csv(case/(name.replace(' ','_')+'.csv'),index=False)
            rname=f'Castl rank {arm}'
            pd.DataFrame({'gene':genes,'label':label,'score':rank.score.to_numpy()}).to_csv(case/(rname.replace(' ','_')+'.csv'),index=False)
            if 'sample' not in info:
                rr,cc=evaluate(label,{rname:rank.score.to_numpy(),name:output.score.to_numpy()},
                               {name:output.pvalue.to_numpy()},info)
                row=cc[0];selected=output.official_BY_call.to_numpy().astype(bool);truth=label!='null'
                row['official_BY_calls']=int(selected.sum())
                row['official_BY_FDP']=float((selected&~truth).sum()/max(selected.sum(),1))
                row['official_BY_recall']=float((selected&truth).sum()/truth.sum()) if truth.any() else np.nan
                rows.append(row)
                # Separate scale audit: same upstream tangent and inverse transform,
                # with average rather than sum. This is not labeled official Castl.
                matrix=np.stack([d.pvalue.to_numpy() for d in dfs])
                adjusted_p=.5-np.arctan(np.tan(np.pi*(.5-matrix)).mean(0))/np.pi
                audit_name=f'Cauchy mean {arm}'
                audit_score=-np.log10(np.maximum(adjusted_p,1e-300))
                audit_q=multipletests(adjusted_p,method='fdr_by')[1]
                pd.DataFrame({'gene':genes,'label':label,'score':audit_score,'pvalue':adjusted_p,
                              'qvalue_BH':bh(adjusted_p),'qvalue_BY':audit_q}).to_csv(case/(audit_name.replace(' ','_')+'.csv'),index=False)
                ar,ac=evaluate(label,{audit_name:audit_score},{audit_name:adjusted_p},info)
                selected=audit_q<=.1
                ac[0]['official_BY_calls']=int(selected.sum())
                ac[0]['official_BY_FDP']=float((selected&~truth).sum()/max(selected.sum(),1))
                ac[0]['official_BY_recall']=float((selected&truth).sum()/truth.sum()) if truth.any() else np.nan
                rows.extend(ac);rr.extend(ar)
                pd.DataFrame(rr).to_csv(case/f'castl_{arm}_ranking.csv',index=False)
    pd.DataFrame(rows).to_csv(a.out/'castl_calibration.csv',index=False)
    print('Castl case-arms evaluated',len(rows))
if __name__=='__main__':main()
