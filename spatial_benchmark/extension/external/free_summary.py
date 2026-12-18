"""Aggregate across sections within each draw before averaging. Run from extension/."""
from pathlib import Path
import pandas as pd
import numpy as np
import sys, zipfile
root=Path(__file__).resolve().parent
def read(mode):
    x=pd.read_csv(root/(mode+'_free.csv'))
    assert len(x)==8*18*dict(cortex=264,panels=24,scDesign3=48)[mode]
    fields=['section','K','baseline','specialist']
    if mode=='panels':
        ref=pd.read_csv('sections.csv',keep_default_na=False)
        ref=ref[ref.group!='cortex'].rename(columns=dict(k='K',baseline='baseline_hits',base='baseline',gains='gained',losses='lost'))
        ref['section']=np.where(ref.group=='simulation',ref.section,'tissue_'+ref.section)
        ref=ref[ref.baseline.isin(x.baseline)&ref.specialist.isin(x.specialist)]
        x['source']=np.select([x.section.str.startswith('sim'),x.section.str.match('tissue_[0-9]')],['NB','Bulb'],'Breast')
    else:
        with zipfile.ZipFile(root/'runs.zip') as z:
            ref=pd.read_csv(z.open(mode+'.csv')).query("rule=='reserve'")
        fields+=['draw','depth','exposure']
        x['source']=np.where(x.draw>0,'SRTsim','DLPFC') if mode=='cortex' else mode
    a=x[x.fraction==.125].set_index(fields).sort_index()
    b=ref.set_index(fields).sort_index()
    assert a.index.equals(b.index)
    for new,old in [('baseline_hits','baseline_hits'),('restricted_gain','gained'),('restricted_loss','lost')]:
        assert a[new].equals(b[old]), (mode,new,(a[new]!=b[old]).sum())
    print(mode,len(a),'matched')
    x['budget']=np.where(x.source.isin(['DLPFC','SRTsim','NB']),x.K.astype(str), (100*x.K/x.genes).round().astype(int).astype(str)+'%')
    assert (x.net==x.gained-x.lost).all() and (x.change==x.lower_hits-x.displaced_vs_restricted).all()
    assert (x.change==x.net-x.restricted_net).all()
    return x
if __name__=='__main__':
    x=pd.concat([read(m) for m in sys.argv[1:]],ignore_index=True)
    groups=['source','exposure','depth','budget','fraction','baseline','specialist']
    cols=list(x.columns[x.columns.get_loc('slots'):x.columns.get_loc('source')])
    table=x.groupby(groups+['draw'])[cols].sum().groupby(groups).mean().round(3).reset_index()
    table[table.fraction==.125].to_csv(root/'unrestricted.csv',index=False)
    table.to_csv(root/'grid_free.csv',index=False)
    print(table.query("fraction==.125 and depth==1").groupby(groups[:4])[['lower_entries','lower_hits','change']].sum())
    with zipfile.ZipFile(root/'reserve_grid.zip','w',zipfile.ZIP_DEFLATED) as z:
        z.write(root/'grid_free.csv','grid_free.csv')
        for m in sys.argv[1:]:
            f=m+'_free.csv'
            z.write(root/f,f)
