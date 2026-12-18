"""Examine common settings; no new tuning on external outcomes."""
import pandas as pd
from pathlib import Path
root=Path(__file__).resolve().parent
for file in ['all','transfer']:
    x=pd.read_csv(root/(file+'.csv'))
    a=x.query("depth==1 and exposure!='constant' and budget in ['20','20%','5%','48']")
    t=a.pivot(index=['rule','baseline','size','specialist'],columns='source',values='net')
    if file=='all':
        print('Both external positive and better than every same-baseline single specialist')
        good=a.query("source in ['scDesign3','SRTsim'] and net>0 and vs_best_single>0")
        print(good.groupby(['rule','baseline','specialist']).size().eq(2).sum())
        print('positive on measured cortex and both external designs:')
        print(t[(t[['scDesign3','SRTsim','DLPFC']]>0).all(axis=1)].head(12))
    else:
        print(t.loc['full'].to_string())
        print('NB-selected positive in both external:')
        print(t[(t[['scDesign3','SRTsim']]>0).all(axis=1)].to_string())
    t.reset_index().to_csv(root/(file+'_primary.csv'),index=False)
