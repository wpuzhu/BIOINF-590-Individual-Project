from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
d=pd.read_csv(root/'cortex.csv')
s=pd.read_csv(root/'scDesign3.csv')
assert len(d)==6*11*2*2*45 and len(s)==4*2*2*3*45
for x in [d,s]:
    assert (x.hits-x.baseline_hits==x.net).all() and (x.gained-x.lost==x.net).all()
    assert not x.constant_genes.any()
d['source']=d.draw.eq(0).map({True:'Measured',False:'SRTsim'})
s['source']='scDesign3'
s['K']=(100*s.K/s.genes).astype(int).astype(str)+'%'
keys=['source','depth','exposure','K','baseline','specialist','rule']
values=['baseline_hits','hits','replaced','gained','lost','net']
x=pd.concat([d,s])
total=x.groupby(keys+['draw'])[values].sum().reset_index()
table=total.groupby(keys)[values].mean()
table.to_csv(root/'totals.csv',float_format='%.2f')
print(table.query("exposure=='library' and rule=='single' and baseline in ['Moran','Geary','Hotspot']").hits)
for src,k in [('SRTsim',20),('SRTsim',50),('scDesign3','20%')]:
    sub=table.reset_index().query("source==@src and K==@k and rule!='single' and exposure=='library' and depth==1")
    print(src,k,sub.pivot(index='specialist',columns=['rule','baseline'],values='net'))
