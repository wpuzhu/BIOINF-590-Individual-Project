import pandas as pd
d=pd.read_csv('replicates.csv')
assert not d.duplicated(['experiment','setting','method','seed']).any()
assert d.groupby(['experiment','setting','method']).size().eq(12).all()
assert d.query("experiment=='A'").eval('FDP == (calls>0)').all()
for a,b in [('rank','local'),('weighted','rank'),('compatible','mixed'),('rank','naive')]:
 p=d[d.experiment=='D'].pivot(index='seed',columns='method',values='AP')
 v=p[a]-p[b];print(a,b,round(v.mean(),4),sum(v>0),sum(v<0))
print(d.query("experiment=='C' and method=='local'").groupby('setting')[['FDP','recall']].mean().round(3))
