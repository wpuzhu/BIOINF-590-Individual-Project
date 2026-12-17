from comparison import *
for p in sorted(Path('inputs').glob('sim*/a.npz')):
    a=np.load(p)
    y=pd.read_csv(p.with_name('resampled.csv'),index_col=0).values.T
    assert y.shape==a['y'].shape
    score(y,a['z'],y.sum(1)).to_csv(p.with_name('repeat.csv'),index=False)
