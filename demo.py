import os, numpy as np, anndata as ad
from spamend import fit,transfer
rng=np.random.default_rng(24)
xy=np.indices((10,10)).reshape(2,-1).T
labels=(xy[:,0]>=5).astype(int)
def section(tag):
    x=rng.poisson(2,(100,48))
    x[labels==1,:8]+=4
    a=ad.AnnData(x.astype('f'))
    a.obsm['spatial']=xy
    a.var_names=[f'g{i}' for i in range(16)]+[f'{tag}{i}' for i in range(32)]
    return a
kw={'backend':os.environ['INSPIRE_DIR']} if 'INSPIRE_DIR' in os.environ else {}
r=fit(section('a'),section('b'),steps=3,**kw)
y=transfer(r['smooth0'],r['smooth1'],labels)
assert y.shape==(100,) and np.isclose(r['weight'].sum(),1)
assert r['z0'].shape[0]==100 and np.isfinite(r['z1']).all()
print('PASS',r['z0'].shape,len(r['weight']),len(y))
