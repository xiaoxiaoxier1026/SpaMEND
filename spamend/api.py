from pathlib import Path
import tempfile, hashlib, urllib.request
import anndata as ad
import numpy as np
import torch
from scipy.spatial.distance import cdist
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.neighbors import NearestNeighbors, KNeighborsClassifier
from threadpoolctl import threadpool_limits
from .model import matches, SpaMENDNetwork, core

REV='1d7e7a6954106349772e13d8451661b900ff5a5f'
HASH={'model.py':'3157ea1558e935f3e4133079f63c2c99ad449f1e73795795bddc3b277ed03a9d',
      'networks.py':'85de5b0b7dd92500cf97e8a0aef25c9603624a9525ab643269fb64ac0542242f'}
CACHE=Path.home()/'.cache'/'spamend'/REV

def prepare_backend(directory=CACHE):
    """Explicitly download the two pinned INSPIRE files."""
    p=Path(directory)
    p.mkdir(exist_ok=True,parents=True)
    for f,h in HASH.items():
        url=f'https://raw.githubusercontent.com/jiazhao97/INSPIRE/{REV}/INSPIRE/{f}'
        with urllib.request.urlopen(url,timeout=45) as r:
            b=r.read()
        if hashlib.sha256(b).hexdigest()!=h: raise ValueError('Unexpected upstream file: '+f)
        (p/f).write_bytes(b)
    return p

def _backend(src,tmp):
    out=Path(tmp)/'INSPIRE'
    out.mkdir()
    for f,h in HASH.items():
        b=(Path(src)/f).read_bytes()
        if hashlib.sha256(b).hexdigest()!=h: raise ValueError('Check INSPIRE revision: '+f)
        if f=='model.py':
            b=b.replace(b'            loss_total.backward()',b'            loss_total = loss_total + 5.0*self.net.private_loss + 2.5*self.net.alignment\n            loss_total.backward()',1)
            if hashlib.sha256(b).hexdigest()!='293f88924a3ac023bf1b6e72a536a11a4bb3164418dfe58a4a783104e63a71e3':
                raise RuntimeError('Loss patch mismatch')
            b=b.replace(b'from INSPIRE.networks import *',b'from _spamend_backend.networks import *')
        (out/f).write_bytes(b)
    return core.official_modules(tmp)

def _counts(a,names):
    x=a[:,names].X
    x=np.asarray(x.toarray() if hasattr(x,'toarray') else x,dtype=np.float32)
    if not np.isfinite(x).all() or x.min()<0: raise ValueError('Expected finite nonnegative counts')
    t=x.astype(float)
    return x,np.log1p(1000*t/np.maximum(t.sum(1,keepdims=True),1e-30)).astype('f')

def _prepare(pair, imaging=False):
    if any(not a.var_names.is_unique or a.n_obs<20 for a in pair):
        raise ValueError('Use unique genes and at least 20 spots per section')
    genes=pair[0].var_names.intersection(pair[1].var_names,sort=False)
    if len(genes)<1: raise ValueError('No shared genes')
    inputs,panels,xy=[],[],[]
    for i,a in enumerate(pair):
        private=a.var_names.difference(genes,sort=False)
        if len(private)<17: raise ValueError('Need >=17 private genes per section')
        x,s=_counts(a,genes)
        if (x.sum(1)>0).sum()<10: raise ValueError('Insufficient nonzero shared profiles')
        _,private_values=_counts(a,private)
        if imaging:
            # Match the native precision of the imaging benchmark.
            s=np.log1p(1000*x/np.maximum(x.sum(1,keepdims=True),1)).astype('f')
            raw=a[:,private].X
            raw=raw.toarray() if hasattr(raw,'toarray') else np.asarray(raw)
            if raw.dtype.kind in 'iu':
                raw=raw.astype('int64')
            private_values=np.log1p(1000*raw/np.maximum(raw.sum(1,keepdims=True),1)).astype('f')
        panels.append(np.column_stack([s,private_values]))
        pos=np.asarray(a.obsm['spatial'],float)
        if pos.shape!=(len(a),2) or not np.isfinite(pos).all(): raise ValueError('Expected finite n by 2 coordinates')
        xy.append(pos)
        t=ad.AnnData(s)
        t.var_names=genes
        t.obs_names=a.obs_names
        t.obs['slice']=i
        t.obs['library_size']=x.sum(1)
        t.obsm['count']=x
        if 'graph' in a.obsm:
            graph=np.asarray(a.obsm['graph'],dtype='f')
        else:
            d=cdist(pos,pos)
            if not d.any(): raise ValueError('Identical coordinates')
            graph=(d<1.1*d[d>0].min()).astype('f')
        if graph.shape!=(len(a),len(a)) or not np.isfinite(graph).all() or not graph.diagonal().all() or graph.sum(1).mean()<=2:
            raise ValueError('Provide a dense spatial graph with self loops in obsm["graph"] for irregular coordinates')
        t.obsm['graph']=graph
        t.obsm['graph_cos']=cosine_similarity(s).astype('f')
        inputs.append(t)
    return inputs,panels,xy

def fit(left,right,*,steps=1000,seed=17,backend=CACHE,field_key=None):
    """Fit one pair. Return raw and smoothed embeddings and anchor arrays."""
    if steps<1: raise ValueError('steps must be positive')
    with tempfile.TemporaryDirectory() as tmp, threadpool_limits(limits=2):
        inputs,panels,xy=_prepare([left,right],imaging=field_key is not None)
        groups=None if field_key is None else [t.obs[field_key].to_numpy() for t in (left,right)]
        a,b,_,v=matches(inputs,xy,groups)
        networks,official=_backend(backend,tmp)
        model=core.build_model(official,networks,inputs,panels,'measured_dual',steps,seed)
        model.net.__class__=SpaMENDNetwork
        for k,t,d in [('left',a,torch.long),('right',b,torch.long),('conf',v,torch.float32)]:
            model.net.register_buffer(k,torch.as_tensor(t,device=model.device,dtype=d))
        torch.backends.cudnn.benchmark=False
        torch.backends.cuda.matmul.allow_tf32=False
        torch.backends.cudnn.allow_tf32=False
        model.train()
        result=core.results(model)
        for i,pos in enumerate(xy):
            nn=NearestNeighbors(n_neighbors=6).fit(pos).kneighbors(return_distance=False)
            z=result['z'+str(i)]
            if groups is None:
                local=z[nn].mean(1)
            else:
                from scipy.sparse import csr_matrix
                g=inputs[i].obsm['graph']
                local=csr_matrix(g/g.sum(1,keepdims=True))@z
            result['smooth'+str(i)]=.8*z+.2*local
        result.update(left=a,right=b,weight=v)
        return result

def transfer(reference,query,labels,k=15):
    """Majority vote from reference labels. Exclude missing labels before calling."""
    return KNeighborsClassifier(n_neighbors=k).fit(reference,labels).predict(query)
