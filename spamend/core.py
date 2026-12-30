"""Unsupervised private-gene neighborhood preservation in final spatial embedding."""
from pathlib import Path
import importlib.util
import numpy as np
import torch
from torch.nn import functional as F
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from . import base
official_modules=base.official_modules
results=base.results

class PrivateNeighborhoodDual(base.DualEncoder):
    def forward(self,graphs,features,slice_labels):
        output=super().forward(graphs,features,slice_labels)
        zs=output[0]
        losses=[]
        for i in range(len(features)):
            z=F.normalize(zs[i],dim=1)
            anchor=getattr(self,'private_anchor_'+str(i))
            pos=getattr(self,'private_pos_'+str(i))
            neg=getattr(self,'private_neg_'+str(i))
            positive=(z[anchor]*z[pos]).sum(1)
            negative=(z[anchor]*z[neg]).sum(1)
            losses.append(F.softplus((negative-positive)/0.2).mean())
        self.private_loss=torch.stack(losses).mean()
        return output

def build_model(official,networks,inputs,panels,mode,steps,seed):
    model=base.build_model(official,networks,inputs,panels,mode,steps,seed)
    if mode=='original':return model
    assert mode=='measured_dual'
    model.net.__class__=PrivateNeighborhoodDual
    common=inputs[0].n_vars
    for i,panel in enumerate(panels):
        private=np.asarray(panel[:,common:],dtype=np.float32)
        assert private.shape[0]==inputs[i].n_obs and private.shape[1]>16
        factors=PCA(n_components=16,svd_solver='randomized',random_state=seed).fit_transform(private)
        nearby=NearestNeighbors(n_neighbors=11).fit(factors).kneighbors(factors,return_distance=False)[:,1:]
        rng=np.random.default_rng(seed+7100+i)
        n=len(private);anchor=rng.integers(n,size=min(4096,4*n))
        pos=nearby[anchor,rng.integers(nearby.shape[1],size=len(anchor))]
        neg=rng.integers(n,size=len(anchor))
        neg=np.where((neg==anchor)|(neg==pos),(neg+17)%n,neg)
        for name,values in [('anchor',anchor),('pos',pos),('neg',neg)]:
            model.net.register_buffer('private_'+name+'_'+str(i),
                                      torch.as_tensor(values,dtype=torch.long,device=model.device))
    return model
