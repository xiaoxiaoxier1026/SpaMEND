import numpy as np,torch
from torch.nn import functional as F
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits
from . import core
class SpaMENDNetwork(core.PrivateNeighborhoodDual):
    def forward(self,*args,**kwargs):
        output=super().forward(*args,**kwargs)
        a,b=[F.normalize(output[0][i],dim=1) for i in (0,1)]
        self.alignment=((a[self.left]-b[self.right]).square().sum(1)*self.conf).sum()
        return output

def matches(inputs,xy,groups=None):
    x=[a.X.astype('float64') for a in inputs]
    valid=[np.flatnonzero(np.linalg.norm(t,axis=1)>0) for t in x]
    def knn(i):
        j=1-i
        return NearestNeighbors(n_neighbors=10,metric='cosine',algorithm='brute').fit(x[j][valid[j]]).kneighbors(x[i][valid[i]])
    (da,ia),(db,ib)=knn(0),knn(1)
    rev={(int(k),j):r+1 for j,row in enumerate(ib) for r,k in enumerate(row)}
    edges=[(valid[0][i],valid[1][j],(1-da[i,r])**2/np.sqrt((r+1)*rev[i,j])) for i,row in enumerate(ia) for r,j in enumerate(row) if (i,j) in rev and da[i,r]<1]
    if not edges: raise ValueError("No positive reciprocal anchors")
    a,b,w=np.array(edges).T;a=a.astype(int);b=b.astype(int);w=w/w.sum()
    vec=[]
    for i,t in enumerate(x):
        t=(t-t.mean(0))/np.maximum(t.std(0),1e-8)
        y=np.zeros_like(t)
        g=np.zeros(len(t)) if groups is None else groups[i]
        for u in np.unique(g):
            ix=np.flatnonzero(g==u)
            if len(ix)>1:
                nn=NearestNeighbors(n_neighbors=min(6,len(ix)-1)).fit(xy[i][ix]).kneighbors(return_distance=False)
                y[ix]=t[ix[nn]].mean(1)
        vec.append(y/np.maximum(np.linalg.norm(y,axis=1,keepdims=True),1e-10))
    sim=np.einsum('ij,ij->i',vec[0][a],vec[1][b])
    v=w*np.exp(sim/.25)
    return a,b,w.astype('f'),v/v.sum()
