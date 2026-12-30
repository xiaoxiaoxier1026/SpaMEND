import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix
import spamend as sm


def data(tag):
    x=ad.AnnData(csr_matrix(np.random.default_rng(8).poisson(2,(40,48))))
    x.var_names=[str(i) for i in range(24)]+[tag+str(i) for i in range(24)]
    x.obsm["spatial"]=np.indices((5,8)).reshape(2,-1).T
    x.obs["field"]=np.arange(40)%2
    x.obsm["z"]=np.arange(80).reshape(40,2)
    return x


def test_overlap():
    assert sm.inspect_pair(data("a"),data("b"))["private"]==[24,24]


def test_no_cross_field_edges():
    i,j=sm.field_graph(data("a"),"field").nonzero()
    assert (i%2==j%2).all()


def test_pca_balance():
    x,y=data("a"),data("b")
    z=np.vstack(sm.joint_pca(x,y,[x.obsm["z"],y.obsm["z"]]))
    assert z.shape==(80,22)
    for block in (z[:,:2],z[:,2:]):
        np.testing.assert_allclose((block**2).sum(1).mean(),.5)


def test_labels(tmp_path):
    x,y=data("a"),data("b")
    x.obs["type"]=["A"]*20+["B"]*19+[None]
    sm.map_labels(x,y,"type",use_rep="z",k=3)
    assert y.obs.spamend_label.iloc[-1]=="B"
    assert y.obs.spamend_label_vote.between(0,1).all()
    with pytest.raises(ValueError):
        sm.map_labels(x,y,"type",use_rep="z")
    y.write_h5ad(tmp_path/"q.h5ad")
    assert len(ad.read_h5ad(tmp_path/"q.h5ad"))==40


def test_invalid_panels():
    with pytest.raises(ValueError):
        sm.integrate(data("a"),data("a"))
