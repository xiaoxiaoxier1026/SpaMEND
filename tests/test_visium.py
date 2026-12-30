import gzip

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.io import mmwrite

import spamend as sm


def fixture(root, *, h5=True, legacy=False, compressed=False):
    counts = sparse.csc_matrix([[2, 4, 8], [3, 5, 9], [1, 0, 1]])
    barcodes = ["C-1", "A-1", "B-1"]
    fields = [["g1", "x", "Gene Expression"], ["g2", "y", "Gene Expression"],
              ["id", "z", "Antibody Capture"]]
    folder = root if legacy else root / "outs" / "spatial"
    folder.mkdir(parents=True, exist_ok=True)
    names = "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
    data = "A-1,1,2,3,12,31\nB-1,0,4,5,14,51\nC-1,1,8,9,18,91\n"
    if legacy:
        (folder / "tissue_positions_list.csv").write_text(data)
    else:
        (folder / "tissue_positions.csv").write_text(names + data)
    matrix = (root if legacy else root / "outs") / "filtered_feature_bc_matrix"
    if h5:
        with h5py.File(matrix.with_suffix(".h5"), "w") as f:
            m = f.create_group("matrix")
            for key in ("data", "indices", "indptr", "shape"):
                m[key] = getattr(counts, key)
            m["barcodes"] = np.array(barcodes, dtype="S")
            for key, values in zip(("id", "name", "feature_type"), zip(*fields)):
                m["features/" + key] = np.array(values, dtype="S")
    else:
        matrix.mkdir()
        mmwrite(matrix / "matrix.mtx", counts)
        (matrix / "barcodes.tsv").write_text("\n".join(barcodes))
        (matrix / "features.tsv").write_text("\n".join("\t".join(r) for r in fields))
        if compressed:
            for path in matrix.iterdir():
                if path.suffix != ".gz":
                    path.with_name(path.name + ".gz").write_bytes(gzip.compress(path.read_bytes()))
                    path.unlink()


@pytest.mark.parametrize("h5,compressed", [(True, False), (False, True), (False, False)])
@pytest.mark.parametrize("legacy", [True, False])
def test_import(tmp_path, h5, compressed, legacy):
    fixture(tmp_path, h5=h5, legacy=legacy, compressed=compressed)
    a = sm.read_section(tmp_path)
    assert sparse.isspmatrix_csr(a.X)
    assert list(a.var_names) == ["g1", "g2"]
    assert list(a.obs_names) == ["C-1", "A-1"]
    np.testing.assert_array_equal(a.X.toarray(), [[2, 3], [4, 5]])
    np.testing.assert_array_equal(a.obsm["spatial"], [[91, 18], [31, 12]])
    full = sm.read_visium(tmp_path, var_names="gene_symbols", tissue_only=False)
    assert list(full.var_names) == ["x", "y"] and len(full) == 3
    a.write_h5ad(tmp_path / "section.h5ad")
    np.testing.assert_array_equal(sm.read_section(tmp_path / "section.h5ad").X.toarray(),
                                  a.X.toarray())


def test_annotations(tmp_path):
    fixture(tmp_path)
    a = sm.read_visium(tmp_path / "outs")
    path = tmp_path / "layers.csv"
    path.write_text("barcode,layer\nA-1,L3\n")
    sm.add_annotations(a, path)
    assert pd.isna(a.obs.layer.iloc[0]) and a.obs.layer.iloc[1] == "L3"
    for ids in (["missing"], ["C-1", "C-1"], ["A-1"]):
        with pytest.raises(ValueError):
            sm.add_annotations(a, pd.DataFrame({"barcode": ids, "layer": "L1"}))


def test_positions(tmp_path):
    fixture(tmp_path, legacy=True)
    for text in ("A-1,1,2,3,12,31\n", "A-1,1,2,3,12,31\n" * 2):
        (tmp_path / "tissue_positions_list.csv").write_text(text)
        with pytest.raises(ValueError, match="barcode"):
            sm.read_visium(tmp_path)


def test_draw():
    a = ad.AnnData(sparse.csr_matrix(np.random.default_rng(7).poisson(3, (40, 110))))
    b = a[:, ::-1].copy()
    for shared in [10, 20]:
        left, right, held = sm.make_panels(a, b, size=40, shared=shared, pool_size=90, holdout=10)
        assert len(held) == 10 and not set(held).intersection(left.var_names.union(right.var_names))
        assert sm.inspect_pair(left, right)["shared"] == shared
        assert a.n_vars == b.n_vars == 110
        if shared == 10:
            fixed = left.var_names
        else:
            assert left.var_names.equals(fixed)
    with pytest.raises(ValueError):
        sm.make_panels(a, b, size=40, shared=30, pool_size=90)
    with pytest.raises(ValueError):
        sm.make_panels(a, b)
