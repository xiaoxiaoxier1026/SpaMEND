"""Sparse, image-independent import of standard Visium Space Ranger outputs."""
import gzip
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

_POS = ["barcode", "in_tissue", "array_row", "array_col",
        "pxl_row_in_fullres", "pxl_col_in_fullres"]


def _file(folder, name):
    for path in (folder / name, folder / (name + ".gz")):
        if path.is_file():
            return path
    raise FileNotFoundError(f"Expected {folder / name} or its .gz version")


def _counts(root):
    h5 = root / "filtered_feature_bc_matrix.h5"
    mex = root / "filtered_feature_bc_matrix"
    if h5.is_file():
        with h5py.File(h5, "r") as f:
            m = f["matrix"]
            x = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                                  shape=tuple(m["shape"][:]))
            barcodes = m["barcodes"].asstr()[:]
            feat = m["features"]
            ids, names = feat["id"].asstr()[:], feat["name"].asstr()[:]
            types = feat["feature_type"].asstr()[:] if "feature_type" in feat else None
    elif mex.is_dir():
        path = _file(mex, "matrix.mtx")
        with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as handle:
            x = mmread(handle)
        if not sparse.issparse(x):
            raise ValueError("Expected a sparse Matrix Market coordinate file")
        frame = pd.read_csv(_file(mex, "features.tsv"), sep="\t", header=None,
                            dtype=str, keep_default_na=False)
        ids, names = frame[0].to_numpy(), frame[1].to_numpy()
        types = frame[2].to_numpy() if 2 in frame else None
        barcodes = pd.read_csv(_file(mex, "barcodes.tsv"), sep="\t", header=None,
                               dtype=str, keep_default_na=False)[0].to_numpy()
    else:
        raise FileNotFoundError(f"Missing filtered_feature_bc_matrix.h5 or "
                                f"filtered_feature_bc_matrix/ under {root}")
    if x.shape != (len(ids), len(barcodes)):
        raise ValueError("Count dimensions disagree with features or barcodes")
    if not pd.Index(barcodes).is_unique or any(b == "" for b in barcodes):
        raise ValueError("Matrix barcodes must be unique and nonempty")
    if not np.isfinite(x.data).all() or (x.data < 0).any() or (x.data % 1 != 0).any():
        raise ValueError("Expected finite nonnegative integer counts")
    mask = types == "Gene Expression" if types is not None else np.ones(len(ids), bool)
    if not mask.any():
        raise ValueError("No Gene Expression features")
    var = pd.DataFrame(dict(gene_id=ids[mask], gene_symbol=names[mask]))
    return x.T.tocsr()[:, mask], pd.Index(barcodes, dtype=str), var


def _positions(root, barcodes):
    folder = root / "spatial" if (root / "spatial").is_dir() else root
    try:
        pos = pd.read_csv(_file(folder, "tissue_positions.csv"), dtype=str)
    except FileNotFoundError:
        pos = pd.read_csv(_file(folder, "tissue_positions_list.csv"), header=None,
                          names=_POS, dtype=str)
    if not set(_POS).issubset(pos) or pos.barcode.isna().any() or not pos.barcode.is_unique:
        raise ValueError("Check position columns and duplicate or missing barcodes")
    pos = pos.set_index("barcode")
    missing = barcodes.difference(pos.index)
    if len(missing):
        raise ValueError(f"Missing positions for {len(missing)} matrix barcodes")
    pos = pos.loc[barcodes, _POS[1:]].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(pos.to_numpy()).all() or not pos.in_tissue.isin([0, 1]).all():
        raise ValueError("Check numeric coordinates and in_tissue values")
    return pos


def read_visium(path, *, var_names="gene_ids", tissue_only=True):
    """Load a sample or outs/ directory. Return raw counts and (x, y) full-res pixels.

    Use stable gene IDs for matching by default. To match by symbol, request
    var_names="gene_symbols" only if symbols are unambiguous in both assays.
    No histology files, scale factors or annotation tables are needed.
    """
    root = Path(path).expanduser()
    if not root.is_dir():
        raise NotADirectoryError(root)
    if (root / "outs").is_dir():
        root = root / "outs"
    x, barcodes, var = _counts(root)
    pos = _positions(root, barcodes)
    if var_names not in ("gene_ids", "gene_symbols"):
        raise ValueError("Choose gene_ids or gene_symbols")
    index = var["gene_id" if var_names == "gene_ids" else "gene_symbol"]
    if not index.is_unique or index.eq("").any():
        raise ValueError("Duplicate or empty gene identifiers. Check features or use gene_ids")
    var.index = pd.Index(index.to_numpy(), dtype=str)
    if tissue_only:
        keep = pos.in_tissue.to_numpy() == 1
        x, pos = x[keep], pos.loc[keep].copy()
    if not len(pos):
        raise ValueError("No spots retained. Check the in_tissue column")
    a = ad.AnnData(X=x, obs=pos, var=var)
    a.obsm["spatial"] = pos[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(float)
    return a


def read_section(path, **kwargs):
    """Read a Visium directory or an existing .h5ad without altering the latter."""
    path = Path(path).expanduser()
    if path.is_dir():
        return read_visium(path, **kwargs)
    if path.suffix.lower() == ".h5ad" and not kwargs:
        return ad.read_h5ad(path)
    raise ValueError("Supply a Visium directory or a .h5ad file without Visium options")


def add_annotations(adata, table, *, barcode="barcode"):
    """Add columns from a CSV, TSV or DataFrame by exact barcode, in place.

    A subset of the spots can be annotated. Unmatched observations remain missing.
    Unknown or repeated table barcodes and existing column names are rejected.
    """
    if isinstance(table, pd.DataFrame):
        frame = table.copy()
    else:
        sep = "\t" if ".tsv" in Path(table).suffixes else ","
        frame = pd.read_csv(table, sep=sep, dtype={barcode: str}, keep_default_na=False,
                            na_values=[""])
    if barcode not in frame or frame[barcode].isna().any() or frame.shape[1] < 2:
        raise ValueError("Include a barcode column and at least one annotation")
    frame = frame.set_index(barcode)
    frame.index = frame.index.astype(str)
    if not frame.index.is_unique or not adata.obs_names.is_unique or frame.empty:
        raise ValueError("Use a nonempty table with unique barcodes")
    if not frame.index.isin(adata.obs_names).all():
        raise ValueError("Unknown annotation barcodes. Check section, filtering and suffixes")
    if not frame.columns.is_unique or len(frame.columns.intersection(adata.obs.columns)):
        raise ValueError("Choose unused annotation column names")
    adata.obs = adata.obs.join(frame, how="left")


def make_panels(reference, query, *, size=500, shared=50, seed=101, pool_size=4000,
                holdout=200, filter_spots=True):
    """Draw two partially overlapping panels from full counts for a controlled example.

    Rank common genes using only reference expression. The default screen matches
    the study's 20-gene QC draw. Return two new objects and the held-out gene IDs.
    Native, partially overlapping assays should bypass this step.
    """
    dims = (size, shared, pool_size, holdout)
    if any(isinstance(i, bool) or not isinstance(i, (int, np.integer)) for i in dims):
        raise ValueError("Panel dimensions must be integers")
    if shared < 1 or size - shared < 17 or holdout < 0 or pool_size < 2*size - shared:
        raise ValueError("Need shared genes, >=17 private genes per panel and a sufficient pool")
    if not reference.var_names.is_unique or not query.var_names.is_unique:
        raise ValueError("Use unique feature names")
    genes = reference.var_names.intersection(query.var_names, sort=False)
    genes = genes[~genes.str.upper().str.startswith("MT-")]
    if len(genes) < pool_size + holdout:
        raise ValueError("Too few common genes for this pool. Use native panels directly")
    x = sparse.csr_matrix(reference[:, genes].X, dtype=np.float64)
    if not np.isfinite(x.data).all() or (x.data < 0).any():
        raise ValueError("Expected nonnegative counts")
    total = np.asarray(x.sum(1)).ravel()
    norm = x.multiply((1e4 / np.maximum(total, 1))[:, None]).tocsr()
    norm.data = np.log1p(norm.data)
    variance = np.asarray(norm.multiply(norm).mean(0)).ravel() - np.asarray(norm.mean(0)).ravel()**2
    eligible = np.flatnonzero(np.asarray((x > 0).mean(0)).ravel() >= 0.05)
    ranked = eligible[np.argsort(-variance[eligible], kind="stable")]
    if len(ranked) < pool_size + holdout:
        raise ValueError(f"Only {len(ranked)} eligible genes. Reduce pool_size or holdout")
    pool = ranked[:pool_size]
    held = genes[ranked[pool_size:pool_size + holdout]].tolist()
    draw = np.random.default_rng(seed).permutation(pool)
    panels = (draw[:size], np.r_[draw[:shared], draw[size:2*size-shared]])
    qc = genes[np.random.default_rng(17).permutation(pool)[:20]]
    result = []
    for a, indices in zip((reference, query), panels):
        keep = np.ones(len(a), bool)
        if filter_spots:
            keep = np.asarray(a[:, qc].X.sum(1)).ravel() > 0
        if not keep.any():
            raise ValueError("The fixed QC draw retained no spots")
        out = a[keep, genes[indices]].copy()
        # Do not carry full expression or a graph over removed spots into the fit.
        out.raw = None
        if "graph" in out.obsm:
            del out.obsm["graph"]
        out.uns["panel_draw"] = dict(seed=seed, size=size, shared=shared,
                                     pool_size=pool_size, filter_spots=filter_spots)
        result.append(out)
    return result[0], result[1], held
