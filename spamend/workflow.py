"""AnnData workflows for paired spatial sections."""
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors, KNeighborsClassifier
from sklearn.preprocessing import StandardScaler
from .api import fit, CACHE


def inspect_pair(reference, query):
    """Return panel sizes and a lower bound for dense graph storage."""
    pair = (reference, query)
    if any(not x.var_names.is_unique or not x.obs_names.is_unique for x in pair):
        raise ValueError("Use unique observation IDs and gene names per section")
    genes = reference.var_names.intersection(query.var_names, sort=False)
    return dict(spots=[len(x) for x in pair], shared=len(genes),
                private=[x.n_vars-len(genes) for x in pair],
                graph_mib=round(sum(8*len(x)**2 for x in pair)/2**20, 2))


def field_graph(adata, field_key):
    """Directed six-neighbor graph within fields, including self loops."""
    if adata.obs[field_key].isna().any():
        raise ValueError("Every position needs a field ID")
    groups = adata.obs[field_key].to_numpy()
    xy = np.asarray(adata.obsm["spatial"], float)
    graph = np.eye(len(adata), dtype="f")
    for group in np.unique(groups):
        idx = np.flatnonzero(groups == group)
        if len(idx) < 2:
            continue
        d, nn = NearestNeighbors(n_neighbors=min(7,len(idx))).fit(xy[idx]).kneighbors(xy[idx])
        i, j = np.where(d <= 4*np.median(d[:, 1]))
        graph[idx[i], idx[nn[i, j]]] = 1
    return sparse.csr_matrix(graph)


def _unit(block):
    centered = block - block.mean(0)
    radius = np.sqrt(np.mean(np.sum(centered**2, axis=1)))
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("Cannot rescale a constant or non-finite representation")
    return centered/radius


def joint_pca(reference, query, embeddings, n_components=20):
    """Equal-weight model/PCA readout. Return a pair of matrices in input order."""
    genes = sorted(reference.var_names.intersection(query.var_names))
    if not 1 <= n_components <= min(len(genes), len(reference)+len(query)):
        raise ValueError("Check PCA dimensions against the shared panel")
    blocks, latent = [], []
    for i, x in enumerate((reference, query)):
        if len(embeddings[i]) != len(x):
            raise ValueError("Embedding rows must match observations")
        counts = x[:,genes].X
        counts = np.asarray(counts.toarray() if sparse.issparse(counts) else counts,float)
        logged = np.log1p(1e4*counts/np.maximum(counts.sum(1,keepdims=True),1))
        blocks.append(StandardScaler().fit_transform(logged))
        latent.append(StandardScaler().fit_transform(np.asarray(embeddings[i],float)))
    scores = PCA(n_components=n_components,random_state=17).fit_transform(np.vstack(blocks))
    merged = np.column_stack((_unit(np.vstack(latent)),_unit(scores)))/np.sqrt(2)
    return tuple(np.split(merged,[len(reference)]))


def integrate(reference, query, *, field_key=None, pca=False, steps=1000,
              seed=17, backend=CACHE, key="X_spamend", overwrite=False):
    """Write embeddings in place and return a table of cross-section anchors."""
    info = inspect_pair(reference,query)
    pair = (reference,query)
    if reference is query or not info["shared"] or min(info["private"]) < 17:
        raise ValueError("Provide two sections with shared genes and >=17 private genes each")
    if pca and info["shared"] < 20:
        raise ValueError("The joint readout needs at least 20 shared genes")
    if not overwrite and any(key in x.obsm or key in x.uns or key+"_joint" in x.obsm for x in pair):
        raise ValueError("Choose a new key or explicitly set overwrite=True")
    if field_key is not None:
        genes = sorted(reference.var_names.intersection(query.var_names))
        work = [x[:,genes+list(x.var_names.difference(genes,sort=False))].copy() for x in pair]
        for x in work:
            x.obsm["graph"] = field_graph(x,field_key).toarray()
    else:
        work = pair
    r = fit(*work,steps=steps,seed=seed,backend=backend,field_key=field_key)
    z = [r["smooth0"],r["smooth1"]]
    joint = joint_pca(*pair,z) if pca else None
    for i,x in enumerate(pair):
        x.obsm[key] = z[i]
        if pca:
            x.obsm[key+"_joint"] = joint[i]
        elif overwrite and key+"_joint" in x.obsm:
            del x.obsm[key+"_joint"]
        x.uns[key] = dict(info,seed=seed,steps=steps,field_key=field_key or "",
                          joint_pca=pca,version="0.2.0")
    return pd.DataFrame(dict(reference=reference.obs_names[r["left"]],
                             query=query.obs_names[r["right"]],weight=r["weight"]))


def map_labels(reference, query, label_key, *, use_rep="X_spamend", k=15,
               key="spamend_label", overwrite=False):
    """Write majority labels and vote fractions. Query labels are never read."""
    if not overwrite and (key in query.obs or key+"_vote" in query.obs):
        raise ValueError("Choose a new prediction key")
    labels = reference.obs[label_key]
    ok = labels.notna().to_numpy()
    if not 1 <= k <= ok.sum():
        raise ValueError("k must be between 1 and the labeled reference size")
    model = KNeighborsClassifier(k).fit(reference.obsm[use_rep][ok],labels[ok].astype(str))
    votes = model.predict_proba(query.obsm[use_rep])
    query.obs[key] = pd.Categorical(model.classes_[votes.argmax(1)])
    query.obs[key+"_vote"] = votes.max(1)


def map_values(reference, query, values, *, use_rep="X_spamend", k=15):
    """Average continuous reference measurements over k embedding neighbors.

    Pass a Series or DataFrame indexed by reference observation IDs. Missing
    rows are ineligible. All columns use the same complete reference rows.
    Return a DataFrame in query order. Neither AnnData object is modified.
    """
    if isinstance(values, pd.Series):
        values = values.to_frame(name=values.name if values.name is not None else "value")
    if not isinstance(values, pd.DataFrame) or values.shape[1] == 0:
        raise ValueError("Supply an indexed Series or a non-empty DataFrame")
    if not all(x.is_unique for x in (reference.obs_names, query.obs_names,
                                     values.index, values.columns)):
        raise ValueError("Observation IDs and value columns must be unique")
    if not values.index.isin(reference.obs_names).all():
        raise ValueError("Unknown reference observation IDs")
    data = values.reindex(reference.obs_names).to_numpy(dtype=float, na_value=np.nan)
    if np.isinf(data).any():
        raise ValueError("Infinite measurements are invalid")
    ok = ~np.isnan(data).any(axis=1)
    if isinstance(k, bool) or not isinstance(k, (int, np.integer)) or not 1 <= k <= ok.sum():
        raise ValueError("k must be between 1 and the number of complete reference rows")
    search = NearestNeighbors(n_neighbors=k, metric="euclidean")
    search.fit(reference.obsm[use_rep][ok])
    nn = search.kneighbors(query.obsm[use_rep], return_distance=False)
    valid = data[ok]
    # Accumulate one neighbor at a time to avoid an n_query by k by genes cube.
    out = np.zeros((len(query), data.shape[1]), dtype=float)
    for rank in range(k):
        out += valid[nn[:, rank]]
    return pd.DataFrame(out / k, index=query.obs_names.copy(), columns=values.columns.copy())

