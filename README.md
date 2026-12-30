# SpaMEND

**Transfer tissue states between spatial transcriptomics sections with partially overlapping gene panels.**

[Install](#quick-start) · [Notebook](tutorials/01_mapping.ipynb) · [API](docs/api.md) · [Study data](docs/data.md) · [Validation](docs/validation.md) · [中文指南](使用与验证.md)

SpaMEND learns a joint representation from two count matrices. A shared encoder captures common genes, while section-specific encoders use each measured panel. Within-section neighborhoods are derived from private genes. Across sections, nearby expression profiles reweight reciprocal anchors. The graph encoder and base objective extend [INSPIRE](https://github.com/jiazhao97/INSPIRE).

![Synthetic field A with direct and joint label predictions and neighbor agreement](tutorials/mapping.png)

*Illustrative synthetic field. The last panel shows agreement among 15 reference neighbors. No accuracy claim is implied.*

## Quick start

Use an isolated Python 3.10 environment for the original settings. Install [PyTorch 2.6.0](https://pytorch.org/get-started/previous-versions/) for your hardware. Clone the repository or download and extract the source archive.

```bash
git clone https://github.com/xiaoxiaoxier1026/SpaMEND.git
cd SpaMEND
```

From the project root, install the package, prepare the backend once and run a three-step synthetic example.

```bash
python -m pip install -c constraints.txt .
python -c "import spamend; spamend.prepare_backend()"
python demo.py
```

A successful example prints `PASS`, the embedding shape, the number of anchors and the number of predictions. The second command retrieves two pinned INSPIRE files and checks their SHA-256 digests. Review [backend terms](NOTICE.md) and [offline setup](docs/api.md). For the [notebook](tutorials/01_mapping.ipynb), install `python -m pip install -c constraints.txt ".[tutorial]"`. It generates data locally.

## Map two regular tissue grids

```python
import anndata as ad
import spamend as sm

ref = ad.read_h5ad("reference.h5ad")
query = ad.read_h5ad("query.h5ad")
print(sm.inspect_pair(ref, query))
edges = sm.integrate(ref, query)
sm.map_labels(ref, query, label_key="layer")
edges.to_csv("anchors.csv", index=False)
query.write_h5ad("mapped.h5ad")
```

Both objects need raw counts in X, unique gene names, two-dimensional coordinates in obsm["spatial"], and at least 17 nonshared genes each. Use a reference annotation column in obs. Training uses both sections without labels. This is a joint fit, not a pretrained query service.

## Transfer a score or held-out genes

Use the same fitted pair for categorical and continuous predictions. The following example assumes a numeric depth column in the reference. Each query position receives the mean over its 15 closest eligible reference positions.

```python
depth = sm.map_values(ref, query, ref.obs["depth"])
query.obs["pred_depth"] = depth["depth"]
```

For several genes, pass a numeric DataFrame indexed by reference observation IDs. Keep evaluation genes out of both input panels. The [paired analysis script](examples/map_pair.py) accepts prepared files and saves embeddings, predictions and an anchor table in a new directory.

```bash
python examples/map_pair.py reference.h5ad query.h5ad results --label layer --score depth
```

## Image-based panels with several fields

Start with fresh objects for this alternative. Set a field ID for every cell on both sides. Distinct fields may reuse coordinate systems. For the optional joint readout, at least 20 genes must be shared.

```python
edges = sm.integrate(ref, query, field_key="field", pca=True, steps=300, seed=29)
sm.map_labels(ref, query, "cell_type", key="direct")
sm.map_labels(ref, query, "cell_type", use_rep="X_spamend_joint", key="joint")
```

Use direct and joint predictions side by side. The PCA block is computed from shared genes and added only at readout. Choose the readout before evaluating held-out labels.

## Study data and tests

Research preview 0.2.0. Dense graph memory grows quadratically. Use small sections or selected fields. This package does not reproduce the full manuscript benchmark or implement whole-slide streaming. Do not interpret anchors as anatomical registration or vote fractions as calibrated uncertainty.

See the [data guide](docs/data.md) for the DLPFC, OSCC and ICON2 inputs and settings. Run `python -m pip install -c constraints.txt ".[test]"` and `python -m pytest -q tests`. Unit tests use synthetic data and do not download backend files. See the [validation record](docs/validation.md) for the separate training checks.

## Citation and license

Please cite the software version in [CITATION.cff](CITATION.cff), the upstream method and the data used in your study. The [MIT license](LICENSE) applies to SpaMEND's original contributions. [INSPIRE and data attribution](NOTICE.md) describes the external components.
