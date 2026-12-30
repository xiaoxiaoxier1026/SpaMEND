# SpaMEND

**Cross-section mapping of spatial transcriptomics data across heterogeneous gene panels**

[Installation](#installation) · [Visium quick start](#visium-quick-start) · [Your data](#your-data) · [Tutorials](#tutorials) · [API](docs/api.md) · [中文指南](使用与验证.md)

[![SpaMEND workflow. Joint encoding, within-section neighborhoods, spatially weighted alignment and transfer to a target section.](docs/figure1.png)](docs/figure1.png)

**Figure 1 | SpaMEND workflow.** **a** Shared and full-panel encoders learn a joint representation. Genes specific to each panel define local expression neighborhoods. Spatial context weights the matches between sections. **b** Nearest reference neighbors vote on a label or provide a mean value. **c** Example outputs include cortical layers, cell types, relative depth, tumor scores and held-out gene expression. The graph encoder and base objective extend [INSPIRE](https://github.com/jiazhao97/INSPIRE).

## Installation

Use Python 3.10 and install [PyTorch 2.6.0](https://pytorch.org/get-started/previous-versions/) for your hardware. Run the examples from the project root.

```bash
git clone https://github.com/xiaoxiaoxier1026/SpaMEND.git
cd SpaMEND
python -m pip install -c constraints.txt . matplotlib
python -c "import spamend; spamend.prepare_backend()"
```

The last command downloads and verifies two pinned upstream files once. See [terms](NOTICE.md) and [offline setup](docs/api.md). For a small synthetic installation check run `python demo.py`.

## Visium quick start

Start with the filtered counts and spot positions from **Space Ranger**. No prebuilt `.h5ad`, histology image or annotations are needed for this example. The first command retrieves two public oral squamous cell carcinoma (OSCC) sections from [GSE208253](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208253) and verifies their checksums.

```bash
python tutorials/download_oscc.py data/oscc
python tutorials/map_sections.py data/oscc/sample_7 data/oscc/sample_8 outputs/oscc --draw
```

Open `outputs/oscc/expression.png` to see the predicted spatial pattern of the first held-out gene. The output folder also contains the two embeddings in `reference.h5ad` and `mapped.h5ad`, anchor weights in `anchors.csv`, the exact gene lists in `panels.json` and predictions for 200 withheld genes in `held_out.csv`. Use a fresh output folder for each run.

Both sections originally cover the same transcriptome. **`--draw` explicitly simulates two 500-gene panels with 50 shared genes.** Leave it off when your assays already have different panels. The public example uses all tissue spots passing the expression screen. The study's pathology-stratified subset is described [separately](docs/data.md).

## Your data

Pass a sample directory or its `outs/` folder. The reader accepts `filtered_feature_bc_matrix.h5` or the `filtered_feature_bc_matrix/` directory containing `matrix.mtx`, `features.tsv` and `barcodes.tsv` (plain or gzipped). Provide `spatial/tissue_positions.csv` or `spatial/tissue_positions_list.csv`. A flat folder with counts and positions side by side also works.

```python
import spamend as sm

ref = sm.read_visium("section_A/outs")
query = sm.read_visium("section_B/outs")
print(sm.inspect_pair(ref, query))

# Only for a controlled panel experiment on two whole-transcriptome sections:
# ref, query, held = sm.make_panels(ref, query, size=500, shared=50, seed=101)

anchors = sm.integrate(ref, query)
anchors.to_csv("anchors.csv", index=False)
query.write_h5ad("mapped.h5ad")
```

Use at least one shared gene and 17 private genes per section for integration. To read an existing count object use `sm.read_section("section.h5ad")`. The fit uses both sections without labels. No pretrained model is required.

### Optional label transfer

Space Ranger provides positions and counts. Supply biological labels separately, using a reference CSV or TSV with columns such as `barcode,layer`. Keep the full barcode including the suffix. Rows can be in any order. After fitting, run

```python
sm.add_annotations(ref, "reference_layers.csv")
sm.map_labels(ref, query, "layer")
query.obs[["spamend_label", "spamend_label_vote"]].to_csv("labels.csv")
query.write_h5ad("mapped_with_labels.h5ad")
```

For a numeric reference measurement use `sm.map_values(ref, query, ref.obs["depth"])`. A vote fraction measures neighbor agreement. It does not estimate prediction accuracy.

## Tutorials

| Task | Input and example |
| --- | --- |
| Transfer cortical layers | [DLPFC 151507 → 151508](docs/data.md#cortical-layer-transfer), including a public reference annotation table |
| Predict held-out expression | [OSCC samples 7 → 8](#visium-quick-start), with optional pathology labels |
| Transfer cell types between technologies | [CosMx and Xenium](docs/data.md#imaging-example), native panels and direct versus PCA-assisted readout |
| Analyze your own sections | [Visium, annotations and existing AnnData](docs/api.md#visium-input) |
| Run without study data | [Synthetic notebook](tutorials/01_mapping.ipynb) with `python -m pip install -c constraints.txt ".[tutorial]"` |

## Study data and tests

Research preview 0.3.0. Dense graph memory grows quadratically. Use small sections or selected fields. This package does not reproduce the full manuscript benchmark or implement whole-slide streaming. Do not interpret anchors as anatomical registration or vote fractions as calibrated uncertainty.

See the [data guide](docs/data.md) for the DLPFC, OSCC and ICON2 inputs and settings. Run `python -m pip install -c constraints.txt ".[test]"` and `python -m pytest -q tests`. Unit tests use synthetic data and do not download backend files. See the [validation record](docs/validation.md) for the separate training checks.

## Citation and license

Please cite the software version in [CITATION.cff](CITATION.cff), the upstream method and the data used in your study. The [MIT license](LICENSE) applies to SpaMEND's original contributions. [INSPIRE and data attribution](NOTICE.md) describes the external components.
