# SpaMEND

**Map tissue states between spatial transcriptomics sections with different gene panels.**

SpaMEND learns from both sections together. Use labels from one section to annotate the other, or predict the spatial pattern of a gene omitted from both panels.

## Start with a notebook

**New to spatial transcriptomics?** [Read the first example](tutorials/01_mapping.ipynb) to see the code, maps and interpretation together. To run it in a browser, choose **Open in Colab** and select **Runtime → Run all**. Use **Shift + Enter** to run one cell at a time. The examples fetch their own data or generate it locally.

| Notebook | What you will see | Run online |
| --- | --- | --- |
| **01** · [Transfer cortical layers](tutorials/01_mapping.ipynb) | Public human cortex sections 151507 and 151508. Compare predicted layers with annotations, inspect neighbor votes and read a confusion matrix. | [Open in Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/01_mapping.ipynb) |
| **02** · [Predict a held-out gene](tutorials/02_expression.ipynb) | Public oral tumor sections 7 and 8. Hide *SPRR1B*, predict its expression and compare measured and predicted values at the same spots. | [Open in Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/02_expression.ipynb) |
| **03** · [Map cells across imaging fields](tutorials/03_fields.ipynb) | Two small simulated fields. Compare label transfer with and without shared-gene PCA. Start here for the shortest run. | [Open in Colab](https://colab.research.google.com/github/xiaoxiaoxier1026/SpaMEND/blob/main/tutorials/03_fields.ipynb) |

### What does one cell produce?

The first notebook loads two Space Ranger directories and plots the number of detected molecules per spot. Both sections use the same color scale.

```python
import spamend as sm
from spamend import datasets, tutorial as view

folder = datasets.dlpfc()
reference = sm.read_visium(folder / "151507" / "outs")
target = sm.read_visium(folder / "151508" / "outs")
view.counts([reference, target], ["151507  ·  Reference", "151508  ·  Query"])
```

[![Total counts per spot in the two cortex sections, shown on the same scale](tutorials/cortex_counts.png)](tutorials/01_mapping.ipynb)

[Continue with panel selection and label transfer →](tutorials/01_mapping.ipynb)

## How SpaMEND works

[![SpaMEND workflow from panel-specific counts to shared representations, label transfer and gene prediction](docs/figure1.png)](docs/figure1.png)

**Figure 1.** SpaMEND combines shared genes with the full panel of each section. Panel-specific genes define local expression neighborhoods. Spatial context weights cross-section matches during training. After fitting, reference neighbors vote for a label or supply an average expression value.

## Local setup

You can read all outputs on GitHub without installing anything. To run in JupyterLab, [download and extract the repository](https://github.com/xiaoxiaoxier1026/SpaMEND/archive/refs/heads/main.zip). Open a terminal in the folder containing `pyproject.toml`. In a fresh Python 3.10 environment, install [PyTorch 2.6.0](https://pytorch.org/get-started/previous-versions/) for your hardware and run

```bash
python -m pip install -c constraints.txt ".[tutorial]"
jupyter lab
```

Open `tutorials/01_mapping.ipynb` and select **Kernel → Restart Kernel and Run All Cells**. The first run needs internet access for public counts and the two pinned [INSPIRE](NOTICE.md) files. A CPU is sufficient for these examples. The training cells use fewer steps than the study. Results can vary by device and software version.

## Use your own data

For standard Visium, start with your sequencing provider's Space Ranger output. No prebuilt AnnData file, image or tissue annotation is needed to fit a pair.

| What you have | Where it belongs |
| --- | --- |
| Filtered counts | `outs/filtered_feature_bc_matrix.h5` or `outs/filtered_feature_bc_matrix/` with matrix, features and barcodes |
| Spot positions | `outs/spatial/tissue_positions.csv` or `outs/spatial/tissue_positions_list.csv` |
| Reference labels, optional | CSV or TSV with a `barcode` column and a label such as `layer`. Preserve barcode suffixes. |

In notebook 01, replace the loading cell with your own paths. For two **different** panels, skip the simulated panel draw and keep the measured genes.

```python
ref = sm.read_visium("section_A/outs")
query = sm.read_visium("section_B/outs")
sm.inspect_pair(ref, query)
```

Check for at least one shared gene and at least 17 genes unique to each panel. If both sections measure the full transcriptome, follow the controlled panel draw in notebook 01. With prepared raw-count AnnData files, use `sm.read_section("section_A.h5ad")`. See [input requirements](docs/api.md#visium-input) for details.

## Troubleshooting

| Problem | What to check |
| --- | --- |
| Cannot import `datasets` or `tutorial` | Install the current source in the environment used by the notebook, then restart the kernel. Earlier builds lack these helpers. |
| A download stopped | Rerun the download cell. Verified inputs are reused. For an offline backend, see [local files](docs/api.md#backend-and-reproducibility). |
| Missing or mismatched labels | Match complete barcodes in the correct section. Space Ranger supplies positions, not biological labels. |
| Training runs out of memory | Start with notebook 03. Dense graph memory grows quadratically with the number of spots. Use small sections or selected fields. |

## Reference

[API](docs/api.md) · [Data sources and study settings](docs/data.md) · [Validation](docs/validation.md) · [Batch processing](docs/data.md#batch-processing)

Please cite [SpaMEND](CITATION.cff), [INSPIRE](https://doi.org/10.1038/s41588-026-02579-x) and the datasets you use. The graph encoder and base objective extend INSPIRE. The [MIT license](LICENSE) covers the original SpaMEND contributions. See [third-party attribution](NOTICE.md).
