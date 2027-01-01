# Data sources and analysis settings

For an illustrated walkthrough, open a notebook below. Each one contains its inputs, code, figures and exported file names. The figures are saved outputs of short teaching runs. The settings used for the study are described separately below.

## Cortical layer transfer

[Notebook 01 · Transfer cortical layers](../tutorials/01_mapping.ipynb) loads counts from [spatialLIBD](https://research.libd.org/spatialLIBD/) and positions and annotations from [HumanPilot](https://github.com/LieberInstitute/HumanPilot/tree/044446d6bd8fc154aa74f7be62ec67effb1ec376/10X). `datasets.dlpfc()` creates a separate folder for each sample, a reference table (`layers.csv`) and a query evaluation table (`test_layers.csv`). Only 151507 supplies transfer labels. Compare against 151508 after prediction.

This introductory run shares 200 of the 500 genes. To explore less overlap, change the draw to 50 shared genes and restart the notebook. The example uses identical feature order to assign unique symbols in both sections. For unmatched feature lists, keep stable gene IDs.

## Oral tumor example

[Notebook 02 · Predict held-out expression](../tutorials/02_expression.ipynb) downloads counts and coordinates for samples 7 and 8. It explicitly removes *SPRR1B* before drawing panels and checks predictions against independent measurements from the query. Removing this gene changes the panel draw and can change the number of spots retained.

The public example uses all spots passing its count screen. To transfer pathology labels, supply a separate reference table with columns `barcode,pathology`. Restricting this table alone does not restrict the training cohort.

## Imaging example

[Notebook 03 · Transfer labels across fields](../tutorials/03_fields.ipynb) simulates two fields so you can compare the direct and PCA-assisted readouts without downloading an imaging study. For real CosMx and Xenium data, replace the generated inputs with prepared raw-count objects. Start with one or two fields and keep the field IDs. The batch example also accepts a matrix prefix.

Use the native panels with two prepared count objects, or a matching prefix per platform. A prefix such as `data/CosMx` denotes a genes-by-cells `CosMx.mtx.gz`, a `CosMx.genes.txt` file in row order and a `CosMx_spots.csv` file in column order. The latter needs `cell_id,x,y,field` and a reference `annotation` column. Use unique cell IDs, physical coordinates and a field ID on both platforms.

## Cortex · DLPFC

[spatialLIBD data access](https://research.libd.org/spatialLIBD/) provides the human dorsolateral prefrontal cortex data and layer annotations. Pair 151507 with 151508, 151669 with 151670 and 151673 with 151674. Both directions within a pair use a single fit. Keep the annotation column outside the expression matrix.

For each pair, intersect the original genes, exclude mitochondrial genes and require detection in at least 5% of spots in the first section. Rank genes in that section by the variance of log1p counts normalized to 10,000 per spot. Use the top 4,000 for panel draws and keep the next 200 aside for evaluation. The spot filter retains spots with nonzero counts over a fixed sample of 20 pool genes drawn with seed 17.

For a permuted gene pool, take the first 500 genes for panel A. For panel B, take the first 50, 100 or 200 from A and fill the remaining slots from the next unused genes. Use draw seeds 101, 202, 303, 404 and 505. Keep A fixed within each draw. Use the same withheld gene IDs in both evaluation matrices. Row IDs in the reference values table must match the reference AnnData object.

## Oral squamous cell carcinoma · OSCC

[GSE208253](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208253) contains the Visium sections. The study used samples 7–10 (GSM6339637–GSM6339640), paired as 7/8 and 9/10. A pair denotes an analysis unit. These IDs alone do not establish adjacency or patient identity.

Each input panel has 500 genes with 50 in common. The retained draw seeds are 101, 202, 707, 909 and 2121. POSTN, COL11A1, ITGA11, CXCL10 and CD74 are excluded from both input panels. Store pathology annotations in obs. For an expression contrast, keep any measured comparison genes outside both model inputs. Average continuous reference scores with `map_values`. Use the original target annotations only when evaluating predictions.

## Lung tumor tissue microarray · ICON2

- [CosMx, GSE299786](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299786) — 1,000 genes, 4,272 sampled cells, 38 fields.
- [Xenium, GSE300007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE300007) — 339 genes, 5,000 sampled cells, one coordinate group for multimodal segmentation.

The two panels share 154 genes. The five categories are tumor cells, fibroblasts, plasma cells, mast cells and smooth muscle cells. Use 1,000 cells per type per platform except for CosMx mast cells (272). Keep sampled cells fixed. Give each CosMx cell its field ID and each Xenium cell the same field ID within that platform. Use global pixel coordinates on CosMx and centroid coordinates on Xenium. Joint PCA is an optional readout after fitting. Compare direct and joint predictions using exactly the same cells.

## Reusing a fit

Use 1,000 steps for the spot examples and 300 for the imaging example. The cortical and oral tumor training seeds are 17, 29 and 43. The imaging seeds are 17, 29, 43, 59, 71, 83, 97, 109, 127 and 139. Distinguish panel draws, initializations and transfer directions from biological replicates.

For the reverse direction, reuse the two objects written by the first run. With an annotated query, call `sm.map_labels(query, ref, "cell_type", key="reverse")`. Select `use_rep="X_spamend_joint"` to use the optional joint representation. Prediction neighbors are searched again in the new direction.

This page describes input preparation and analysis choices. Exact recovery of a study run also requires the original selected cell IDs, panel manifests, preprocessing outputs, and evaluation code. The API and example script operate on prepared inputs. They do not regenerate the full benchmark or figures from GEO downloads.


## Batch processing

These commands are optional alternatives for repeated runs. From the project root, install the tutorial extras and run `import spamend as sm` followed by `sm.prepare_backend()` once in Python. Choose an unused output folder for each run. The scripts use the study training length by default. They are separate from the shorter notebook examples.

### Visium

```bash
python tutorials/download_dlpfc.py data/dlpfc
python tutorials/map_sections.py data/dlpfc/151507 data/dlpfc/151508 outputs/cortex --draw --libd-symbols --annotations data/dlpfc/layers.csv --label layer
python tutorials/download_oscc.py data/oscc
python tutorials/map_sections.py data/oscc/sample_7 data/oscc/sample_8 outputs/oscc --draw
```

The scripts use 50 shared genes by default and automatically set aside 200 genes. They save both embeddings, anchors and a panel manifest. The oral tumor notebook instead sets aside one named gene before drawing panels. Skip `--draw` if the input panels are already different.

### Imaging and prepared objects

```bash
python tutorials/map_imaging.py data/CosMx data/Xenium_MM outputs/imaging
python examples/map_pair.py ref.h5ad query.h5ad results --values withheld.csv --field field --pca --steps 300
```

To reverse the direction, exchange the inputs and supply labels on the new reference. For continuous predictions, use reference IDs in the first column of the values file, then one column per held-out gene. Only compare directions or readouts on matched inputs.
