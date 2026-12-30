# Data sources and analysis settings

SpaMEND takes two raw count matrices with coordinates and keeps the gene lists separate. Unmeasured genes should be absent from the corresponding input. Use original accessions and check the data providers' terms for reuse. This repository includes a synthetic example. It contains no patient matrices, clinical information, original histology images or third-party source code.

## Cortical layer transfer

```bash
python tutorials/download_dlpfc.py data/dlpfc
python tutorials/map_sections.py data/dlpfc/151507 data/dlpfc/151508 outputs/cortex --draw --libd-symbols --annotations data/dlpfc/layers.csv --label layer
```

The downloader obtains matrices from the [spatialLIBD data resource](https://research.libd.org/spatialLIBD/) and positions and layer annotations from [HumanPilot](https://github.com/LieberInstitute/HumanPilot/tree/044446d6bd8fc154aa74f7be62ec67effb1ec376/10X). Only section 151507 supplies labels. The example checks feature order before using the same gene symbols as the cortical study. See `outputs/cortex/labels.png` and `labels.csv`. Keep the target labels separate for evaluation. With the original annotated count files, use

```bash
python tutorials/map_sections.py 151507_10xvisium.h5ad 151508_10xvisium.h5ad outputs/cortex_h5ad --draw --label spatialLIBD
```

## Oral tumor example

The [quick start](../README.md#visium-quick-start) downloads the two matrices and two position tables for GSM6339637 and GSM6339638. To transfer a pathologist's labels as well, supply an independent `barcode,pathology` table for section 7.

```bash
python tutorials/map_sections.py data/oscc/sample_7 data/oscc/sample_8 outputs/pathology --draw --annotations sample_7.csv --label pathology
```

The public matrix and spot coordinates suffice for expression prediction. The reader cannot derive pathology annotations from these files. The paper used 1,200 selected spots per section before the fixed expression screen. Restricting the reference annotations alone does not restrict the training cohort.

## Imaging example

Use the native panels with two prepared count objects, or a matching prefix per platform. A prefix such as `data/CosMx` denotes a genes-by-cells `CosMx.mtx.gz`, a `CosMx.genes.txt` file in row order and a `CosMx_spots.csv` file in column order. The latter needs `cell_id,x,y,field` and a reference `annotation` column. Use unique cell IDs, physical coordinates and a field ID on both platforms.

```bash
python tutorials/map_imaging.py data/CosMx data/Xenium_MM outputs/imaging
```

To use Xenium as the reference, exchange the two inputs and provide its labels. The script writes direct and joint predictions, vote fractions, anchors and fitted count objects. It requires prepared cells and coordinates. See the original accessions and sampling details below.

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
