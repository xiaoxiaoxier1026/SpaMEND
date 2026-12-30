# API and assumptions

## Visium input

`read_visium(path, var_names="gene_ids", tissue_only=True)` reads standard spot-based Space Ranger output. Use the sample folder or `outs/`, with a filtered matrix and a position table. It accepts HDF5 (preferred if both formats exist) and Matrix Market with two- or three-column features. Only Gene Expression features are retained when types are supplied. The result contains sparse raw counts, `var["gene_id"]`, `var["gene_symbol"]`, grid columns in `obs` and full-resolution (column, row) pixels in `obsm["spatial"]`. Matrix barcode order is preserved. Duplicate barcodes or missing positions cause an error. By default, spots outside tissue are dropped. No images or scale factors are read. FASTQ, Visium HD parquet bins and segmentation files require separate preprocessing.

Use stable gene IDs from the same genome build on both sides. For unambiguous symbols, pass `var_names="gene_symbols"`. `read_section(path)` also accepts prepared `.h5ad` files containing raw counts, unique feature names and spatial coordinates. The reader leaves such files unchanged.

`add_annotations(ref, table)` accepts a CSV, TSV or DataFrame. Supply a unique `barcode` column and one or more new measurement columns. Keep the complete barcode (for example `AAACAAGTATCTCCCA-1`). Unlabeled spots are allowed. Unknown or repeated keys and column collisions raise errors. Check any library-specific barcode suffix using a verified sample crosswalk. Use the reference table only for transfer. Training does not require annotations.

For a pair of different panels on regular spot grids, run

```bash
python tutorials/map_sections.py section_A section_B outputs/my_pair
python tutorials/map_sections.py section_A section_B outputs/my_labels --annotations reference.csv --label layer
```

If both sections have full transcriptomes, opt into a controlled masking experiment by adding `--draw`. `make_panels(ref, query, size=500, shared=50, seed=101, pool_size=4000, holdout=200, filter_spots=True)` returns two new objects and a list of withheld features. The fixed 20-gene spot screen uses the candidate pool before panel masking. The ranking excludes names with the MT- prefix, so stable Ensembl IDs and gene symbols need not yield the same draw. Check [study settings](data.md) for details. No panel is inferred from a zero count.

## Inputs

Pass two AnnData objects in reference, query order. Use matching gene identifiers including case. Do not zero-pad unmeasured genes. Supply at least 20 spots on each side and at least 10 nonzero shared expression profiles on each. Avoid duplicate coordinates within a field. Remove all-zero cells. Sparse count matrices are supported; graph construction and training still allocate dense matrices.

## Functions

- `inspect_pair(ref, query)` reports shared and private panel sizes. graph_mib counts only two float32 square matrices per section. Peak memory can be substantially larger.
- `field_graph(adata, field_key)` returns a CSR graph with self loops. Within each field, select up to six other neighbors within four times the median nearest-neighbor distance.
- `integrate(ref, query, *, field_key=None, pca=False, steps=1000, seed=17, backend=..., key="X_spamend", overwrite=False)` writes spatially smoothed embeddings to obsm and parameters to uns. Return columns reference, query, weight describe reciprocal anchors with globally normalized weights. Keep the CSV with both original ID sets. Use a new key to preserve previous runs.
- Regular grids use distances below 1.1 times the minimum positive spacing and 20% smoothing over six other nearest positions. A dense binary adjacency including self loops may be supplied in obsm["graph"] for the encoder. The regular-grid smoothing still uses coordinates.
- With field_key, spatial edges, local context and smoothing stay inside fields. Smoothing mixes 80% latent output with 20% graph mean including self. This mode rebuilds the graph and sorts shared features. Expression-space matching can cross fields.
- `joint_pca(ref, query, embeddings, n_components=20)` standardizes normalized shared expression within each section, fits pooled PCA, standardizes latent dimensions within each section and balances the two blocks by pooled root mean squared radius. With pca=True, integrate writes the concatenated representation under the key plus _joint.
- `map_labels(ref, query, label_key, *, use_rep="X_spamend", k=15, key="spamend_label", overwrite=False)` ignores missing reference labels and writes categorical strings and winning vote fraction to query.obs under key and key+"_vote". Use genuine missing values, not a literal "unknown" class. Ties follow sorted class order. Novel query classes are forced into available reference classes.
- Low-level `fit(ref, query)` returns z0, z1, smooth0, smooth1, left, right and weight plus model diagnostics. Use integrate for multi-field data. `transfer(reference_matrix, query_matrix, labels, k=15)` returns predicted labels only.

## Continuous scores and expression

`map_values(ref, query, values, *, use_rep="X_spamend", k=15)` takes a pandas Series or DataFrame indexed by unique reference observation IDs. It aligns rows by ID, excludes rows missing any requested value and returns a DataFrame in query order. Use separate calls for columns with different eligible populations. Include identifiers as strings when importing CSV files. The function leaves both inputs unchanged. Neighbors receive equal weight during prediction. Training anchors are not reused as prediction weights.

Use `examples/map_pair.py ref.h5ad query.h5ad results --values withheld.csv --field field --pca --steps 300` for prepared multi-field panels. The CSV's first column holds reference IDs. Each remaining column is a gene absent from both panels. Use numeric values in the desired prediction scale. The example writes direct and joint predictions separately. The script also accepts `--label` and `--score` for reference obs columns, `--seed`, and `--k`. Choose an unused output directory.

## Backend and reproducibility

[INSPIRE revision](https://github.com/jiazhao97/INSPIRE/tree/1d7e7a6954106349772e13d8451661b900ff5a5f) supplies model.py and networks.py. Use unmodified files with original line endings. Offline, set INSPIRE_DIR to the directory containing both files for demo.py or the notebook. Pass backend=that_directory to integrate or fit. A temporary copy adds the private-neighborhood and anchor penalties with coefficients 5 and 2.5 and isolates network imports. No third-party source is bundled. Check upstream terms before redistribution.

Use a separate process for training. The backend sets random seeds, uses CUDA when available and changes PyTorch precision flags. constraints.txt records tested direct dependencies rather than a full environment lock.
