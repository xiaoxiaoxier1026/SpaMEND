"""Map prepared field-resolved imaging counts with native panels, in either direction."""
import argparse
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmread
import spamend as sm


def load(prefix):
    if prefix.suffix == ".h5ad":
        return sm.read_section(prefix)
    table = pd.read_csv(str(prefix) + "_spots.csv", dtype={"cell_id": str}).set_index("cell_id")
    genes = Path(str(prefix) + ".genes.txt").read_text(encoding="utf8").splitlines()
    x = mmread(str(prefix) + ".mtx.gz").T.tocsr()
    if x.shape != (len(table), len(genes)):
        raise ValueError("Expected genes by cells, in gene-list and spots-table order")
    obj = ad.AnnData(x, obs=table)
    obj.var_names = genes
    obj.obsm["spatial"] = table[["x", "y"]].to_numpy()
    return obj


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("query", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--label", default="annotation")
    parser.add_argument("--steps", type=int, default=300)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError("Choose a new output folder")
    ref, query = load(args.reference), load(args.query)
    if args.label not in ref.obs:
        raise ValueError("The reference needs an annotation column")
    print(sm.inspect_pair(ref, query), flush=True)
    edges = sm.integrate(ref, query, field_key="field", seed=29, steps=args.steps, pca=True)
    sm.map_labels(ref, query, args.label, key="direct")
    sm.map_labels(ref, query, args.label, use_rep="X_spamend_joint", key="joint")
    args.out.mkdir(parents=True)
    query.obs[["direct", "direct_vote", "joint", "joint_vote"]].to_csv(args.out / "labels.csv")
    edges.to_csv(args.out / "anchors.csv", index=False)
    ref.write_h5ad(args.out / "reference.h5ad")
    query.write_h5ad(args.out / "mapped.h5ad")
    print(f"Wrote {len(edges)} anchors and {len(query)} predictions per readout")
