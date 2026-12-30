"""Fit a pair of prepared AnnData objects and save transferred annotations."""
import argparse
from pathlib import Path
import os

import anndata as ad
import numpy as np
import pandas as pd
import spamend as sm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("query", type=Path)
    parser.add_argument("out", type=Path, help="New directory for results")
    parser.add_argument("--label", help="Reference obs column to vote on")
    parser.add_argument("--score", help="Reference obs column to average")
    parser.add_argument("--values", type=Path, help="CSV of withheld values with reference IDs in column 1")
    parser.add_argument("--field", help="Name of the field column in both objects")
    parser.add_argument("--pca", action="store_true", help="Also predict with shared-gene PCA")
    parser.add_argument("--steps", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--k", type=int, default=15)
    args = parser.parse_args()
    if not any([args.label, args.score, args.values]):
        parser.error("Supply --label, --score or --values")
    if args.out.exists():
        parser.error("Choose a new output directory")
    ref, query = ad.read_h5ad(args.reference), ad.read_h5ad(args.query)
    print(sm.inspect_pair(ref, query))
    for col in (args.label, args.score):
        if col and col not in ref.obs:
            parser.error(f"Missing reference annotation: {col}")
    measures = {}
    if args.score:
        measures["score"] = ref.obs[args.score]
    if args.values:
        table = pd.read_csv(args.values, dtype=str, keep_default_na=False)
        values = table.set_index(table.columns[0]).replace("", np.nan).astype(float)
        if not values.index.is_unique or not values.index.isin(ref.obs_names).all():
            parser.error("Value rows need unique matching reference IDs")
        if set(values.columns).intersection(set(ref.var_names).union(query.var_names)):
            parser.error("Remove withheld genes from both inputs before fitting")
        measures["expression"] = values
    kwargs = {}
    if os.getenv("INSPIRE_DIR"):
        kwargs["backend"] = os.environ["INSPIRE_DIR"]
    edges = sm.integrate(ref, query, field_key=args.field, pca=args.pca,
                         seed=args.seed, steps=args.steps, **kwargs)
    predictions = {}
    for name in (["direct", "joint"] if args.pca else ["direct"]):
        rep = "X_spamend" if name == "direct" else "X_spamend_joint"
        if args.label:
            sm.map_labels(ref, query, args.label, use_rep=rep, k=args.k,
                          key="pred_" + name)
        for kind, matrix in measures.items():
            predictions[f"{kind}_{name}"] = sm.map_values(
                ref, query, matrix, use_rep=rep, k=args.k)
    args.out.mkdir(parents=True, exist_ok=False)
    edges.to_csv(args.out / "anchors.csv", index=False)
    for tag, prediction in predictions.items():
        prediction.to_csv(args.out / f"{tag}.csv")
    ref.write_h5ad(args.out / "reference.h5ad")
    query.write_h5ad(args.out / "query.h5ad")


if __name__ == "__main__":
    main()
