"""Map regular Visium grids. Accept two sample folders, two h5ad files or one of each."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import spamend as sm


def plot(query, name, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.5, 5), layout="constrained")
    xy = query.obsm["spatial"]
    if name == "spamend_label":
        labels = query.obs[name]
        colors = plt.get_cmap("tab20", len(labels.cat.categories))
        for i, label in enumerate(labels.cat.categories):
            ax.scatter(*xy[labels == label].T, s=5, color=colors(i), lw=0, label=label)
        ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1, .5), markerscale=2)
        ax.set_title("Transferred labels")
    else:
        dots = ax.scatter(*xy.T, c=query.obs[name], cmap="magma", s=7, lw=0)
        fig.colorbar(dots, ax=ax, shrink=.6, label="Predicted log-normalized expression")
        ax.set_title(f"Held-out gene · {name}")
    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main(args):
    ref, query = (sm.read_section(p) for p in (args.reference, args.query))
    if args.libd_symbols:
        # The archived cortical pair uses symbols in the same feature order.
        if not args.draw or not ref.var_names.equals(query.var_names):
            raise ValueError("Use --libd-symbols only with --draw and matching LIBD features")
        if not ref.var.gene_symbol.equals(query.var.gene_symbol):
            raise ValueError("Gene symbols disagree across the two matrices")
        for x in (ref, query):
            x.var_names = x.var["gene_symbol"].to_numpy()
            x.var_names_make_unique()
    if args.annotations:
        sm.add_annotations(ref, args.annotations)
    if args.label and (args.label not in ref.obs or ref.obs[args.label].notna().sum() < 15):
        raise ValueError("Provide at least 15 reference annotations for the requested label")
    if args.out.exists():
        raise FileExistsError(f"Choose a new output folder instead of {args.out}")
    scores = None
    if args.draw:
        # Reproduce the cortical example's naming convention on legacy h5ad inputs.
        for x in (ref, query):
            x.var_names_make_unique()
        original = ref
        genes = ref.var_names.intersection(query.var_names, sort=False)
        ref, query, held = sm.make_panels(ref, query, size=args.size, shared=args.shared,
                                           seed=args.draw_seed)
        genes = genes[~genes.str.upper().str.startswith("MT-")]
        totals = np.asarray(original[ref.obs_names, genes].X.sum(1)).ravel()
        values = original[ref.obs_names, held].X
        values = values.toarray() if hasattr(values, "toarray") else np.asarray(values)
        scores = pd.DataFrame(np.log1p(values * (1e4 / np.maximum(totals, 1))[:, None]),
                              index=ref.obs_names, columns=held)
        del original
    info = sm.inspect_pair(ref, query)
    print(info, flush=True)
    if min(info["private"]) < 17:
        raise ValueError("For two whole-transcriptome sections choose --draw explicitly")
    edges = sm.integrate(ref, query, steps=args.steps, seed=args.seed)
    args.out.mkdir(parents=True)
    edges.to_csv(args.out / "anchors.csv", index=False)
    manifest = dict(reference=ref.var_names.tolist(), query=query.var_names.tolist(),
                    held_out=[] if scores is None else held, steps=args.steps,
                    seed=args.seed, panel_seed=args.draw_seed if args.draw else None,
                    version=sm.__version__, **info)
    (args.out / "panels.json").write_text(json.dumps(manifest, indent=2), encoding="utf8")
    if args.label:
        sm.map_labels(ref, query, args.label)
        query.obs[["spamend_label", "spamend_label_vote"]].to_csv(args.out / "labels.csv")
        plot(query, "spamend_label", args.out / "labels.png")
    if scores is not None:
        predicted = sm.map_values(ref, query, scores)
        predicted.to_csv(args.out / "held_out.csv")
        # Plot the first prespecified holdout, without looking at query expression.
        gene = held[0]
        query.obs["pred_" + gene] = predicted[gene]
        plot(query, "pred_" + gene, args.out / "expression.png")
    ref.write_h5ad(args.out / "reference.h5ad")
    query.write_h5ad(args.out / "mapped.h5ad")
    print(f"Wrote {len(edges)} anchors and {len(query)} mapped positions to {args.out}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("query", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--draw", action="store_true", help="Draw panels from two full assays")
    p.add_argument("--libd-symbols", action="store_true", help="Match the LIBD tutorial gene names")
    p.add_argument("--size", type=int, default=500)
    p.add_argument("--shared", type=int, default=50)
    p.add_argument("--draw-seed", type=int, default=101)
    p.add_argument("--annotations", type=Path, help="Reference barcode CSV or TSV")
    p.add_argument("--label", help="Reference column for optional label transfer")
    p.add_argument("--seed", type=int, default=17)
    p.add_argument("--steps", type=int, default=1000)
    main(p.parse_args())
