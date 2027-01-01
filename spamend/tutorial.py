"""Plotting and setup for the optional worked examples. No model fitting here."""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from .api import CACHE, prepare_backend

LAYERS = {"L1": "#f0bc42", "L2": "#dc7036", "L3": "#b33f72", "L4": "#704bad",
          "L5": "#347fc0", "L6": "#0a8c81", "WM": "#788995"}


def backend():
    """Prefer a supplied offline backend or a complete cache. Fitting rechecks both hashes."""
    if os.environ.get("INSPIRE_DIR"):
        folder = Path(os.environ["INSPIRE_DIR"]).expanduser()
        if not all((folder / f).is_file() for f in ("model.py", "networks.py")):
            raise FileNotFoundError("Check INSPIRE_DIR for both model.py and networks.py")
        return folder
    if all((CACHE / f).is_file() for f in ("model.py", "networks.py")):
        return CACHE
    return prepare_backend()


def _axis(ax, title):
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_axis_off()
    ax.set_title(title, fontsize=11, pad=9)
    ax.margins(.025)


def maps(sections, values, titles, *, palette=None, cmap="viridis", limits=None,
         unit="", size=8):
    """Use one categorical legend or one numerical scale for the complete row."""
    if not (len(sections) == len(values) == len(titles)):
        raise ValueError("Pass one value vector and one title per section.")
    fig, row = plt.subplots(1, len(sections), figsize=(4.2 * len(sections), 3.9),
                            squeeze=False, layout="constrained", dpi=120)
    axes = row[0]
    if palette is None:
        joined = np.concatenate([np.asarray(v, float) for v in values])
        norm = Normalize(*(limits or (np.nanmin(joined), np.nanmax(joined))))
    for ax, section, value, title in zip(axes, sections, values, titles):
        if isinstance(value, pd.Series):
            value = value.reindex(section.obs_names)
        xy = section.obsm["spatial"]
        if palette is not None:
            colors = [palette[v] if pd.notna(v) else "#e2e6ea" for v in value]
            ax.scatter(*xy.T, s=size, c=colors, lw=0)
        else:
            pts = ax.scatter(*xy.T, s=size, c=np.asarray(value, float), lw=0, norm=norm, cmap=cmap)
        _axis(ax, title)
    if palette is not None:
        keys = [Line2D([], [], marker="o", lw=0, color=c, label=k, markersize=7)
                for k, c in palette.items()]
        fig.legend(handles=keys, loc="outside lower center", ncol=len(keys),
                   frameon=False, columnspacing=1.3, handletextpad=.15, fontsize=10)
    else:
        fig.colorbar(pts, ax=list(axes), shrink=.73, label=unit)
    plt.show()


def counts(sections, titles):
    """Count maps for the unmasked Visium sections."""
    total = [np.asarray(x.X.sum(axis=1)).ravel() for x in sections]
    cap = np.percentile(np.concatenate(total), 99)
    maps(sections, total, titles, cmap="viridis", limits=(0, cap), unit="UMIs per spot")


def mock_fields():
    """Two synthetic panels, each with two fields that reuse the same coordinates."""
    import anndata as ad
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(24)
    objects = []
    for tag in ("ref", "query"):
        xy = np.tile(np.indices((12, 12)).reshape(2, -1).T, (2, 1))
        x, y = xy.T
        field = np.repeat(["A", "B"], 144)
        region = np.where(field == "A", (x-5)**2+(y-5)**2 < 17, y >= 6)
        counts = rng.poisson(2, (len(xy), 60))
        counts[region, :8] += 3
        counts[~region, 8:16] += 3
        counts[region, 30:40] += 3
        obj = ad.AnnData(csr_matrix(counts))
        obj.var_names = [f"g{i}" for i in range(30)] + [f"{tag}{i}" for i in range(30)]
        obj.obs_names = [f"{tag}_{i}" for i in range(len(xy))]
        obj.obsm["spatial"] = xy
        obj.obs["field"] = field
        if tag == "ref":
            obj.obs["type"] = np.where(region, "Type 1", "Type 2")
        objects.append(obj)
    return tuple(objects)
