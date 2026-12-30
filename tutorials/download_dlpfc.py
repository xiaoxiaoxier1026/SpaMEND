"""Prepare a Visium pair and a separate reference-layer file from public LIBD data."""
import argparse
import csv
from pathlib import Path
from urllib.request import urlopen

PILOT = ("https://raw.githubusercontent.com/LieberInstitute/HumanPilot/"
         "044446d6bd8fc154aa74f7be62ec67effb1ec376/10X/")
H5 = "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/"


def fetch(root):
    if root.exists():
        raise FileExistsError("Use a new destination for the two public sections")
    with urlopen(PILOT + "barcode_level_layer_map.tsv", timeout=90) as response:
        rows = csv.reader(response.read().decode().splitlines(), delimiter="\t")
        labels = [(b, label) for b, sample, label in rows
                  if sample == "151507" and label in {"L1", "L2", "L3", "L4", "L5", "L6", "WM"}]
    if not labels:
        raise ValueError("No reference layers found")
    for sample in ("151507", "151508"):
        folder = root / sample / "outs"
        (folder / "spatial").mkdir(parents=True)
        matrix = "filtered_feature_bc_matrix.h5"
        with urlopen(H5 + sample + "_" + matrix, timeout=120) as response:
            data = response.read()
        if not data.startswith(b"\x89HDF"):
            raise ValueError("Expected a 10x HDF5 matrix")
        (folder / matrix).write_bytes(data)
        with urlopen(PILOT + sample + "/tissue_positions_list.txt", timeout=90) as response:
            (folder / "spatial/tissue_positions_list.csv").write_bytes(response.read())
        print("Prepared", sample)
    with (root / "layers.csv").open("x", newline="", encoding="utf8") as dest:
        table = csv.writer(dest)
        table.writerow(["barcode", "layer"])
        table.writerows(labels)
    print("Reference annotations", len(labels))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    fetch(parser.parse_args().destination)
