"""Small public Visium examples. No data are downloaded at import time."""
import csv
import gzip
from http.client import HTTPException
from time import sleep
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

_PILOT = ("https://raw.githubusercontent.com/LieberInstitute/HumanPilot/"
          "044446d6bd8fc154aa74f7be62ec67effb1ec376/10X/")
_LIBD = "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/"
_MATRIX = "filtered_feature_bc_matrix.h5"
_POS = "spatial/tissue_positions_list.csv"
_DLPFC = {
    "151507": ("686521ab02a68dfdd810c3cde26daea2257d016c8047859877ffb8c7ac5bdd01",
               "5c5be4dcd51c914bad02634f1ed2d96bd0c200ae487e236f644d94ded983efd0"),
    "151508": ("48ab74b340c79f19070e433b8b7db67932a6e889d421a691f70293587fff0621",
               "cf10de46b124381a2cd28dbe3e8bdcfa469ceb5659f26de1039c9a5b9da1a257"),
}
_OSCC = {
    7: ("68de2bc3177294703a69a7b8bee09d469408958d20712b4f80ecf428c5651513",
        "26753d813593db7feef02a120d230e3290565c05048bddf79d0425b5924a22f4"),
    8: ("4c29298c4f9dcb25c8b642600dcb3d2b27fd3d576bc1e28482ed8800b89225de",
        "610e3e27c42884428e63fb5c01cd667c23b086d3f768c9fe00242cb8dda7d2cb"),
}


def _get(path, url, digest):
    """Validate both downloads and cached files. Never replace a local input."""
    if path.exists():
        data = path.read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(url, timeout=120) as response:
                    data = response.read()
                break
            except (OSError, HTTPException) as error:
                if attempt == 2:
                    raise ConnectionError(
                        f"Could not download {path.name}. Check your connection and rerun "
                        f"the data cell. Verified files are kept. Source: {url}"
                    ) from error
                sleep(2 ** attempt)
        if url.endswith(".gz"):
            data = gzip.decompress(data)
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Checksum mismatch for {path}. Check the source or use a fresh folder.")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as out:
            out.write(data)
    return data


def dlpfc(root="data/dlpfc"):
    """Fetch 151507, 151508 and a separate table of layers for each section."""
    root = Path(root)
    table = _get(root / "barcode_level_layer_map.tsv", _PILOT + "barcode_level_layer_map.tsv",
                 "b5d81f0e61810bb74d8a02495eda8f84e0eb9335211dcdd03513d747036e5ca9")
    rows = list(csv.reader(table.decode().splitlines(), delimiter="\t"))
    for sample, (matrix, pos) in _DLPFC.items():
        folder = root / sample / "outs"
        _get(folder / _MATRIX, _LIBD + sample + "_" + _MATRIX, matrix)
        _get(folder / _POS, _PILOT + sample + "/tissue_positions_list.txt", pos)
        labels = [(b, label) for b, section, label in rows
                  if section == sample and label in {"L1", "L2", "L3", "L4", "L5", "L6", "WM"}]
        path = root / ("layers.csv" if sample == "151507" else "test_layers.csv")
        expected = [("barcode", "layer"), *labels]
        if path.exists():
            with path.open(encoding="utf-8", newline="") as f:
                if list(map(tuple, csv.reader(f))) != expected:
                    raise ValueError(f"Unexpected annotations in {path}. Use a fresh folder.")
        else:
            with path.open("x", newline="", encoding="utf-8") as f:
                csv.writer(f).writerows(expected)
        print(f"{sample}  |  verified counts and positions  |  {len(labels):,} layer annotations")
    return root


def oscc(root="data/oscc"):
    """Fetch filtered counts and tissue positions for GSE208253, samples 7 and 8."""
    root = Path(root)
    for sample, (matrix, pos) in _OSCC.items():
        acc = f"GSM633963{sample}"
        prefix = (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6339nnn/{acc}/"
                  f"suppl/{acc}_s{sample}_")
        folder = root / f"sample_{sample}" / "outs"
        _get(folder / _MATRIX, prefix + _MATRIX, matrix)
        _get(folder / _POS, prefix + "tissue_positions_list.csv.gz", pos)
        print(f"Sample {sample}  |  {acc}  |  verified counts and positions")
    return root
