"""Fetch only filtered count matrices and spot positions for GSE208253 samples 7 and 8."""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

CHECKS = {
    7: ("68de2bc3177294703a69a7b8bee09d469408958d20712b4f80ecf428c5651513",
        "26753d813593db7feef02a120d230e3290565c05048bddf79d0425b5924a22f4"),
    8: ("4c29298c4f9dcb25c8b642600dcb3d2b27fd3d576bc1e28482ed8800b89225de",
        "610e3e27c42884428e63fb5c01cd667c23b086d3f768c9fe00242cb8dda7d2cb"),
}


def fetch(root):
    for sample, checks in CHECKS.items():
        acc = f"GSM633963{sample}"
        prefix = (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6339nnn/{acc}/"
                  f"suppl/{acc}_s{sample}_")
        folder = root / f"sample_{sample}" / "outs"
        for name, digest in zip(("filtered_feature_bc_matrix.h5",
                                  "spatial/tissue_positions_list.csv"), checks):
            path = folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.exists():
                data = path.read_bytes()
            else:
                url = prefix + path.name + (".gz" if path.suffix == ".csv" else "")
                with urlopen(url, timeout=120) as response:
                    data = response.read()
                if url.endswith(".gz"):
                    data = gzip.decompress(data)
            if sha256(data).hexdigest() != digest:
                raise ValueError(f"Checksum mismatch for {path}. Check the GEO record.")
            if not path.exists():
                with path.open("xb") as out:
                    out.write(data)
            print("Verified", path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    fetch(parser.parse_args().destination)
