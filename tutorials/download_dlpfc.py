"""Download the two public cortical sections and separate layer files."""
import argparse
from pathlib import Path

from spamend.datasets import dlpfc as fetch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    fetch(parser.parse_args().destination)
