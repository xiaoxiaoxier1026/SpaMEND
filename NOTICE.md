# Software and data attribution

The [MIT license](LICENSE) covers the original SpaMEND code and documentation contributed to this repository.

The graph attention network and base training objective use [INSPIRE](https://github.com/jiazhao97/INSPIRE) by Zhao and colleagues ([paper](https://doi.org/10.1038/s41588-026-02579-x)). Its sources and datasets are separate from this distribution. The SpaMEND license grants no rights to those materials. Consult the upstream project for the terms of using or modifying its code.

The user-invoked `prepare_backend()` retrieves only `INSPIRE/model.py` and `INSPIRE/networks.py` at commit `1d7e7a6954106349772e13d8451661b900ff5a5f`. It checks their SHA-256 digests before caching. During fitting SpaMEND checks the files again and adds its two loss terms in a temporary copy. Installation and package import make no download request. A separately obtained, byte-identical backend also works offline.

The [data guide](docs/data.md) identifies the original studies. Cite the relevant datasets and upstream method alongside SpaMEND when reporting analyses.
