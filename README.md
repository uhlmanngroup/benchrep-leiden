# benchrep-leiden

This plugin adds [Leiden clustering](https://scanpy.scverse.org/en/stable/api/generated/scanpy.tl.leiden.html) to [BenchRep](https://github.com/uhlmanngroup/BenchRep) using Scanpy. Distributing it separately keeps the GPL-licensed dependencies [igraph](https://pypi.org/project/igraph/) and [leidenalg](https://pypi.org/project/leidenalg/) optional for BenchRep users.

## Installation

Install both packages in the same Python 3.12+ environment using Git. If you already have `benchrep>=0.1.0.dev1,<0.2`, run only the second command.

```bash
python -m pip install "benchrep @ git+https://github.com/uhlmanngroup/BenchRep.git@main"
python -m pip install "benchrep-leiden @ git+https://github.com/uhlmanngroup/benchrep-leiden.git@main"
```

## Usage

BenchRep discovers the plugin automatically. To cluster `adata.X`, add the following to your evaluation YAML.

```yaml
clustering:
  leiden:
    enabled: true
    params:
      use_rep: X
      neighbors_key: leiden_neighbors
```

BenchRep stores the cluster labels in `adata.obs["leiden"]`. The separate `neighbors_key` avoids a conflict with UMAP’s default neighbor graph.

## License

This plugin is licensed under [GPL-3.0-or-later](LICENSE). Code adapted from BenchRep retains its [BSD 3-Clause notice](LICENSE.BenchRep).
