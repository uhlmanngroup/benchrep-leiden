# benchrep-leiden

This plugin adds [Leiden clustering](https://scanpy.scverse.org/en/stable/api/generated/scanpy.tl.leiden.html) to [BenchRep](https://github.com/uhlmanngroup/BenchRep) using Scanpy. Distributing it separately keeps the GPL-licensed dependencies [igraph](https://pypi.org/project/igraph/) and [leidenalg](https://pypi.org/project/leidenalg/) optional for BenchRep users.

## Installation

Install the plugin in your BenchRep environment (Python 3.12 or newer). If BenchRep is missing, pip installs it automatically.

```bash
python -m pip install "benchrep-leiden==1.0.0a1"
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

This plugin is licensed under [GPL-3.0-or-later](https://github.com/uhlmanngroup/benchrep-leiden/blob/v1.0.0a1/LICENSE). Code adapted from BenchRep retains its [BSD 3-Clause notice](https://github.com/uhlmanngroup/benchrep-leiden/blob/v1.0.0a1/LICENSE.BenchRep).
