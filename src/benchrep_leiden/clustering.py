# SPDX-License-Identifier: GPL-3.0-or-later
#
# Adapted from BenchRep's Leiden clustering implementation.
# Original copyright and BSD-3-Clause terms are retained in LICENSE.BenchRep.

from __future__ import annotations

from typing import Any
import warnings

import anndata as ad
import pandas as pd
import scanpy as sc

# Import both backends explicitly so missing or broken dependencies
# are detected when BenchRep validates the plugin. Ignore unused warning.
import igraph  # noqa: F401
import leidenalg  # noqa: F401

from benchrep.evaluation.embeddings.clustering import (
    check_obs_key_available,
    validate_clustering_labels,
    store_clustering_metadata,
    warn_if_many_clusters,
)
from benchrep.evaluation.utils import (
    RecoverableEvaluationStepError,
    validate_adata_x,
)


def run_leiden(
    adata: ad.AnnData,
    *,
    n_neighbors: int = 15,
    n_pcs: int | None = None,
    use_rep: str | None = None,
    metric: str = "euclidean",
    neighbors_kwargs: dict[str, Any] | None = None,
    resolution: float = 1.0,
    key_added: str = "leiden",
    leiden_kwargs: dict[str, Any] | None = None,
    neighbors_key: str = "neighbors",
    random_state: int = 137,
    overwrite: bool = False,
) -> ad.AnnData:
    """Construct a Scanpy neighbor graph and run Leiden clustering.

    The representation used for neighbor construction is controlled by
    ``use_rep`` and ``n_pcs``. When ``use_rep`` is ``None``, Scanpy selects
    between ``adata.X`` and ``adata.obsm["X_pca"]`` automatically.

    Cluster labels are stored in ``adata.obs[key_added]``. Neighbor metadata is
    stored in ``adata.uns[neighbors_key]``, with distance and connectivity
    matrices in ``adata.obsp``. BenchRep provenance is stored under
    ``adata.uns["benchrep"]["clustering"][key_added]``.

    Parameters
    ----------
    adata:
        AnnData object containing the representation to cluster.
    n_neighbors:
        Number of kNN neighbors passed to ``scanpy.pp.neighbors()``.
    n_pcs:
        Number of principal components passed to ``scanpy.pp.neighbors()``.
        ``None`` delegates selection to Scanpy; zero forces ``adata.X`` when
        ``use_rep`` is unset.
    use_rep:
        Representation passed to ``scanpy.pp.neighbors()``. ``"X"`` selects
        ``adata.X``; other values name an entry in ``adata.obsm``. ``None``
        delegates selection to Scanpy.
    metric:
        Distance metric passed to ``scanpy.pp.neighbors()``.
    neighbors_kwargs:
        Additional keyword arguments passed to ``scanpy.pp.neighbors()``.
    resolution:
        Resolution passed to ``scanpy.tl.leiden()``. Higher values generally
        produce more clusters.
    key_added:
        Key used by ``scanpy.tl.leiden()`` to store labels in ``adata.obs``.
    leiden_kwargs:
        Additional keyword arguments passed to ``scanpy.tl.leiden()``.
    neighbors_key:
        Namespace used to store the neighbor graph and retrieve it for Leiden.
    random_state:
        Random seed passed to ``scanpy.pp.neighbors()`` and
        ``scanpy.tl.leiden()``.
    overwrite:
        Whether existing Leiden or neighbor-graph outputs may be replaced.

    Returns
    -------
    AnnData
        The input AnnData object, modified in place and returned.
    """
    validate_adata_x(adata)
    check_obs_key_available(adata, key_added=key_added, overwrite=overwrite)

    if neighbors_key in adata.uns and not overwrite:
        raise RecoverableEvaluationStepError(
            f"adata.uns already contains {neighbors_key!r}. "
            "Pass overwrite=True to replace it."
        )
    if resolution <= 0:
        raise ValueError(f"resolution must be > 0, got {resolution}.")

    if n_neighbors < 1:
        raise ValueError(f"n_neighbors must be >= 1, got {n_neighbors}.")

    if n_neighbors >= adata.n_obs:
        raise RecoverableEvaluationStepError(
            "n_neighbors must be smaller than adata.n_obs, got "
            f"n_neighbors={n_neighbors} and n_obs={adata.n_obs}."
        )

    neighbors_kwargs = (
        {} if neighbors_kwargs is None else dict(neighbors_kwargs)
    )
    leiden_kwargs = (
        {} if leiden_kwargs is None else dict(leiden_kwargs)
    )

    sc.pp.neighbors(
        adata,
        n_neighbors=n_neighbors,
        n_pcs=n_pcs,
        use_rep=use_rep,
        metric=metric,
        key_added=None if neighbors_key == "neighbors" else neighbors_key,
        random_state=random_state,
        **neighbors_kwargs,
    )

    # Adopt Scanpy's announced future Leiden defaults explicitly to avoid the
    # FutureWarning while preserving user overrides through leiden_kwargs.
    leiden_kwargs.setdefault("flavor", "igraph")
    leiden_kwargs.setdefault("n_iterations", 2)
    leiden_kwargs.setdefault("directed", False)

    sc.tl.leiden(
        adata,
        resolution=resolution,
        random_state=random_state,
        key_added=key_added,
        neighbors_key=neighbors_key,
        **leiden_kwargs,
    )

    labels = validate_clustering_labels(
        adata.obs[key_added].to_numpy(),
        method_name="Leiden",
        n_observations=adata.n_obs,
        require_integer=False,
    )

    n_clusters = int(pd.unique(labels).size)

    store_clustering_metadata(
        adata,
        key_added=key_added,
        metadata={
            "method": "leiden",
            "n_neighbors": n_neighbors,
            "n_pcs": n_pcs,
            "use_rep": use_rep,
            "metric": metric,
            "neighbors_params": dict(neighbors_kwargs),
            "resolution": resolution,
            "cluster_key": key_added,
            "leiden_params": dict(leiden_kwargs),
            "neighbors_key": neighbors_key,
            "random_state": random_state,
            "n_clusters": n_clusters,
            "adata_x_shape": list(adata.X.shape),
        },
    )

    if n_clusters == 1:
        warnings.warn(
            "Leiden produced only one cluster. Internal clustering metrics "
            "requiring at least two clusters will be unavailable.",
            RuntimeWarning,
            stacklevel=2,
        )

    warn_if_many_clusters(
        cluster_key=key_added,
        n_clusters=n_clusters,
    )

    return adata