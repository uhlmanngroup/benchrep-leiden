"""Test Leiden clustering without invoking Scanpy's actual backend."""

from unittest.mock import Mock

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from benchrep.evaluation.utils import RecoverableEvaluationStepError
from benchrep_leiden import clustering


@pytest.fixture
def scanpy_stub(monkeypatch):
    def neighbors(data, **kwargs):
        data.uns[kwargs["key_added"] or "neighbors"] = {"test_graph": True}

    def labels(data, **kwargs):
        data.obs[kwargs["key_added"]] = pd.Categorical(
            ["left", "right"] * (data.n_obs // 2)
        )

    backend = Mock()
    backend.pp.neighbors.side_effect = neighbors
    backend.tl.leiden.side_effect = labels

    monkeypatch.setattr(clustering, "sc", backend)
    return backend


def _run_leiden(data, **kwargs):
    return clustering.run_leiden(
        data,
        key_added="custom",
        use_rep="X_other",
        random_state=42,
        n_neighbors=2,
        neighbors_key="custom_graph",
        neighbors_kwargs={"method": "gauss"},
        resolution=0.5,
        leiden_kwargs={"n_iterations": 3},
        **kwargs,
    )


def test_leiden_parameters_outputs_provenance_and_overwrite(scanpy_stub):
    data = ad.AnnData(np.arange(24, dtype=float).reshape(8, 3))
    data.obsm["X_other"] = np.ones((8, 2))
    original = data.X.copy()

    assert _run_leiden(data) is data

    # Verify parameters forwarded to Scanpy.
    call = scanpy_stub.tl.leiden
    params = call.call_args.kwargs
    assert call.call_args.args[0] is data
    assert params["key_added"] == "custom"
    assert params["random_state"] == 42
    assert params["resolution"] == 0.5
    assert params["n_iterations"] == 3
    assert params["flavor"] == "igraph"
    assert params["directed"] is False

    # Verify neighbor graph construction.
    graph_params = scanpy_stub.pp.neighbors.call_args.kwargs
    assert graph_params["use_rep"] == "X_other"
    assert graph_params["key_added"] == params["neighbors_key"] == "custom_graph"
    assert graph_params["method"] == "gauss"
    assert graph_params["n_neighbors"] == 2

    # Verify cluster assignments and provenance.
    provenance = data.uns["benchrep"]["clustering"]["custom"]
    assert provenance["method"] == "leiden"
    assert provenance["use_rep"] == "X_other"
    assert provenance["n_clusters"] == 2
    assert data.obs["custom"].tolist() == ["left", "right"] * 4

    # Verify overwrite protection.
    with pytest.raises(RecoverableEvaluationStepError, match="already contains"):
        _run_leiden(data)

    assert call.call_count == 1
    _run_leiden(data, overwrite=True)
    assert call.call_count == 2

    np.testing.assert_array_equal(data.X, original)


def test_leiden_small_dataset_rejected_before_backend_execution(scanpy_stub):
    with pytest.raises(RecoverableEvaluationStepError, match="smaller than adata.n_obs"):
        _run_leiden(ad.AnnData(np.ones((2, 3))))

    scanpy_stub.pp.neighbors.assert_not_called()
    scanpy_stub.tl.leiden.assert_not_called()