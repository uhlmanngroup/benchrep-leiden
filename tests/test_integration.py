"""Test Leiden execution through BenchRep's plugin discovery mechanism."""

import anndata as ad
import numpy as np
import json

from benchrep import evaluate
from benchrep.assembly.schemas import EvaluationConfig
from benchrep.evaluation.embeddings.clustering import run_leiden

def test_leiden_plugin_integration():
    # Two well-separated groups of observations.
    embeddings = np.array(
        [
            [0.0, 0.0],
            [0.1, 0.0],
            [0.0, 0.1],
            [10.0, 10.0],
            [10.1, 10.0],
            [10.0, 10.1],
        ],
        dtype=np.float32,
    )
    adata = ad.AnnData(X=embeddings.copy())

    result = run_leiden(
        adata,
        n_neighbors=3,
        use_rep="X",
        resolution=0.5,
        random_state=137,
        key_added="custom_leiden",
        neighbors_key="custom_neighbors",
    )

    assert result is adata

    # Verify cluster assignments independently of label ordering.
    labels = adata.obs["custom_leiden"].to_numpy()
    assert len(set(labels[:3])) == 1
    assert len(set(labels[3:])) == 1
    assert labels[0] != labels[3]

    # Verify neighbor graph and clustering provenance.
    assert "custom_neighbors" in adata.uns
    metadata = adata.uns["benchrep"]["clustering"]["custom_leiden"]
    assert metadata["method"] == "leiden"
    assert metadata["n_clusters"] == 2

    np.testing.assert_array_equal(adata.X, embeddings)


def test_leiden_evaluation_workflow(tmp_path):
    # Two well-separated populations.
    rng = np.random.default_rng(137)
    embeddings = np.vstack([
        rng.normal(-5, 0.1, size=(20, 4)),
        rng.normal(5, 0.1, size=(20, 4)),
    ]).astype(np.float32)

    path = tmp_path / "embeddings.h5ad"
    ad.AnnData(X=embeddings).write_h5ad(path)

    config = EvaluationConfig.model_validate({
        "source": {"anndata_path": path},
        "run": {"output_root": tmp_path / "outputs"},
        "reductions": {"pca": {"enabled": False}},
        "clustering": {
            "leiden": {
                "enabled": True,
                "params": {
                    "n_neighbors": 15,
                    "resolution": 0.5,
                    "random_state": 137,
                    "key_added": "custom_leiden",
                },
            },
        },
        "metrics": {
            "embedding": {"enabled": False},
            "clustering": {
                "internal": {
                    "enabled": True,
                    "selected": ["silhouette"],
                },
            },
        },
        "plots": {"enabled": False},
    })

    result = evaluate(config=config)

    assert result.status_report.status == "completed"
    assert result.manifest_path.is_file()

    # Verify exported cluster assignments.
    exported = ad.read_h5ad(result.export_paths.evaluated_anndata_path)
    assert "custom_leiden" in exported.obs
    assert exported.obs["custom_leiden"].nunique() == 2

    # Verify downstream clustering metrics.
    metrics = json.loads(result.export_paths.metrics_json_path.read_text())
    internal = metrics["clustering"]["internal"]["custom_leiden"]
    assert internal["metrics"]["silhouette"]["value"] > 0.9