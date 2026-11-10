import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location(
    "x149_test", Path(__file__).resolve().parents[1] / "experiments/spatial_edge_ablation_x149.py")
X = importlib.util.module_from_spec(spec)
spec.loader.exec_module(X)


def test_pair_error_records_keep_unavailable_and_ineligible_observations_visible():
    raw = np.array([[1., 2., np.nan], [100., 100., 100.]])
    uniform = np.array([[2., np.nan, 5.], [0., 0., 0.]])
    edge = np.array([[1., 2., 5.], [0., 0., 0.]])
    r = X.score_pair_rows(raw, (uniform, edge, uniform, edge), np.array([True, False]))
    assert r.n_observed.tolist() == [2, 0]
    assert r.n_uniform.tolist() == [1, 0] and r.n_edge.tolist() == [2, 0]
    assert r.n_common.tolist() == [1, 0]
    assert r.sse_uniform.tolist() == [1., 0.] and r.sse_edge.tolist() == [0., 0.]


def test_real_spatial_fit_cannot_start_without_hosted_colab(monkeypatch):
    monkeypatch.setattr(X, "hosted_colab", lambda: False)
    monkeypatch.setattr("sys.argv", ["spatial_edge_ablation_x149"])
    with pytest.raises(RuntimeError, match="hosted Colab"):
        X.main()
