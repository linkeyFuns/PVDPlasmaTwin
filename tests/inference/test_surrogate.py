"""Tests for the bounded-domain Chebyshev response surrogate."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.inference.surrogate import (
    ChebyshevResponseSurrogate,
    SurrogateDomainError,
    SurrogateTrainingError,
    benchmark_surrogate_speed,
    evaluate_surrogate_errors,
)


def _analytic(x):
    a, b = float(x[0]), float(x[1])
    return np.array([2.0 + a + 0.4 * b * b, 1.5 + 0.3 * a * b + 0.2 * a, 0.7 + 0.2 * (a - 1.0) ** 2])


def test_chebyshev_surrogate_accuracy_domain_and_metadata():
    surrogate = ChebyshevResponseSurrogate(
        bounds=[(0.0, 2.0), (-1.0, 1.0)],
        output_names=["y1", "y2", "y3"],
        forward_fn=_analytic,
        parameter_names=["a", "b"],
        node_count=4,
        log_outputs=False,
    )
    assert not surrogate.is_trained
    with pytest.raises(SurrogateTrainingError):
        surrogate.predict([1.0, 0.0])
    surrogate.train()
    assert surrogate.is_trained
    meta = surrogate.metadata()
    assert meta["kind"] == "chebyshev_response_surface"
    assert meta["n_training_nodes"] == 16
    assert meta["node_count_per_dimension"] == 4
    assert meta["parameter_names"] == ["a", "b"]
    rng = np.random.default_rng(1)
    for _ in range(10):
        x = np.array([rng.uniform(0.0, 2.0), rng.uniform(-1.0, 1.0)])
        pred = surrogate.predict(x)
        truth = _analytic(x)
        assert np.max(np.abs(pred - truth) / np.abs(truth)) < 1.0e-6
    assert surrogate.in_domain([2.0, 1.0]) and surrogate.in_domain([0.0, -1.0])
    assert not surrogate.in_domain([2.1, 0.0]) and not surrogate.in_domain([1.0, 1.1])
    with pytest.raises(SurrogateDomainError):
        surrogate.predict([2.5, 0.0])
    with pytest.raises(ValueError):
        surrogate.predict([1.0])
    with pytest.raises(ValueError):
        surrogate.predict([np.nan, 0.0])


def test_surrogate_fallback_log_outputs_and_errors():
    def positive_fn(x):
        return np.array(
            [2.0 + x[0] + 0.2 * x[1] ** 2, 2.0 + 0.3 * x[0] * x[1], 2.0 + 0.5 * x[0] ** 2 + 0.3 * x[1] ** 2]
        )

    surrogate = ChebyshevResponseSurrogate(
        bounds=[(-1.0, 1.0), (-0.5, 0.5)],
        output_names=["p1", "p2", "p3"],
        forward_fn=positive_fn,
        node_count=4,
        log_outputs=True,
    ).train()
    x = np.array([0.2, -0.1])
    pred = surrogate.predict(x)
    truth = positive_fn(x)
    assert np.max(np.abs(pred - truth) / truth) < 5.0e-3
    # Outside domain: raises, or uses fallback and reports surrogate not used.
    with pytest.raises(SurrogateDomainError):
        surrogate.predict([2.0, 0.0])
    fallback, used = surrogate.predict_with_fallback([2.0, 0.0], positive_fn)
    assert used is False
    np.testing.assert_allclose(fallback, positive_fn([2.0, 0.0]))
    inside, used_inside = surrogate.predict_with_fallback([0.2, -0.1], positive_fn)
    assert used_inside is True
    np.testing.assert_allclose(inside, pred)
    with pytest.raises(ValueError):
        ChebyshevResponseSurrogate([(1.0, 0.0)], ["y"], positive_fn)
    with pytest.raises(ValueError):
        ChebyshevResponseSurrogate([(0.0, 1.0)], [], positive_fn)
    with pytest.raises(ValueError):
        ChebyshevResponseSurrogate([(0.0, 1.0)], ["y"], positive_fn, node_count=1)
    with pytest.raises(TypeError):
        ChebyshevResponseSurrogate([(0.0, 1.0)], ["y"], "not-callable")
    with pytest.raises(SurrogateTrainingError):
        ChebyshevResponseSurrogate(
            bounds=[(-1.0, 1.0)], output_names=["y"], forward_fn=lambda x: np.array([float(x[0])]), node_count=3, log_outputs=True
        ).train()
    with pytest.raises(SurrogateTrainingError):
        ChebyshevResponseSurrogate(
            bounds=[(-1.0, 1.0)], output_names=["y"], forward_fn=lambda x: np.array([1.0, 2.0]), node_count=3
        ).train()
    with pytest.raises(SurrogateTrainingError):
        ChebyshevResponseSurrogate(
            bounds=[(-1.0, 1.0)], output_names=["y"], forward_fn=lambda x: (_ for _ in ()).throw(ValueError("boom")), node_count=3
        ).train()


def test_error_report_and_speed_benchmark():
    surrogate = ChebyshevResponseSurrogate(
        bounds=[(0.0, 2.0), (-1.0, 1.0)],
        output_names=["y1", "y2", "y3"],
        forward_fn=_analytic,
        node_count=3,
        log_outputs=False,
    ).train()
    points = [[0.5, -0.5], [1.0, 0.2], [1.6, 0.7]]
    errors = evaluate_surrogate_errors(surrogate, points, _analytic)
    assert len(errors) == 3
    assert list(errors["test_index"]) == [0, 1, 2]
    assert all(errors[f"rel_error_{name}"].max() < 1.0e-3 for name in surrogate.output_names)
    speed = benchmark_surrogate_speed(surrogate, _analytic, points, n_surrogate_evaluations=20, n_physics_evaluations=5)
    assert speed.n_surrogate_evaluations == 20 and speed.n_physics_evaluations == 5
    assert speed.surrogate_per_eval_s > 0.0 and speed.physics_per_eval_s > 0.0
    assert speed.speedup > 0.0
    with pytest.raises(ValueError):
        benchmark_surrogate_speed(surrogate, _analytic, [[0.5]])
