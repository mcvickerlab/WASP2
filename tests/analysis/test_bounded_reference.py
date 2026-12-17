"""Guards for the alternative numerical reference used by research builds."""

import numpy as np
import pandas as pd
import pytest
from scipy.special import expit
from scipy.stats import betabinom
from scripts.research_linear_reference import align_symmetric_modes, bounded_fit


def test_constant_depth_reference():
    k = np.array([2, 4, 6, 12, 16, 18])
    n = np.full_like(k, 20)
    intercept, slope = bounded_fit(None, None, (k, n)).x
    assert slope == 0
    assert -10 <= intercept <= 10
    rho = expit(np.r_[intercept, np.linspace(-10, 10, 5001)])[:, None]
    shape = (1 - rho) / (2 * rho)
    ll = betabinom.logpmf(k, n, shape, shape).sum(axis=1)
    assert ll[0] >= ll[1:].max() - 1e-8


def test_reflection_requires_balanced_anchor_and_complement():
    markers = pd.DataFrame(
        {"region": list("aabbcc"), "ref_count": [6, 3, 7, 6, 6, 3], "alt_count": [6] * 6}
    )
    ref = pd.DataFrame({"region": list("abc"), "mu": [0.25] * 3, "lrt": [1, 2, 3]})
    observed = ref.assign(mu=[0.75, 0.75, 0.8])
    align_symmetric_modes(ref, observed, markers)
    assert ref.mu.tolist() == [0.75, 0.25, 0.25]
    assert ref.lrt.tolist() == [1, 2, 3]


def test_no_converged_reference_fit(monkeypatch):
    from scipy.optimize import OptimizeResult
    from scripts import research_linear_reference

    def fail(*args, **kwargs):
        return OptimizeResult(success=False, x=np.zeros(2))

    monkeypatch.setattr(research_linear_reference, "minimize", fail)
    with pytest.raises(RuntimeError, match="no bounded reference fit"):
        bounded_fit(None, None, ([3, 9], [10, 20]))
