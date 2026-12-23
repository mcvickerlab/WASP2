"""Test-only numerical reference for the opt-in bounded linear estimator."""

import numpy as np
from scipy.optimize import OptimizeResult, minimize, minimize_scalar
from scipy.special import betaln, digamma


def bounded_fit(fun, x0, args, **kwargs):
    """Independently optimize endpoint logits with an analytic beta score."""
    k, n = (np.asarray(x, dtype=float) for x in args)
    span = np.ptp(n)
    t = (n - n.min()) / max(span, 1)
    design = np.column_stack([1 - t, t])

    def loss(ends):
        a = 0.5 * np.exp(-(design @ ends))
        ll = betaln(k + a, n - k + a) - betaln(a, a)
        grad = (
            digamma(k + a)
            + digamma(n - k + a)
            - 2 * digamma(n + 2 * a)
            - 2 * digamma(a)
            + 2 * digamma(2 * a)
        )
        return -ll.sum(), (a * grad) @ design

    def constant(z):
        return loss([z, z])[0]

    scalar = minimize_scalar(constant, method="bounded", bounds=(-10, 10))
    if not scalar.success or not np.isfinite(scalar.fun):
        raise RuntimeError("constant reference fit did not converge")
    best = min([-10, scalar.x, 10], key=constant)
    candidates = [np.array([best, best])]
    if span:
        for start in ([best, best], [-6, -2], [-2, -6], [-4, -4]):
            result = minimize(
                loss,
                start,
                jac=True,
                method="L-BFGS-B",
                bounds=[(-10, 10)] * 2,
                options={"ftol": 1e-14, "gtol": 1e-9},
            )
            if result.success and np.isfinite(result.fun) and np.isfinite(result.x).all():
                candidates.append(result.x)
        if len(candidates) == 1:
            raise RuntimeError("no bounded reference fit converged")
    left, right = min(candidates, key=lambda ends: loss(ends)[0])
    slope = (right - left) / span if span else 0.0
    return OptimizeResult(x=np.array([left - n.min() * slope, slope]), success=True)


def select_linear_fit(modules):
    """Keep archive inference, changing only its nuisance fit for research builds."""
    if research_build():
        modules["as_analysis"].minimize = bounded_fit


def research_build():
    import wasp2_rust

    return getattr(wasp2_rust, "RESEARCH_LINEAR", False)


def align_symmetric_modes(reference, observed, markers):
    """The unphased mixture is invariant to reflection when its anchor is balanced.

    Check the independent estimate up to reflection only in this case. Leave
    likelihoods, p-values, BH, identities and all counts untouched.
    """
    anchor = markers.drop_duplicates("region").set_index("region")
    balanced = anchor.index[anchor.ref_count == anchor.alt_count]
    actual = reference.region.map(observed.set_index("region").mu)
    reflected = (
        reference.region.isin(balanced)
        & np.isclose(1 - reference.mu, actual, rtol=5e-5, atol=5e-5)
        & ~np.isclose(reference.mu, actual, rtol=5e-5, atol=5e-5)
    )
    reference.loc[reflected, "mu"] = 1 - reference.loc[reflected, "mu"]
