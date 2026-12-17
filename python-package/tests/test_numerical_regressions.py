"""Regression tests for the sample variance, radial integral, and Gaussian tail."""

import math

import pytest
from scipy.stats import t as student_t

from eville import ev_log_evidence, ev_log_mixture, ev_prior, ev_prior_density
from eville import ev_ttest, t_statistic


def test_null_shift_preserves_sample_variance_in_all_entry_points():
    x, mu = [0.0, 1.0], 1e16
    # With two observations, t = (x[0] + x[1] - 2*mu) / abs(x[1] - x[0]).
    expected = -2e16
    assert t_statistic(x, mu=mu) == pytest.approx(expected, rel=2e-15)
    prior = ev_prior("gaussian")
    log_m = ev_log_mixture(expected, 2, prior)
    assert ev_log_evidence(x, prior=prior, mu=mu) == pytest.approx(log_m)
    fit = ev_ttest(x, prior=prior, mu=mu, calibration_method="deterministic")
    assert fit.path["log_evidence"].iloc[0] == pytest.approx(log_m)


def test_small_difference_at_large_null_and_opposite_extremes():
    assert t_statistic([1e16, 1e16 + 2], mu=1e16) == pytest.approx(1.0)
    assert t_statistic([-1e308, 1e308], mu=1e308) == pytest.approx(-1.0)
    with pytest.raises(ValueError, match="Positive sample variance"):
        t_statistic([1.0, 1.0], mu=1e16)


@pytest.mark.parametrize("side, t", [("greater", -20.0), ("less", 20.0)])
def test_directional_gaussian_against_closed_form(side, t):
    n, s = 1000, 1.0
    v = n - 1
    w = math.sqrt(1 + n*s*s)
    oriented = t if side == "greater" else -t
    q = n*s*oriented / math.hypot(w * math.sqrt(v), t)
    # Ratio of the scaled and ordinary t densities, times the sign probability.
    expected = (math.log(2 / w) + student_t.logpdf(t / w, v)
                - student_t.logpdf(t, v) + student_t.logcdf(q, n))
    prior = ev_prior("gaussian", location=0, scale=s, alternative=side)
    assert ev_log_mixture(t, n, prior) == pytest.approx(expected, abs=1e-9, rel=0)


@pytest.mark.parametrize("side, sign", [("greater", 1), ("less", -1)])
def test_conditioning_on_extreme_gaussian_tail(side, sign):
    a = 1e8
    prior = ev_prior("gaussian", location=-sign*a, scale=1, alternative=side)
    # Normal hazard at a is a*(1+O(a^-2)); at 1/a the log density is log(a)-1+O(a^-2).
    assert ev_prior_density(sign / a, prior, log=True) == pytest.approx(
        math.log(a) - 1, abs=1e-12, rel=0)
    assert ev_prior_density(-sign / a, prior) == 0
    # At t=0, n=2 the likelihood ratio is exp(-theta**2).
    # The conditional prior has E[theta**2] = O(a^-2), so log evidence is nearly zero.
    assert ev_log_mixture(0.0, 2, prior) == pytest.approx(0.0, abs=1e-12)
