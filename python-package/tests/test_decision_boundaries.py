"""Public-API checks for decisions at a boundary and the R acceptance example."""

import math

import numpy as np
import pytest

from eville import ev_calibration, ev_prior, ev_ttest


@pytest.mark.parametrize("method, column", [("Ville", "p_ville"), ("eVille", "p_eville")])
def test_equality_at_first_look_counts_as_rejection(method, column):
    x = [2.0, 3.0]
    prior = ev_prior("gaussian")
    cal = ev_calibration(prior, method="deterministic")

    def fit_at(alpha):
        return ev_ttest(x, prior=prior, calibration=cal, alpha=alpha)

    p = float(fit_at(0.05).path[column].iloc[0])
    assert 0.0 < p < 1.0
    assert fit_at(p).stopping_times[method] == 2
    assert fit_at(math.nextafter(p, 0.0)).stopping_times[method] is None


def test_calibration_lower_bound_equal_to_alpha_warns_without_rejecting():
    x = [2.0, 3.0]
    prior = ev_prior("gaussian", location=1, scale=1)
    cal = ev_calibration(prior, method="deterministic", tolerance=1e-3)
    path = ev_ttest(x, prior=prior, calibration=cal).path
    lower = float(path["calibration_lower"].iloc[0])
    assert 0 < lower < path["p_eville"].iloc[0] < 1
    with pytest.warns(RuntimeWarning, match="bracket straddles alpha"):
        fit = ev_ttest(x, prior=prior, calibration=cal, alpha=lower)
    assert fit.calibration_ambiguous_n == (2,)
    assert fit.stopping_times["eVille"] is None


@pytest.mark.parametrize("argument", ["observations", "null_t"])
def test_masked_values_cannot_be_used_as_observations_or_calibration_draws(argument):
    x = np.ma.array([-1.0, 0.0, 1.0], mask=[False, True, False])
    prior = ev_prior("gaussian")
    with pytest.raises(ValueError, match="masked"):
        if argument == "observations":
            ev_ttest(x, prior=prior, calibration_method="deterministic")
        else:
            ev_calibration(prior, method="monte_carlo", null_t=x)


def test_myeloid_stopping_times_match_r_acceptance_fixture():
    # RPL38 scores in ascending ModelID order, using the R fixture's precision.
    x = [
        -1.380266, -2.145474, -1.582594, -2.657914, -1.217929,
        -1.053355, -1.876488, -1.416731, -2.050196, -1.623992,
        -1.453196, -1.941555, -2.143044, -0.972360, -1.698510,
    ]
    prior = ev_prior("gaussian", location=-7.73753662, scale=1.33929556,
                     alternative="less")
    fit = ev_ttest(x, prior=prior, mu=0, alpha=0.05,
                   calibration_method="deterministic")
    assert fit.path["n"].tolist() == list(range(2, 16))
    assert fit.stopping_times == {"eVille": 3, "Ville": 7}


def test_relative_mc_bracket_at_small_probability():
    # Fixed Cauchy quantiles, not a random sample; compare to the exact same-draw mean.
    u = np.tan(np.pi * ((np.arange(129) + 0.5) / 129 - 0.5))
    prior = ev_prior("gaussian", location=0, scale=1)
    cal = ev_calibration(prior, null_t=u, tolerance=1e-8)
    c = 1e8
    m2 = math.sqrt(3) / (1 + 2 / (1 + u**2))
    expected = np.minimum(1, m2 / c).mean()
    r = cal.evaluate(math.log(c), relative_tolerance=1e-3)
    assert r["mc_lower"] <= expected + 1e-14
    assert r["mc_upper"] >= expected - 1e-14
    assert r["mc_upper"] - r["mc_lower"] <= 1.01e-3 * expected + 1e-14
