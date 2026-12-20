"""Tests for SoilSample.fit: default bounds, NaN handling, and covariance."""

import numpy as np

import pedon as pe
from pedon._params import get_params


def test_gardner_default_param_bounds() -> None:
    """Gardner has default bounds and Brooks has explicit h_b bounds."""
    gardner = get_params(pe.Gardner)
    expected = {
        "k_s": (1.0, 1e-8, 1e8),
        "theta_s": (0.40, 0.05, 1.0),
        "m": (0.05, 1e-4, 2.0),
        "c": (0.1, 1e-4, 5.0),
        "h_b": (1.0, 0.0, 100.0),
    }
    for param, (p_ini, p_min, p_max) in expected.items():
        assert gardner.loc[param, "p_ini"] == p_ini
        assert gardner.loc[param, "p_min"] == p_min
        assert gardner.loc[param, "p_max"] == p_max

    brooks = get_params(pe.Brooks)
    assert brooks.loc["h_b", "p_ini"] == 1.0
    assert brooks.loc["h_b", "p_min"] == 1e-4
    assert brooks.loc["h_b", "p_max"] == 100.0


def test_fit_gardner_default_bounds() -> None:
    """Gardner fits synthetic retention+conductivity data without pbounds."""
    true = pe.Gardner(k_s=25.0, theta_s=0.45, m=0.08, c=0.15, h_b=5.0)
    h = np.logspace(-1, 3, 25)
    theta = true.theta(h)
    k = true.k(h)

    model = pe.SoilSample(h=h, theta=theta, k=k).fit(pe.Gardner)

    params = np.array([model.k_s, model.theta_s, model.m, model.c, model.h_b])
    assert np.all(np.isfinite(params))
    assert np.all(np.isfinite(model.theta(h)))
    assert np.all(np.isfinite(model.k(h)))


def test_fit_nan_masking_matches_zero_weights() -> None:
    """NaN-padded arrays give the same fit as placeholders with zero weights."""
    true = pe.Genuchten(k_s=30.0, theta_r=0.02, theta_s=0.45, alpha=0.03, n=1.6)
    h_theta = np.logspace(0, 3, 10)
    h_k = np.logspace(0, 3, 8)
    theta_vals = true.theta(h_theta)
    k_vals = true.k(h_k)
    n_theta, n_k = len(h_theta), len(h_k)
    h_all = np.concatenate([h_theta, h_k])

    # NaN-padded: theta is NaN where k is measured and vice versa.
    theta_nan = np.concatenate([theta_vals, np.full(n_k, np.nan)])
    k_nan = np.concatenate([np.full(n_theta, np.nan), k_vals])
    fit_nan = pe.SoilSample(h=h_all, theta=theta_nan, k=k_nan).fit(pe.Genuchten)

    # Same data with neutral placeholders (0.0 theta, 1.0 k) and zero weights.
    theta_ph = np.concatenate([theta_vals, np.zeros(n_k)])
    k_ph = np.concatenate([np.ones(n_theta), k_vals])
    weights = np.concatenate(
        [
            np.ones(n_theta),
            np.zeros(n_k),
            np.zeros(n_theta),
            np.ones(n_k),
        ]
    )
    fit_zw = pe.SoilSample(h=h_all, theta=theta_ph, k=k_ph).fit(
        pe.Genuchten, weights=weights
    )

    for param in ("k_s", "theta_r", "theta_s", "alpha", "n", "l"):
        assert np.isclose(
            getattr(fit_nan, param),
            getattr(fit_zw, param),
            rtol=1e-8,
            atol=1e-10,
        ), f"parameter {param} differs between NaN-masked and zero-weighted fit"


def test_fit_returns_covariance() -> None:
    """Fit attaches a covariance matrix with positive diagonal to the model."""
    rng = np.random.default_rng(42)
    true = pe.Genuchten(k_s=30.0, theta_r=0.02, theta_s=0.45, alpha=0.03, n=1.6)
    h = np.logspace(0, 3, 25)
    theta = true.theta(h) + rng.normal(0.0, 0.005, h.size)
    k = true.k(h) * 10.0 ** rng.normal(0.0, 0.05, h.size)

    model = pe.SoilSample(h=h, theta=theta, k=k).fit(pe.Genuchten)

    n_params = len(get_params(pe.Genuchten))
    covariance = model.covariance_
    assert covariance.shape == (n_params, n_params)
    assert np.all(np.diag(covariance) > 0)
    assert model.param_sd_.shape == (n_params,)
    assert np.all(np.isfinite(model.param_sd_))
    assert np.all(model.param_sd_ > 0)
