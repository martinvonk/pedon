"""Tests for grain-size porosity and saturated hydraulic conductivity models."""

import logging
import math

import pytest

from pedon.soil import (
    STANDARD_GRAVITY,
    WATER_KINEMATIC_VISCOSITY_10C,
    SoilSample,
    beyer,
    hazen,
    istomina,
    kozeny_carman,
)


def test_istomina_exact_values_and_monotonicity() -> None:
    """Test Istomina (1957) effective porosity values and monotonic decrease with U."""
    # Uniform grains: U = 1.0 -> 0.255 * (1 + 0.83) = 0.46665
    n_u1 = istomina(d10=2e-4, d60=2e-4)
    assert n_u1 == pytest.approx(0.255 * (1.0 + 0.83), rel=1e-12)

    # Medium sand: U = 2.0 -> 0.255 * (1 + 0.83^2) = 0.4306695
    n_u2 = istomina(d10=2e-4, d60=4e-4)
    assert n_u2 == pytest.approx(0.255 * (1.0 + 0.83**2), rel=1e-12)

    # Poorly sorted: U = 10.0
    n_u10 = istomina(d10=1e-4, d60=1e-3)
    assert n_u10 == pytest.approx(0.255 * (1.0 + 0.83**10), rel=1e-12)

    # Effective porosity strictly decreases as uniformity coefficient U increases
    assert n_u1 > n_u2 > n_u10 > 0.255

    # Scale invariance: Istomina depends only on ratio d60 / d10
    assert istomina(d10=0.2, d60=0.4) == pytest.approx(n_u2, rel=1e-12)


def test_istomina_soilsample_method_and_validation() -> None:
    """Test SoilSample.istomina delegation and input validation errors."""
    sample = SoilSample(d10=2e-4, d60=4e-4)
    assert sample.istomina() == pytest.approx(istomina(2e-4, 4e-4), rel=1e-12)

    with pytest.raises(ValueError, match="requires both 'd10' and 'd60'"):
        SoilSample(d10=2e-4).istomina()

    with pytest.raises(ValueError, match="d10 must be a finite positive"):
        istomina(d10=0.0, d60=4e-4)

    with pytest.raises(ValueError, match="d60 must be a finite positive"):
        istomina(d10=2e-4, d60=-1e-4)

    with pytest.raises(ValueError, match="must be greater than or equal to d10"):
        istomina(d10=4e-4, d60=2e-4)

    with pytest.raises(ValueError, match="d10 must be a finite positive"):
        istomina(d10=math.nan, d60=4e-4)


def test_hazen_exact_values_and_explicit_porosity() -> None:
    """Test Hazen (1892) conductivity with Istomina porosity and explicit n."""
    d10, d60 = 2e-4, 4e-4
    n_ist = istomina(d10, d60)
    expected = (
        (STANDARD_GRAVITY / WATER_KINEMATIC_VISCOSITY_10C)
        * 6e-4
        * (1.0 + 10.0 * (n_ist - 0.26))
        * (d10**2)
    )
    assert hazen(d10, d60) == pytest.approx(expected, rel=1e-12)

    sample = SoilSample(d10=d10, d60=d60)
    assert sample.hazen() == pytest.approx(expected, rel=1e-12)

    # Explicit porosity works without d60 and matches custom fluid viscosity (20 C)
    nu_20c = 1.004e-6
    expected_custom = (
        (STANDARD_GRAVITY / nu_20c) * 6e-4 * (1.0 + 10.0 * (0.38 - 0.26)) * (d10**2)
    )
    assert SoilSample(d10=d10).hazen(n=0.38, nu=nu_20c) == pytest.approx(
        expected_custom, rel=1e-12
    )


def test_hazen_warnings_and_validation(caplog: pytest.LogCaptureFixture) -> None:
    """Test Hazen applicability warnings and validation errors."""
    with caplog.at_level(logging.WARNING):
        hazen(d10=5e-5, d60=3e-4)  # d10 < 1e-4 m and U = 6 >= 5
    messages = [rec.message for rec in caplog.records]
    assert any("outside the Hazen applicability range" in m for m in messages)
    assert any("exceeds the Hazen applicability limit" in m for m in messages)

    with pytest.raises(ValueError, match="requires 'd10'"):
        SoilSample().hazen()

    with pytest.raises(ValueError, match="Either 'd60' or porosity 'n'"):
        hazen(d10=2e-4)

    with pytest.raises(ValueError, match="Porosity n must be between 0 and 1"):
        hazen(d10=2e-4, n=1.0)

    with pytest.raises(ValueError, match="must be greater than 0.16"):
        hazen(d10=2e-4, n=0.16)

    with pytest.raises(ValueError, match="g must be a finite positive"):
        hazen(d10=2e-4, d60=4e-4, g=0.0)

    with pytest.raises(ValueError, match="nu must be a finite positive"):
        hazen(d10=2e-4, d60=4e-4, nu=-1e-6)


def test_beyer_exact_values_and_soilsample() -> None:
    """Test Beyer (1964) / Beyer & Schweiger (1969) conductivity calculation."""
    d10, d60 = 2e-4, 4e-4
    u = d60 / d10
    expected = (
        (STANDARD_GRAVITY / WATER_KINEMATIC_VISCOSITY_10C)
        * 6e-4
        * math.log10(500.0 / u)
        * (d10**2)
    )
    assert beyer(d10, d60) == pytest.approx(expected, rel=1e-12)
    assert SoilSample(d10=d10, d60=d60).beyer() == pytest.approx(expected, rel=1e-12)

    # Higher uniformity coefficient (poorer sorting) reduces K at fixed d10
    assert beyer(d10=2e-4, d60=2e-3) < beyer(d10=2e-4, d60=4e-4)


def test_beyer_warnings_and_validation(caplog: pytest.LogCaptureFixture) -> None:
    """Test Beyer applicability warnings and validation errors."""
    with caplog.at_level(logging.WARNING):
        beyer(d10=1e-3, d60=2.5e-2)  # d10 > 6e-4 m and U = 25 > 20
    messages = [rec.message for rec in caplog.records]
    assert any("outside the Beyer applicability range" in m for m in messages)
    assert any("exceeds the Beyer applicability range" in m for m in messages)

    with pytest.raises(ValueError, match="requires both 'd10' and 'd60'"):
        SoilSample(d10=2e-4).beyer()

    with pytest.raises(ValueError, match="must be less than 500"):
        beyer(d10=1e-4, d60=5e-2)


def test_kozeny_carman_exact_values_and_soilsample() -> None:
    """Test Kozeny (1927)-Carman (1956) conductivity calculation."""
    d10, d60 = 2e-4, 4e-4
    n_ist = istomina(d10, d60)
    expected = (
        (STANDARD_GRAVITY / WATER_KINEMATIC_VISCOSITY_10C)
        * 8.3e-3
        * (n_ist**3 / (1.0 - n_ist) ** 2)
        * (d10**2)
    )
    assert kozeny_carman(d10, d60) == pytest.approx(expected, rel=1e-12)
    assert SoilSample(d10=d10, d60=d60).kozeny_carman() == pytest.approx(
        expected, rel=1e-12
    )

    # Explicit porosity works without d60
    expected_n = (
        (STANDARD_GRAVITY / WATER_KINEMATIC_VISCOSITY_10C)
        * 8.3e-3
        * (0.35**3 / (1.0 - 0.35) ** 2)
        * (d10**2)
    )
    assert SoilSample(d10=d10).kozeny_carman(n=0.35) == pytest.approx(
        expected_n, rel=1e-12
    )


def test_kozeny_carman_warnings_and_validation(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Test Kozeny-Carman applicability warning and validation errors."""
    with caplog.at_level(logging.WARNING):
        kozeny_carman(d10=4e-3, d60=8e-3)  # d10 > 3e-3 m
    assert any(
        "exceeds the Kozeny-Carman applicability limit" in rec.message
        for rec in caplog.records
    )

    with pytest.raises(ValueError, match="requires 'd10'"):
        SoilSample().kozeny_carman()

    with pytest.raises(ValueError, match="Either 'd60' or porosity 'n'"):
        kozeny_carman(d10=2e-4)

    with pytest.raises(ValueError, match="Porosity n must be between 0 and 1"):
        kozeny_carman(d10=2e-4, n=0.0)


def test_physical_agreement_across_models_for_uniform_medium_sand() -> None:
    """Verify Hazen, Beyer, and Kozeny-Carman yield consistent order of magnitude."""
    sample = SoilSample(d10=2e-4, d60=4e-4)
    ks_hazen = sample.hazen()
    ks_beyer = sample.beyer()
    ks_kc = sample.kozeny_carman()

    # Medium sand (d10 = 0.2 mm, U = 2) should yield ~4e-4 to 6.5e-4 m/s
    for ks in (ks_hazen, ks_beyer, ks_kc):
        assert 3e-4 < ks < 8e-4
