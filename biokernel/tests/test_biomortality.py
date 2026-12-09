"""Gompertz-Makeham fits over the supplied HMD US cohort series.

The point of these tests is the band. Ages 40-80 are shared by many cohorts;
each cohort's own observation window is not, because US registration starts in
1933. The band-restricted slope trend is positive; the unbanded cross-cohort
comparison must be refused rather than silently computed.
"""

import warnings

import pytest

from enigma_engine import biomortality as bm


def test_data_loads_and_carries_the_band_flag():
    rows = bm.load_death_rates()
    assert rows
    assert bm.DATA_PATH.exists()
    banded = [r for r in rows if r["in_common_band_40_80"]]
    assert banded
    assert all(bm.COMMON_BAND[0] <= r["age_lo"] <= bm.COMMON_BAND[1] for r in banded)


def test_fit_recovers_known_parameters_on_synthetic_rates():
    A, B, b = 0.002, 1e-4, 0.085
    ages = list(range(40, 85, 5))
    rates = [A + B * pow(2.718281828459045, b * a) for a in ages]
    fa, fb, fbb = bm.fit_gompertz_makeham(ages, rates)
    assert fa == pytest.approx(A, rel=0.05)
    assert fb == pytest.approx(B, rel=0.05)
    assert fbb == pytest.approx(b, rel=0.01)


def test_band_restricted_fits_are_tagged_supplied():
    fits = bm.fit_all_cohorts()
    assert len(fits) >= 5
    for f in fits:
        assert f.tier == "supplied"
        assert f.basis == "hmd_us_cohort_5x5:in_common_band_40_80"
        assert f.band == "in_common_band_40_80"
        assert (f.age_lo, f.age_hi) == bm.COMMON_BAND
        assert f.n == bm.COMMON_BAND_AGE_GROUPS
        assert f.b > 0 and f.b_loglinear > 0
        assert 4.0 < f.doubling_time_loglinear_years < 20.0


def test_slope_trend_is_positive_in_the_common_band():
    """r > 0 across cohorts within 40-80 (PROVENANCE reports r = +0.83)."""
    trend = bm.slope_trend(bm.fit_all_cohorts(sex="total"))
    assert trend["r"] > 0.5
    assert trend["band"] == "in_common_band_40_80"
    assert trend["tier"] == "supplied"
    assert trend["basis"] == "hmd_us_cohort_5x5:in_common_band_40_80"
    # The spread narrows in the band; the naive fit shows a ~14-fold spread.
    assert trend["b_spread"] < 1.5
    assert 8.0 < trend["median_doubling_time_years"] < 11.0


def test_unbanded_cross_cohort_fit_is_refused():
    with pytest.raises(bm.BandRefused) as exc:
        bm.fit_all_cohorts(band="own_window")
    assert "cross-cohort" in str(exc.value)

    with pytest.raises(bm.BandRefused):
        bm.fit_cohort("1910-1914", band="own_window")


def test_explicit_override_warns_and_is_tagged_as_mixed_band():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = bm.fit_cohort("1910-1914", band="own_window", allow_mixed_band=True)
    assert any(issubclass(w.category, bm.MixedBandWarning) for w in caught)
    assert fit.band == "own_window"
    assert fit.basis == bm.OWN_WINDOW_BASIS
    assert fit.tier == "supplied"
    assert fit.n > bm.COMMON_BAND_AGE_GROUPS


def test_unbanded_cross_cohort_trend_is_the_truncation_artefact():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", bm.MixedBandWarning)
        fits = bm.fit_all_cohorts(
            band="own_window", allow_mixed_band=True, min_points=6,
        )
    trend = bm.slope_trend(fits)
    assert trend["basis"] == bm.OWN_WINDOW_BASIS
    # Sign flip against the band-restricted fit: this is the artefact, and it is
    # why the band is the default.
    assert trend["r"] < bm.slope_trend(bm.fit_all_cohorts(sex="total"))["r"]


def test_bad_arguments_are_rejected():
    with pytest.raises(ValueError):
        bm.fit_cohort("1910-1914", band="ages_20_85")
    with pytest.raises(ValueError):
        bm.fit_cohort("1910-1914", sex="other")
    with pytest.raises(ValueError):
        bm.fit_gompertz_makeham([40, 45, 50], [0.01, 0.02, 0.03])
    with pytest.raises(ValueError):
        bm.fit_cohort("1852-1854")
