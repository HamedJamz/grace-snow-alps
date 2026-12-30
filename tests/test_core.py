"""Unit tests on synthetic data and consistency tests of the included GravIS files."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.era5 import glacier_mask, to_grace_grid  # noqa: E402
from src.grace import PRODUCTS, load_tws, regional_mean  # noqa: E402
from src.smoothing import gaussian_weights, smooth  # noqa: E402
from src.timeseries import (block_bootstrap_trend_sd, fit_seasonal_trend, missing_months,  # noqa: E402
                            to_monthly)


def series(trend=0.0, amp=0.0, phase=0.0, noise=None, n=240):
    t = pd.date_range("2005-01-01", periods=n, freq="MS") + pd.Timedelta(days=14)
    x = 2005 + np.arange(n) / 12 + 14 / 365.25
    y = trend * (x - 2010) + amp * np.cos(2 * np.pi * (x - phase))
    return pd.Series(y if noise is None else y + noise, index=t)


# ---------------------------------------------------------------- time series
def test_fit_recovers_trend_amplitude_and_phase():
    f = fit_seasonal_trend(series(trend=-7.5, amp=60, phase=0.2))
    assert f["trend_per_yr"] == pytest.approx(-7.5, abs=0.05)
    assert f["annual_amp"] == pytest.approx(60, abs=0.5)
    assert f["annual_max_doy"] == pytest.approx(0.2 * 365.25, abs=2)


def ar1(n, r, rng):
    e = rng.normal(size=n)
    for i in range(1, n):
        e[i] += r * e[i - 1]
    return e


def test_trend_errors_match_the_scatter_of_simulated_ar1_series():
    """The formal error is too small for autocorrelated noise; both corrections are close."""
    rng = np.random.default_rng(0)
    fits = [fit_seasonal_trend(series(noise=ar1(240, 0.7, rng))) for _ in range(300)]
    scatter = np.std([f["trend_per_yr"] for f in fits])
    assert np.mean([f["trend_err"] for f in fits]) < 0.6 * scatter
    assert np.mean([f["trend_err_ar1"] for f in fits]) == pytest.approx(scatter, rel=0.2)
    boot = np.mean([block_bootstrap_trend_sd(f, n_boot=200) for f in fits[:60]])
    assert boot == pytest.approx(scatter, rel=0.25)


def test_two_solutions_in_a_month_are_averaged_and_gaps_are_listed():
    t = pd.to_datetime(["2011-09-15", "2011-10-02", "2011-10-31", "2011-12-15"])
    s = pd.Series([1.0, 2.0, 4.0, 5.0], index=t)
    m = to_monthly(s)
    assert m[pd.Period("2011-10", "M")] == 3.0
    assert missing_months(s) == ["2011-11"]


# ---------------------------------------------------------------- grids
def test_to_grace_grid_averages_the_points_of_a_cell():
    lat, lon = np.round(np.arange(47, 49, 0.1), 1), np.round(np.arange(10, 12, 0.1), 1)
    v = np.add.outer(lat, 10 * lon)[None]
    da = xr.DataArray(v, dims=("time", "lat", "lon"), coords={"time": [0], "lat": lat, "lon": lon})
    out = to_grace_grid(da, [47.5, 48.5], [10.5, 11.5])
    assert float(out.sel(lat=47.5, lon=11.5)[0]) == pytest.approx(v[0, :10, 10:].mean())


def test_glacier_mask_needs_permanent_snow():
    swe = xr.DataArray([[10000.0, 0.0], [10000.0, 3000.0]], dims=("time", "x"))
    assert glacier_mask(swe).values.tolist() == [True, False]


def test_smoothing_keeps_constants_and_damps_a_narrow_signal():
    lat, lon = np.arange(40.5, 55), np.arange(0.5, 20)
    assert np.allclose(gaussian_weights(lat, lon, 300).sum(axis=1), 1)
    f = np.zeros((1, len(lat), len(lon)))
    f[0, 7, 10] = 100.0
    da = xr.DataArray(f, dims=("time", "lat", "lon"), coords={"time": [0], "lat": lat, "lon": lon}, name="x")
    peaks = [float(smooth(da, r).max()) for r in (150, 300, 400)]
    assert 100 > peaks[0] > peaks[1] > peaks[2] > 0


def test_regional_mean_uses_area_weights():
    da = xr.DataArray([[[0.0], [1.0]]], dims=("time", "lat", "lon"),
                      coords={"time": [0], "lat": [0.0, 60.0], "lon": [10.0]})
    mask = xr.DataArray([[True], [True]], dims=("lat", "lon"), coords={"lat": da.lat, "lon": da.lon})
    assert float(regional_mean(da, mask)[0]) == pytest.approx(0.5 / 1.5)


# ---------------------------------------------------------------- included data
def test_grace_products_share_grid_units_and_solution_dates():
    a, b = (load_tws(p) for p in PRODUCTS)
    assert np.array_equal(a.lat, b.lat) and np.array_equal(a.lon, b.lon)
    ma = pd.DatetimeIndex(a.time.values).to_period("M")
    mb = pd.DatetimeIndex(b.time.values).to_period("M")
    assert set(map(str, set(ma) ^ set(mb))) == {"2026-08"}
    assert float(a.tws.std()) == pytest.approx(float(b.tws.std()), rel=0.2)     # both in mm
