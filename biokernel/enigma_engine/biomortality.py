"""Gompertz-Makeham mortality fitting over the HMD US cohort series.

Data
----
`supplied/mortality/hmd_us_cohort_death_rates.csv` - Human Mortality Database,
United States, cohort 5x5 death rates, supplied by the operator. Every number
this module returns is therefore **tier `supplied`** (measured), with
basis `hmd_us_cohort_5x5:in_common_band_40_80` when the default band is used.

The band is the whole point
---------------------------
US death registration reached national coverage only in 1933, so each cohort is
observed over a different slice of the age range (see `PROVENANCE.md`). Fitting
each cohort over its own window and comparing cohorts measures which part of the
curve happened to be visible, not how mortality changed: the Gompertz slope then
appears to collapse (r < 0 against birth year). Restricted to the band many
cohorts share, ages 40-80, the trend reverses to r > 0.

So `in_common_band_40_80` is enforced by default. A cross-cohort comparison on
mixed, per-cohort windows is **refused** unless the caller explicitly passes
`band="own_window"` together with `allow_mixed_band=True`, which emits a
`MixedBandWarning`. This is a guard on interpretation, not a circumference
check, and the refusal carries its reason.

Model
-----
mu(age) = A + B * exp(b * age), fitted by non-linear least squares on the
log of the rate (so relative error is what is minimised, as mortality rates span
orders of magnitude). Doubling time is ln(2) / b.

Simulation-only rules apply: this is a mortality series and carries no protocol,
reagent or dose.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

__all__ = [
    "MixedBandWarning",
    "BandRefused",
    "GMFit",
    "DATA_PATH",
    "TIER",
    "BAND_BASIS",
    "OWN_WINDOW_BASIS",
    "COMMON_BAND",
    "load_death_rates",
    "fit_gompertz_makeham",
    "fit_cohort",
    "fit_all_cohorts",
    "gompertz_slope",
    "slope_trend",
]

#: Repo-relative location of the supplied series (package lives at
#: biokernel/enigma_engine, the data at biokernel/supplied/mortality).
DATA_PATH = Path(__file__).resolve().parents[1] / "supplied" / "mortality" / "hmd_us_cohort_death_rates.csv"

TIER = "supplied"
BAND_BASIS = "hmd_us_cohort_5x5:in_common_band_40_80"
OWN_WINDOW_BASIS = "hmd_us_cohort_5x5:own_window_mixed_band"

#: Ages 40-80 inclusive: the band flagged in the supplied file.
COMMON_BAND: Tuple[int, int] = (40, 80)

#: Age groups in the common band; a cohort with fewer than this is truncated.
COMMON_BAND_AGE_GROUPS = 9

SEXES = ("female", "male", "total")


class MixedBandWarning(UserWarning):
    """Raised as a warning when a fit leaves the common band on purpose."""


class BandRefused(ValueError):
    """Refusal: a cross-cohort comparison was asked for on mixed bands."""


@dataclass
class GMFit:
    """One Gompertz-Makeham fit. Every field carries its tier and basis."""

    cohort: str
    mid: float
    sex: str
    A: float
    B: float
    b: float
    b_loglinear: float
    doubling_time_years: float
    doubling_time_loglinear_years: float
    n: int
    age_lo: int
    age_hi: int
    band: str
    tier: str = TIER
    basis: str = BAND_BASIS

    def as_dict(self) -> Dict[str, object]:
        return asdict(self)


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #

def load_death_rates(path: Optional[Path] = None) -> List[Dict[str, object]]:
    """Read the supplied CSV into plain rows (no pandas dependency).

    Numeric fields are floats or None; `observed` and `in_common_band_40_80`
    are bools. Nothing is imputed: a blank rate stays absent.
    """
    import csv

    src = Path(path) if path is not None else DATA_PATH
    if not src.exists():
        raise FileNotFoundError(f"supplied mortality series not found: {src}")
    rows: List[Dict[str, object]] = []
    with open(src, newline="", encoding="utf-8") as fh:
        for raw in csv.DictReader(fh):
            row: Dict[str, object] = {
                "cohort": raw["cohort"].strip(),
                "mid": float(raw["mid"]),
                "age_lo": int(raw["age_lo"]),
                "observed": raw["observed"].strip().lower() == "true",
                "window_age_lo": int(raw["window_age_lo"]),
                "window_age_hi": int(raw["window_age_hi"]),
                "in_common_band_40_80": raw["in_common_band_40_80"].strip().lower() == "true",
            }
            for sex in SEXES:
                val = (raw.get(sex) or "").strip()
                row[sex] = float(val) if val else None
            rows.append(row)
    return rows


def _select(
    rows: Sequence[Dict[str, object]],
    cohort: str,
    sex: str,
    band: str,
) -> List[Dict[str, object]]:
    if sex not in SEXES:
        raise ValueError(f"sex must be one of {SEXES}, got {sex!r}")
    out = []
    for r in rows:
        if r["cohort"] != cohort or r[sex] is None or not r["observed"]:
            continue
        if r[sex] <= 0:
            continue
        if band == "in_common_band_40_80" and not r["in_common_band_40_80"]:
            continue
        out.append(r)
    return out


# --------------------------------------------------------------------------- #
# Fitting
# --------------------------------------------------------------------------- #

def gompertz_slope(ages: Sequence[float], rates: Sequence[float]) -> float:
    """Plain Gompertz slope: OLS of log(mu) on age. The cross-cohort statistic.

    In a nine-point band the Makeham term A is only weakly identified, and its
    estimation noise leaks into b. This two-parameter slope is the stable
    summary, and it is what reproduces the supplied PROVENANCE's common-band
    result (r = +0.83 against birth year, spread ~1.18x).
    """
    x = np.asarray(ages, dtype=float)
    y = np.log(np.asarray(rates, dtype=float))
    slope, _ = np.polyfit(x, y, 1)
    return float(slope)


def fit_gompertz_makeham(ages: Sequence[float], rates: Sequence[float]) -> Tuple[float, float, float]:
    """Fit mu = A + B*exp(b*age) by least squares on log(mu). Deterministic.

    Starts from a Gompertz-only linear fit of log(mu) on age with A = 0, then
    refines A, B, b with a damped Gauss-Newton pass. No randomness, no RNG seed.
    """
    x = np.asarray(ages, dtype=float)
    y = np.asarray(rates, dtype=float)
    if x.size < 4:
        raise ValueError(f"need at least 4 age groups for a 3-parameter fit, got {x.size}")

    slope, intercept = np.polyfit(x, np.log(y), 1)
    theta = np.array([max(float(y.min()) * 0.5, 1e-6), math.exp(intercept), float(slope)])

    def resid(t):
        A, B, b = t
        mu = A + B * np.exp(b * x)
        mu = np.clip(mu, 1e-12, None)
        return np.log(mu) - np.log(y)

    lam = 1e-3
    cost = float(np.sum(resid(theta) ** 2))
    for _ in range(200):
        A, B, b = theta
        mu = np.clip(A + B * np.exp(b * x), 1e-12, None)
        e = np.exp(b * x)
        J = np.column_stack([1.0 / mu, e / mu, B * x * e / mu])
        r = np.log(mu) - np.log(y)
        try:
            step = np.linalg.solve(J.T @ J + lam * np.eye(3), -(J.T @ r))
        except np.linalg.LinAlgError:
            break
        cand = theta + step
        cand[0] = max(cand[0], 0.0)
        cand[1] = max(cand[1], 1e-12)
        new_cost = float(np.sum(resid(cand) ** 2))
        if new_cost < cost:
            theta, cost, lam = cand, new_cost, max(lam * 0.3, 1e-9)
        else:
            lam *= 10.0
            if lam > 1e9:
                break
    A, B, b = (float(theta[0]), float(theta[1]), float(theta[2]))
    return A, B, b


def fit_cohort(
    cohort: str,
    sex: str = "total",
    rows: Optional[Sequence[Dict[str, object]]] = None,
    band: str = "in_common_band_40_80",
    allow_mixed_band: bool = False,
    min_points: int = 4,
) -> GMFit:
    """Fit one cohort. Band-restricted by default; result is tier `supplied`."""
    if band not in ("in_common_band_40_80", "own_window"):
        raise ValueError("band must be 'in_common_band_40_80' or 'own_window'")
    if band == "own_window" and not allow_mixed_band:
        raise BandRefused(
            "Refused: band='own_window' fits this cohort over its own observation "
            "window, which is not comparable across cohorts (US registration "
            "starts 1933). Pass allow_mixed_band=True to override explicitly."
        )
    if band == "own_window":
        warnings.warn(
            f"cohort {cohort}: fitted on its own window, not {COMMON_BAND[0]}-{COMMON_BAND[1]}; "
            "do not compare this fit across cohorts",
            MixedBandWarning,
            stacklevel=2,
        )
    data = load_death_rates() if rows is None else rows
    sel = _select(data, cohort, sex, band)
    if len(sel) < max(4, int(min_points)):
        raise ValueError(
            f"cohort {cohort!r} has {len(sel)} usable age groups in band {band!r}; "
            f"need at least {max(4, int(min_points))}"
        )
    ages = [float(r["age_lo"]) for r in sel]
    rates = [float(r[sex]) for r in sel]
    A, B, b = fit_gompertz_makeham(ages, rates)
    b_ll = gompertz_slope(ages, rates)
    return GMFit(
        cohort=cohort,
        mid=float(sel[0]["mid"]),
        sex=sex,
        A=A,
        B=B,
        b=b,
        b_loglinear=b_ll,
        doubling_time_years=float(math.log(2.0) / b) if b > 0 else float("inf"),
        doubling_time_loglinear_years=float(math.log(2.0) / b_ll) if b_ll > 0 else float("inf"),
        n=len(sel),
        age_lo=int(min(ages)),
        age_hi=int(max(ages)),
        band=band,
        tier=TIER,
        basis=BAND_BASIS if band == "in_common_band_40_80" else OWN_WINDOW_BASIS,
    )


def fit_all_cohorts(
    sex: str = "total",
    rows: Optional[Sequence[Dict[str, object]]] = None,
    band: str = "in_common_band_40_80",
    allow_mixed_band: bool = False,
    min_points: int = COMMON_BAND_AGE_GROUPS,
) -> List[GMFit]:
    """Fit every cohort with enough points. Cross-cohort, so the band is enforced.

    `min_points` defaults to the full common band (9 groups), i.e. only
    cohorts observed across all of 40-80 enter a cross-cohort comparison.
    """
    if band == "own_window" and not allow_mixed_band:
        raise BandRefused(
            "Refused: a cross-cohort comparison on per-cohort windows compares "
            "different parts of the mortality curve, not different mortality. "
            "Use band='in_common_band_40_80', or pass allow_mixed_band=True and "
            "state the band you used."
        )
    data = load_death_rates() if rows is None else rows
    seen: List[str] = []
    for r in data:
        if r["cohort"] not in seen:
            seen.append(str(r["cohort"]))
    fits: List[GMFit] = []
    for cohort in seen:
        try:
            fits.append(fit_cohort(
                cohort, sex=sex, rows=data, band=band,
                allow_mixed_band=allow_mixed_band, min_points=min_points,
            ))
        except ValueError:
            continue
    return fits


def slope_trend(fits: Sequence[GMFit], attr: str = "b_loglinear") -> Dict[str, object]:
    """Pearson r of the Gompertz slope against cohort mid-year.

    `attr` selects the slope: `b_loglinear` (default, the two-parameter
    Gompertz slope, the statistic that is stable across cohorts in a nine-point
    band) or `b` (the Makeham-adjusted slope, noisier in a narrow band).

    In the common band this is positive (the supplied PROVENANCE reports
    r = +0.83 for well-observed cohorts); on mixed per-cohort windows it is
    negative, which is the truncation artefact, not a mortality trend.
    """
    if len(fits) < 3:
        raise ValueError("need at least 3 fits for a trend")
    if attr not in ("b", "b_loglinear"):
        raise ValueError("attr must be 'b' or 'b_loglinear'")
    x = np.array([f.mid for f in fits], dtype=float)
    y = np.array([getattr(f, attr) for f in fits], dtype=float)
    r = float(np.corrcoef(x, y)[0, 1])
    bands = sorted({f.band for f in fits})
    return {
        "r": r,
        "slope_field": attr,
        "n_cohorts": len(fits),
        "b_min": float(y.min()),
        "b_max": float(y.max()),
        "b_spread": float(y.max() / y.min()) if y.min() > 0 else float("inf"),
        "median_doubling_time_years": float(np.median([
            f.doubling_time_loglinear_years if attr == "b_loglinear" else f.doubling_time_years
            for f in fits
        ])),
        "band": bands[0] if len(bands) == 1 else "mixed",
        "tier": TIER,
        "basis": BAND_BASIS if bands == ["in_common_band_40_80"] else OWN_WINDOW_BASIS,
    }
