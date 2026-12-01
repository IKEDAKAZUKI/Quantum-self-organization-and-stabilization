#!/usr/bin/env python3
"""Deterministic evaluation of the existing leakage/repair record bound.

No physical histories, entropy estimators, or statistical allocations are made.
The rational certificate is independent of floating-point transcendental calls.
Run from any directory with Python 3, mpmath, and scipy installed.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
import os
import platform

import mpmath as mp
import scipy
from scipy.integrate import solve_ivp


ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "data/reservoir_correlations"
OUTPUT = Path(os.environ.get("QTP_OUTPUT_DIR", str(ROOT / "reproduced"))) / "reservoir_correlations"
OUT = OUTPUT
A = Fraction(1, 5000)
B = Fraction(2)
K = A + B
C = A * B / K**2
RATE = A * B / K
M = 2688
LATE_TIMES = (400, 500, 600, 800, 1200)
SELECTED_TIMES = (0, 100, *LATE_TIMES)
LOG_TERMS = 192
MP_DPS = 100


def mp_fraction(value: Fraction) -> mp.mpf:
    return mp.mpf(value.numerator) / value.denominator


def display(value: mp.mpf, digits: int = 45) -> str:
    return mp.nstr(value, digits)


def write_csv(name: str, rows: list[dict]) -> None:
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(name: str, value: dict) -> None:
    (OUT / name).write_text(
        json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def outward_decimal(value: Fraction, rounding: str, digits: int = 45) -> str:
    """Directed decimal division of exact integers, in significant digits."""
    with localcontext() as context:
        context.prec = digits
        context.rounding = rounding
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def fraction_record(value: Fraction) -> dict:
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def log10000_enclosure() -> tuple[Fraction, Fraction]:
    # ln(10000) = 8 atanh(9/11). The positive omitted tail is bounded
    # by replacing every denominator by the first omitted denominator.
    z = Fraction(9, 11)
    lower = 8 * sum(
        (z ** (2 * n + 1) / (2 * n + 1) for n in range(LOG_TERMS)),
        Fraction(0),
    )
    remainder_upper = 8 * z ** (2 * LOG_TERMS + 1) / (
        (2 * LOG_TERMS + 1) * (1 - z**2)
    )
    return lower, lower + remainder_upper


def bound_enclosure(
    time: int, log_lower: Fraction, log_upper: Fraction
) -> tuple[Fraction, Fraction]:
    if time == 0:
        return Fraction(0), Fraction(0)
    x = K * time
    if x <= 1:
        raise ValueError("This elementary exponential enclosure requires k t > 1")
    # 0 < exp(-x) < 2^(-floor(x)) follows from exp(1) > 2.
    exp_upper = Fraction(1, 2 ** (x.numerator // x.denominator))
    lower = C * (x - 1) * log_lower
    upper = C * (x - 1 + exp_upper) * log_upper
    return lower, upper


def stable_double(time: float) -> float:
    x = float(K) * time
    if x < 1.0e-3:
        # x + expm1(-x) = sum_{n=2}^infinity (-x)^n/n!.
        term = x * x / 2.0
        terms = [term]
        n = 2
        while term != 0.0:
            n += 1
            term *= -x / n
            terms.append(term)
            if abs(term) <= 1.0e-17 * abs(terms[0]):
                break
        reduced = math.fsum(terms)
    else:
        reduced = x + math.expm1(-x)
    return float(C) * reduced * math.log(float(B / A))


def high_precision(time: mp.mpf | int | str) -> dict:
    t = mp.mpf(time)
    a, b, k = mp_fraction(A), mp_fraction(B), mp_fraction(K)
    log_ratio = mp.log(b / a)
    x = k * t
    leak = a / k * (-mp.expm1(-x))
    expected_repairs = a * b / k**2 * (x + mp.expm1(-x))
    return {
        "leak_probability": leak,
        "expected_repairs_per_cell": expected_repairs,
        "L": expected_repairs * log_ratio,
        "dL_dt": b * leak * log_ratio,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    mp.mp.dps = MP_DPS
    a, b, k = mp_fraction(A), mp_fraction(B), mp_fraction(K)
    log_ratio = mp.log(b / a)
    log_lower, log_upper = log10000_enclosure()
    assert mp_fraction(log_lower) < log_ratio < mp_fraction(log_upper)

    selected = []
    certificates = []
    for time in SELECTED_TIMES:
        values = high_precision(time)
        lower, upper = bound_enclosure(time, log_lower, log_upper)
        if time:
            assert mp_fraction(lower) < values["L"] < mp_fraction(upper)
        else:
            assert values["L"] == lower == upper == 0
        selected.append({
            "time": time,
            "L_nats_per_cell_approx": display(values["L"]),
            "M_times_L_nats_approx": display(M * values["L"]),
            "expected_repairs_per_cell_approx": display(values["expected_repairs_per_cell"]),
            "leak_probability_approx": display(values["leak_probability"]),
            "dL_dt_nats_per_cell_time_approx": display(values["dL_dt"]),
            "L_certified_decimal_lower": outward_decimal(lower, ROUND_FLOOR),
            "L_certified_decimal_upper": outward_decimal(upper, ROUND_CEILING),
            "scope": "analytic lower envelope evaluated deterministically",
        })
        certificates.append({
            "time": time,
            "rational_lower": fraction_record(lower),
            "rational_upper": fraction_record(upper),
            "interval_width_decimal_upper": outward_decimal(upper - lower, ROUND_CEILING),
            "endpoints_strict_for_positive_time": bool(time),
        })
    write_csv("selected_times.csv", selected)
    write_csv("late_checkpoints.csv", [r for r in selected if r["time"] in LATE_TIMES])

    # Dense plotting data include the initial transient and every integer time.
    times = sorted(set([i / 100 for i in range(101)] + list(range(1201))))
    dense = []
    double_errors = []
    double_relative_errors = []
    for time in times:
        exact_reference = high_precision(str(time))
        value = stable_double(time)
        absolute_error = abs(mp.mpf(value) - exact_reference["L"])
        double_errors.append(absolute_error)
        if time:
            double_relative_errors.append(absolute_error / exact_reference["L"])
        dense.append({
            "time": f"{time:g}",
            "L_nats_per_cell_approx": f"{value:.17g}",
            "M_times_L_nats_approx": f"{M * value:.17g}",
            "dL_dt_nats_per_cell_time_approx": f"{float(exact_reference['dL_dt']):.17g}",
        })
    assert all(float(dense[i + 1]["L_nats_per_cell_approx"]) >=
               float(dense[i]["L_nats_per_cell_approx"]) for i in range(len(dense) - 1))
    write_csv("analytic_bound_curve.csv", dense)

    # Independent numerical integral of b * ell(t), without the integrated formula.
    quadrature = []
    for time in (0.01, 0.1, 1, 100, *LATE_TIMES):
        t = mp.mpf(str(time))
        knots = sorted(set([mp.mpf(0), min(t, 1 / k), min(t, 10 / k), t]))
        repair_integral = mp.quad(lambda u: b * a / k * (-mp.expm1(-k * u)), knots)
        values = high_precision(str(time))
        error = abs(repair_integral - values["expected_repairs_per_cell"])
        assert error < mp.mpf("1e-90")
        quadrature.append({
            "time": time,
            "expected_repairs_quadrature_approx": display(repair_integral),
            "closed_form_absolute_discrepancy_approx": display(error, 12),
        })
    write_csv("quadrature_check.csv", quadrature)

    # A deterministic two-state master equation provides another computation.
    # y[0] is P(leakage flag = 1), y[1] is the expected repair count.
    ode_times = [0, 0.01, 0.1, 1, 100, *LATE_TIMES]
    solution = solve_ivp(
        lambda _t, y: (float(A) - float(K) * y[0], float(B) * y[0]),
        (0, 1200), (0, 0), method="DOP853", t_eval=ode_times,
        rtol=2e-13, atol=(2e-16, 2e-16), max_step=0.5,
    )
    assert solution.success
    ode_checks = []
    for i, time in enumerate(ode_times):
        values = high_precision(time)
        l_error = abs(mp.mpf(float(solution.y[0, i])) - values["leak_probability"])
        n_error = abs(mp.mpf(float(solution.y[1, i])) - values["expected_repairs_per_cell"])
        L_ode = float(solution.y[1, i]) * math.log(float(B / A))
        L_error = abs(mp.mpf(L_ode) - values["L"])
        assert L_error < mp.mpf("5e-12")
        ode_checks.append({
            "time": time,
            "leak_probability_ODE_approx": f"{solution.y[0, i]:.17g}",
            "expected_repairs_ODE_approx": f"{solution.y[1, i]:.17g}",
            "leak_probability_absolute_discrepancy_approx": display(l_error, 12),
            "expected_repairs_absolute_discrepancy_approx": display(n_error, 12),
            "L_absolute_discrepancy_approx": display(L_error, 12),
        })
    write_csv("ODE_check.csv", ode_checks)

    # Tiny times exercise the series branch and the quadratic initial limit.
    small_time_checks = []
    quadratic_coefficient = a * b * log_ratio / 2
    for text_time in ("1e-2", "1e-4", "1e-6", "1e-8", "1e-10", "1e-12"):
        t = mp.mpf(text_time)
        values = high_precision(t)
        ratio = values["L"] / (quadratic_coefficient * t**2)
        double = stable_double(float(t))
        relative_error = abs(mp.mpf(double) - values["L"]) / values["L"]
        assert relative_error < mp.mpf("5e-13")
        small_time_checks.append({
            "time": text_time,
            "L_nats_per_cell_approx": display(values["L"]),
            "ratio_to_ab_log_b_over_a_t_squared_over_2_approx": display(ratio),
            "stable_double_relative_discrepancy_approx": display(relative_error, 12),
        })
    write_csv("small_time_check.csv", small_time_checks)

    slope = mp_fraction(RATE) * log_ratio
    intercept = -mp_fraction(C) * log_ratio
    lower1200, upper1200 = bound_enclosure(1200, log_lower, log_upper)
    margin = lower1200 - Fraction(2209, 1000)
    assert margin > 0  # Exact rational comparison, the advertised strict certificate.
    old_display = mp.mpf("2.2093398133")
    old_error = abs(high_precision(1200)["L"] - old_display)
    assert old_error < mp.mpf("5e-11")

    write_json("exact_rational_certificate.json", {
        "parameters": {"a": "1/5000", "b": "2", "M": M},
        "bound": "L(t) = ab/(a+b)^2 * ((a+b)t - 1 + exp(-(a+b)t)) * log(b/a)",
        "log_certificate": {
            "identity": "log(10000) = 8 * sum_{n=0}^infinity (9/11)^(2n+1)/(2n+1)",
            "terms": LOG_TERMS,
            "remainder_upper": "8*z^(2N+1)/((2N+1)*(1-z^2)), z=9/11",
            "rational_lower": fraction_record(log_lower),
            "rational_upper": fraction_record(log_upper),
        },
        "exponential_certificate": "For x=(a+b)t>1, 0 < exp(-x) < 2^(-floor(x)), because exp(1)>2.",
        "decimal_conversion": "Exact integer division with directed Decimal rounding, 45 significant digits.",
        "selected_time_enclosures": certificates,
        "L1200_greater_than_2209_over_1000": True,
        "exact_positive_margin_above_2209_over_1000": fraction_record(margin),
        "margin_decimal_lower": outward_decimal(margin, ROUND_FLOOR),
        "statistical_allocation": "none",
    })

    validation = {
        "status": "passed",
        "scope": "Deterministic evaluation of an existing analytic inequality on the original full lattice.",
        "parameters_exact": {"a": "1/5000", "b": "2", "M": M},
        "runtime": {"python": platform.python_version(), "mpmath": mp.__version__, "scipy": scipy.__version__},
        "high_precision_decimal_digits": MP_DPS,
        "dense_curve_rows": len(dense),
        "dense_curve_grid": "0 to 1 in steps of 0.01, then every integer through 1200",
        "stable_double_max_absolute_discrepancy_approx": display(max(double_errors), 15),
        "stable_double_max_relative_discrepancy_approx": display(max(double_relative_errors), 15),
        "quadrature_max_absolute_repair_count_discrepancy_approx": max(
            (r["closed_form_absolute_discrepancy_approx"] for r in quadrature), key=lambda v: mp.mpf(v)
        ),
        "ODE_max_absolute_L_discrepancy_approx": max(
            (r["L_absolute_discrepancy_approx"] for r in ode_checks), key=lambda v: mp.mpf(v)
        ),
        "ODE_settings": {"method": "DOP853", "rtol": 2e-13, "atol": 2e-16, "max_step": 0.5},
        "small_time_limit": "L(t)/t^2 -> ab*log(b/a)/2",
        "small_time_quadratic_coefficient_approx": display(quadratic_coefficient),
        "long_time_slope_formula": "ab/(a+b)*log(b/a)",
        "long_time_slope_approx": display(slope),
        "long_time_intercept_approx": display(intercept),
        "relative_derivative_deficit_at_1200_approx": display(mp.exp(-k * 1200), 15),
        "derivative_relation": "L'(t) = b*P(leakage flag=1 at t)*log(b/a)",
        "old_displayed_L1200": str(old_display),
        "old_display_absolute_discrepancy_approx": display(old_error),
        "old_display_matches_rounding_to_10_decimal_places": True,
        "new_physical_histories": 0,
        "statistical_allocation": "none",
        "MCSE_or_confidence_claim": "none",
        "excluded_inferences": [
            "Values of L are not evaluations of the exact quantum mutual information.",
            "L(t2)-L(t1) is not a lower bound on the actual mutual-information increment.",
            "Record mutual information does not establish reservoir entanglement.",
            "No individual seven-reservoir output spectrum is computed.",
        ],
    }
    write_json("validation.json", validation)

    print(json.dumps({
        "status": validation["status"],
        "L400": selected[2]["L_nats_per_cell_approx"],
        "L1200": selected[-1]["L_nats_per_cell_approx"],
        "long_time_slope": validation["long_time_slope_approx"],
        "strict_rational_certificate": "L(1200) > 2.209",
        "new_physical_histories": 0,
        "output_directory": str(OUT),
    }, indent=2))


if __name__ == "__main__":
    main()
