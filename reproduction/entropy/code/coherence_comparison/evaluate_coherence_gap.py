#!/usr/bin/env python3
"""Evaluate the original no-register local solution and a coherence gap.

The only confidence input is the previously established principal-cohort
incomplete-conversion upper bound. No trajectories or new statistical
allocations are generated. Exact rational logarithm enclosures certify the
safe printed gap; a three-state matrix exponential checks the local formula.
"""
from __future__ import annotations

import csv
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import os
import platform

import mpmath as mp
import numpy as np
import scipy
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "data/coherence_comparison"
OUTPUT = Path(os.environ.get("QTP_OUTPUT_DIR", str(ROOT / "reproduced"))) / "coherence_comparison"
RESULTS = OUTPUT
LOG_TERMS = 32
DECIMAL_PRECISION = 50


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mp_fraction(value: Fraction) -> mp.mpf:
    return mp.mpf(value.numerator) / value.denominator


def display(value: mp.mpf) -> str:
    return mp.nstr(value, 26)


def fraction_record(value: Fraction) -> dict:
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def directed_decimal(value: Fraction, rounding: str) -> str:
    with localcontext() as context:
        context.prec = 26
        context.rounding = rounding
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def logarithm_enclosure(value: Fraction) -> tuple[Fraction, Fraction]:
    """Exact enclosure from ln(x) = 2 atanh((x-1)/(x+1))."""
    assert value > 0
    if value == 1:
        return Fraction(0), Fraction(0)
    if value < 1:
        low, high = logarithm_enclosure(1 / value)
        return -high, -low
    z = (value - 1) / (value + 1)
    lower = 2 * sum((z ** (2*j+1) / (2*j+1) for j in range(LOG_TERMS)), Fraction(0))
    tail_upper = 2*z**(2*LOG_TERMS+1) / ((2*LOG_TERMS+1)*(1-z*z))
    return lower, lower + tail_upper


def phi(e: mp.mpf, ell: mp.mpf) -> mp.mpf:
    nonleaked = 1 - ell
    z = e / nonleaked
    return nonleaked * ((1+z)*mp.log1p(z) + (1-z)*mp.log1p(-z)) / 2


def write_csv(name: str, rows: list[dict]) -> None:
    with (RESULTS / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parameters = json.loads((ROOT / "data/models/coherence_parameters.json").read_text())
    rates = parameters["rates"]
    r = Fraction(rates["source_r"])
    eta = Fraction(rates["dephasing_eta"])
    leakage = Fraction(rates["leakage"])
    repair = Fraction(rates["repair"])
    q_upper = Fraction(parameters["principal_incomplete_conversion_upper"])
    safe_gap = Fraction(parameters["safe_common_gap_nats_per_cell"])
    e_initial = Fraction(parameters["initial_coherence_e"])
    ell_initial = Fraction(parameters["initial_leakage_ell"])
    assert e_initial == ell_initial == 0
    a = r + 2*eta + leakage
    k = leakage + repair
    ell_infinity = leakage/k
    e_infinity = r*(1-ell_infinity)/a
    coefficient = r*ell_infinity/(a-k)
    assert a-k == 20 and coefficient == ell_infinity
    assert 2**20 * ell_infinity > e_infinity + ell_infinity

    mp.mp.dps = DECIMAL_PRECISION
    rm, em, lm, bm, am, km, ell_inf, e_inf, cm, qm = (
        mp_fraction(v) for v in
        (r, eta, leakage, repair, a, k, ell_infinity, e_infinity, coefficient, q_upper)
    )

    def exact_solution(time: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        ell = ell_inf * (-mp.expm1(-km*time))
        e = e_inf*(-mp.expm1(-am*time)) + cm*(mp.exp(-km*time)-mp.exp(-am*time))
        return e, ell

    RESULTS.mkdir(parents=True, exist_ok=True)
    upper = qm * mp.log(2)
    checkpoint_rows = []
    for time in parameters["late_checkpoints"]:
        e, ell = exact_solution(mp.mpf(time))
        coherence_lower = phi(e, ell)
        gap = coherence_lower-upper
        assert gap > mp_fraction(safe_gap)
        checkpoint_rows.append({
            "time": time,
            "e_without_registers_approx": display(e),
            "ell_both_protocols_approx": display(ell),
            "coherence_without_lower_nats_per_cell_approx": display(coherence_lower),
            "coherence_with_upper_nats_per_cell_approx": display(upper),
            "coherence_gap_lower_expression_approx": display(gap),
            "safe_common_gap_nats_per_cell": str(float(safe_gap)),
            "safe_reference_free_energy_gap_lower_in_M_kB_T": str(float(safe_gap)),
            "scope": "three principal preparations on the existing simultaneous event",
        })
    write_csv("late_checkpoints.csv", checkpoint_rows)

    # For t >= 1, exp(20 t) > 2^20 and the exact inequality above show
    # e(t) >= e_inf. Since phi increases with both e >= 0 and ell >= 0,
    # phi(e(t),ell(t)) >= phi(e_inf,0). The with-register bound holds
    # for every t >= 400 on the previously allocated confidence event.
    plus_log = logarithm_enclosure(1+e_infinity)
    minus_log = logarithm_enclosure(1-e_infinity)
    two_log = logarithm_enclosure(Fraction(2))
    p_plus, p_minus = (1+e_infinity)/2, (1-e_infinity)/2
    lower = p_plus*plus_log[0] + p_minus*minus_log[0] - q_upper*two_log[1]
    higher = p_plus*plus_log[1] + p_minus*minus_log[1] - q_upper*two_log[0]
    uniform_gap = phi(e_inf, mp.mpf(0))-upper
    assert lower > safe_gap
    assert mp_fraction(lower) < uniform_gap < mp_fraction(higher)
    uniform_record = {
        "valid_from_time": parameters["confidence_valid_from_time"],
        "phi_einf_zero_lower_comparison_approx": display(phi(e_inf, mp.mpf(0))),
        "coherence_with_upper_approx": display(upper),
        "uniform_gap_expression_approx": display(uniform_gap),
        "uniform_lower_expression_certified_lower": directed_decimal(lower, ROUND_FLOOR),
        "uniform_lower_expression_certified_upper": directed_decimal(higher, ROUND_CEILING),
        "safe_common_gap_nats_per_cell": str(float(safe_gap)),
        "existing_joint_confidence_at_least": parameters["principal_confidence_coverage_at_least"],
    }
    write_csv("uniform_bound.csv", [uniform_record])
    certificate = {
        "scope": "Exact numerical enclosure of the deterministic expression phi(e_inf,0) - 0.014 ln 2",
        "mathematical_uniform_time_argument": [
            "a-k = 20 and r ell_inf/(a-k) = ell_inf",
            "e(t)-e_inf = exp(-k t)[ell_inf-(e_inf+ell_inf) exp(-20 t)]",
            "For t >= 1, exp(20 t) > 2^20 and 2^20 ell_inf > e_inf+ell_inf, so e(t) >= e_inf",
            "partial_e phi = atanh(e/(1-ell)) >= 0",
            "partial_ell phi = -0.5 ln(1-(e/(1-ell))^2) >= 0",
            "Therefore phi(e(t),ell(t)) >= phi(e_inf,0) for t >= 1",
            "The existing principal q(t) <= 0.014 event applies for every t >= 400",
        ],
        "exact_exponential_comparison_margin": fraction_record(2**20*ell_infinity-e_infinity-ell_infinity),
        "logarithm_series_terms": LOG_TERMS,
        "logarithm_remainder_rule": "For x>1 and z=(x-1)/(x+1), the positive omitted tail is <= 2 z^(2N+1)/((2N+1)(1-z^2)); for x<1 use -ln(1/x)",
        "rational_lower": fraction_record(lower),
        "rational_upper": fraction_record(higher),
        "decimal_interval": uniform_record,
        "lower_strictly_exceeds_249_over_500": lower > Fraction(249,500),
        "exact_margin_above_safe_gap": fraction_record(lower-safe_gap),
        "new_probability_allocations": 0,
    }
    (RESULTS/"uniform_gap_certificate.json").write_text(json.dumps(certificate,indent=2)+"\n")

    # Independent deterministic three-label generator. Columns are source
    # labels in the order plus, minus, leaked. The source sends minus to plus.
    generator = np.array([
        [-float(eta+leakage), float(r+eta), float(repair/2)],
        [float(eta), -float(r+eta+leakage), float(repair/2)],
        [float(leakage), float(leakage), -float(repair)],
    ])
    assert np.max(np.abs(generator.sum(axis=0))) < 1e-14
    initial = np.array([0.5,0.5,0.0])
    checks = []
    for time in [0,0.01,0.05,0.1,1,*parameters["late_checkpoints"]]:
        population = expm(generator*float(time))@initial
        e_check = population[0]-population[1]
        ell_check = population[2]
        e, ell = exact_solution(mp.mpf(str(time)))
        error_e, error_ell = abs(e_check-float(e)), abs(ell_check-float(ell))
        assert error_e < 2e-11 and error_ell < 2e-14
        assert abs(population.sum()-1) < 2e-11 and np.min(population) >= -1e-14
        checks.append({"time":time,"e_closed":float(e),"e_matrix":e_check,
                       "ell_closed":float(ell),"ell_matrix":ell_check,
                       "absolute_error_e":error_e,"absolute_error_ell":error_ell})
    write_csv("local_chain_check.csv", checks)

    validation = {
        "status":"passed",
        "new_physical_histories":0,"new_probability_allocations":0,
        "full_lattice_occupation_entropy_evaluated":False,
        "total_free_energy_difference_evaluated":False,
        "autonomous_extracted_work_evaluated":False,
        "additional_preparations_01_02_included":False,
        "local_parameters_are_shared_by_all_three_original_morphologies":True,
        "existing_confidence_event_is_used_without_additional_allocation":True,
        "valid_for_all_times_at_least_400_on_that_event":True,
        "coherence_lower_at_late_checkpoints_approx":checkpoint_rows[0]["coherence_without_lower_nats_per_cell_approx"],
        "coherence_upper_with_registers_approx":display(upper),
        "checkpoint_gap_expression_approx":checkpoint_rows[0]["coherence_gap_lower_expression_approx"],
        "uniform_gap_expression_approx":display(uniform_gap),
        "printed_safe_gap":str(float(safe_gap)),
        "strict_safe_gap_certified_using_exact_rational_arithmetic":True,
        "max_independent_local_chain_error_e":max(row["absolute_error_e"] for row in checks),
        "max_independent_local_chain_error_ell":max(row["absolute_error_ell"] for row in checks),
        "working_decimal_digits":DECIMAL_PRECISION,
        "versions":{"python":platform.python_version(),"mpmath":mp.__version__,"numpy":np.__version__,"scipy":scipy.__version__},
    }
    (RESULTS/"validation.json").write_text(json.dumps(validation,indent=2)+"\n")
    print(json.dumps({"status":"passed","checkpoint_gap":display(phi(e_inf,ell_inf)-upper),
                      "uniform_gap":display(uniform_gap),"safe_printed_gap":"0.498",
                      "validity":"all t >= 400 on the existing principal >=95% event",
                      "new_physical_histories":0,"new_probability_allocations":0},indent=2))


if __name__ == "__main__":
    main()
