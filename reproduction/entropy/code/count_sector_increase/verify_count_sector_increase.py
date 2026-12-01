#!/usr/bin/env python3
"""Certify the increase and endpoint fractions of mean entropy within count sectors.

Standard-library integers and Fraction arithmetic only, including all displayed
endpoints. The quantum-output increment >= 57/100 is checked against the pinned
analytic comparison and full-generator evaluation. This component certifies its count-entropy correction and strict lower
bounds on the fraction of each output entropy carried within count sectors.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def reject_float(value: str) -> None:
    raise ValueError(f"Use a quoted exact rational instead of a JSON float: {value}")


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_float=reject_float)


def rounded(value: F, places: int, upper: bool = False) -> F:
    scale = 10**places
    integer = value.numerator * scale // value.denominator
    if upper and F(integer, scale) < value:
        integer += 1
    return F(integer, scale)


def decimal(value: F, places: int) -> str:
    scaled = value * 10**places
    require(scaled.denominator == 1, "Decimal endpoint is not on its grid")
    whole, fraction = divmod(abs(scaled.numerator), 10**places)
    return ("-" if value < 0 else "") + f"{whole}.{fraction:0{places}d}"


def endpoint(value: F, places: int, upper: bool = False) -> dict:
    bound = rounded(value, places, upper)
    return {"exact_rational": str(bound), "decimal": decimal(bound, places)}


def add(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
    return x[0] + y[0], x[1] + y[1]


def subtract(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
    return x[0] - y[1], x[1] - y[0]


def scale(c: F, x: tuple[F, F]) -> tuple[F, F]:
    return (c * x[0], c * x[1]) if c >= 0 else (c * x[1], c * x[0])


def exp_minus_bounds(x: F, even_degree: int) -> tuple[F, F]:
    require(0 <= x <= 1 and even_degree >= 2 and even_degree % 2 == 0,
            "Alternating exponential series conditions failed")
    term, upper = F(1), F(1)
    for k in range(1, even_degree + 1):
        term *= -x / k
        upper += term
    lower = upper - term * x / (even_degree + 1)
    return lower, upper


def log_series(x: F, terms: int) -> tuple[F, F]:
    require(1 <= x <= 2 and terms >= 1, "Logarithm series conditions failed")
    z = (x - 1) / (x + 1)
    power, total = z, F(0)
    for k in range(terms):
        total += power / (2 * k + 1)
        power *= z * z
    remainder = 2 * power / ((2 * terms + 1) * (1 - z * z))
    return 2 * total, 2 * total + remainder


def log_bounds(x: F, terms: int) -> tuple[F, F]:
    require(x > 0, "Logarithm argument must be positive")
    exponent = 0
    while x < 1:
        x *= 2
        exponent -= 1
    while x > 2:
        x /= 2
        exponent += 1
    return add(log_series(x, terms), scale(F(exponent), log_series(F(2), terms)))


def entropy_bounds(probabilities: list[tuple[F, F]], terms: int) -> tuple[F, F]:
    result = (F(0), F(0))
    for lower, upper in probabilities:
        require(0 < lower <= upper < 1, "Probability enclosure is invalid")
        # p and log(1/p) are positive. Independent interval products enclose
        # -p log(p) without assuming its monotonicity over a probability bin.
        lo = lower * log_bounds(1 / upper, terms)[0]
        hi = upper * log_bounds(1 / lower, terms)[1]
        result = add(result, (lo, hi))
    return result


def poisson_count_entropy_upper(mu: F, terms: int, places: int) -> F:
    require(0 < mu < 1, "Poisson comparison requires mean below one")
    log2_upper = log_bounds(F(2), terms)[1]
    return rounded(mu * (1 + log_bounds(1 / mu, terms)[1])
                   + mu**2 * log2_upper / 2, places, True)


def record_entropy_lower(a: F, b: F, t: F, terms: int, places: int) -> F:
    rate_sum = a + b
    require(b > a > 0 and t > 1 / rate_sum,
            "Positive lower bound from the record law is required")
    # The omitted term ab*exp(-(a+b)*t)/(a+b)^2 is strictly positive.
    lower = a * b / rate_sum * (t - 1 / rate_sum) * log_bounds(b / a, terms)[0]
    return rounded(lower, places)


def fraction_certificates(inputs: dict, a: F, b: F, late: dict,
                          terms: int, places: int) -> dict:
    rows = []
    expected = [(F(400), F(57, 200), F(147, 200), F(61, 100)),
                (F(1200), F(603, 1000), F(2209, 1000), F(18, 25))]
    configured = inputs["fraction_targets"]
    require(len(configured) == len(expected), "Two fraction endpoints are required")
    for target, required in zip(configured, expected):
        t, h_target, l_target, fraction_target = (
            F(target[key]) for key in ("time", "count_entropy_upper",
                                      "record_entropy_lower", "fraction_lower"))
        require((t, h_target, l_target, fraction_target) == required,
                "The original endpoint fraction targets are required")
        h_upper = poisson_count_entropy_upper(a * t, terms, places)
        l_lower = record_entropy_lower(a, b, t, terms, places)
        require(h_upper < h_target, "Endpoint count-entropy upper target failed")
        require(l_lower > l_target, "Endpoint record lower target failed")
        source_row = next(row for row in late["selected_time_enclosures"]
                          if F(row["time"]) == t)
        source_bound = source_row["rational_lower"]
        source_lower = F(int(source_bound["numerator"]), int(source_bound["denominator"]))
        require(source_row["endpoints_strict_for_positive_time"] is True
                and source_lower > l_target,
                "Pinned record certificate does not support the fraction threshold")
        strict_fraction_lower = 1 - h_target / l_target
        require(strict_fraction_lower > fraction_target,
                "Strict mean entropy fraction target failed")
        rows.append({
            "time": str(t),
            "count_entropy_upper": endpoint(h_upper, places, True),
            "record_entropy_lower": endpoint(l_lower, places),
            "count_entropy_strict_upper_target": str(h_target),
            "record_entropy_strict_lower_target": str(l_target),
            "strict_fraction_lower": str(strict_fraction_lower),
            "fraction_display_threshold": str(fraction_target),
            "margin_above_display_threshold": str(strict_fraction_lower - fraction_target),
            "pinned_record_endpoint_verified": True,
            "all_strict_targets_passed": True,
        })
    return {
        "units": "dimensionless",
        "output_families": ["leak", "repair"],
        "scope": "Both outputs and all six original conditions at each stated endpoint.",
        "identity": "Mean entropy fraction = 1-H(J_i)/(s(B_i)/M).",
        "quantum_lower_inequality": "s(B_i(t))/M >= L(t).",
        "fraction_inequality": "Mean entropy fraction >= 1-H(J_i(t))/L(t).",
        "record_lower_formula": "L(t) > ab/(a+b)*(t-1/(a+b))*log(b/a).",
        "record_lower_computation": "Positive exponential term discarded, logarithm bounded by the same rational series.",
        "rows": rows,
        "all_checks_passed": True,
    }


def read_sources(inputs: dict, source_root: Path) -> tuple[dict, dict]:
    sources, verified = {}, {}
    for role, entry in inputs["sources"].items():
        raw = (source_root / entry["path"]).read_bytes()
        selected = raw
        if "selection" in entry:
            start = entry["selection"]["start_inclusive"].encode("utf-8")
            end = entry["selection"]["end_exclusive"].encode("utf-8")
            require(raw.count(start) == raw.count(end) == 1,
                    f"Source selection is ambiguous: {entry['path']}")
            require(raw.index(start) < raw.index(end), "Source markers are reversed")
            selected = raw[raw.index(start):raw.index(end)]
        digest = hashlib.sha256(selected).hexdigest()
        require(digest == entry["sha256"], f"Pinned source changed: {entry['path']}")
        verified[role] = dict(entry)
        sources[role] = (selected.decode("utf-8") if "selection" in entry
                         else json.loads(selected, parse_float=reject_float))
    return sources, verified


def coarse_laws(a: F, b: F, t: F, inputs: dict) -> dict:
    d = b - a
    require(d > 0 and d * t > 2, "Original alternating-wait law is required")
    ea = exp_minus_bounds(a * t, int(inputs["exp_even_degree"]))
    bt = b * t
    require(bt.denominator == 1 and bt > 0, "Integer fast exponential is required")
    # e > 2 gives 0 < exp(-b*t) < 2^(-b*t).
    eb = (F(0), F(1, 2**bt.numerator))
    p00 = ea
    p10 = scale(a / d, subtract(ea, eb))
    p01 = scale(a * b / d**2, add(scale(d * t - 1, ea), eb))
    p11 = scale(a * a * b / d**3,
                add(scale(d * t - 2, ea), scale(d * t + 2, eb)))
    marginals = {"leak": (p00, add(p01, p10)),
                 "repair": (add(p00, p10), add(p01, p11))}
    places = int(inputs["probability_decimal_places"])
    result = {}
    for family, (p0, p1) in marginals.items():
        p2 = subtract((F(1), F(1)), add(p0, p1))
        probabilities = [(rounded(p[0], places), rounded(p[1], places, True))
                         for p in (p0, p1, p2)]
        require(sum(p[0] for p in probabilities) <= 1
                <= sum(p[1] for p in probabilities), "Normalization enclosure failed")
        result[family] = probabilities
    return result


def evaluate(inputs: dict, source_root: Path) -> dict:
    require(inputs["schema"] == "QTP-count-sector-increase-inputs-1", "Unknown schema")
    sources, hashes = read_sources(inputs, source_root)
    params, late = sources["record_parameters"], sources["quantum_late_certificate"]
    a, b = F(params["a"]), F(params["b"])
    t0, t1 = F(inputs["time_start"]), F(inputs["time_end"])
    require((a, b, t0, t1) == (F(1, 5000), F(2), F(400), F(1200)),
            "Original rates and comparison endpoints are required")
    require([F(t) for t in params["report_times"]] == [t0, t1], "Source times differ")
    require(F(inputs["initial_leakage_flag"]) == 0, "Initially zero leakage is required")
    require(F(late["parameters"]["a"]) == a and F(late["parameters"]["b"]) == b
            and late["parameters"]["M"] == 2688, "Quantum certificate parameters differ")
    late_row = next(row for row in late["selected_time_enclosures"]
                    if F(row["time"]) == t1)
    late_bound = late_row["rational_lower"]
    require(F(int(late_bound["numerator"]), int(late_bound["denominator"]))
            > F(2209, 1000), "Pinned late quantum lower certificate differs")
    quantum_lower = F(inputs["input_quantum_increment_lower_per_cell"])
    proof = sources["quantum_increment_proof"]
    require(quantum_lower == F(57, 100)
            and r"\geq L(t_2)-U_i(t_1)" in proof
            and r"\label{eq:entropy-reservoir-persistence-increase}" in proof,
            "The analytic quantum-output comparison is not the pinned proof")
    count_proof = sources["count_increment_proof"]
    require(r"-H_{\rm up}(t_2)+H_i^{(3)}(t_1)" in count_proof
            and r"\label{eq:entropy-count-sector-increase}" in count_proof,
            "The analytic count-sector comparison is not the pinned proof")
    evaluated = sources["quantum_increment_evaluation"]
    evaluated_endpoint = evaluated["endpoint_certificate"]
    require(evaluated["passed"] is True
            and F(evaluated["rates_exact"]["a"]) == a
            and F(evaluated["rates_exact"]["b"]) == b
            and F(evaluated_endpoint["early_time"]) == t0
            and F(evaluated_endpoint["late_time"]) == t1
            and evaluated_endpoint["fixed_J"] == 22
            and F(evaluated_endpoint["common_increment_lower"]) >= quantum_lower,
            "The full-generator evaluation does not support the imported increment")

    terms = int(inputs["log_series_terms"])
    places = int(inputs["endpoint_decimal_places"])
    require(terms >= 1 and places >= 1, "Accuracy settings must be positive")
    h_upper = poisson_count_entropy_upper(a * t1, terms, places)
    targets = {name: F(value) for name, value in inputs["targets"].items()}
    require(h_upper < targets["count_entropy_end_upper"], "Late count entropy target failed")
    rows = []
    for family, probabilities in coarse_laws(a, b, t0, inputs).items():
        h0 = entropy_bounds(probabilities, terms)
        h_lower = rounded(h0[0], places)
        count_increase_upper = h_upper - h_lower
        sector_increase_lower = quantum_lower - count_increase_upper
        require(h_lower > targets["count_entropy_start_lower"], "Early entropy target failed")
        require(count_increase_upper < targets["count_entropy_increment_upper"],
                "Count entropy increment target failed")
        require(sector_increase_lower > targets["mean_sector_increment_lower"],
                "Mean count-sector entropy increment target failed")
        six_place_lower = rounded(sector_increase_lower, 6)
        require(sector_increase_lower > six_place_lower, "Strict display bound failed")
        rows.append({
            "family": family,
            "coarse_probabilities_400": [
                {"event": label, "lower": endpoint(p[0], places),
                 "upper": endpoint(p[1], places, True)}
                for label, p in zip(("0", "1", "at_least_2"), probabilities)],
            "coarse_entropy_400_lower": endpoint(h_lower, places),
            "coarse_entropy_400_upper": endpoint(h0[1], places, True),
            "count_entropy_1200_upper": endpoint(h_upper, places, True),
            "count_entropy_increment_upper": endpoint(count_increase_upper, places, True),
            "mean_sector_entropy_increment_lower": endpoint(sector_increase_lower, places),
            "strict_six_decimal_lower": decimal(six_place_lower, 6),
            "strict_margin_above_common_target": endpoint(
                sector_increase_lower - targets["mean_sector_increment_lower"], places),
            "all_strict_targets_passed": True,
        })
    return {
        "schema": "QTP-count-sector-increase-results-1",
        "scope": inputs["scope"],
        "units": "nats per cell",
        "parameters": {"a": str(a), "b": str(b), "M": 2688,
                       "time_start": str(t0), "time_end": str(t1),
                       "initial_leakage_flag": "0"},
        "verified_sources": hashes,
        "input_quantum_inequality": {
            "increment_lower_per_cell": str(quantum_lower),
            "source_equation": "eq:entropy-reservoir-persistence-increase",
            "status": "Analytic two-time comparison checked against the pinned full-generator evaluation.",
            "evaluation_source": "data/full_generator_bounds/results.json",
            "qualification": "The full-generator component evaluates the quantum temporal-mode upper bound. This component verifies its pinned result before applying the count-entropy correction."},
        "method": {
            "arithmetic": "Exact integers and fractions, including decimal endpoints.",
            "exp_even_degree": inputs["exp_even_degree"],
            "fast_exp_upper": "2^(-800)",
            "log_series_terms": terms,
            "log_remainder": "2*z^(2*N+1)/((2*N+1)*(1-z^2)), z=(y-1)/(y+1), 1<=y<=2",
            "probability_decimal_places": inputs["probability_decimal_places"],
            "endpoint_decimal_places": places,
            "late_entropy_upper_formula": "mu*(1+log(1/mu))+(mu^2/2)*log(2), mu=6/25",
            "early_entropy_lower": "Entropy of the events 0, 1, and at least 2 counts.",
            "sector_identity": "Mean within-sector entropy = s(B_i)-M*H(J_i)."},
        "common_strict_targets": inputs["targets"],
        "rows": rows,
        "fraction_certificates": fraction_certificates(inputs, a, b, late, terms, places),
        "new_lattice_trajectories": 0,
        "new_confidence_events": 0,
        "statistical_allocation": "none",
        "all_checks_passed": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path,
                        default=ROOT / "data/count_sector_increase/inputs.json")
    parser.add_argument("--source-root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path,
                        default=ROOT / "data/count_sector_increase/results.json")
    args = parser.parse_args()
    result = evaluate(load_json(args.inputs), args.source_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print("Certified both mean entropy increments > 1/4 and the endpoint "
          f"fractions > 61% and > 72%. Wrote {args.output}")


if __name__ == "__main__":
    main()
