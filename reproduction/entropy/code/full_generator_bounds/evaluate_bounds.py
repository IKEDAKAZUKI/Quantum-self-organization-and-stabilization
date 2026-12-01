#!/usr/bin/env python3
"""Enclose the existing full-generator temporal-mode bounds in Appendix E.6.

Python standard library only. Every plotted endpoint is rounded outwards.
This evaluates analytical bounds and creates no physical trajectories.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "data/full_generator_bounds/inputs.json"
OUTPUT = Path(os.environ.get("QTP_OUTPUT_DIR", str(ROOT / "reproduced"))) / "full_generator_bounds"
PRECISION = 80
PLACES = 18


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def reject_float(value: str) -> None:
    raise ValueError(f"Use a quoted exact number instead of a JSON float: {value}")


def arithmetic(function, rounding: str) -> Decimal:
    with localcontext() as context:
        context.prec = PRECISION
        context.rounding = rounding
        return function()


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    def __post_init__(self) -> None:
        require(self.lo.is_finite() and self.hi.is_finite() and self.lo <= self.hi,
                "Invalid finite interval")

    @classmethod
    def exact(cls, value) -> "Interval":
        if isinstance(value, cls):
            return value
        value = Fraction(value)
        numerator, denominator = Decimal(value.numerator), Decimal(value.denominator)
        return cls(arithmetic(lambda: numerator / denominator, ROUND_FLOOR),
                   arithmetic(lambda: numerator / denominator, ROUND_CEILING))

    def __add__(self, other) -> "Interval":
        other = self.exact(other)
        return Interval(arithmetic(lambda: self.lo + other.lo, ROUND_FLOOR),
                        arithmetic(lambda: self.hi + other.hi, ROUND_CEILING))

    __radd__ = __add__

    def __neg__(self) -> "Interval":
        # Decimal.copy_negate is exact and independent of context precision.
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other) -> "Interval":
        return self + (-self.exact(other))

    def __rsub__(self, other) -> "Interval":
        return self.exact(other) - self

    def __mul__(self, other) -> "Interval":
        other = self.exact(other)
        pairs = ((x, y) for x in (self.lo, self.hi) for y in (other.lo, other.hi))
        pairs = tuple(pairs)
        return Interval(min(arithmetic(lambda x=x, y=y: x * y, ROUND_FLOOR)
                            for x, y in pairs),
                        max(arithmetic(lambda x=x, y=y: x * y, ROUND_CEILING)
                            for x, y in pairs))

    __rmul__ = __mul__

    def __truediv__(self, other) -> "Interval":
        other = self.exact(other)
        require(other.lo > 0 or other.hi < 0, "Division interval includes zero")
        pairs = tuple((x, y) for x in (self.lo, self.hi) for y in (other.lo, other.hi))
        return Interval(min(arithmetic(lambda x=x, y=y: x / y, ROUND_FLOOR)
                            for x, y in pairs),
                        max(arithmetic(lambda x=x, y=y: x / y, ROUND_CEILING)
                            for x, y in pairs))

    def log(self) -> "Interval":
        require(self.lo > 0, "Logarithm requires a positive interval")
        with localcontext() as context:
            context.prec = PRECISION
            # Decimal ln is correctly rounded, using ROUND_HALF_EVEN.
            # One adjacent representable number on each side encloses it.
            return Interval(self.lo.ln().next_minus(), self.hi.ln().next_plus())

    def exp(self) -> "Interval":
        with localcontext() as context:
            context.prec = PRECISION
            return Interval(self.lo.exp().next_minus(), self.hi.exp().next_plus())

    def record(self) -> dict:
        return {"lower": decimal_endpoint(self.lo, False),
                "upper": decimal_endpoint(self.hi, True)}


def decimal_endpoint(value: Decimal, upper: bool) -> str:
    with localcontext() as context:
        context.prec = PRECISION
        context.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        quantum = Decimal(1).scaleb(-PLACES)
        return format(value.quantize(quantum), "f")


def thermal_entropy(mean: Interval) -> Interval:
    require(mean.lo >= 0, "A mode mean cannot be negative")
    if mean.hi == 0:
        return Interval.exact(0)
    require(mean.lo > 0, "Positive means are required away from t=0")
    return (1 + mean) * (1 + mean).log() - mean * mean.log()


def latex_number(value: str) -> Fraction:
    value = value.strip().strip("$")
    power = re.fullmatch(r"(?:(\d+(?:\.\d+)?)\\times)?10\^\{(-?\d+)\}", value)
    if power:
        return Fraction(power[1] or 1) * Fraction(10) ** int(power[2])
    return Fraction(value)


def verify_sources(inputs: dict) -> list[dict]:
    verified = []
    for source in inputs["sources"]:
        content = (ROOT / source["path"]).read_bytes()
        selection = source.get("selection")
        if selection:
            start = selection["start_inclusive"].encode()
            end = selection["end_inclusive"].encode()
            start_at = content.index(start)
            end_at = content.index(end, start_at) + len(end)
            content = content[start_at:end_at]
        digest = sha256(content).hexdigest()
        require(digest == source["sha256"], f"Source hash mismatch: {source['path']}")
        verified.append({"path": source["path"], "sha256": digest,
                         **({"selection": selection} if selection else {})})

    rates = {key: Fraction(value) for key, value in inputs["rates"].items()}
    common = {key: Fraction(value) for key, value in inputs["common_parameters"].items()}
    model = json.loads((ROOT / "data/models/coherence_parameters.json").read_text())
    for key, model_key in (("a", "leakage"), ("b", "repair"),
                           ("r", "source_r"), ("eta", "dephasing_eta")):
        require(rates[key] == Fraction(model["rates"][model_key]),
                f"Rate differs from the original model: {key}")

    # Check the actual table entries as well as their source pin. The nonlinear
    # coefficients b3,c5 are distinct from the repair rate b.
    names = {r"\delta": "delta", "D_4": "D4", "b": "b3", "c": "c5",
             "r": "r", r"\eta": "eta", r"\leak": "a", r"\repair": "b",
             r"\Dcl": "Dcl", "w": "w", "U": "U", r"\ee": "epsilon"}
    table_values = {}
    morphology_values = {}
    for line in (ROOT / "manuscript/parameters.tex").read_text().splitlines():
        if "&" not in line:
            continue
        cells = line.split(r"\\", 1)[0].strip().split("&")
        cells = [cell.strip().strip("$") for cell in cells]
        if len(cells) != 4:
            continue
        if cells[0].lower() in ("stripe", "spot", "labyrinth"):
            morphology_values[cells[0].lower()] = tuple(latex_number(x) for x in cells[1:])
        for position in (0, 2):
            if cells[position] in names:
                table_values[names[cells[position]]] = latex_number(cells[position + 1])
    expected = {**rates, **{key: value for key, value in common.items()
                          if key not in ("Gamma", "beta")}}
    require(table_values == expected, "Input parameters do not match the manuscript table")
    for morphology in inputs["morphologies"]:
        require(morphology_values[morphology["name"]] == tuple(
            Fraction(morphology[key]) for key in ("D2", "nu", "zeta")),
            "Morphology parameters do not match the manuscript table")
    methods = (ROOT / "manuscript/methods.tex").read_text()
    for key in ("Gamma", "beta"):
        match = re.search(r"\\" + key + r"\s*=\s*([0-9.]+)", methods)
        require(match is not None and Fraction(match[1]) == common[key],
                f"Input {key} differs from the original conversion parameter")
    return verified


def exact_constants(inputs: dict) -> tuple[dict, list[dict], dict]:
    p = {key: Fraction(value) for key, value in inputs["common_parameters"].items()}
    rates = {key: Fraction(value) for key, value in inputs["rates"].items()}
    a, b, r, eta = (rates[key] for key in ("a", "b", "r", "eta"))
    require((a, b, r, eta) == (Fraction(1, 5000), Fraction(2), Fraction(20), Fraction(1)),
            "This release certifies the original leakage, repair, source and dephasing rates")
    u_effective = p["U"] + p["epsilon"] / 2
    delta_upper = p["delta"] * (1 + p["w"])
    coherence_rows = []
    coherence_max = Fraction(0)
    for morphology in inputs["morphologies"]:
        d2, nu, zeta = (Fraction(morphology[key]) for key in ("D2", "nu", "zeta"))
        j_effective = d2 * (1 + p["w"])
        field = 4 * j_effective * u_effective / p["epsilon"] + Fraction(1, 4) * (
            delta_upper + 64 * p["D4"] + 4 * zeta + 8 * p["Dcl"]
            + 8 * j_effective + 2 * abs(nu) * u_effective
            + 3 * p["b3"] * u_effective**2 + 5 * p["c5"] * u_effective**4)
        for with_registers in (False, True):
            coherence = (a + b) / 2 + eta + field
            if with_registers:
                coherence += p["Gamma"] + p["beta"] + 2 * p["Gamma"]
            coherence_max = max(coherence_max, coherence)
            coherence_rows.append({
                "morphology": morphology["name"], "with_registers": with_registers,
                "field_bound_exact": str(field),
                "coherence_bound_exact": str(coherence),
                "coherence_bound": Interval.exact(coherence).record(),
            })
    ceiling = -(-coherence_max.numerator // coherence_max.denominator)
    require(ceiling == int(inputs["required_common_coherence_ceiling"]) == 783,
            "Full-generator coherence ceiling differs from Appendix E.6")
    constants = {
        "leakage": a * a + 2 * a * ceiling + a * r / 2,
        "repair": a * b + a * b / (a + b) * (2 * ceiling + r / 2),
    }
    return rates, coherence_rows, {"ceiling": ceiling, "gram": constants}


def means_and_lower(time: int, rates: dict) -> tuple[dict, Interval]:
    if time == 0:
        zero = Interval.exact(0)
        return {"leakage": zero, "repair": zero}, zero
    a, b = rates["a"], rates["b"]
    k = a + b
    transient = 1 - (-Interval.exact(k * time)).exp()
    repair = Interval.exact(a * b * time / k) - Interval.exact(a * b / k**2) * transient
    leakage = Interval.exact(a * b * time / k) + Interval.exact(a * a / k**2) * transient
    lower = repair * Interval.exact(b / a).log()
    return {"leakage": leakage, "repair": repair}, lower


def mode_bound(time: int, mean: Interval, gram: Fraction, level: int) -> dict | None:
    if time == 0:
        zero = Interval.exact(0)
        return {"J": 0, "beta": zero, "retained": zero, "tail": zero, "upper": zero}
    beta_exact = gram * time**2 / (16 * 4**level)
    if beta_exact > 1:
        return None
    beta = Interval.exact(beta_exact)
    dimension = 2 ** (level + 1)  # d/M, including the constant temporal mode.
    retained = dimension * thermal_entropy(mean / dimension)
    tail = dimension * (2 * beta * (1 - beta.log() + Interval.exact(4).log())
                        + Fraction(4, 7) * beta * beta)
    return {"J": level, "beta": beta, "retained": retained,
            "tail": tail, "upper": retained + tail}


def serializable_bound(bound: dict) -> dict:
    return {key: value.record() if isinstance(value, Interval) else value
            for key, value in bound.items()}


def evaluate(inputs: dict) -> tuple[dict, list[dict]]:
    source_checks = verify_sources(inputs)
    rates, coherence_rows, constants = exact_constants(inputs)
    grid = inputs["time_grid"]
    levels = inputs["temporal_levels"]
    require(grid == {"start": 0, "stop": 1200, "step": 10}, "Unexpected plotting grid")
    require(levels == {"minimum_J": 0, "maximum_J": 32}, "Unexpected temporal-level search")
    rows = []
    for time in range(grid["start"], grid["stop"] + 1, grid["step"]):
        means, lower = means_and_lower(time, rates)
        selected = {}
        for family in ("leakage", "repair"):
            candidates = [mode_bound(time, means[family], constants["gram"][family], level)
                          for level in range(levels["minimum_J"], levels["maximum_J"] + 1)]
            candidates = [candidate for candidate in candidates if candidate is not None]
            require(bool(candidates), "No admissible temporal level")
            selected[family] = min(candidates, key=lambda candidate: (candidate["upper"].hi,
                                                                      candidate["J"]))
        common = max(selected[family]["upper"].hi for family in selected)
        require(lower.hi <= min(selected[family]["upper"].lo for family in selected),
                "Analytical lower and upper envelopes are inconsistent")
        rows.append({
            "time": time,
            "lower_L_nats_per_cell": decimal_endpoint(lower.lo, False),
            "upper_common_nats_per_cell": decimal_endpoint(common, True),
            "upper_leakage_nats_per_cell": decimal_endpoint(selected["leakage"]["upper"].hi, True),
            "upper_repair_nats_per_cell": decimal_endpoint(selected["repair"]["upper"].hi, True),
            "J_leakage": selected["leakage"]["J"],
            "J_repair": selected["repair"]["J"],
        })

    certificate = inputs["endpoint_certificate"]
    require(certificate["early_time"] == 400 and certificate["late_time"] == 1200
            and certificate["fixed_J"] == 22, "Unexpected endpoint certificate")
    early_means, early_lower = means_and_lower(400, rates)
    _, late_lower = means_and_lower(1200, rates)
    fixed_bounds = {family: mode_bound(400, early_means[family], gram, 22)
                    for family, gram in constants["gram"].items()}
    require(all(bound is not None for bound in fixed_bounds.values()),
            "The selected J=22 is inadmissible")
    common_upper = max(bound["upper"].hi for bound in fixed_bounds.values())
    increment_lower = arithmetic(lambda: late_lower.lo - common_upper, ROUND_FLOOR)
    early_target = Decimal(certificate["early_upper_target"])
    late_target = Decimal(certificate["late_lower_target"])
    increment_target = Decimal(certificate["increment_lower_target"])
    require((early_target, late_target, increment_target)
            == (Decimal("1.632"), Decimal("2.209"), Decimal("0.57")),
            "The retained numerical verification thresholds must be preserved")
    checks = {
        "common_coherence_ceiling_is_783": constants["ceiling"] == 783,
        "both_J22_beta_at_400_at_most_one": all(bound["beta"].hi <= 1 for bound in fixed_bounds.values()),
        "both_output_entropies_at_400_below_1_632": common_upper < early_target,
        "simple_L_at_1200_above_2_209": late_lower.lo > late_target,
        "both_output_entropy_increments_at_least_0_57": increment_lower >= increment_target,
    }
    require(all(checks.values()), "A retained numerical verification target failed")
    results = {
        "schema": "QTP-full-generator-bounds-results-1",
        "scope": inputs["scope"],
        "input_sha256": sha256(INPUT.read_bytes()).hexdigest(),
        "verified_sources": source_checks,
        "arithmetic": inputs["arithmetic"],
        "rates_exact": {key: str(value) for key, value in rates.items()},
        "coherence_derivation": coherence_rows,
        "common_coherence_ceiling": constants["ceiling"],
        "gram_constants_per_cell_exact": {key: str(value) for key, value in constants["gram"].items()},
        "endpoint_certificate": {
            "early_time": 400, "late_time": 1200, "fixed_J": 22,
            "fixed_J_bounds_at_400": {key: serializable_bound(value) for key, value in fixed_bounds.items()},
            "L_at_400": early_lower.record(),
            "L_at_1200": late_lower.record(),
            "common_upper_at_400": decimal_endpoint(common_upper, True),
            "common_increment_lower": decimal_endpoint(increment_lower, False),
            "checks": checks,
        },
        "curve": {
            "path": "curve.csv", "rows": len(rows), "grid": grid,
            "level_candidates": levels,
            "selection": "For each family, minimize the upper endpoint over admissible J, then take the maximum of those two upper bounds. This finite search supplies an upper bound without claiming a global optimum over all J.",
            "lower": "L(t)=ab/(a+b)^2*((a+b)*t-1+exp(-(a+b)*t))*ln(b/a)",
            "columns": list(rows[0]),
            "rounding": "Lower curve downwards and upper curves upwards to 18 decimal places.",
        },
        "new_physical_trajectories": 0,
        "new_reference_fits": 0,
        "new_confidence_events": 0,
        "passed": True,
    }
    return results, rows


def main() -> None:
    inputs = json.loads(INPUT.read_text(), parse_float=reject_float)
    require(inputs["arithmetic"]["decimal_precision"] == PRECISION
            and inputs["arithmetic"]["output_decimal_places"] == PLACES,
            "Unexpected arithmetic precision")
    results, rows = evaluate(inputs)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    (OUTPUT / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    with (OUTPUT / "curve.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"passed": True, "curve_rows": len(rows),
                      "U400_upper": results["endpoint_certificate"]["common_upper_at_400"],
                      "L1200_minus_U400_lower": results["endpoint_certificate"]["common_increment_lower"],
                      "new_physical_trajectories": 0}))


if __name__ == "__main__":
    main()
