#!/usr/bin/env python3
"""Verify the retained entropy claims from saved scores and count summaries.

The late bound expectations and their covariance are reaggregated from the
included parent scores. Probability endpoints are recomputed from the archived
counts and original allocation. Earlier entropy contrasts and register lower
bounds are checked as saved summaries. No physical trajectory or fitted
reference distribution is reconstructed.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

ROOT = Path(__file__).resolve().parents[2]
FAMILIES = ("stripe", "spot", "labyrinth")
TIMES = (400, 500, 600, 800, 1200)
M = 2688
INPUTS = (
    "data/models/coherence_parameters.json",
    "data/protocol_entropy/main_summary.json",
    "data/protocol_entropy/matched_entropy_bounds.csv",
    "data/protocol_entropy/cohort_provenance.json",
    "data/protocol_entropy/late_parent_scores.csv",
    "data/protocol_entropy/late_entropy_bounds.csv",
    "data/protocol_entropy/late_variable_definitions.csv",
    "data/protocol_entropy/late_mean_covariance.csv",
    "data/protocol_entropy/late_frozen_plan.json",
    "data/protocol_entropy/late_frozen_selection.json",
    "data/protocol_entropy/late_summary.json",
    "data/protocol_entropy/original_score_sources.json",
    "data/reference_results/reservoir_correlations/exact_rational_certificate.json",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(value, expected, description, tolerance=2e-12):
    require(math.isclose(float(value), float(expected), rel_tol=tolerance,
                         abs_tol=tolerance), f"Mismatch in {description}: {value} != {expected}")


def read_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def read_csv(name):
    with (ROOT / name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def binary_entropy(p):
    return -p * math.log(p) - (1 - p) * math.log1p(-p) if 0 < p < 1 else 0.0


def log_interval(x, terms=32):
    """Rational enclosure using log(x)=2 atanh((x-1)/(x+1))."""
    x = F(x)
    require(x > 0, "Positive logarithm argument required")
    if x == 1:
        return F(0), F(0)
    if x < 1:
        lower, upper = log_interval(1 / x, terms)
        return -upper, -lower
    z = (x - 1) / (x + 1)
    lower = 2 * sum((z ** (2*j+1) / (2*j+1) for j in range(terms)), F(0))
    tail = 2*z**(2*terms+1) / ((2*terms+1)*(1-z*z))
    return lower, lower + tail


def variable(bound, target, time):
    return f"{bound}_{target}_t{int(time)}"


def reaggregate_late(output):
    folder = "data/protocol_entropy/"
    parents = read_csv(folder + "late_parent_scores.csv")
    endpoints = read_csv(folder + "late_entropy_bounds.csv")
    definitions = read_csv(folder + "late_variable_definitions.csv")
    covariance_rows = read_csv(folder + "late_mean_covariance.csv")
    plan = read_json(folder + "late_frozen_plan.json")
    selection = read_json(folder + "late_frozen_selection.json")
    saved_summary = read_json(folder + "late_summary.json")
    require(saved_summary["table_sha256"] == sha(ROOT / (folder + "late_entropy_bounds.csv")),
            "Archived late endpoint table hash differs")
    training, validation, evaluation = (set(plan[key]) for key in
                                       ("training_ids", "validation_ids", "evaluation_ids"))
    require(len(training) == len(validation) == 126 and len(evaluation) == 192,
            "Original late development/evaluation counts differ")
    require(not training & validation and not (training | validation) & evaluation,
            "Reference fitting, selection and evaluation overlap")
    require(set(plan["refit_ids"]) == training | validation,
            "Selected references must be refitted only on development histories")
    require(len(parents) == 13320 and len(definitions) == 60 and len(covariance_rows) == 1200,
            "Late score or covariance table size differs")
    names = [variable(bound, target, time) for bound in ("lower", "upper")
             for target in ("N", "S") for time in TIMES]
    saved_mean = {(r["family"], r["variable"]): r for r in definitions}
    saved_cov = {(r["family"], r["variable_i"], r["variable_j"]): float(r["covariance"])
                 for r in covariance_rows}
    audits, values, means_out, covariance_out = [], {}, [], []
    maximum_mean_error = maximum_covariance_error = 0.0
    for family in FAMILIES:
        rows = [r for r in parents if r["family"] == family]
        ids = sorted({int(r["parent_id"]) for r in rows})
        require(ids == [i for i in range(8, 512) if i % 8 in (4, 5, 6, 7)],
                f"Lower evaluation assignment differs for {family}")
        id_index, name_index = ({pid: i for i, pid in enumerate(ids)},
                                {name: i for i, name in enumerate(names)})
        wide = np.full((len(ids), len(names)), np.nan)
        for row in rows:
            i = id_index[int(row["parent_id"])]
            j = name_index[variable(row["bound"], row["target"], float(row["t"]))]
            require(math.isnan(wide[i, j]), "Repeated parent score")
            wide[i, j] = float(row["score"])
        observed = np.isfinite(wide)
        counts = observed.sum(axis=0)
        covariance = np.zeros((len(names), len(names)))
        group_counts = []
        # Fixed evaluation membership is retained. For each membership group g,
        # n_g Cov(Y_i/n_i,Y_j/n_j) contributes to Cov(mean_i,mean_j).
        for membership in sorted({tuple(row) for row in observed}):
            select = np.all(observed == np.asarray(membership), axis=1)
            group = np.nan_to_num(wide[select], nan=0.0) / counts
            n = len(group)
            centered = group - group.mean(axis=0)
            covariance += n * (centered.T @ centered) / (n - 1)
            group_counts.append(n)
        require(sorted(group_counts) == [60, 192], "Original membership groups differ")
        require(float(np.linalg.eigvalsh(covariance).min()) > -1e-14,
                "Reaggregated covariance is not positive semidefinite")
        values[family] = {}
        for j, name in enumerate(names):
            scores = wide[observed[:, j], j]
            selected_ids = [ids[i] for i in np.flatnonzero(observed[:, j])]
            require(len(scores) == (252 if name.startswith("lower") else 192),
                    "Endpoint parent count differs")
            if name.startswith("upper"):
                require(selected_ids == plan["evaluation_ids"], "Upper evaluation assignment differs")
            mean = float(scores.mean())
            ordinary = float(scores.std(ddof=1) / math.sqrt(len(scores)))
            fixed = math.sqrt(max(0.0, float(covariance[j, j])))
            previous = saved_mean[(family, name)]
            for key, actual in (("mean", mean), ("ordinary_mcse", ordinary),
                                ("fixed_membership_mcse", fixed)):
                close(actual, previous[key], f"{family}/{name}/{key}", 1e-13)
            maximum_mean_error = max(maximum_mean_error, abs(mean-float(previous["mean"])))
            values[family][name] = {"mean": mean, "ordinary_mcse": ordinary,
                                    "fixed_membership_mcse": fixed, "parents": len(scores)}
            means_out.append({"family": family, "variable": name, **values[family][name]})
            for k, other in enumerate(names):
                actual = float(covariance[j, k])
                previous_cov = saved_cov[(family, name, other)]
                require(abs(actual-previous_cov) < 1e-15, "Late covariance entry differs")
                maximum_covariance_error = max(maximum_covariance_error, abs(actual-previous_cov))
                covariance_out.append({"family": family, "variable_i": name,
                                       "variable_j": other, "covariance": actual})
        chosen = [r for r in selection["selected"] if r["family"] == family]
        require(len(chosen) == len(TIMES), "One frozen selection per late time is required")
        for row in chosen:
            if family == "stripe":
                require(row["kind"] == "mixture" and row["k"] == 4
                        and row["source"] == "fixed400", "Stripe reference selection differs")
            else:
                require(row["kind"] == "baseline" and row["candidate"] == "single_gaussian",
                        f"Single-Gaussian reference selection differs for {family}")
        audits.append({"family": family, "lower_parents": 252, "upper_parents": 192,
                       "shared_parents": 192, "lower_only_parents": 60})
    for row in endpoints:
        for bound in ("lower", "upper"):
            result = values[row["family"]][variable(bound, row["target"], float(row["t"]))]
            for key, result_key in ((bound, "mean"), (bound+"_mcse", "ordinary_mcse"),
                                    (bound+"_mcse_fixed_membership", "fixed_membership_mcse")):
                close(row[key], result[result_key], "Reaggregated endpoint table", 1e-13)
    write_csv(output / "reaggregated_late_scores.csv", means_out)
    write_csv(output / "reaggregated_late_covariance.csv", covariance_out)
    return values, {"score_rows": len(parents), "mean_variables": len(definitions),
                    "covariance_entries": len(covariance_rows), "cohorts": audits,
                    "maximum_mean_discrepancy": maximum_mean_error,
                    "maximum_covariance_discrepancy": maximum_covariance_error,
                    "fixed_reference_selection_verified": True,
                    "fitted_models_rescored": False}


def probability_claims(summary, parameters):
    alpha = F(13, 1089000)
    delta = 129 * alpha
    allocation = summary["confidence_allocation"]
    close(allocation["unchanged_register_per_inequality"], float(alpha), "Register allocation")
    close(allocation["completion_band_failure_probability"], float(delta), "Completion allocation")
    require(F(2493+6*129)*alpha == F(39,1000), "Register family allocation changed")
    require(F(39,1000)+F(6,6000)+F(1,100) == F(1,20), "Original joint allocation changed")
    rates = parameters["rates"]
    a, b = float(F(rates["leakage"])), float(F(rates["repair"]))
    ell_inf, k = a/(a+b), a+b
    integrated_leakage = ell_inf*(400 + math.expm1(-k*400)/k)
    completions = {r["family"]: r for r in summary["completion_cohort_counts"]}
    continuation = {r["family"]: r for r in summary["continuation"]["headline_common_400_to1200"]}
    turnover = {r["family"]: r for r in summary["register_certified_turnover"]}
    result = []
    for family in FAMILIES:
        row = completions[family]
        n = int(row["completion_history_count"])
        require(n == (640 if family == "labyrinth" else 512), "Completion cohort count differs")
        tail = float(delta)/2 if family == "labyrinth" else float(delta)*(n+1)/(2*n)
        q_raw = -math.expm1(math.log(tail)/n)
        q_saved = float(row["trace_distance_upper"])
        require(0 <= q_saved-q_raw < 2e-12, "Archived completion endpoint is not an outward enclosure")
        register_upper = binary_entropy(q_saved)/M + q_saved*math.log(2)
        conversion_lower = max(0.0, 1-q_saved-.082*integrated_leakage)*math.log(2)
        close(register_upper, row["register_entropy_upper_confidence_per_cell"], "Final register upper")
        close(conversion_lower, row["conversion_entropy_lower_per_cell"], "Conversion output lower")
        close(q_saved*math.log(2), row["coherence_upper_confidence_per_cell"], "Coherence upper")
        require(q_saved <= .014 and register_upper <= .0097 and conversion_lower >= .68,
                "Printed conversion/register endpoint is unsupported")
        occupation_gap = (ell_inf+q_saved)*math.log(2)
        require(occupation_gap <= .010, "Late occupation/entropy increment gap is unsupported")
        hold = continuation[family]
        require(hold["parents"] == 512 and hold["observations_per_parent"] == 321
                and hold["fine_spacing"] == 2.5 and hold["start"] == 400 and hold["end"] == 1200,
                "Continuation observation design differs")
        n = int(hold["parents"])
        failed = n-int(hold["persistent_histories"])
        weight = (n+1)/(n*(failed+1)*(failed+2))
        persistence_raw = float(betaincinv(n-failed, failed+1, weight/6000))
        persistence = float(hold["persistence_probability_lower"])
        require(0 <= persistence_raw-persistence < 2e-12,
                "Archived persistence endpoint is not rounded outward")
        classical = max(0.0, persistence-q_saved)
        close(classical, hold["classical_persistence_probability_lower"], "Classical persistence")
        require(persistence >= hold["display_persistence_lower"]
                and classical >= hold["display_classical_persistence_lower"], "Printed persistence rounding")
        peak = turnover[family]
        decrease = float(peak["intermediate_lower_confidence"])-register_upper
        close(decrease, peak["certified_decrease_at_least"], "Register turnover summary")
        require(decrease > .14, "Register decrease threshold is unsupported")
        result.append({"family": family, "completion_histories": int(row["completion_history_count"]),
                       "incomplete_conversion_upper_400": q_saved,
                       "register_entropy_upper_per_cell": register_upper,
                       "conversion_output_lower_per_cell": conversion_lower,
                       "late_occupation_gap_upper_per_cell": occupation_gap,
                       "persistent_histories_400_to1200": int(hold["persistent_histories"]),
                       "persistence_lower": persistence, "classical_persistence_lower": classical,
                       "register_turnover_lower_per_cell_from_saved_lower_endpoint": decrease})
    return {"rows": result, "joint_confidence_at_least": .95,
            "original_allocations_retained": True, "new_probability_events": 0,
            "recomputed": "Completion and persistence endpoints from saved counts, then their analytic consequences.",
            "summary_only": "Intermediate register lower endpoints. Underlying register path scores are not included.",
            "scope": "The q and register upper endpoints extend to all times >=400. Persistence refers to the stated observation grid."}


def entropy_claims(summary, values):
    endpoint_rows = read_csv("data/protocol_entropy/matched_entropy_bounds.csv")
    cohort_rows = read_json("data/protocol_entropy/cohort_provenance.json")
    require(summary["common_physical_time_count"] == 130, "Common observation count differs")
    close(summary["exact_initial"]["S"], math.log(2), "Exact initial system entropy")
    close(summary["exact_initial"]["SE"], math.log(2), "Exact initial joint entropy")
    early = [r for r in summary["requested_time_comparisons"]
             if r["t1"] == .02 and r["t2"] == 1 and
             (r["target"] == "S" or (r["target"] == "SE" and r["protocol"] == "autonomous"))]
    require(len(early) == 9 and all(r["change_upper"] < 0 for r in early),
            "Saved early common-time contrasts do not support all nine decreases")
    for row in early:
        close(row["change_upper"], row["final_upper"]-row["initial_lower"], "Early entropy contrast")
    increases, late = [], []
    for family in FAMILIES:
        cohort = [r for r in cohort_rows if r["family"] == family]
        require(len(cohort) == 2, "Both register conditions must be represented")
        for row in cohort:
            registered = row["protocol"] == "autonomous"
            require(row["physical_histories"] == (512 if registered else 128), "Physical cohort count differs")
            require(row["upper_evaluation_histories"] == (192 if registered else 60), "Evaluation cohort count differs")
        comparison = next(r for r in summary["S_formation_to_late_comparisons"]
                          if r["family"] == family and r["protocol"] == "autonomous"
                          and r["t1"] == 1 and r["t2"] == 400)
        initial = next(r for r in endpoint_rows if r["family"] == family
                       and r["protocol"] == "autonomous" and r["target"] == "S"
                       and float(r["t"]) == 1)
        lower = values[family]["lower_S_t400"]["mean"]-float(initial["upper"])
        close(lower, comparison["change_lower"], "Formation to late entropy lower contrast")
        require((lower > 0) == (family != "labyrinth"), "Resolved formation contrast differs")
        increases.append({"family": family, "time_start": 1, "time_end": 400,
                          "lower_estimate": lower, "saved_mcse": comparison["change_lower_mcse"],
                          "mcse_scope": "Saved paired standard error; early raw parent scores are not included."})
        for time in TIMES:
            bound = values[family][f"lower_S_t{time}"]
            increment = bound["mean"]-math.log(2)
            require(increment > 0, "Late system entropy lower estimate is below its initial entropy")
            late.append({"family": family, "time": time, "increment_lower_estimate": increment,
                         "mcse": bound["fixed_membership_mcse"]})
    at400 = [r["increment_lower_estimate"] for r in late if r["time"] == 400]
    require(round(min(at400), 3) == .431 and round(max(at400), 3) == .459,
            "Printed range of late lower estimates differs")
    p_lower, d_n = .981, 402
    ordered = []
    for time in TIMES:
        bound = values["stripe"][f"lower_N_t{time}"]
        estimate = max(0.0, (bound["mean"]-binary_entropy(p_lower)/M
                            -(1-p_lower)*math.log(d_n))/p_lower)
        standard_error = bound["fixed_membership_mcse"]/p_lower
        require(.320 <= estimate <= .324 and .001 <= standard_error <= .0014,
                "Printed ordered-stripe entropy estimate differs")
        ordered.append({"time": time, "lower_estimate": estimate,
                        "mcse_with_probability_endpoint_fixed": standard_error})
    return {"late_increments": late, "formation_to_400": increases,
            "early_common_time_summary_contrasts_verified": len(early),
            "ordered_stripe": {"persistence_lower_used": p_lower, "occupation_values_per_cell": d_n,
                               "parents": 252, "rows": ordered,
                               "finite_sample_entropy_sign_claim": False},
            "uncertainty": "Monte Carlo errors quantify estimates of bound expectations. They are separate from probability confidence events.",
            "early_figure_panel": "Retained vector asset from the original independent early comparison; its parent scores are not included."}


def analytic_consequences(parameters):
    rates = parameters["rates"]
    source, dephase, a, b = (F(rates[k]) for k in
                            ("source_r", "dephasing_eta", "leakage", "repair"))
    q = F(parameters["principal_incomplete_conversion_upper"])
    ell_inf = a/(a+b)
    e_inf = source*(1-ell_inf)/(source+2*dephase+a)
    plus, minus, log2 = log_interval(1+e_inf), log_interval(1-e_inf), log_interval(F(2))
    phi_lower = (1+e_inf)*plus[0]/2+(1-e_inf)*minus[0]/2
    ratio_upper = q*log2[1]/phi_lower
    require(ratio_upper < F(1,50), "Uniform coherence ratio <2% failed")
    # The exact local solution lies above e_inf for t>=1 for these rates.
    require(source+2*dephase-b == 20 and source*ell_inf/20 == ell_inf
            and 2**20*ell_inf > e_inf+ell_inf, "Uniform-time local-solution comparison failed")
    cert = read_json("data/reference_results/reservoir_correlations/exact_rational_certificate.json")
    require(F(cert["parameters"]["a"]) == a and F(cert["parameters"]["b"]) == b,
            "Reservoir certificate rates differ")
    rows = []
    for time, threshold in ((400, F(389,500)), (1200, F(93,25))):
        saved = next(r for r in cert["selected_time_enclosures"] if r["time"] == time)
        raw = saved["rational_lower"]
        l_lower = F(int(raw["numerator"]), int(raw["denominator"]))
        sum_lower = 2*l_lower-log2[1]
        require(sum_lower > threshold, "Printed subsystem entropy-sum threshold failed")
        rows.append({"time": time, "strict_display_lower": float(threshold),
                     "certified_lower_expression_approx": float(sum_lower)})
    raw_log = cert["log_certificate"]["rational_lower"]
    log_ratio_lower = F(int(raw_log["numerator"]), int(raw_log["denominator"]))
    output_rate = a*b/(a+b)*log_ratio_lower
    return {"uniform_coherence_ratio_upper_approx": float(ratio_upper),
            "coherence_ratio_strictly_below_two_percent_exact": True,
            "coherence_ratio_valid_for_all_t_ge400_on_existing_event": True,
            "subsystem_entropy_sum_increases": rows,
            "individual_output_asymptotic_rate_lower_approx": float(output_rate),
            "output_correlation_asymptotic_rate_lower_approx": float(2*output_rate),
            "arithmetic": "Exact rational logarithm enclosures for the displayed threshold comparisons."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path(os.environ.get("QTP_OUTPUT_DIR", str(ROOT/"reproduced")))/"release_claims")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    input_hashes = {name: sha(ROOT/name) for name in INPUTS}
    summary = read_json("data/protocol_entropy/main_summary.json")
    parameters = read_json("data/models/coherence_parameters.json")
    values, audit = reaggregate_late(output)
    result = {"schema": "QTP-release-claims-1", "passed": True,
              "late_parent_score_reaggregation": audit,
              "entropy": entropy_claims(summary, values),
              "probabilities": probability_claims(summary, parameters),
              "analytic_consequences": analytic_consequences(parameters),
              "input_sha256": input_hashes,
              "new_lattice_trajectories": 0, "new_reference_fits": 0,
              "raw_trajectory_replay": False,
              "reference_model_scope": "Frozen selections and available model hashes are included. Fitted model files and original physical histories are not reconstructed.",
              "proof_scope": "The manuscript and its appendices supply the analytic inequalities. This script checks their retained numerical consequences and saved empirical summaries."}
    require(input_hashes == {name: sha(ROOT/name) for name in INPUTS}, "An input changed during verification")
    (output/"results.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"passed": True, "late_score_rows_reaggregated": audit["score_rows"],
                      "mean_variables": audit["mean_variables"],
                      "covariance_entries": audit["covariance_entries"],
                      "new_lattice_trajectories": 0, "output": str(output)}, indent=2))


if __name__ == "__main__":
    main()
