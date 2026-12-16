import csv
import json
import math
import random
import sys

from pathlib import Path

from coloc_abf import coloc_abf, log_abf

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

rng = random.Random(20261215)

N_VARIANTS = 80
SE = 0.03
PRIOR_SD = 0.15
P1 = P2 = 1e-4
P12 = 1e-5

variants = [
    f"synthetic_{i+1:03d}"
    for i in range(N_VARIANTS)
]


def correlated_noise(rho):

    z = [rng.gauss(0, 1)]

    for _ in range(1, N_VARIANTS):

        z.append(
            rho * z[-1]
            + math.sqrt(1 - rho**2)
            * rng.gauss(0, 1)
        )

    return z


def simulate(causal, rho):

    z = correlated_noise(rho)

    if causal is not None:

        for i in range(N_VARIANTS):

            z[i] += 12 * rho ** abs(i - causal)

    return {
        key: (SE * value, SE)
        for key, value in zip(variants, z)
    }


def exhaustive_reference(t1, t2, p12):

    # Independent O(n^2) enumeration on moderate
    # synthetic fixtures, using ordinary Bayes factors.

    v = SE**2
    w = PRIOR_SD**2

    def bf(beta):
        return (
            math.sqrt(v / (v + w))
            * math.exp(
                beta**2 * w / (2*v*(v+w))
            )
        )

    a = [bf(t1[key][0]) for key in variants]
    b = [bf(t2[key][0]) for key in variants]

    shared = math.fsum(
        x*y for x, y in zip(a, b)
    )

    distinct = math.fsum(
        a[i]*b[j]
        for i in range(N_VARIANTS)
        for j in range(N_VARIANTS)
        if i != j
    )

    weights = [
        1.0,
        P1 * math.fsum(a),
        P2 * math.fsum(b),
        P1 * P2 * distinct,
        p12 * shared
    ]

    total = math.fsum(weights)

    return {
        f"H{i}": x/total
        for i, x in enumerate(weights)
    }


scenarios = [
    ("H0", None, None, 0.65),
    ("H1", 17, None, 0.65),
    ("H2", None, 62, 0.65),
    ("H3", 17, 62, 0.65),
    ("H4", 17, 17, 0.65),

    # Deliberately difficult case:
    # distinct neighbouring causal variants in very high LD.
    ("distinct_high_ld", 17, 18, 0.995)
]

summaries = []
sensitivity = []
synthetic_inputs = []
maximum_error = 0.0

for expected, c1, c2, rho in scenarios:

    t1 = simulate(c1, rho)
    t2 = simulate(c2, rho)

    for key in variants:

        synthetic_inputs.append({
            "scenario": expected,
            "variant": key,
            "beta1": t1[key][0],
            "se1": t1[key][1],
            "beta2": t2[key][0],
            "se2": t2[key][1]
        })

    posterior, shared = coloc_abf(t1, t2)

    reference = exhaustive_reference(t1, t2, P12)

    error = max(
        abs(posterior[h] - reference[h])
        for h in posterior
    )

    maximum_error = max(maximum_error, error)

    assert error < 1e-10

    winner = max(posterior, key=posterior.get)

    if expected != "distinct_high_ld":

        assert winner == expected, (
            expected, posterior
        )

        assert posterior[expected] >= 0.8

    top_shared = max(shared, key=shared.get)

    if expected == "H4":
        assert top_shared == variants[c1]

    # Variant-order invariance.

    reversed_t2 = dict(reversed(list(t2.items())))

    reordered, _ = coloc_abf(t1, reversed_t2)

    assert reordered == posterior

    # ABF posterior invariance to reversal of an
    # entire trait's effect direction.

    reversed_effects = {
        key: (-beta, se)
        for key, (beta, se) in t2.items()
    }

    sign_test, _ = coloc_abf(t1, reversed_effects)

    assert sign_test == posterior

    row = {
        "scenario": expected,
        "causal_trait1": (
            variants[c1] if c1 is not None else ""
        ),
        "causal_trait2": (
            variants[c2] if c2 is not None else ""
        ),
        "rho": rho,
        **posterior,
        "highest_posterior_hypothesis": winner,
        "top_variant_conditional_on_H4": top_shared,
        "enumeration_error": error
    }

    summaries.append(row)

    print(
        expected,
        "| selected:", winner,
        "| posterior:", round(posterior[winner], 6)
    )

    for prior in (
        1e-8, 1e-7, 1e-6,
        5e-6, 1e-5, 5e-5, 1e-4
    ):

        probabilities, _ = coloc_abf(
            t1, t2, p12=prior
        )

        reference = exhaustive_reference(
            t1, t2, prior
        )

        difference = max(
            abs(probabilities[h] - reference[h])
            for h in probabilities
        )

        maximum_error = max(
            maximum_error, difference
        )

        assert difference < 1e-10

        sensitivity.append({
            "scenario": expected,
            "p1": P1,
            "p2": P2,
            "p12": prior,
            **probabilities,
            "H4_at_least_0_8":
                probabilities["H4"] >= 0.8
        })


# Stress test: extremely strong association.
# Ordinary Bayes-factor exponentiation would overflow.

extreme = {
    key: (30.0 if i == 17 else 0.0, SE)
    for i, key in enumerate(variants)
}

posterior, _ = coloc_abf(extreme, extreme)

assert all(
    math.isfinite(x)
    for x in posterior.values()
)

assert posterior["H4"] > 0.999

print("PASS: Extreme-signal numerical stability.")


# Invalid-input rejection tests.

def must_reject(operation):

    try:
        operation()
    except ValueError:
        return

    raise AssertionError("Invalid input was accepted")


must_reject(lambda: log_abf(1.0, 0.0))

must_reject(lambda: log_abf(float("nan"), SE))

must_reject(
    lambda: coloc_abf(
        {"a": (0.1, SE)},
        {"b": (0.1, SE)}
    )
)

must_reject(
    lambda: coloc_abf(
        extreme, extreme, p12=0.5
    )
)

print("PASS: Invalid-input rejection.")


def write_tsv(filename, rows):

    with (out / filename).open(
        "w", newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)


write_tsv(
    "synthetic_summary_statistics.tsv",
    synthetic_inputs
)

write_tsv(
    "hypothesis_validation.tsv",
    summaries
)

write_tsv(
    "prior_sensitivity.tsv",
    sensitivity
)

report = {
    "status": "synthetic_abf_validation_passed",
    "implementation": "independent_python_abf",
    "simulation_seed": 20261215,
    "variants_per_scenario": N_VARIANTS,
    "standard_scenarios_passed": 5,
    "high_ld_stress_scenarios": 1,
    "prior_sensitivity_configurations": len(sensitivity),
    "maximum_exhaustive_enumeration_error": maximum_error,
    "posterior_normalisation_passed": True,
    "variant_order_invariance_passed": True,
    "effect_direction_invariance_passed": True,
    "extreme_signal_stability_passed": True,
    "invalid_input_rejection_passed": True,
    "official_coloc_package_comparison": "pending",
    "real_data_colocalisation": "not_performed",
    "limitations": [
        "Synthetic correlated summary statistics.",
        "Fixed marginal standard errors.",
        "Strong single-causal-variant fixtures.",
        "Not a statistical calibration study.",
        "High LD can obscure distinct causal variants."
    ]
}

(out / "validation_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

print("PASS: All synthetic ABF validation tests.")
