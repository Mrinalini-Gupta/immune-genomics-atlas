"""Independent single-causal-variant ABF implementation.

Methodological reference:
Giambartolomei et al. (2014).
DOI: 10.1371/journal.pgen.1004383

This is not the official R coloc package.
"""

import math


def logsumexp(values):

    values = tuple(values)

    if not values:
        return -math.inf

    maximum = max(values)

    if maximum == -math.inf:
        return maximum

    return maximum + math.log(
        math.fsum(
            math.exp(x - maximum)
            for x in values
        )
    )


def log_abf(beta, se, prior_sd=0.15):

    if not all(
        math.isfinite(x)
        for x in (beta, se, prior_sd)
    ):
        raise ValueError("Non-finite ABF input")

    if se <= 0 or prior_sd <= 0:
        raise ValueError("Invalid standard deviation")

    v = se ** 2
    w = prior_sd ** 2
    z = beta / se

    return 0.5 * (
        math.log(v / (v + w))
        + w / (v + w) * z ** 2
    )


def coloc_abf(
    trait1,
    trait2,
    p1=1e-4,
    p2=1e-4,
    p12=1e-5,
    prior_sd1=0.15,
    prior_sd2=0.15
):

    if not trait1 or set(trait1) != set(trait2):
        raise ValueError(
            "Both traits require identical variant sets"
        )

    if len(trait1) < 2:
        raise ValueError("At least two variants required")

    if not (
        0 < p1 < 1
        and 0 < p2 < 1
        and 0 < p12 <= min(p1, p2)
    ):
        raise ValueError("Invalid priors")

    variants = sorted(trait1)

    n = len(variants)

    if n * max(p1, p2) >= 1:
        raise ValueError("Region too large for supplied priors")

    a = [
        log_abf(*trait1[key], prior_sd1)
        for key in variants
    ]

    b = [
        log_abf(*trait2[key], prior_sd2)
        for key in variants
    ]

    joint = [x + y for x, y in zip(a, b)]

    # Compute distinct-variant configurations without
    # subtracting nearly equal large floating-point values.

    prefix = [-math.inf] * (n + 1)
    suffix = [-math.inf] * (n + 1)

    for i in range(n):
        prefix[i + 1] = logsumexp(
            (prefix[i], b[i])
        )

    for i in range(n - 1, -1, -1):
        suffix[i] = logsumexp(
            (suffix[i + 1], b[i])
        )

    distinct = logsumexp(
        a[i] + logsumexp(
            (prefix[i], suffix[i + 1])
        )
        for i in range(n)
    )

    log_weights = [
        0.0,
        math.log(p1) + logsumexp(a),
        math.log(p2) + logsumexp(b),
        math.log(p1) + math.log(p2) + distinct,
        math.log(p12) + logsumexp(joint)
    ]

    denominator = logsumexp(log_weights)

    posterior = {
        f"H{i}": math.exp(value - denominator)
        for i, value in enumerate(log_weights)
    }

    shared_denominator = logsumexp(joint)

    conditional_shared = {
        key: math.exp(value - shared_denominator)
        for key, value in zip(variants, joint)
    }

    assert abs(sum(posterior.values()) - 1) < 1e-10
    assert abs(sum(conditional_shared.values()) - 1) < 1e-10

    return posterior, conditional_shared
