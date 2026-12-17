import os
import csv
import json
import math
import hashlib

from pathlib import Path
from collections import defaultdict

run = Path(os.environ["RUN"])
ora = Path(os.environ["ORA"])

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

summary = read(run / "results/GSEA_summary.tsv")

assert len(summary) == 6
assert len({s["analysis"] for s in summary}) == 6

members = defaultdict(set)

for r in read(ora / "results/pathway_memberships.tsv"):
    members[(r["database"], r["term_id"])].add(
        r["ensembl_gene_id"]
    )

max_bh_error = 0
max_es_error = 0
total_tests = 0

for s in summary:

    name = s["analysis"]

    rows = read(run / "results" / f"{name}_results.tsv")
    ranks = read(run / "results" / f"{name}_ranks.tsv")

    assert len(rows) == int(s["pathways_tested"])
    assert len(ranks) == int(s["ranked_genes"])

    ids = [r["gene_id"] for r in ranks]
    scores = [float(r["statistic"]) for r in ranks]
    weights = [float(r["fgsea_weight"]) for r in ranks]

    assert len(set(ids)) == len(ids)

    assert all(
        math.isfinite(w) and w >= 0 for w in weights
    )

    assert all(
        a >= b for a, b in zip(scores, scores[1:])
    )

    positions = {g: i for i, g in enumerate(ids)}

    valid = sorted(
        [r for r in rows if r["pval"] != "NA"],
        key=lambda r: float(r["pval"])
    )

    running = 1.0

    for i in range(len(valid)-1, -1, -1):

        r = valid[i]
        p = float(r["pval"])

        assert 0 <= p <= 1

        running = min(
            running, p * len(rows) / (i+1)
        )

        max_bh_error = max(
            max_bh_error,
            abs(running - float(r["FDR"]))
        )

    for r in rows:

        member = members[
            (s["database"], r["pathway"])
        ] & positions.keys()

        assert len(member) == int(r["size"])
        assert 10 <= len(member) <= 500

        leading = {
            g for g in r["leadingEdge"].split(";") if g
        }

        assert leading <= member
        assert len(leading) == int(r["leading_edge_count"])

        if r["ES"] == "NA":
            continue

        hits = sorted(positions[g] for g in member)
        w = [weights[i] for i in hits]
        total = sum(w)

        if total == 0:
            w = [1.0] * len(hits)
            total = len(hits)

        nmiss = len(ids) - len(hits)

        cumulative = 0.0
        high, low = 0.0, 0.0

        for j, (pos, weight) in enumerate(zip(hits, w)):

            before = cumulative - (pos-j)/nmiss

            cumulative += weight/total

            after = cumulative - (pos-j)/nmiss

            high = max(high, after)
            low = min(low, before)

        observed = float(r["ES"])

        expected = high if high > -low else low

        # Handle exact or numerically near-equal extrema.
        if abs(high + low) < 1e-12:
            error = min(
                abs(observed),
                abs(observed-high),
                abs(observed-low)
            )
        else:
            error = abs(observed-expected)

        max_es_error = max(max_es_error, error)

    assert sum(
        r["pval"] == "NA" for r in rows
    ) == int(s["unavailable_pvalues"])

    assert sum(
        r["significant"] == "TRUE" for r in rows
    ) == (
        int(s["significant_higher"]) +
        int(s["significant_lower"])
    )

    total_tests += len(rows)

    print("PASS:", name, len(rows), "pathways")

assert max_bh_error < 1e-10
assert max_es_error < 1e-8

assert len(list((run / "figures").glob("*_GSEA.png"))) == 2
assert len(list((run / "figures").glob("*_GSEA.pdf"))) == 2

files = [
    *sorted((run / "results").iterdir()),
    *sorted((run / "figures").iterdir()),
    run / "rank_inputs.tsv",
    run / "run_gsea.R",
    run / "validate_gsea.py",
    run / "sessionInfo.txt",
    run / "fgsea-osx-arm64.lock.txt",
    run / "upstream_checksums.json"
]

report = {
    "status": "ranked_gene_set_enrichment_passed",
    "analyses": 6,
    "total_pathway_tests": total_tests,
    "fgsea_version": "1.36.2",
    "seed": 20261216,
    "minimum_pvalue_boundary": 1e-20,
    "rankings": [
        "signed_sqrt_edgeR_F",
        "limma_voom_moderated_t"
    ],
    "background": "existing_ORA_database_eligible_genes",
    "fgsea_internal_weights_recorded": True,
    "independent_BH_max_error": max_bh_error,
    "independent_ES_max_error": max_es_error,
    "summary": summary,
    "independent_biological_replication": False,
    "causal_inference": False,
    "output_sha256": {
        str(p.relative_to(run)): digest(p)
        for p in files
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("PASS: Independent BH verification:", max_bh_error)
print("PASS: Independent enrichment scores:", max_es_error)
print("PASS: Leading-edge membership validation.")
print("PASS: Output checksums recorded.")
