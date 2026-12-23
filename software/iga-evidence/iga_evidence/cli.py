"""Dependency-free checkpoint verification and ranking audit."""

import argparse
import csv
import gzip
import hashlib
import json
import math

from collections import defaultdict
from pathlib import Path

from iga_evidence import __version__


class IntegrityError(RuntimeError):
    """Raised when an evidence integrity check fails."""


def require(condition, message):
    if not condition:
        raise IntegrityError(message)


def sha256(path):

    digest = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def read_json(path):

    return json.loads(
        Path(path).read_text(encoding="utf-8")
    )


def safe_path(root, relative):

    root = Path(root).resolve()
    relative = Path(relative)

    require(
        not relative.is_absolute()
        and ".." not in relative.parts,
        f"Unsafe relative path: {relative}"
    )

    path = (root / relative).resolve()

    require(
        path.is_relative_to(root),
        f"Path escapes permitted root: {relative}"
    )

    return path


def verify_file(path, expected, cache):

    path = Path(path).resolve()

    require(
        path.is_file(),
        f"Missing file: {path}"
    )

    if path not in cache:
        cache[path] = sha256(path)

    require(
        cache[path] == expected,
        f"SHA256 mismatch: {path}"
    )


def verify_checkpoints(root, contract):

    root = Path(root).resolve()
    scratch = (root / "scratch").resolve()

    checked = {}
    output_count = 0
    protected_paths = set()
    summaries = {}

    for name, entry in contract[
        "checkpoints"
    ].items():

        folder = safe_path(
            root,
            entry["relative_path"]
        )

        require(
            folder.is_relative_to(scratch),
            "Checkpoint is outside scratch"
        )

        manifest = folder / "validation.json"

        verify_file(
            manifest,
            entry["manifest_sha256"],
            checked
        )

        report = read_json(manifest)

        require(
            report["status"] == entry["status"]
            and report["published_commit"]
                == entry["published_commit"],
            f"Unexpected checkpoint identity: {name}"
        )

        for field, expected in entry[
            "expected_metrics"
        ].items():

            require(
                report[field] == expected,
                f"Unexpected metric: {name}/{field}"
            )

        for relative, digest in report[
            "output_checksums"
        ].items():

            verify_file(
                safe_path(folder, relative),
                digest,
                checked
            )

            output_count += 1

        protected = (
            folder / "protected_input_checksums.json"
        )

        if entry.get("protected_inventory_required", True):

            require(
                "protected_input_checksums.json"
                in report["output_checksums"],
                f"Missing protected inventory: {name}"
            )

        if protected.is_file():

            inputs = read_json(protected)

            for relative, digest in inputs.items():

                path = safe_path(root, relative)

                require(
                    path.is_relative_to(scratch),
                    "Protected input outside scratch"
                )

                verify_file(
                    path,
                    digest,
                    checked
                )

                protected_paths.add(path)

        summaries[name] = {
            "status": "passed",
            "outputs_verified":
                len(report["output_checksums"]),
            "historical_metrics_verified":
                len(entry["expected_metrics"])
        }

    return {
        "status": "evidence_checkpoint_verification_passed",
        "checkpoints_verified": len(summaries),
        "checkpoint_output_records_verified": output_count,
        "unique_files_checksummed": len(checked),
        "unique_protected_inputs_verified":
            len(protected_paths),
        "checkpoint_summary": summaries,
        "verification_scope":
            "frozen_artifact_integrity",
        "new_model_fits_performed": False
    }


def read_table(path):

    csv.field_size_limit(10000000)

    path = Path(path)

    opener = (
        gzip.open
        if path.name.endswith(".gz")
        else open
    )

    with opener(
        path,
        "rt",
        encoding="utf-8",
        newline=""
    ) as stream:

        reader = csv.DictReader(
            stream,
            delimiter="\t"
        )

        require(
            reader.fieldnames is not None
            and len(reader.fieldnames)
                == len(set(reader.fieldnames)),
            f"Invalid table header: {path}"
        )

        rows = list(reader)

        require(
            all(None not in row for row in rows),
            "Unexpected extra table columns"
        )

        return rows


def number(value):

    result = float(value)

    require(
        math.isfinite(result),
        "Nonfinite numerical value"
    )

    return result


def boolean(value):

    value = str(value).lower()

    require(
        value in {"true", "false", "1", "0"},
        "Invalid Boolean value"
    )

    return value in {"true", "1"}


def close(a, b):

    return math.isclose(
        a,
        b,
        rel_tol=1e-10,
        abs_tol=1e-13
    )


def weighted_score(record, weights):

    require(
        bool(weights)
        and all(
            math.isfinite(w) and w >= 0
            for w in weights.values()
        )
        and close(
            math.fsum(weights.values()),
            1.0
        ),
        "Invalid scoring weights"
    )

    terms = []

    for field, weight in weights.items():

        value = number(record[field])

        require(
            0 <= value <= 1,
            f"Invalid scoring dimension: {field}"
        )

        terms.append(value * weight)

    return math.fsum(terms)


def record_key(row):

    return (
        row["gene_id"],
        row["annotation"],
        row["direction"]
    )


def rank_gene_records(rows, field):

    best = {}

    ordered = sorted(
        rows,
        key=lambda row: (
            -number(row[field]),
            *record_key(row)
        )
    )

    for row in ordered:

        best.setdefault(
            row["gene_id"],
            row
        )

    ranked = {}
    score_ranks = {}

    for position, (gene, row) in enumerate(
        best.items(), 1
    ):

        score = number(row[field])

        rank = score_ranks.setdefault(
            score,
            position
        )

        ranked[gene] = {
            "rank": rank,
            "score": score,
            "record_key": record_key(row)
        }

    return ranked


def audit_rankings(folder, expected):

    folder = Path(folder)

    config = read_json(
        folder / "configuration.json"
    )

    scenarios = config["scenario_weights"]
    cutoff = config["top_rank_threshold"]

    rows = read_table(
        folder / "all_candidate_prioritisation_records.tsv"
    )

    historical = read_table(
        folder / "all_weighting_scenario_rankings.tsv.gz"
    )

    final = read_table(
        folder / "final_exploratory_gene_prioritisation.tsv"
    )

    robust_saved = read_table(
        folder / "scenario_robust_priority_candidates.tsv"
    )

    require(
        len(rows) == expected[
            "original_candidate_gene_lineage_records"
        ],
        "Candidate record count differs"
    )

    keys = [record_key(row) for row in rows]

    require(
        len(keys) == len(set(keys)),
        "Duplicate candidate record identity"
    )

    genes = {
        row["gene_id"] for row in rows
    }

    require(
        len(genes) == expected[
            "unique_candidate_genes"
        ],
        "Candidate gene count differs"
    )

    require(
        len(scenarios) == expected[
            "weighting_scenarios"
        ],
        "Weighting scenario count differs"
    )

    historical_by_scenario = defaultdict(dict)

    for row in historical:

        name = row["scenario"]
        gene = row["gene_id"]

        require(
            gene not in historical_by_scenario[name],
            "Duplicate historical scenario record"
        )

        historical_by_scenario[name][gene] = row

    require(
        set(historical_by_scenario) == set(scenarios),
        "Historical scenario inventory differs"
    )

    score_checks = 0
    rank_checks = 0
    maximum_error = 0.
    scenario_results = {}
    ranks_by_gene = defaultdict(dict)
    top_sets = []

    for name, weights in scenarios.items():

        field = "score_" + name

        # Independently recompute every weighted
        # score using the exported evidence dimensions.

        for row in rows:

            calculated = weighted_score(
                row,
                weights
            )

            saved = number(row[field])

            require(
                close(calculated, saved),
                f"Weighted score mismatch: {record_key(row)}"
            )

            maximum_error = max(
                maximum_error,
                abs(calculated-saved)
            )

            score_checks += 1

        # Independently reconstruct competition ranks
        # using the verified frozen numerical scores.
        # This preserves their exact floating-point ties.

        ranked = rank_gene_records(
            rows,
            field
        )

        saved = historical_by_scenario[name]

        require(
            set(ranked) == set(saved) == genes,
            f"Scenario gene inventory differs: {name}"
        )

        top = set()

        for gene, value in ranked.items():

            original = saved[gene]

            require(
                value["rank"] ==
                    number(original["priority_rank"]),
                f"Rank mismatch: {name}/{gene}"
            )

            require(
                value["record_key"] ==
                    record_key(original),
                f"Selected lineage mismatch: {name}/{gene}"
            )

            require(
                close(
                    value["score"],
                    number(original[field])
                ),
                "Historical ranked score differs"
            )

            included = value["rank"] <= cutoff

            require(
                included == boolean(
                    original["top_25_including_ties"]
                ),
                "Historical top-set membership differs"
            )

            ranks_by_gene[gene][name] = value["rank"]

            if included:
                top.add(gene)

            rank_checks += 1

        top_sets.append(top)

        scenario_results[name] = {
            "ranked_genes": len(ranked),
            "top_set_including_ties": len(top)
        }

    robust = set.intersection(*top_sets)

    final_genes = {
        row["gene_id"] for row in final
    }

    require(
        len(final) == len(final_genes)
        and final_genes == genes,
        "Final gene inventory differs"
    )

    for row in final:

        gene = row["gene_id"]

        for scenario, rank in ranks_by_gene[
            gene
        ].items():

            require(
                number(row["rank_" + scenario]) == rank,
                "Final combined ranking differs"
            )

        require(
            boolean(
                row["robust_top_25_priority"]
            ) == (gene in robust),
            "Final robust membership differs"
        )

        require(
            not boolean(
                row["validated_therapeutic_target"]
            ),
            "Unsupported validated target claim"
        )

    saved_robust_ids = {
        row["gene_id"] for row in robust_saved
    }

    require(
        len(robust_saved) == len(saved_robust_ids)
        and saved_robust_ids == robust,
        "Robust candidate table differs"
    )

    require(
        len(robust) == expected[
            "robust_top_25_priority_candidates"
        ]
        and rank_checks == expected[
            "gene_scenario_records"
        ],
        "Final ranking audit inventory differs"
    )

    return {
        "status": "independent_ranking_audit_passed",
        "candidate_records": len(rows),
        "unique_candidate_genes": len(genes),
        "weighting_scenarios": len(scenarios),
        "weighted_scores_independently_recomputed":
            score_checks,
        "gene_scenario_ranks_independently_verified":
            rank_checks,
        "maximum_absolute_score_error":
            maximum_error,
        "robust_priority_candidates": len(robust),
        "scenario_results": scenario_results,
        "validated_therapeutic_targets": 0,
        "raw_evidence_reconstructed": False,
        "new_external_API_requests": 0
    }


def main(argv=None):

    parser = argparse.ArgumentParser(
        prog="iga-evidence",
        description=(
            "Offline immune-genomics evidence "
            "verification and ranking auditing"
        )
    )

    parser.add_argument(
        "--version",
        action="version",
        version=__version__
    )

    commands = parser.add_subparsers(
        dest="command",
        required=True
    )

    for command in [
        "verify",
        "audit-ranking",
        "audit-all"
    ]:

        sub = commands.add_parser(command)

        sub.add_argument(
            "--root",
            required=True,
            type=Path
        )

        sub.add_argument(
            "--contract",
            required=True,
            type=Path
        )

    args = parser.parse_args(argv)

    try:

        contract = read_json(args.contract)

        result = {
            "software_version": __version__
        }

        # Always verify the frozen input evidence
        # before auditing numerical rankings.

        verification = verify_checkpoints(
            args.root,
            contract
        )

        result["verification"] = verification

        if args.command in {
            "audit-ranking",
            "audit-all"
        }:

            entry = contract["checkpoints"][
                "target_prioritisation"
            ]

            folder = safe_path(
                args.root,
                entry["relative_path"]
            )

            result["ranking_audit"] = (
                audit_rankings(
                    folder,
                    entry["expected_metrics"]
                )
            )

        result["status"] = "passed"

        print(
            json.dumps(
                result,
                indent=2,
                sort_keys=True,
                allow_nan=False
            )
        )

    except (
        IntegrityError,
        OSError,
        ValueError,
        KeyError
    ) as exc:

        parser.exit(
            1,
            f"Integrity audit failed: {exc}\n"
        )


if __name__ == "__main__":
    main()
