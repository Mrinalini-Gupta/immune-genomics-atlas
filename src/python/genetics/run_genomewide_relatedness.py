#!/usr/bin/env python3

"""Checksum-verified autosomal KING count aggregation."""

import hashlib
import json
import math
import os
import re
import shutil
import statistics
import subprocess

from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(os.environ["IGA_ROOT"])
WORK = Path(os.environ["IGA_WORK"])

RAW = ROOT / "data/raw/ld_reference/1000genomes_phase3_grch37"

CHR1 = (
    ROOT / "scratch/ld-reference-chr1-filtered.IMqLPK"
)

PREVIOUS = ROOT / "scratch/ld-marker-sensitivity.cToZDi"

BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp"

TREE = BASE + "/current.tree"

THRESHOLD = 0.0884

SAMPLES = (
    RAW / "EUR.samples.txt"
).read_text().splitlines()

SAMPLE_SET = set(SAMPLES)

assert len(SAMPLES) == len(SAMPLE_SET) == 503

EXPECTED_PAIRS = 503 * 502 // 2


def execute(*args):

    args = [str(a) for a in args]

    print("+", " ".join(args), flush=True)

    subprocess.run(args, check=True)


def digest(path, algorithm="sha256"):

    with path.open("rb") as handle:

        return hashlib.file_digest(
            handle, algorithm
        ).hexdigest()


def save_json(path, value):

    temporary = path.with_suffix(
        path.suffix + ".tmp"
    )

    temporary.write_text(
        json.dumps(value, indent=2) + "\n"
    )

    temporary.replace(path)


def filename(chrom):

    return (
        f"ALL.chr{chrom}."
        "phase3_shapeit2_mvncall_integrated_v5b."
        "20130502.genotypes.vcf.gz"
    )


def verify_previous():

    qc = json.loads(
        (CHR1 / "filtered_reference_report.json").read_text()
    )

    assert qc["retained_samples"] == 503
    assert qc["retained_snps"] == 661226

    for name, expected in qc["output_sha256"].items():

        assert digest(CHR1 / name) == expected, name

    report = json.loads(
        (PREVIOUS / "marker_sensitivity_report.json").read_text()
    )

    assert report["kinship_summary"]["all_common"][
        "pairs_above_0.0884"
    ] == 1

    assert report["threshold_crossing_comparison"][
        "flagged_in_all_three"
    ] == 1

    assert digest(
        RAW / filename(1)
    ) == (
        "d259ae8ba408048e9b793dd70970fde5d"
        "426e8f165464d5e6bdee7963f27c4b9"
    )

    print("PASS: Previous scientific evidence verified.")


def acquire_inventory():

    target = WORK / "publisher_inventory.tsv"

    pattern = re.compile(
        r"^ftp/release/20130502/"
        r"ALL\.chr([0-9]+)\."
        r"phase3_shapeit2_mvncall_integrated_v5b\."
        r"20130502\.genotypes\.vcf\.gz$"
    )

    def parse_inventory(path):

        records = {}

        for line in path.read_text().splitlines():

            fields = line.split()

            match = pattern.fullmatch(fields[0])

            if not match:
                continue

            chrom = int(match.group(1))

            if not 1 <= chrom <= 22:
                continue

            size = int(fields[2])
            md5 = fields[-1].lower()

            assert re.fullmatch(
                r"[0-9a-f]{32}", md5
            )

            assert chrom not in records

            records[chrom] = {
                "filename": filename(chrom),
                "size": size,
                "md5": md5,
                "url": BASE + "/release/20130502/"
                       + filename(chrom)
            }

        assert set(records) == set(range(1, 23))

        return records

    if target.exists():

        return parse_inventory(target)

    print(
        "Retrieving official publisher inventory.",
        flush=True
    )

    temporary = target.with_suffix(".tmp")

    process = subprocess.Popen(
        [
            "curl",
            "--fail",
            "--location",
            "--silent",
            "--show-error",
            "--connect-timeout", "60",
            "--max-time", "600",
            TREE
        ],
        stdout=subprocess.PIPE,
        text=True
    )

    with temporary.open("w") as handle:

        for line in process.stdout:

            fields = line.split()

            if fields and pattern.fullmatch(fields[0]):

                handle.write(line)

    if process.wait() != 0:

        raise RuntimeError(
            "Publisher inventory retrieval failed."
        )

    records = parse_inventory(temporary)

    temporary.replace(target)

    return records


def verify_file(path, entry):

    return (
        path.exists()
        and path.stat().st_size == entry["size"]
        and digest(path, "md5") == entry["md5"]
    )


def acquire_chromosome(entry):

    path = RAW / entry["filename"]

    if verify_file(path, entry):

        print(
            "PASS: Existing publisher-verified file:",
            path.name
        )

        return path

    if path.exists():

        timestamp = datetime.now(
            timezone.utc
        ).strftime("%Y%m%dT%H%M%S%f")

        path.rename(
            path.with_name(
                path.name + ".unverified." + timestamp
            )
        )

    candidate = path.with_name(path.name + ".part")

    if candidate.exists() and not verify_file(candidate, entry):

        if candidate.stat().st_size >= entry["size"]:

            candidate.rename(
                candidate.with_name(
                    candidate.name + ".failed."
                    + datetime.now(timezone.utc).strftime(
                        "%Y%m%dT%H%M%S%f"
                    )
                )
            )

    if not verify_file(candidate, entry):

        command = [
            "curl",
            "--fail",
            "--location",
            "--connect-timeout", "60",
            "--max-time", "7200",
            "--progress-bar"
        ]

        if candidate.exists():

            command += ["--continue-at", "-"]

        command += [
            "--output", str(candidate),
            entry["url"]
        ]

        execute(*command)

    if not verify_file(candidate, entry):

        raise RuntimeError(
            f"Publisher checksum mismatch: {candidate}"
        )

    execute("bgzip", "-t", candidate)

    candidate.replace(path)

    print("PASS: Publisher checksum verified.")

    return path


def king_from_counts(hh, ibs0, h1, h2):

    denominator = 4 * (hh + min(h1, h2))

    assert denominator > 0

    return 0.5 - (
        4 * ibs0 + h1 + h2
    ) / denominator


assert king_from_counts(10, 0, 0, 0) == 0.5

assert king_from_counts(10, 5, 0, 0) == 0.0


def read_king(path):

    with path.open() as handle:

        header = handle.readline().split()

        header = [
            {"IID1": "ID1", "IID2": "ID2"}.get(
                name.lstrip("#"),
                name.lstrip("#")
            )
            for name in header
        ]

        required = {
            "ID1", "ID2", "NSNP",
            "HETHET", "IBS0",
            "HET1_HOM2", "HET2_HOM1",
            "KINSHIP"
        }

        assert required <= set(header), header

        for line in handle:

            fields = line.split()

            if not fields:
                continue

            assert len(fields) == len(header)

            row = dict(zip(header, fields))

            a, b = row["ID1"], row["ID2"]

            assert a in SAMPLE_SET
            assert b in SAMPLE_SET
            assert a != b

            nsnp = int(row["NSNP"])
            hh = int(row["HETHET"])
            ibs0 = int(row["IBS0"])
            h1 = int(row["HET1_HOM2"])
            h2 = int(row["HET2_HOM1"])

            assert nsnp > 0
            assert min(hh, ibs0, h1, h2) >= 0
            assert hh + ibs0 + h1 + h2 <= nsnp

            observed = float(row["KINSHIP"])

            calculated = king_from_counts(
                hh, ibs0, h1, h2
            )

            assert math.isclose(
                observed,
                calculated,
                abs_tol=5e-6,
                rel_tol=5e-6
            ), (path.name, observed, calculated)

            if a > b:

                a, b = b, a
                h1, h2 = h2, h1

            yield (a, b), (
                nsnp, hh, ibs0, h1, h2
            ), observed


def validate_chromosome(table):

    seen = set()

    marker_counts = set()

    flagged = 0

    values = []

    for pair, counts, coefficient in read_king(table):

        assert pair not in seen

        seen.add(pair)

        marker_counts.add(counts[0])

        flagged += coefficient > THRESHOLD

        values.append(coefficient)

    assert len(seen) == EXPECTED_PAIRS

    # Genotype missingness filter is zero.
    assert len(marker_counts) == 1

    return {
        "pairs": len(seen),
        "markers": next(iter(marker_counts)),
        "median_kinship": statistics.median(values),
        "maximum_kinship": max(values),
        "flagged_pairs": flagged
    }


def process_chromosome(chrom, entry):

    out = WORK / f"chr{chrom:02d}"

    out.mkdir(exist_ok=True)

    table = out / "king.kin0"

    checkpoint = out / "validated.json"

    if checkpoint.exists() and table.exists():

        recorded = json.loads(
            checkpoint.read_text()
        )

        if (
            recorded["source_md5"] == entry["md5"]
            and recorded["king_sha256"] == digest(table)
            and recorded["sample_list_sha256"] == digest(
                RAW / "EUR.samples.txt"
            )
            and recorded["method"] == "common_snp_king_v1"
        ):

            validate_chromosome(table)

            print(
                f"PASS: Chromosome {chrom} already validated."
            )

            return recorded

    source = acquire_chromosome(entry)

    if chrom == 1:

        input_args = [
            "--pfile",
            str(CHR1 / "chr1_eur_maf01")
        ]

    else:

        subset = out / "eur_biallelic_snps.vcf.gz"

        execute(
            "bcftools", "view",
            "--samples-file", RAW / "EUR.samples.txt",
            "--min-alleles", "2",
            "--max-alleles", "2",
            "--types", "snps",
            "--threads", "2",
            "--output-type", "z",
            "--output", subset,
            source
        )

        execute("bgzip", "-t", subset)

        input_args = [
            "--vcf", str(subset)
        ]

    execute(
        "plink2",
        *input_args,
        "--chr", str(chrom),
        "--snps-only", "just-acgt",
        "--maf", "0.05",
        "--geno", "0",
        "--make-king-table",
        "counts",
        "cols=id,nsnp,hethet,ibs0,ibs1,kinship",
        "--threads", "2",
        "--memory", "2048",
        "--out", out / "king"
    )

    result = validate_chromosome(table)

    if chrom == 1:

        assert result["markers"] == 461074
        assert result["flagged_pairs"] == 1

        assert abs(
            result["median_kinship"] - (-0.00846847)
        ) < 1e-6

        print("PASS: Original chr1 result reproduced.")

    result.update({
        "chromosome": chrom,
        "source_md5": entry["md5"],
        "source_url": entry["url"],
        "king_sha256": digest(table),
        "sample_list_sha256": digest(
            RAW / "EUR.samples.txt"
        ),
        "method": "common_snp_king_v1",
        "maf_threshold": 0.05,
        "maximum_missingness": 0.0,
        "ld_pruning": False
    })

    save_json(checkpoint, result)

    print(
        f"PASS: Chromosome {chrom}: "
        f"{result['markers']:,} common SNPs; "
        f"{result['flagged_pairs']} flagged pairs.",
        flush=True
    )

    return result


def aggregate(results):

    totals = {}

    for chrom in range(1, 23):

        table = WORK / f"chr{chrom:02d}" / "king.kin0"

        seen = set()

        for pair, counts, _ in read_king(table):

            assert pair not in seen

            seen.add(pair)

            if pair not in totals:

                totals[pair] = [0, 0, 0, 0, 0]

            for i, count in enumerate(counts):

                totals[pair][i] += count

        assert len(seen) == EXPECTED_PAIRS

        assert seen == set(totals)

    expected_markers = sum(
        result["markers"] for result in results
    )

    values = []

    flagged = []

    target = WORK / "genomewide_kinship.tsv"

    header = (
        "IID1\tIID2\tNSNP\tHETHET\tIBS0\t"
        "HET1_HOM2\tHET2_HOM1\tKINSHIP\n"
    )

    with target.open("w") as handle:

        handle.write(header)

        for (a, b), counts in sorted(totals.items()):

            nsnp, hh, ibs0, h1, h2 = counts

            assert nsnp == expected_markers

            coefficient = king_from_counts(
                hh, ibs0, h1, h2
            )

            values.append(coefficient)

            handle.write(
                "\t".join(
                    map(str, [
                        a, b, *counts, coefficient
                    ])
                ) + "\n"
            )

            if coefficient > THRESHOLD:

                flagged.append(
                    (a, b, coefficient)
                )

    assert len(values) == EXPECTED_PAIRS

    flagged.sort(
        key=lambda row: row[2],
        reverse=True
    )

    with (
        WORK / "genomewide_flagged_pairs.tsv"
    ).open("w") as handle:

        handle.write("IID1\tIID2\tKINSHIP\n")

        for row in flagged:

            handle.write(
                "\t".join(map(str, row)) + "\n"
            )

    old_flagged = set()

    old_table = PREVIOUS / "all_common.kin0"

    with old_table.open() as handle:

        header = handle.readline().split()

        header[0] = header[0].lstrip("#")

        for line in handle:

            if not line.strip():
                continue

            row = dict(zip(header, line.split()))

            if float(row["KINSHIP"]) > THRESHOLD:

                old_flagged.add(
                    tuple(sorted([
                        row["IID1"], row["IID2"]
                    ]))
                )

    assert len(old_flagged) == 1

    new_flagged = {
        (a, b) for a, b, value in flagged
    }

    report = {
        "status": "autosomal_kinship_screen_completed",
        "chromosomes": list(range(1, 23)),
        "samples": len(SAMPLES),
        "pairs": len(values),
        "total_common_snps": expected_markers,
        "median_kinship": statistics.median(values),
        "mean_kinship": statistics.fmean(values),
        "minimum_kinship": min(values),
        "maximum_kinship": max(values),
        "review_threshold": THRESHOLD,
        "flagged_pairs": len(flagged),
        "flagged_individuals": len({
            sample
            for a, b, value in flagged
            for sample in [a, b]
        }),
        "previous_chr1_pair_still_flagged": bool(
            old_flagged & new_flagged
        ),
        "individuals_removed": 0,
        "chromosome_results": results,
        "output_sha256": {
            target.name: digest(target),
            "genomewide_flagged_pairs.tsv": digest(
                WORK / "genomewide_flagged_pairs.tsv"
            )
        },
        "limitations": [
            "Unpruned markers are correlated.",
            "Chromosomes contribute according to marker counts.",
            "Kinship screening does not establish exact pedigree.",
            "No automatic sample exclusions."
        ]
    }

    save_json(
        WORK / "genomewide_report.json",
        report
    )

    print(json.dumps(report, indent=2))


def main():

    verify_previous()

    records = acquire_inventory()

    assert records[1]["md5"] == (
        "76f1d3fef27c6c3f451cdfc515250a0e"
    )

    remaining = sum(
        entry["size"]
        for entry in records.values()
        if not (RAW / entry["filename"]).exists()
    )

    free = shutil.disk_usage(ROOT).free

    print(
        "Additional downloads approximately:",
        round(remaining / 2**30, 2), "GiB"
    )

    print(
        "Available storage:",
        round(free / 2**30, 2), "GiB"
    )

    assert free > remaining * 1.5 + 15 * 2**30

    results = []

    for chrom in range(1, 23):

        print(
            f"\n===== CHROMOSOME {chrom}/22 =====",
            flush=True
        )

        results.append(
            process_chromosome(
                chrom, records[chrom]
            )
        )

    print("\n===== AGGREGATE AUTOSOMAL KING COUNTS =====")

    aggregate(results)

    print("\nPASS: Genome-wide relatedness screen complete.")


if __name__ == "__main__":
    main()
