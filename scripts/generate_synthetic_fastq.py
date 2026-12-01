#!/usr/bin/env python3

"""Generate deterministic synthetic Phred+33 FASTQ fixtures."""

import argparse
import random
from pathlib import Path


N_READS = 500
READ_LENGTH = 75
SEED = 42


def generate_fastq(output_dir):

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    rng = random.Random(SEED)

    samples = {
        "high_quality": "I" * 75,
        "degraded_quality": "I" * 50 + "+" * 25,
    }

    for sample, quality in samples.items():

        path = output_dir / f"{sample}.fastq"

        with path.open(
            "w",
            encoding="ascii",
        ) as handle:

            for index in range(N_READS):

                sequence = "".join(
                    rng.choices(
                        "ACGT",
                        k=READ_LENGTH,
                    )
                )

                scores = quality

                # Prevent FastQC from incorrectly
                # inferring legacy Phred+64 encoding.
                if (
                    sample == "high_quality"
                    and index == 0
                ):
                    scores = "5" + quality[1:]

                handle.write(
                    f"@{sample}_{index + 1:04d}\n"
                    f"{sequence}\n"
                    f"+\n"
                    f"{scores}\n"
                )

        print(f"CREATED: {path}")


def validate_fastq(path):

    lines = path.read_text(
        encoding="ascii"
    ).splitlines()

    if len(lines) != N_READS * 4:
        raise ValueError(
            f"Incorrect FASTQ record count: {path}"
        )

    identifiers = set()
    qualities = []

    for index in range(0, len(lines), 4):

        header, seq, separator, scores = (
            lines[index:index + 4]
        )

        if not header.startswith("@"):
            raise ValueError("Invalid read header")

        if header in identifiers:
            raise ValueError("Duplicate read identifier")

        identifiers.add(header)

        if separator != "+":
            raise ValueError("Invalid FASTQ separator")

        if len(seq) != READ_LENGTH:
            raise ValueError("Invalid read length")

        if len(scores) != len(seq):
            raise ValueError("Sequence-quality mismatch")

        if not set(seq) <= set("ACGT"):
            raise ValueError("Invalid synthetic nucleotide")

        decoded = [ord(c) - 33 for c in scores]

        if not all(0 <= q <= 40 for q in decoded):
            raise ValueError("Invalid Phred score")

        qualities.extend(decoded)

    if path.stem == "high_quality":
        if (
            qualities.count(20) != 1
            or qualities.count(40) != 37499
        ):
            raise ValueError(
                "High-quality fixture has changed"
            )

    elif path.stem == "degraded_quality":
        if (
            qualities.count(10) != 12500
            or qualities.count(40) != 25000
        ):
            raise ValueError(
                "Degraded-quality fixture has changed"
            )

    print(
        f"PASS: {path.name} — "
        f"{len(identifiers)} valid reads"
    )


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        required=True,
    )

    args = parser.parse_args()

    generate_fastq(args.outdir)

    for name in (
        "high_quality",
        "degraded_quality",
    ):
        validate_fastq(
            args.outdir / f"{name}.fastq"
        )

    print("PASS: Synthetic FASTQ fixtures validated.")


if __name__ == "__main__":
    main()
