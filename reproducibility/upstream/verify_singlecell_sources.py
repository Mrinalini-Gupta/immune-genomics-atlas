"""Validate deposited single-cell matrix source material.

This checks original archive identity, extracted member
identity and sparse matrix dimensions without densifying
expression matrices or performing biological inference.
"""

import argparse
import csv
import gzip
import hashlib
import re
import tarfile
from pathlib import Path


def digest_stream(handle):

    h = hashlib.sha256()

    for block in iter(
        lambda: handle.read(4 * 1024 * 1024),
        b""
    ):

        h.update(block)

    return h.hexdigest()


def digest(path):

    with path.open("rb") as f:

        return digest_stream(f)


def write_table(path, records, fields):

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(records)


def matrix_dimensions(path):

    with gzip.open(path, "rt") as f:

        header = f.readline().strip()

        if not header.startswith("%%MatrixMarket"):

            raise RuntimeError(
                f"Invalid MatrixMarket header: {path}"
            )

        for line in f:

            if line.startswith("%"):
                continue

            if not line.strip():
                continue

            dimensions = tuple(
                int(v) for v in line.split()
            )

            if len(dimensions) != 3:
                raise RuntimeError(
                    f"Invalid dimensions: {path}"
                )

            return header, dimensions

    raise RuntimeError(
        f"Matrix dimensions unavailable: {path}"
    )


def count_lines(path):

    with gzip.open(path, "rb") as f:

        return sum(1 for _ in f)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--archives",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--extracted",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--manifest",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    args = parser.parse_args()

    args.output.mkdir(
        parents=True,
        exist_ok=False
    )

    with args.manifest.open(newline="") as f:

        contracts = list(
            csv.DictReader(f, delimiter="\t")
        )

    assert {
        r["accession"] for r in contracts
    } == {"GSE200815", "GSE246416"}

    archive_records = []
    member_records = []
    matrix_records = []
    nested_records = []

    for contract in contracts:

        accession = contract["accession"]

        archive = (
            args.archives /
            contract["filename"]
        )

        assert archive.is_file()

        assert archive.stat().st_size == int(
            contract["bytes"]
        )

        assert digest(archive) == contract["sha256"]

        print(
            "\nPASS: Original archive checksum",
            accession,
            flush=True
        )

        root = args.extracted / accession

        assert root.is_dir(), root

        extracted_files = {}

        for p in root.rglob("*"):

            if p.is_file() and not p.is_symlink():

                extracted_files.setdefault(
                    p.name, []
                ).append(p)

        with tarfile.open(archive, "r:*") as tar:

            members = [
                m for m in tar.getmembers()
                if m.isfile()
            ]

            names = [m.name for m in members]

            assert len(names) == len(set(names))

            matched = 0

            for member in members:

                basename = Path(member.name).name

                candidates = extracted_files.get(
                    basename, []
                )

                candidates = [

                    p for p in candidates

                    if p.stat().st_size == member.size
                ]

                status = "NOT_LOCATED"

                archive_hash = "NA"

                matches = []

                if candidates:

                    stream = tar.extractfile(member)

                    assert stream is not None

                    with stream:

                        archive_hash = digest_stream(
                            stream
                        )

                    for candidate in candidates:

                        if digest(candidate) == archive_hash:

                            matches.append(candidate)

                    status = (

                        "MATCHED_ARCHIVE_MEMBER"

                        if matches

                        else "CHECKSUM_MISMATCH"
                    )

                matched += int(bool(matches))

                member_records.append({

                    "accession": accession,

                    "member_type":

                        "nested_archive"

                        if basename.endswith(".tar.gz")

                        else "deposited_matrix_component"

                        if basename.endswith((
                            ".mtx.gz",
                            "features.tsv.gz",
                            "barcodes.tsv.gz"
                        ))

                        else "other",

                    "bytes": member.size,

                    "candidate_files": len(candidates),

                    "matching_files": len(matches),

                    "status": status
                })

                print(
                    accession,
                    basename,
                    status,
                    flush=True
                )

                # Verify matrix files within nested
                # healthy-control archives, without
                # extracting or overwriting any files.

                if basename.endswith(".tar.gz") and matches:

                    nested_path = matches[0]

                    with tarfile.open(
                        nested_path, "r:*"
                    ) as nested:

                        for nm in nested.getmembers():

                            if not nm.isfile():
                                continue

                            nested_name = Path(
                                nm.name
                            ).name

                            if not nested_name.endswith((
                                "matrix.mtx.gz",
                                "features.tsv.gz",
                                "barcodes.tsv.gz"
                            )):
                                continue

                            sample_root = nested_path.parent.parent

                            nested_candidates = [

                                p

                                for p in sample_root.rglob(
                                    nested_name
                                )

                                if p.is_file()

                                and not p.is_symlink()

                                and p.stat().st_size == nm.size
                            ]

                            stream = nested.extractfile(nm)

                            assert stream is not None

                            with stream:

                                expected = digest_stream(
                                    stream
                                )

                            matching = [

                                p for p in nested_candidates

                                if digest(p) == expected
                            ]

                            nested_records.append({

                                "accession": accession,

                                "component": nested_name,

                                "bytes": nm.size,

                                "matching_files": len(matching),

                                "status":

                                    "MATCHED_NESTED_MEMBER"

                                    if matching

                                    else "UNRESOLVED"
                            })

        archive_records.append({

            "accession": accession,

            "archive_bytes": archive.stat().st_size,

            "regular_archive_members": len(members),

            "verified_extracted_members": matched,

            "unverified_members": len(members) - matched,

            "archive_identity":
                "MATCHED_HISTORICAL_SHA256"
        })

        # Validate feature and barcode dimensions
        # using streaming reads of compressed files.

        matrices = sorted(

            p for p in root.rglob("*matrix.mtx.gz")

            if p.is_file() and not p.is_symlink()
        )

        for matrix in matrices:

            prefix = matrix.name[
                :-len("matrix.mtx.gz")
            ]

            features = matrix.parent / (
                prefix + "features.tsv.gz"
            )

            barcodes = matrix.parent / (
                prefix + "barcodes.tsv.gz"
            )

            if not features.is_file() or not barcodes.is_file():

                matrix_records.append({

                    "accession": accession,

                    "features": "NA",

                    "barcodes": "NA",

                    "stored_entries": "NA",

                    "feature_file_rows": "NA",

                    "barcode_file_rows": "NA",

                    "status": "COMPONENT_UNAVAILABLE"
                })

                continue

            header, dims = matrix_dimensions(matrix)

            nf, nb, nnz = dims

            frows = count_lines(features)
            brows = count_lines(barcodes)

            valid = (

                nf > 0

                and nb > 0

                and nnz >= 0

                and frows == nf

                and brows == nb
            )

            matrix_records.append({

                "accession": accession,

                "features": nf,

                "barcodes": nb,

                "stored_entries": nnz,

                "feature_file_rows": frows,

                "barcode_file_rows": brows,

                "status":

                    "DIMENSIONS_MATCH"

                    if valid

                    else "DIMENSION_MISMATCH"
            })

            print(
                accession,
                "matrix dimensions",
                dims,
                "PASS" if valid else "FAIL",
                flush=True
            )

    write_table(

        args.output / "archive_summary.tsv",

        archive_records,

        list(archive_records[0])
    )

    write_table(

        args.output / "archive_member_verification.tsv",

        member_records,

        [

            "accession",

            "member_type",

            "bytes",

            "candidate_files",

            "matching_files",

            "status"
        ]
    )

    write_table(

        args.output / "nested_member_verification.tsv",

        nested_records,

        [

            "accession",

            "component",

            "bytes",

            "matching_files",

            "status"
        ]
    )

    write_table(

        args.output / "sparse_matrix_structure.tsv",

        matrix_records,

        [

            "accession",

            "features",

            "barcodes",

            "stored_entries",

            "feature_file_rows",

            "barcode_file_rows",

            "status"
        ]
    )

    assert matrix_records, "No sparse matrices located"

    assert not any(

        r["status"] == "CHECKSUM_MISMATCH"

        for r in member_records
    )

    assert not any(

        r["status"] == "DIMENSION_MISMATCH"

        for r in matrix_records
    )

    print("\nArchive records:", len(archive_records))

    print("Outer member records:", len(member_records))

    print("Nested member records:", len(nested_records))

    print("Sparse matrix records:", len(matrix_records))

    print("Source structure verification finished")

    print(
        "This is not a replay of cell calling, "
        "annotation or pseudobulk construction."
    )


if __name__ == "__main__":

    main()
