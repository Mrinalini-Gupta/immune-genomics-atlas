#!/usr/bin/env python3

"""GSE89408 raw RNA-seq technical pilot replay.

The historical two-sample pilot is distinct from the
publisher-supplied cohort expression analysis.

All newly generated results are retained outside Git.
No dataset downloads or environment installations occur.
"""

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone


ROOT = Path(__file__).resolve().parents[3]
PILOT = Path(__file__).resolve().parent

SAMPLES = {
    "SRR4785836": "healthy",
    "SRR4785924": "early_RA"
}

EXPRESSION_SOURCE = (
    ROOT / "src/R/transcriptomics/"
    "import_gse89408_expression.R"
)

HASH_CACHE = {}


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def digest(path, algorithm="sha256"):

    path = Path(path).resolve()
    stat = path.stat()

    key = (
        str(path),
        algorithm,
        stat.st_size,
        stat.st_mtime_ns
    )

    if key not in HASH_CACHE:

        h = hashlib.new(algorithm)

        with path.open("rb") as handle:

            for chunk in iter(
                lambda: handle.read(8 * 1024 * 1024), b""
            ):
                h.update(chunk)

        HASH_CACHE[key] = h.hexdigest()

    return HASH_CACHE[key]


def read_json(path):

    with Path(path).open() as handle:
        return json.load(handle)


def write_json(path, obj):

    with Path(path).open("w") as handle:
        json.dump(obj, handle, indent=2)
        handle.write("\n")


def read_tsv(path):

    with Path(path).open(newline="") as handle:

        return list(csv.DictReader(
            handle, delimiter="\t"
        ))


def write_tsv(path, rows):

    require(bool(rows), "Empty TSV input")

    with Path(path).open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)


def git(*args):

    return subprocess.check_output(
        ["git", *args], cwd=ROOT
    )


def verify_hash(path, expected):

    require(Path(path).is_file(), f"Missing file: {path}")

    observed = digest(path)

    require(
        observed == expected,
        f"SHA256 mismatch: {path}"
    )

    print("PASS SHA256:", path, flush=True)


def verify_map(mapping, bases):

    require(
        isinstance(mapping, dict) and bool(mapping),
        "Missing or invalid checksum mapping"
    )

    bases = [Path(p).resolve() for p in bases]

    for name, expected in sorted(mapping.items()):

        require(
            isinstance(expected, str)
            and len(expected) == 64
            and all(c in "0123456789abcdef" for c in expected),
            f"Invalid SHA256 entry: {name}"
        )

        candidates = set()

        for base in bases:

            path = (base / name).resolve()

            if path.is_relative_to(base) and path.is_file():

                candidates.add(path)

        require(
            len(candidates) == 1,
            f"Missing or ambiguous checksum path: {name}"
        )

        verify_hash(candidates.pop(), expected)

    return len(mapping)


def checkpoint(directory, filename, expected_status):

    path = directory / filename
    report = read_json(path)

    require(
        report.get("status") == expected_status,
        f"Unexpected checkpoint status: {path}"
    )

    print(
        "PASS CHECKPOINT:",
        expected_status,
        flush=True
    )

    return report


def run(command, cwd=None, env=None, logfile=None):

    command = [str(x) for x in command]

    print("\nCOMMAND:", " ".join(command), flush=True)

    if logfile is None:

        subprocess.run(
            command,
            cwd=cwd,
            env=env,
            check=True
        )

        return

    with Path(logfile).open("w") as log:

        process = subprocess.Popen(
            command,
            cwd=cwd,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1
        )

        for line in process.stdout:

            print(line, end="", flush=True)
            log.write(line)

        code = process.wait()

    require(
        code == 0,
        f"Command failed ({code}): {logfile}"
    )


def verify_historical(args):

    print("\n===== VERIFY PERMANENT SOURCE INTEGRITY =====")

    source_manifest = read_json(
        PILOT / "source_checksums.json"
    )

    require(
        len(source_manifest) == 24,
        "Expected 24 permanent analytical sources"
    )

    source_count = verify_map(
        source_manifest, [ROOT]
    )

    print("\n===== VERIFY METADATA =====")

    metadata = checkpoint(
        args.metadata,
        "metadata_report.json",
        "rnaseq_metadata_audited"
    )

    require(
        metadata["biological_samples"] == 218
        and metadata["matched_runs"] == 218,
        "Unexpected metadata cohort dimensions"
    )

    metadata_count = verify_map(
        metadata["file_sha256"], [args.metadata]
    )

    print("\n===== VERIFY GENCODE REFERENCE =====")

    reference = checkpoint(
        args.reference,
        "reference_report.json",
        "gencode_reference_validated"
    )

    require(
        reference["reference_transcripts"] == 385659,
        "Unexpected reference transcript count"
    )

    reference_count = verify_map(
        reference["sha256"], [args.reference]
    )

    print("\n===== VERIFY EFFECTIVE RAW FASTQ INPUTS =====")

    acquisition = checkpoint(
        args.raw_qc,
        "acquisition_report.json",
        "fastq_acquisition_validated"
    )

    require(
        acquisition["files_verified"] == 4
        and acquisition["effective_case"] == "SRR4785924"
        and acquisition["sample_substitution"] is True,
        "Unexpected acquisition provenance"
    )

    expected_files = {
        f"{sample}_{mate}.fastq.gz"
        for sample in SAMPLES
        for mate in (1, 2)
    }

    records = acquisition["files"]

    require(
        len(records) == 4
        and {r["filename"] for r in records} == expected_files,
        "Unexpected raw FASTQ inventory"
    )

    for record in records:

        path = args.raw / "fastq" / record["filename"]

        require(
            path.is_file()
            and path.stat().st_size == record["bytes"],
            f"FASTQ size mismatch: {path}"
        )

        print("Verifying FASTQ:", path.name, flush=True)

        verify_hash(path, record["sha256"])

        require(
            digest(path, "md5") == record["publisher_md5"],
            f"Publisher MD5 mismatch: {path}"
        )

        print("PASS: Publisher MD5:", path.name)

    print("\n===== VERIFY RAW QC OUTPUTS =====")

    raw_qc = checkpoint(
        args.raw_qc,
        "validation.json",
        "real_data_nextflow_qc_execution_passed"
    )

    require(
        raw_qc["total_read_pairs"] == 160235418
        and raw_qc["paired_read_counts_agree"] is True,
        "Unexpected raw QC checkpoint"
    )

    raw_count = verify_map(
        raw_qc["output_sha256"], [args.raw_qc]
    )

    print("\n===== VERIFY TRIMMING OUTPUTS =====")

    trimming = checkpoint(
        args.trimming,
        "validation.json",
        "nextflow_fastp_preprocessing_passed"
    )

    require(
        trimming["fastp_version"] == "0.24.3"
        and trimming["paired_read_counts_agree"] is True,
        "Unexpected trimming checkpoint"
    )

    trimming_count = verify_map(
        trimming["output_sha256"], [args.trimming]
    )

    print("\n===== VERIFY SALMON INDEX =====")

    index = checkpoint(
        args.index,
        "validation.json",
        "nextflow_salmon_index_passed"
    )

    require(
        index["salmon_version"] == "1.10.3"
        and index["genome_decoys"] is False,
        "Unexpected Salmon index configuration"
    )

    index_count = verify_map(
        index["index_sha256"],
        [
            args.index,
            args.index / "results/salmon_index"
        ]
    )

    print("\n===== VERIFY QUANTIFICATION OUTPUTS =====")

    quantification = checkpoint(
        args.quantification,
        "validation.json",
        "nextflow_salmon_quantification_passed"
    )

    require(
        quantification["identical_transcript_targets"] is True
        and quantification["biological_inference"] is False,
        "Unexpected quantification checkpoint"
    )

    quantification_count = verify_map(
        quantification["output_sha256"],
        [args.quantification]
    )

    print("\n===== VERIFY MAPPING DIAGNOSTICS =====")

    mapping = checkpoint(
        args.quantification / "mapping_review",
        "mapping_review.json",
        "mapping_diagnostics_completed"
    )

    require(
        mapping["reference_transcripts"] == 385659
        and mapping["quantified_transcripts"] == 384354
        and mapping["missing_transcripts"] == 1305
        and mapping["unexplained_missing_transcripts"] == 0
        and mapping["cross_gene_duplicate_relationships"] == 1133,
        "Unexpected duplicate-transcript reconciliation"
    )

    sensitivity = checkpoint(
        args.sensitivity,
        "validation.json",
        "mapping_sensitivity_completed"
    )

    print("\n===== VERIFY HISTORICAL GENE EXPRESSION =====")

    expression = checkpoint(
        args.expression,
        "validation.json",
        "gene_expression_aggregation_passed"
    )

    require(
        expression["full_genes"] == 78277
        and expression["biological_inference"] is False,
        "Unexpected gene-expression checkpoint"
    )

    affected = args.sensitivity / "affected_genes.txt"

    verify_hash(
        affected,
        expression["affected_gene_list_sha256"]
    )

    require(
        len(set(affected.read_text().splitlines())) == 1043,
        "Unexpected affected-gene inventory"
    )

    expression_count = verify_map(
        expression["output_sha256"],
        [
            args.expression,
            args.expression / "results"
        ]
    )

    print("\nPASS: Historical checkpoint checksum audit.")

    return {
        "source_checksums_verified": source_count,
        "metadata_checksums_verified": metadata_count,
        "reference_checksums_verified": reference_count,
        "raw_fastq_files_verified": 4,
        "raw_qc_checksums_verified": raw_count,
        "trimming_checksums_verified": trimming_count,
        "index_checksums_verified": index_count,
        "quantification_checksums_verified": quantification_count,
        "expression_checksums_verified": expression_count,
        "affected_gene_list_verified": True,
        "mapping_quality_review": mapping["mapping_quality_review"],
        "mapping_sensitivity_status": sensitivity["status"],
        "unmapped_read_composition_established": False,
        "biological_inference": False
    }


def check_runtime(args, fresh=False):

    print("\n===== CHECK RUNTIME ENVIRONMENTS =====")

    require(
        sys.version_info >= (3, 11),
        "Python 3.11 or later is required"
    )

    require(
        args.r_library.is_dir(),
        "Missing isolated R library"
    )

    require(
        (args.r_library / "tximport/DESCRIPTION").is_file(),
        "tximport is unavailable"
    )

    env = os.environ.copy()

    env["IGA_LIBRARY"] = str(args.r_library)

    run([
        args.rscript, "--vanilla", "-e",
        """
        lib <- Sys.getenv("IGA_LIBRARY")
        .libPaths(c(lib, .Library), include.site = FALSE)
        stopifnot(
            packageVersion("tximport") ==
                package_version("1.42.0")
        )
        stopifnot(
            normalizePath(find.package("tximport")) ==
                normalizePath(file.path(lib, "tximport"))
        )
        cat("PASS: tximport 1.42.0 isolated library.\\n")
        """
    ], env=env)

    if not fresh:
        return

    require(
        args.fastp_env.is_dir()
        and args.salmon_env.is_dir(),
        "Missing isolated Conda environment"
    )

    run([
        args.conda, "run", "--no-capture-output",
        "-n", args.core_env, "nextflow", "-version"
    ])

    for tool, version, prefix in [
        ("fastp", "0.24.3", args.fastp_env),
        ("salmon", "1.10.3", args.salmon_env)
    ]:

        output = subprocess.check_output([
            args.conda, "run", "-p", str(prefix),
            tool, "--version"
        ], stderr=subprocess.STDOUT, text=True)

        require(
            version in output,
            f"Unexpected {tool} version: {output}"
        )

        print(output.strip())

    for tool in ["fastqc", "multiqc"]:

        run([
            args.conda, "run", "--no-capture-output",
            "-n", "iga-ngs", tool, "--version"
        ])


def prepare_stage(output, name):

    stage = output / name

    shutil.copytree(PILOT / name, stage)

    (stage / "results").mkdir()

    return stage


def nextflow_run(args, stage, params):

    execution = stage / "execution"

    execution.mkdir()

    command = [
        args.conda, "run",
        "--no-capture-output",
        "-n", args.core_env,
        "bash", "-c",
        """
        set -euo pipefail
        export JAVA_HOME="$CONDA_PREFIX/lib/jvm"
        export NXF_JAVA_HOME="$JAVA_HOME"
        export NXF_OPTS="-Xms128m -Xmx1024m"
        exec nextflow "$@"
        """,
        "bash",
        "-c", str(stage / "nextflow.config"),
        "run", str(stage / "main.nf"),
        "-ansi-log", "false",
        "-with-trace", "trace.tsv",
        "--conda_exe", args.conda,
        "--outdir", str(stage / "results")
    ]

    for key, value in params.items():

        command.extend([f"--{key}", str(value)])

    run(
        command,
        cwd=execution,
        logfile=execution / "nextflow.log"
    )

    require(
        (execution / "trace.tsv").is_file(),
        "Missing Nextflow execution trace"
    )

    return execution


def validator(stage, filename, variables):

    env = os.environ.copy()

    env.update({
        k: str(v) for k, v in variables.items()
    })

    run(
        [sys.executable, "-B", stage / filename],
        env=env,
        cwd=stage,
        logfile=stage / (
            Path(filename).stem + ".log"
        )
    )


def fresh_workflows(args, output):

    print("\n===== FRESH RAW QC =====")

    raw = prepare_stage(output, "raw-qc")

    shutil.copy2(
        args.raw_qc / "acquisition_report.json",
        raw / "acquisition_report.json"
    )

    rows = [
        {
            "sample": sample,
            "group": group,
            "r1": str(
                args.raw / "fastq" /
                f"{sample}_1.fastq.gz"
            ),
            "r2": str(
                args.raw / "fastq" /
                f"{sample}_2.fastq.gz"
            )
        }
        for sample, group in SAMPLES.items()
    ]

    write_tsv(raw / "samplesheet.tsv", rows)

    execution = nextflow_run(
        args, raw,
        {"samplesheet": raw / "samplesheet.tsv"}
    )

    validator(raw, "validate_qc.py", {
        "IGA_RUN": raw,
        "IGA_EVIDENCE": execution
    })

    print("\n===== FRESH READ PREPROCESSING =====")

    trim = prepare_stage(output, "trimming")

    shutil.copy2(
        raw / "samplesheet.tsv",
        trim / "samplesheet.tsv"
    )

    execution = nextflow_run(args, trim, {
        "samplesheet": trim / "samplesheet.tsv",
        "fastp_env": args.fastp_env
    })

    validator(trim, "validate_trimming.py", {
        "IGA_RUN": trim,
        "IGA_RAWQC": raw,
        "IGA_EVIDENCE": execution
    })

    print("\n===== FRESH SALMON INDEX =====")

    index = prepare_stage(output, "salmon-index")

    execution = nextflow_run(args, index, {
        "transcriptome": (
            args.reference /
            "gencode.v47.transcripts.fa.gz"
        ),
        "salmon_env": args.salmon_env
    })

    index_dir = index / "results/salmon_index"

    require(
        (index_dir / "versionInfo.json").is_file()
        and (index_dir / "duplicate_clusters.tsv").is_file(),
        "Incomplete fresh Salmon index"
    )

    tasks = read_tsv(execution / "trace.tsv")

    require(
        len(tasks) == 1
        and tasks[0]["status"] == "COMPLETED"
        and "SALMON_INDEX" in tasks[0]["name"],
        "Unexpected Salmon index execution trace"
    )

    write_json(index / "replay_index_validation.json", {
        "status": "fresh_index_execution_completed",
        "reference": "GENCODE_v47_GRCh38.p14",
        "index_type": "sparse_transcriptome_only",
        "genome_decoys": False,
        "index_sha256": {
            str(p.relative_to(index_dir)): digest(p)
            for p in sorted(index_dir.rglob("*"))
            if p.is_file()
        }
    })

    print("\n===== FRESH SALMON QUANTIFICATION =====")

    quant = prepare_stage(output, "quantification")

    trimmed = {
        row["sample"]: row
        for row in read_tsv(
            trim / "trimming_summary.tsv"
        )
    }

    rows = []

    for sample, group in SAMPLES.items():

        rows.append({
            "sample": sample,
            "group": group,
            "r1": str(
                trim / "results/trimmed" /
                f"{sample}_1.trim.fastq.gz"
            ),
            "r2": str(
                trim / "results/trimmed" /
                f"{sample}_2.trim.fastq.gz"
            ),
            "expected_fragments": (
                trimmed[sample]["retained_read_pairs"]
            )
        })

    write_tsv(quant / "samplesheet.tsv", rows)

    execution = nextflow_run(args, quant, {
        "samplesheet": quant / "samplesheet.tsv",
        "index": index_dir,
        "salmon_env": args.salmon_env
    })

    validator(
        quant, "validate_quantification.py", {
            "IGA_RUN": quant,
            "IGA_REF": args.reference,
            "IGA_EVIDENCE": execution
        }
    )

    print("\n===== FRESH MAPPING DIAGNOSTICS =====")

    validator(
        quant,
        "mapping_review/audit_mapping.py",
        {
            "IGA_RUN": quant,
            "IGA_IDX": index,
            "IGA_REF": args.reference,
            "IGA_TRIM": trim
        }
    )

    mapping = read_json(
        quant / "mapping_review/mapping_review.json"
    )

    require(
        mapping["unexplained_missing_transcripts"] == 0,
        "Fresh quantification has unexplained targets"
    )

    duplicates = read_tsv(
        quant / "mapping_review/cross_gene_duplicates.tsv"
    )

    affected = {
        row[column]
        for row in duplicates
        for column in ["retained_gene", "duplicate_gene"]
    }

    historical = set(
        (args.sensitivity / "affected_genes.txt")
        .read_text().splitlines()
    )

    require(
        affected == historical,
        "Fresh duplicate-affected genes differ from "
        "historical sensitivity input; review required"
    )

    print("PASS: Fresh affected-gene set matches historical input.")

    return quant


def replay_expression(args, output, quantification):

    print("\n===== REPLAY GENE EXPRESSION =====")

    stage = output / "gene-expression"

    stage.mkdir()

    (stage / "results").mkdir()

    (stage / "library").symlink_to(
        args.r_library,
        target_is_directory=True
    )

    shutil.copy2(
        EXPRESSION_SOURCE,
        stage / "import_expression.R"
    )

    env = os.environ.copy()

    env.update({
        "IGA_RUN": str(stage),
        "IGA_QUANT": str(quantification),
        "IGA_REF": str(args.reference),
        "IGA_SENS": str(args.sensitivity),
        "OPENBLAS_NUM_THREADS": "2",
        "OMP_NUM_THREADS": "2",
        "VECLIB_MAXIMUM_THREADS": "2"
    })

    run(
        [
            args.rscript,
            "--vanilla",
            stage / "import_expression.R"
        ],
        cwd=stage,
        env=env,
        logfile=stage / "expression.log"
    )

    result_dir = stage / "results"

    expected = {
        "gene_counts.tsv",
        "gene_tpm.tsv",
        "gene_effective_length.tsv",
        "gene_counts_conservative.tsv",
        "gene_tpm_conservative.tsv",
        "gene_effective_length_conservative.tsv",
        "tximport_full.rds",
        "tximport_conservative.rds",
        "gene_ambiguity_flags.tsv",
        "sample_metadata.tsv",
        "genes_absent_from_quantification.txt",
        "gene_expression_summary.tsv"
    }

    require(
        {p.name for p in result_dir.iterdir()} == expected,
        "Unexpected expression output inventory"
    )

    summary = read_tsv(
        result_dir / "gene_expression_summary.tsv"
    )

    require(
        {r["sample"]: r["group"] for r in summary}
        == SAMPLES,
        "Unexpected expression sample metadata"
    )

    require(
        all(int(r["full_genes"]) == 78277 for r in summary),
        "Unexpected full gene-expression dimensions"
    )

    comparisons = {}

    print("\n===== COMPARE EXPRESSION OUTPUTS =====")

    for name in sorted(expected):

        new = result_dir / name
        old = args.expression / "results" / name

        require(old.is_file(), f"Missing baseline output: {old}")

        comparisons[name] = {
            "replay_sha256": digest(new),
            "historical_sha256": digest(old),
            "byte_identical": digest(new) == digest(old)
        }

        print(
            name,
            "IDENTICAL" if comparisons[name]["byte_identical"]
            else "DIFFERENT"
        )

    non_rds_identical = all(
        entry["byte_identical"]
        for name, entry in comparisons.items()
        if not name.endswith(".rds")
    )

    rds_equal = None

    if args.mode == "expression":

        env["IGA_NEW_RESULTS"] = str(result_dir)

        env["IGA_OLD_RESULTS"] = str(
            args.expression / "results"
        )

        run([
            args.rscript, "--vanilla", "-e",
            """
            for (f in c(
                "tximport_full.rds",
                "tximport_conservative.rds"
            )) {
                old <- readRDS(file.path(
                    Sys.getenv("IGA_OLD_RESULTS"), f
                ))
                new <- readRDS(file.path(
                    Sys.getenv("IGA_NEW_RESULTS"), f
                ))
                stopifnot(isTRUE(all.equal(
                    old, new, tolerance = 1e-10
                )))
                cat("PASS: RDS content equality:", f, "\\n")
            }
            """
        ], env=env)

        rds_equal = True

        require(
            non_rds_identical,
            "Expression text output differs from historical baseline"
        )

    report = {
        "status": (
            "gene_expression_same_machine_replay_passed"
            if args.mode == "expression"
            else "fresh_gene_expression_execution_completed"
        ),
        "compared_outputs": len(comparisons),
        "byte_identical_outputs": sum(
            x["byte_identical"]
            for x in comparisons.values()
        ),
        "text_outputs_byte_identical": non_rds_identical,
        "rds_content_equal": rds_equal,
        "comparisons": comparisons,
        "samples": summary,
        "biological_inference": False,
        "differential_expression_performed": False
    }

    write_json(stage / "replay_validation.json", report)

    return report


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--mode",
        choices=["verify", "expression", "fresh"],
        default="verify"
    )

    for name in [
        "raw", "metadata", "reference", "raw-qc",
        "trimming", "index", "quantification",
        "sensitivity", "expression", "output"
    ]:

        parser.add_argument(
            "--" + name,
            type=Path,
            required=True
        )

    parser.add_argument(
        "--r-library", type=Path, required=True
    )

    parser.add_argument(
        "--fastp-env", type=Path, required=True
    )

    parser.add_argument(
        "--salmon-env", type=Path, required=True
    )

    parser.add_argument(
        "--core-env", default="iga-core"
    )

    parser.add_argument(
        "--conda", default=shutil.which("conda")
    )

    parser.add_argument(
        "--rscript", default=shutil.which("Rscript")
    )

    args = parser.parse_args()

    for name, value in vars(args).items():

        if isinstance(value, Path):

            setattr(args, name, value.resolve())

    require(
        args.output.is_dir(),
        "Create the output directory before running"
    )

    require(
        not any(args.output.iterdir()),
        "Output directory must be empty"
    )

    require(
        args.output.is_relative_to(ROOT / "scratch"),
        "Replay output must be inside ignored scratch storage"
    )

    require(
        subprocess.run([
            "git", "check-ignore", "-q",
            str(args.output / "validation.json")
        ], cwd=ROOT).returncode == 0,
        "Replay output directory is not ignored by Git"
    )

    for name, value in vars(args).items():

        if isinstance(value, Path) and name != "output":

            require(
                value.is_dir(),
                f"Missing dependency: {name}: {value}"
            )

    baseline = git("diff", "--cached", "--binary")

    status = git(
        "status", "--porcelain=v1",
        "--untracked-files=all"
    )

    report = {
        "dataset": "GSE89408",
        "mode": args.mode,
        "started_at_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "status": "running",
        "biological_inference": False,
        "cross_platform_restore_tested": False,
        "cohort_statistical_models_refitted": False,
        "dataset_specific_rights_confirmation": "not_established"
    }

    try:

        report["historical_verification"] = (
            verify_historical(args)
        )

        if args.mode != "verify":

            check_runtime(
                args,
                fresh=args.mode == "fresh"
            )

            quant = args.quantification

            if args.mode == "fresh":

                require(
                    shutil.disk_usage(args.output).free
                    >= 50 * 1024**3,
                    "Fresh replay requires at least 50 GiB free"
                )

                quant = fresh_workflows(args, args.output)

            report["expression_replay"] = (
                replay_expression(
                    args, args.output, quant
                )
            )

        require(
            git("diff", "--cached", "--binary") == baseline,
            "Existing staged Git patch changed"
        )

        require(
            git(
                "status", "--porcelain=v1",
                "--untracked-files=all"
            ) == status,
            "Repository file status changed"
        )

        report["status"] = {
            "verify": "historical_checksum_verification_passed",
            "expression": "historical_verification_and_expression_replay_passed",
            "fresh": "fresh_raw_workflow_execution_completed"
        }[args.mode]

        report["fresh_nextflow_execution"] = (
            args.mode == "fresh"
        )

        report["mapping_sensitivity_experiment_rerun"] = False

        report["mapping_quality_review"] = "open"

        report["repository_status_unchanged"] = True

    except Exception as error:

        report["status"] = "failed"
        report["error"] = str(error)

        raise

    finally:

        report["finished_at_utc"] = datetime.now(
            timezone.utc
        ).isoformat()

        write_json(
            args.output / "validation.json", report
        )

    print("\n===== FINAL REPLAY VALIDATION =====")

    print(json.dumps(report, indent=2))

    print("\nOutput directory:", args.output)


if __name__ == "__main__":
    main()
