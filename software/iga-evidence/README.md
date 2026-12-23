# IGA Evidence

Version 0.1.0

A dependency-free Python command-line application for
auditing frozen immune-genomics research checkpoints
and independently verifying weighted candidate rankings.

## Requirements

- Python 3.9 or newer.
- The original local research checkpoints for real-data audits.
- No runtime dependencies outside the Python standard library.

## Build

From this directory:

```bash
python3 build_zipapp.py --output iga-evidence.pyz
```

The executable archive contains only the software package.

## Run

From the repository root, using the archive built above:

```bash
python3 software/iga-evidence/iga-evidence.pyz --help
```

Verify the historical functional-genomics, multi-omics
and target-prioritisation checkpoints:

```bash
python3 software/iga-evidence/iga-evidence.pyz verify \
  --root "$PWD" \
  --contract configs/functional-genomics/release_contract.json
```

Recompute the weighted scores and independently verify
the saved candidate rankings:

```bash
python3 software/iga-evidence/iga-evidence.pyz audit-all \
  --root "$PWD" \
  --contract configs/functional-genomics/release_contract.json
```

## Synthetic tests

From this directory:

```bash
python3 -B tests/test_evidence.py
```

## Reproducibility scope

The software verifies checkpoint manifests, SHA256
digests, protected input files, weighted scores,
competition ranks, selected lineage records and
scenario-robust candidate membership.

It does not regenerate expression models, perform new
genetic analyses, access external APIs or reconstruct
the entire synovial atlas from raw sequencing data.

Rank reconstruction uses the verified stored scores
to preserve their original floating-point tie structure.

The historical analytical source snapshots preserve
their original dependencies and execution guards.

A GitHub clone alone does not contain the original
human-data checkpoints required for real-data auditing.

Synthetic integrity tests do not require those checkpoints.

No individual-level human data or external reference
database contents are included in the package.

Candidate rankings are research heuristics, not
clinical recommendations or validated therapeutic targets.
