import json
import sys

from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
RUN = Path(sys.argv[2]).resolve()
PYTHON = str(Path(sys.argv[3]).resolve())

SCRATCH = ROOT / "scratch"

checkpoints = {
    "normalisation": [
        "real-synovial-atlas-normalisation-96Wqqw7Q",
        "real_synovial_exploratory_atlas_review_ready"
    ],
    "populations": [
        "real-synovial-population-evaluation-yysbRZKN",
        "real_synovial_analytical_population_review_ready"
    ],
    "descriptive_abundance": [
        "real-synovial-descriptive-abundance-V1ISCzMW",
        "real_synovial_descriptive_abundance_review_ready"
    ],
    "statistical_design": [
        "real-synovial-statistical-design-efQu5mBo",
        "real_synovial_statistical_design_review_ready"
    ],
    "abundance": [
        "real-synovial-differential-abundance-QnYVudMo",
        "real_synovial_exploratory_abundance_review_ready"
    ],
    "pseudobulk": [
        "real-synovial-pseudobulk-UmtgnP7x",
        "real_synovial_pseudobulk_review_ready"
    ],
    "expression": [
        "real-synovial-differential-expression-juL9l5cR",
        "real_synovial_exploratory_expression_review_ready"
    ],
    "pathways": [
        "real-synovial-pathway-enrichment-3NZUQXR7",
        "real_synovial_functional_enrichment_review_ready"
    ],
    "integration": [
        "real-synovial-cross-transcriptomic-integration-pfkX8ibE",
        "real_synovial_cross_transcriptomic_integration_review_ready"
    ]
}

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

sources = {}
input_files = set()

for name, (folder, status) in checkpoints.items():

    path = SCRATCH / folder

    manifest = path / "validation.json"

    report = json.loads(manifest.read_text())

    if report["status"] != status:
        raise RuntimeError(f"Unexpected checkpoint: {name}")

    if report["published_commit"] != HEAD:
        raise RuntimeError(f"Unexpected source commit: {name}")

    sources[name] = {
        "path": str(path),
        "relative_path": str(path.relative_to(ROOT)),
        "expected_status": status
    }

    input_files.add(str(manifest))

    for relative in report["output_checksums"]:

        file = (path / relative).resolve()

        if not file.is_relative_to(path):
            raise RuntimeError(f"Invalid source path: {file}")

        if not file.is_file():
            raise RuntimeError(f"Missing source output: {file}")

        input_files.add(str(file))

    protected = path / "protected_input_checksums.json"

    if protected.is_file():

        input_files.add(str(protected))

        historical = json.loads(protected.read_text())

        for relative in historical:

            file = (ROOT / relative).resolve()

            if not file.is_relative_to(SCRATCH):
                raise RuntimeError(
                    f"Unexpected protected input: {file}"
                )

            if not file.is_file():
                raise RuntimeError(
                    f"Missing protected input: {file}"
                )

            input_files.add(str(file))

configuration = {
    "root": str(ROOT),
    "run": str(RUN),
    "analysis_python": PYTHON,
    "published_commit": HEAD,
    "sources": sources,
    "input_files": sorted(input_files),
    "numeric_relative_tolerance": 1e-10,
    "numeric_absolute_tolerance": 1e-13,
    "workflow_scope": "checkpoint_audit_and_integration_replay",
    "full_raw_data_pipeline_reexecuted": False,
    "expression_models_refitted": False,
    "GSEA_models_refitted": False,
    "human_data_publication_approved": False
}

(RUN / "workflow_config.json").write_text(
    json.dumps(configuration, indent=2, sort_keys=True) + "\n"
)

print("Source checkpoints:", len(sources))
print("Declared workflow inputs:", len(input_files))
print("PASS: Complete workflow input inventory.")
