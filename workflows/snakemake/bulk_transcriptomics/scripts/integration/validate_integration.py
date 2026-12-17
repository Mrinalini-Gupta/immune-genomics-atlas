import os
import csv
import json
import math
import hashlib
import statistics

from pathlib import Path
from collections import Counter

run = Path(os.environ["RUN"])
out = run / "results"

def read(name):
    with (out / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def truth(x):
    return str(x).lower() == "true"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def keys(rows):
    return {
        (r["database"], r["term_id"])
        for r in rows
    }

all_rows = read("all_pathway_evidence.tsv")
robust = read("robust_GSEA_pathways.tsv")
supported = read("ORA_GSEA_supported_pathways.tsv")
genes = read("leading_edge_expression_candidates.tsv")
selected = read("heatmap_selected_genes.tsv")

assert len(robust) == 389
assert len(supported) == 200
assert len(genes) == 1173
assert len(selected) == 30

assert len(keys(all_rows)) == len(all_rows)
assert len(keys(robust)) == len(robust)
assert len(keys(supported)) == len(supported)

assert keys(robust) == keys([
    r for r in all_rows if truth(r["robust_GSEA"])
])

assert keys(supported) == keys([
    r for r in all_rows if truth(r["ORA_supported"])
])

assert keys(supported) <= keys(robust)

leading = {}

for r in supported:
    for field in [
        "edgeR_FDR", "voom_FDR", "expanded_FDR",
        "strict_ORA_FDR", "expanded_ORA_FDR"
    ]:
        assert 0 <= float(r[field]) < 0.05

    nes = [
        float(r[f]) for f in [
            "edgeR_NES", "voom_NES", "expanded_NES"
        ]
    ]

    assert all(math.isfinite(x) for x in nes)

    assert (
        all(x > 0 for x in nes)
        or all(x < 0 for x in nes)
    )

    assert r["direction"] == (
        "higher" if nes[0] > 0 else "lower"
    )

    members = {
        g for g in r["shared_leading_edge"].split(";") if g
    }

    assert len(members) == int(r["shared_leading_edge_count"])

    leading[r["term_id"]] = (r["direction"], members)

assert len({r["ensembl_gene_id"] for r in genes}) == 1173
assert Counter(r["direction"] for r in genes) == {
    "higher": 663, "lower": 510
}

for r in genes:
    terms = r["pathway_ids"].split(";")

    assert len(set(terms)) == int(r["supported_pathways"])

    for term in terms:
        direction, members = leading[term]
        assert r["direction"] == direction
        assert r["ensembl_gene_id"] in members

    for method in ["edgeR", "voom", "DESeq2"]:
        fc = float(r[f"{method}_logFC"])

        assert abs(fc) >= 1
        assert float(r[f"{method}_FDR"]) < 0.05
        assert (fc > 0) == (r["direction"] == "higher")

assert Counter(r["direction"] for r in selected) == {
    "higher": 15, "lower": 15
}

assert {r["feature_id"] for r in selected} <= {
    r["feature_id"] for r in genes
}

print("PASS: All 389 robust pathways verified.")
print("PASS: All 200 ORA-supported pathways verified.")
print("PASS: All 1,173 expression candidates verified.")

print("\n===== HEATMAP MATRIX VALIDATION =====")

logcpm = read("selected_gene_logCPM.tsv")
zscores = read("selected_gene_zscores.tsv")

assert len(logcpm) == len(zscores) == 30

assert len(logcpm[0]) == len(zscores[0]) == 166

assert set(logcpm[0]) == set(zscores[0])

expected_features = [r["feature_id"] for r in selected]

assert [r["feature_id"] for r in logcpm] == expected_features
assert [r["feature_id"] for r in zscores] == expected_features

max_error = 0.0

for a, b in zip(logcpm, zscores):
    samples = [k for k in a if k != "feature_id"]

    assert len(samples) == 165

    x = [float(a[k]) for k in samples]
    z = [float(b[k]) for k in samples]

    assert all(map(math.isfinite, x + z))

    mu = statistics.mean(x)
    sd = statistics.stdev(x)

    assert sd > 0

    assert abs(statistics.mean(z)) < 1e-10
    assert abs(statistics.stdev(z) - 1) < 1e-10

    max_error = max(
        max_error,
        max(abs((v-mu)/sd-w) for v,w in zip(x,z))
    )

assert max_error < 1e-10

print("PASS: Heatmap matrix: 30 genes x 165 samples.")
print("PASS: Independent z-score reconstruction.")
print("Maximum z-score difference:", max_error)

print("\n===== FIGURE VALIDATION =====")

png = sorted((run / "figures").glob("*.png"))
pdf = sorted((run / "figures").glob("*.pdf"))

assert len(png) == len(pdf) == 5
assert {p.stem for p in png} == {p.stem for p in pdf}

for p in png:
    assert p.stat().st_size > 1000
    with p.open("rb") as f:
        assert f.read(8) == b"\x89PNG\r\n\x1a\n"

for p in pdf:
    assert p.stat().st_size > 1000
    with p.open("rb") as f:
        assert f.read(5) == b"%PDF-"

for p in png + pdf:
    print("PASS:", p.name, p.stat().st_size, "bytes")

files = [
    *sorted(out.iterdir()),
    *png, *pdf,
    run / "integrate_pathways.py",
    run / "publication_figures.R",
    run / "publication_figures.original.R",
    run / "validate_integration.py",
    run / "integration_counts.json",
    run / "sessionInfo.txt"
]

report = {
    "status": "integrated_pathway_evidence_passed",
    "robust_GSEA_pathways": 389,
    "ORA_supported_pathways": 200,
    "leading_edge_expression_candidates": 1173,
    "higher_expression_candidates": 663,
    "lower_expression_candidates": 510,
    "heatmap_genes": 30,
    "heatmap_samples": 165,
    "heatmap_matrix_dimensions_preserved": True,
    "independent_zscore_max_difference": max_error,
    "PNG_figures": len(png),
    "PDF_figures": len(pdf),
    "independent_replication": False,
    "therapeutic_targets_validated": False,
    "heatmap_is_descriptive": True,
    "upstream_sha256": {
        key: digest(
            Path(os.environ[key]) / "validation.json"
        )
        for key in ["GSEA", "ANN", "PRIMARY"]
    },
    "output_sha256": {
        str(p.relative_to(run)): digest(p)
        for p in files
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\nPASS: Integrated evidence validation complete.")

print(json.dumps({
    k: v for k, v in report.items()
    if k not in ["output_sha256", "upstream_sha256"]
}, indent=2))
