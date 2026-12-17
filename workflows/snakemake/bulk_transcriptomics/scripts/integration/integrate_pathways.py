import os
import csv
import json
import math
import hashlib

from pathlib import Path
from collections import defaultdict

gsea = Path(os.environ["GSEA"])
ann = Path(os.environ["ANN"])
primary = Path(os.environ["PRIMARY"])
run = Path(os.environ["RUN"])
out = run / "results"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows, fields):
    with (out / name).open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=fields,
            delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)

def truth(x):
    return str(x).lower() == "true"

def verify(directory, status):
    p = directory / "validation.json"
    report = json.loads(p.read_text())
    assert report["status"] == status

    for name, expected in report["output_sha256"].items():
        assert digest(directory / name) == expected, name

    print("PASS:", status)
    return report

gsea_report = verify(
    gsea, "ranked_gene_set_enrichment_passed"
)

verify(
    ann, "historical_annotation_reconciliation_completed"
)

verify(primary, "primary_edger_analysis_passed")

upstream = json.loads(
    (gsea / "upstream_checksums.json").read_text()
)

for name, expected in upstream.items():
    assert digest(Path(name)) == expected, name

ora = Path(
    (gsea / "ora_directory.txt").read_text().strip()
)

verify(ora, "functional_pathway_ora_passed")

assert gsea_report["analyses"] == 6
assert len(gsea_report["summary"]) == 6

print("\n===== FINAL GSEA NUMERICAL SUMMARY =====")
print((gsea / "results/GSEA_summary.tsv").read_text())

print("\n===== 2. INTEGRATE PATHWAY EVIDENCE =====")

def load_gsea(tier, db, method):
    name = f"{tier}_{db}_{method}_results.tsv"
    rows = read(gsea / "results" / name)
    lookup = {r["pathway"]: r for r in rows}
    assert len(lookup) == len(rows)
    return lookup

def significant(r):
    if not r or r["FDR"] == "NA":
        return False
    return (
        float(r["FDR"]) < 0.05
        and math.isfinite(float(r["NES"]))
        and float(r["NES"]) != 0
    )

def direction(r):
    return "higher" if float(r["NES"]) > 0 else "lower"

def leading(r):
    return {g for g in r["leadingEdge"].split(";") if g}

pathways = []
gene_pathways = defaultdict(set)
summary = []

for db in ["GO_BP", "Reactome"]:

    edge = load_gsea("strict", db, "edgeR")
    voom = load_gsea("strict", db, "voom")
    expanded = load_gsea("expanded", db, "edgeR")

    db_rows = []

    for term, a in sorted(edge.items()):

        b = voom.get(term, {})
        c = expanded.get(term, {})

        robust = (
            significant(a)
            and significant(b)
            and significant(c)
            and direction(a) == direction(b)
            and direction(a) == direction(c)
        )

        ora_supported = (
            robust
            and truth(a["ORA_GSEA_agreement"])
            and truth(c["ORA_GSEA_agreement"])
        )

        shared = (
            leading(a) & leading(b) & leading(c)
            if robust else set()
        )

        row = {
            "database": db,
            "term_id": term,
            "term_name": a["term_name"],
            "direction": a["direction"],
            "edgeR_NES": a["NES"],
            "edgeR_FDR": a["FDR"],
            "voom_NES": b.get("NES", "NA"),
            "voom_FDR": b.get("FDR", "NA"),
            "expanded_NES": c.get("NES", "NA"),
            "expanded_FDR": c.get("FDR", "NA"),
            "strict_ORA_FDR": a["ORA_FDR"],
            "expanded_ORA_FDR": c.get("ORA_FDR", "NA"),
            "robust_GSEA": robust,
            "ORA_supported": ora_supported,
            "shared_leading_edge_count": len(shared),
            "shared_leading_edge": ";".join(sorted(shared))
        }

        db_rows.append(row)

        if ora_supported:
            for gene in shared:
                gene_pathways[
                    (gene, row["direction"])
                ].add((db, term))

    pathways.extend(db_rows)

    for d in ["higher", "lower"]:
        subset = [r for r in db_rows if r["direction"] == d]

        summary.append({
            "database": db,
            "direction": d,
            "primary_significant": sum(
                significant(edge[r["term_id"]])
                for r in subset
            ),
            "robust_GSEA": sum(
                r["robust_GSEA"] for r in subset
            ),
            "ORA_supported": sum(
                r["ORA_supported"] for r in subset
            )
        })

assert pathways

robust = [r for r in pathways if r["robust_GSEA"]]
supported = [r for r in pathways if r["ORA_supported"]]

assert supported

write("all_pathway_evidence.tsv",
      pathways, list(pathways[0]))

write("robust_GSEA_pathways.tsv",
      robust, list(pathways[0]))

write("ORA_GSEA_supported_pathways.tsv",
      supported, list(pathways[0]))

write("pathway_integration_summary.tsv",
      summary, list(summary[0]))

print(json.dumps(summary, indent=2))

print("\n===== 3. INTEGRATE LEADING-EDGE GENES =====")

atlas = read(ann / "reconciled_expression_atlas.tsv")

strict = [
    r for r in atlas
    if truth(r["historically_supported_unique"])
]

assert len(strict) == 15621

assert len({
    r["ensembl_gene_id"] for r in strict
}) == len(strict)

genes = []

for r in strict:

    if not truth(
        r["three_method_multi_contrast_large_effect"]
    ):
        continue

    gid = r["ensembl_gene_id"]

    d = (
        "higher" if float(r["edgeR_logFC"]) > 0
        else "lower"
    )

    evidence = sorted(gene_pathways.get((gid, d), set()))

    if not evidence:
        continue

    genes.append({
        "feature_id": r["feature_id"],
        "ensembl_gene_id": gid,
        "gene_name": r["gene_name"],
        "gene_type": r["gene_type"],
        "direction": d,
        "edgeR_logFC": r["edgeR_logFC"],
        "edgeR_FDR": r["edgeR_FDR"],
        "voom_logFC": r["voom_logFC"],
        "voom_FDR": r["voom_FDR"],
        "DESeq2_logFC": r["DESeq2_logFC"],
        "DESeq2_FDR": r["DESeq2_FDR"],
        "GO_pathways": sum(
            db == "GO_BP" for db, term in evidence
        ),
        "Reactome_pathways": sum(
            db == "Reactome" for db, term in evidence
        ),
        "supported_pathways": len(evidence),
        "pathway_ids": ";".join(
            term for db, term in evidence
        )
    })

assert genes

assert len({
    r["ensembl_gene_id"] for r in genes
}) == len(genes)

genes.sort(key=lambda r: (
    float(r["edgeR_FDR"]),
    r["ensembl_gene_id"]
))

write("leading_edge_expression_candidates.tsv",
      genes, list(genes[0]))

# Display selection only, not a therapeutic target ranking.
selected = []

for d in ["higher", "lower"]:

    subset = [r for r in genes if r["direction"] == d]

    selected.extend(subset[:15])

assert len(selected) >= 2

write("heatmap_selected_genes.tsv",
      selected, list(genes[0]))

print("Robust GSEA pathways:", len(robust))
print("ORA-supported robust pathways:", len(supported))
print("Leading-edge expression candidates:", len(genes))
print("Higher-expression candidates:",
      sum(r["direction"] == "higher" for r in genes))
print("Lower-expression candidates:",
      sum(r["direction"] == "lower" for r in genes))
print("Heatmap genes:", len(selected))

print("\nTOP DISPLAY CANDIDATES:")

for r in selected[:10]:
    print(
        r["gene_name"],
        r["direction"],
        r["edgeR_logFC"],
        r["supported_pathways"]
    )

(run / "integration_counts.json").write_text(
    json.dumps({
        "robust_pathways": len(robust),
        "ORA_supported_pathways": len(supported),
        "leading_edge_candidates": len(genes),
        "heatmap_genes": len(selected)
    }, indent=2) + "\n"
)

print("PASS: Integrated pathway and expression evidence.")
