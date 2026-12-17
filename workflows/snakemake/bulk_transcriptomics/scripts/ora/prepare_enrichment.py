import os
import csv
import gzip
import json
import hashlib
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
from datetime import datetime, timezone

ann = Path(os.environ["ANN"])
primary = Path(os.environ["PRIMARY"])
secondary = Path(os.environ["SECONDARY"])
de = Path(os.environ["DE"])
data = Path(os.environ["DATA"])
run = Path(os.environ["RUN"])

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows, fields):
    with (run / "results" / name).open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=fields,
            delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

atlas = read(ann / "reconciled_expression_atlas.tsv")
assert len(atlas) == 20177
assert len({r["feature_id"] for r in atlas}) == 20177

clinical = {
    r["feature_id"]: r
    for r in read(
        secondary / "results/integrated_secondary_evidence.tsv"
    )
}

deseq = {
    r["feature_id"]: r
    for r in read(de / "results/deseq2_results.tsv")
}

sensitivity = []

for name in [
    "M03_no_extreme_composition",
    "M04_common_age_range",
    "M05_alternative_TMM"
]:
    sensitivity.append({
        r["feature_id"]
        for r in read(primary / "results" / f"{name}_results.tsv")
    })

eligible = set.intersection(*sensitivity)

eligible &= {
    r["feature_id"] for r in atlas
    if deseq[r["feature_id"]]["eligible_for_consensus"] == "TRUE"
    and all(
        clinical[r["feature_id"]][f"{c}_tested"] == "TRUE"
        for c in ["C01", "C02", "C04"]
    )
}

tiers = {}

for name, flag, expected in [
    ("strict", "historically_supported_unique", 15621),
    ("expanded", "reconciled_unique_candidate", 15773)
]:
    mapped = [r for r in atlas if r[flag] == "True"]
    assert len(mapped) == expected

    tiers[name] = [
        r for r in mapped if r["feature_id"] in eligible
    ]

    assert len({
        r["ensembl_gene_id"] for r in tiers[name]
    }) == len(tiers[name])

    print(name, "eligible mapped genes:", len(tiers[name]))

assert {
    r["ensembl_gene_id"] for r in tiers["strict"]
} <= {
    r["ensembl_gene_id"] for r in tiers["expanded"]
}

all_genes = {
    r["ensembl_gene_id"]
    for r in tiers["expanded"]
}

# HGNC -> UniProt mapping, excluding ambiguous accessions.
hgnc = {}
protein_owners = defaultdict(set)

for r in read(Path(os.environ["HGNC"])):
    if r["status"] != "Approved":
        continue
    hid = r["hgnc_id"]
    hgnc[hid] = r
    for protein in r["uniprot_ids"].split("|"):
        if protein.strip():
            protein_owners[protein.strip()].add(hid)

protein_to_gene = {}

for r in tiers["expanded"]:
    hid = r["hgnc_id"]
    gene = r["ensembl_gene_id"]
    record = hgnc.get(hid)
    if not record:
        continue
    if record["ensembl_gene_id"] != gene:
        continue
    for protein in record["uniprot_ids"].split("|"):
        protein = protein.strip()
        if protein and protein_owners[protein] == {hid}:
            assert protein_to_gene.get(protein, gene) == gene
            protein_to_gene[protein] = gene

print("Unambiguous UniProt cross-references:",
      len(protein_to_gene))

# Parse GO ontology.
terms = {}
current = None

def store(term):
    if term and "id" in term:
        terms[term["id"]] = term

with (data / "go-basic.obo").open() as f:
    for line in f:
        line = line.strip()

        if line.startswith("["):
            store(current)
            current = {"parents": [], "alt": []} \
                if line == "[Term]" else None
            continue

        if current is None:
            continue

        if line.startswith("id: "):
            current["id"] = line[4:]
        elif line.startswith("name: "):
            current["name"] = line[6:]
        elif line.startswith("namespace: "):
            current["namespace"] = line[11:]
        elif line.startswith("is_a: "):
            current["parents"].append(line.split()[1])
        elif line.startswith("relationship: part_of "):
            current["parents"].append(line.split()[2])
        elif line.startswith("alt_id: "):
            current["alt"].append(line.split()[1])
        elif line == "is_obsolete: true":
            current["obsolete"] = True

store(current)

bp = {
    k: v for k, v in terms.items()
    if v.get("namespace") == "biological_process"
    and not v.get("obsolete", False)
}

alt_ids = {
    alt: k for k, v in bp.items() for alt in v["alt"]
}

assert len(bp) > 10000

@lru_cache(None)
def ancestors(term):
    result = {term}
    for parent in bp[term]["parents"]:
        if parent in bp:
            result.update(ancestors(parent))
    return frozenset(result)

go_members = defaultdict(set)
go_evidence = Counter()
gaf_header = []

with gzip.open(data / "goa_human.gaf.gz", "rt") as f:
    for line in f:
        if line.startswith("!"):
            gaf_header.append(line.strip())
            continue

        p = line.rstrip("\n").split("\t")

        assert len(p) >= 15

        if p[0] != "UniProtKB":
            continue
        if p[8] != "P":
            continue
        if p[12].split("|")[0] != "taxon:9606":
            continue
        if "NOT" in p[3].split("|") or p[6] == "ND":
            continue

        gene = protein_to_gene.get(p[1])
        term = alt_ids.get(p[4], p[4])

        if not gene or term not in bp:
            continue

        go_evidence[p[6]] += 1

        for parent in ancestors(term):
            if parent != "GO:0008150":
                go_members[parent].add(gene)

go_names = {k: bp[k]["name"] for k in go_members}

# Reactome: direct human Ensembl gene identifiers only.
reactome_members = defaultdict(set)
reactome_names = {}
reactome_evidence = Counter()

with (data / "Ensembl2Reactome_All_Levels.txt").open() as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        assert len(p) == 6

        gene, pathway, url, name, evidence, species = p

        if species != "Homo sapiens":
            continue
        if not pathway.startswith("R-HSA-"):
            continue
        if gene not in all_genes:
            continue

        reactome_members[pathway].add(gene)
        reactome_names[pathway] = name
        reactome_evidence[evidence] += 1

assert len(go_members) > 1000
assert len(reactome_members) > 500

print("GO biological process terms:", len(go_members))
print("Reactome human pathways:", len(reactome_members))

# Preserve database membership for reproducibility.
memberships = []

for database, members, names in [
    ("GO_BP", go_members, go_names),
    ("Reactome", reactome_members, reactome_names)
]:
    for term, genes in sorted(members.items()):
        memberships.extend({
            "database": database,
            "term_id": term,
            "term_name": names[term],
            "ensembl_gene_id": gene
        } for gene in sorted(genes))

write("pathway_memberships.tsv", memberships,
      ["database", "term_id", "term_name", "ensembl_gene_id"])

print("\n===== 4. PREPARE HYPERGEOMETRIC TESTS =====")

tests = []
coverage = []

for tier, rows in tiers.items():

    row_by_gene = {r["ensembl_gene_id"]: r for r in rows}
    mapped = set(row_by_gene)

    selected = {
        g for g, r in row_by_gene.items()
        if r["three_method_multi_contrast_large_effect"] == "TRUE"
    }

    for database, members, names in [
        ("GO_BP", go_members, go_names),
        ("Reactome", reactome_members, reactome_names)
    ]:
        represented = set().union(*members.values())
        background = mapped & represented

        for direction in ["higher", "lower"]:
            query = {
                g for g in selected & background
                if (float(row_by_gene[g]["edgeR_logFC"]) > 0)
                    == (direction == "higher")
            }

            assert 0 < len(query) < len(background)

            coverage.append({
                "tier": tier,
                "database": database,
                "direction": direction,
                "eligible_mapped_genes": len(mapped),
                "database_background_N": len(background),
                "selected_genes_n": len(query)
            })

            for term, genes in sorted(members.items()):
                member = genes & background

                # Prespecified pathway size filter.
                if not 10 <= len(member) <= 500:
                    continue

                overlap = member & query

                tests.append({
                    "tier": tier,
                    "database": database,
                    "direction": direction,
                    "term_id": term,
                    "term_name": names[term],
                    "N": len(background),
                    "K": len(member),
                    "n": len(query),
                    "k": len(overlap),
                    "expected_overlap": (
                        len(member) * len(query) / len(background)
                    ),
                    "fold_enrichment": (
                        len(overlap) * len(background) /
                        (len(member) * len(query))
                    ),
                    "overlap_gene_ids": ";".join(sorted(overlap)),
                    "overlap_gene_names": ";".join(
                        row_by_gene[g]["gene_name"]
                        for g in sorted(overlap)
                    )
                })

assert tests

write("enrichment_test_inputs.tsv", tests, list(tests[0]))
write("background_coverage.tsv", coverage, list(coverage[0]))

for r in coverage:
    print(json.dumps(r))

sources = {
    "GO_release": "2025-07-22",
    "GO_ontology_url": os.environ["GO_BASE"] + "/ontology/go-basic.obo",
    "GO_annotation_url": os.environ["GO_BASE"] + "/annotations/goa_human.gaf.gz",
    "Reactome_mapping_url": os.environ["REACTOME_BASE"] +
        "/Ensembl2Reactome_All_Levels.txt",
    "Reactome_release": (data / "reactome_version_after.txt").read_text().strip(),
    "retrieved_or_reused_utc": datetime.now(timezone.utc).isoformat(),
    "GO_GAF_header": gaf_header,
    "GO_evidence_counts": dict(go_evidence),
    "Reactome_evidence_counts": dict(reactome_evidence),
    "source_sha256": {
        p.name: digest(p)
        for p in [
            data / "go-basic.obo",
            data / "goa_human.gaf.gz",
            data / "Ensembl2Reactome_All_Levels.txt",
            Path(os.environ["HGNC"])
        ]
    }
}

(run / "reference_provenance.json").write_text(
    json.dumps(sources, indent=2) + "\n"
)

print("Prepared pathway tests:", len(tests))
print("PASS: Pathway membership and eligibility audit.")
