#!/usr/bin/env bash

set -euo pipefail

cd "$1"

echo "===== VERIFY INSTALLED TOOLS ====="

python --version
samtools --version
bcftools --version
bgzip --version
tabix --version
bedtools --version
plink2 --version

python -c '
import platform
assert platform.machine() == "arm64"
print("PASS: Native ARM64 Python.")
'

echo ""
echo "===== GENERATE SYNTHETIC GENOMIC DATA ====="

python <<'PYTHON'
from pathlib import Path

vcf = [
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "\t".join([
        "#CHROM", "POS", "ID", "REF", "ALT",
        "QUAL", "FILTER", "INFO", "FORMAT",
        "S01", "S02", "S03", "S04"
    ]),
    "\t".join([
        "1", "100", "sim001", "A", "G",
        "60", "PASS", ".", "GT",
        "0/0", "0/1", "1/1", "0/0"
    ]),
    "\t".join([
        "1", "200", "sim002", "C", "T",
        "50", "PASS", ".", "GT",
        "0/1", "0/1", "0/0", "1/1"
    ]),
    "\t".join([
        "1", "500", "sim003", "G", "A",
        "10", "PASS", ".", "GT",
        "0/0", "0/1", "0/0", "0/0"
    ]),
]

Path("synthetic.vcf").write_text(
    "\n".join(vcf) + "\n"
)

sam = [
    "@HD\tVN:1.6\tSO:coordinate",
    "@SQ\tSN:1\tLN:1000",
    "read001\t0\t1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
    "read002\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
]

Path("synthetic.sam").write_text(
    "\n".join(sam) + "\n"
)

Path("regulatory_regions.bed").write_text(
    "1\t90\t150\tSIM_REGULATORY_REGION\n"
)

print("PASS: Synthetic VCF, SAM and BED generated.")
PYTHON

echo ""
echo "===== TEST SAMTOOLS ====="

samtools view \
    -b \
    -o synthetic.bam \
    synthetic.sam

samtools sort \
    -@ 1 \
    -o synthetic.sorted.bam \
    synthetic.bam

samtools index synthetic.sorted.bam

samtools quickcheck -v synthetic.sorted.bam

TOTAL=$(samtools view -c synthetic.sorted.bam)

MAPPED=$(samtools view -c -F 4 synthetic.sorted.bam)

UNMAPPED=$(samtools view -c -f 4 synthetic.sorted.bam)

test "$TOTAL" = "2"
test "$MAPPED" = "1"
test "$UNMAPPED" = "1"

samtools flagstat synthetic.sorted.bam > alignment_summary.txt

echo "Total reads: $TOTAL"
echo "Mapped reads: $MAPPED"
echo "Unmapped reads: $UNMAPPED"

echo "PASS: BAM conversion, sorting, indexing and alignment counts."

echo ""
echo "===== TEST HTSLIB COMPRESSION AND INDEXING ====="

bgzip -c synthetic.vcf > synthetic.vcf.gz

tabix -p vcf synthetic.vcf.gz

tabix synthetic.vcf.gz 1:90-150 > indexed_query.tsv

test "$(wc -l < indexed_query.tsv | tr -d ' ')" = "1"

grep -q 'sim001' indexed_query.tsv

echo "PASS: BGZF compression and indexed variant retrieval."

echo ""
echo "===== TEST BCFTOOLS VARIANT FILTERING ====="

bcftools view \
    -i 'QUAL>=30' \
    -Oz \
    -o filtered.vcf.gz \
    synthetic.vcf.gz

bcftools index -t filtered.vcf.gz

bcftools query \
    -f '%ID\t%QUAL\n' \
    filtered.vcf.gz \
    > filtered_variants.tsv

cat filtered_variants.tsv

test "$(bcftools view -H filtered.vcf.gz | wc -l | tr -d ' ')" = "2"

grep -q '^sim001' filtered_variants.tsv
grep -q '^sim002' filtered_variants.tsv

if grep -q '^sim003' filtered_variants.tsv; then
    echo "ERROR: Low-quality variant was not removed."
    exit 1
fi

echo "PASS: Correct quality-based variant filtering."

echo ""
echo "===== TEST BEDTOOLS GENOMIC INTERSECTION ====="

bcftools query \
    -f '%CHROM\t%POS0\t%POS\t%ID\n' \
    filtered.vcf.gz \
    > variants.bed

bedtools intersect \
    -a variants.bed \
    -b regulatory_regions.bed \
    -wa \
    -wb \
    > regulatory_overlaps.tsv

cat regulatory_overlaps.tsv

test "$(wc -l < regulatory_overlaps.tsv | tr -d ' ')" = "1"

grep -q 'sim001' regulatory_overlaps.tsv

echo "PASS: Correct genomic interval intersection."

echo ""
echo "===== TEST PLINK2 GENOTYPE CONVERSION ====="

plink2 \
    --vcf filtered.vcf.gz \
    --make-pgen \
    --threads 2 \
    --memory 1024 \
    --out synthetic_genotypes

for extension in pgen pvar psam
do
    test -s "synthetic_genotypes.$extension"
done

echo "PASS: PLINK2 genotype files generated."

echo ""
echo "===== TEST PLINK2 ALLELE COUNTS ====="

plink2 \
    --pfile synthetic_genotypes \
    --freq counts \
    --threads 2 \
    --memory 1024 \
    --out allele_counts

cat allele_counts.acount

echo ""
echo "===== INDEPENDENT GENOMIC VALIDATION ====="

python <<'PYTHON'
from pathlib import Path

lines = Path("allele_counts.acount").read_text().splitlines()

header = lines[0].split()

rows = {
    row["ID"]: row
    for row in (
        dict(zip(header, line.split()))
        for line in lines[1:]
        if line.strip()
    )
}

expected = {
    "sim001": 3,
    "sim002": 4
}

assert set(rows) == set(expected)

for variant, alternate_count in expected.items():

    row = rows[variant]

    observed = int(float(row["ALT_CTS"]))
    total = int(float(row["OBS_CT"]))

    assert observed == alternate_count
    assert total == 8

    frequency = observed / total

    print(
        f"PASS: {variant} | "
        f"ALT={observed} | "
        f"Total alleles={total} | "
        f"Frequency={frequency:.3f}"
    )

print("PASS: Independent allele-count verification.")
PYTHON

echo ""
echo "===== ALL GENOMICS SMOKE TESTS PASSED ====="
