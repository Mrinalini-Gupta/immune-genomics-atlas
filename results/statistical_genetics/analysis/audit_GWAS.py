
import csv
import os
import gzip
import math

from decimal import Decimal, InvalidOperation, localcontext
from collections import Counter
from pathlib import Path

out = Path(os.environ["OUT"])
source = Path(os.environ["GWAS"])

required = {
    "variant_id",
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "p_value"
}

qc = Counter()
chromosomes = Counter()

maximum = None
extreme = []

tiny = Decimal("2.2250738585072014e-308")
smallest_subnormal = Decimal("4.9406564584124654e-324")

fields = [
    "source_row",
    "variant_id",
    "chromosome",
    "position",
    "beta",
    "SE",
    "original_pvalue",
    "reported_neglog10p",
    "wald_Z",
    "MHC_25_35Mb",
    "MHC_25_34Mb"
]

destination = out / "local/GWAS_numeric_input.tsv.gz"

with gzip.open(source, "rt") as f, \
     gzip.open(destination, "wt") as g:

    reader = csv.DictReader(f, delimiter="\t")

    assert required.issubset(reader.fieldnames), reader.fieldnames

    writer = csv.DictWriter(
        g,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for i, row in enumerate(reader, 1):

        qc["source_records"] += 1

        try:

            chrom = int(
                row["chromosome"].replace("chr", "")
            )

            pos = int(row["base_pair_location"])

        except (ValueError, TypeError):

            qc["invalid_or_noninteger_coordinates"] += 1
            continue

        if not 1 <= chrom <= 22:

            qc["nonautosomal_records"] += 1
            continue

        if pos <= 0:

            qc["invalid_positions"] += 1
            continue

        chromosomes[chrom] += 1
        qc["autosomal_coordinate_eligible"] += 1

        raw_p = row["p_value"].strip()

        neglog = None

        try:

            p = Decimal(raw_p)

            if not p.is_finite() or p < 0 or p > 1:

                qc["invalid_reported_probability"] += 1

            elif p == 0:

                qc["literal_zero_probability"] += 1

            else:

                qc["positive_reported_probability"] += 1

                if p < tiny:
                    qc["below_normal_double_range"] += 1

                if p < smallest_subnormal:
                    qc["below_subnormal_double_range"] += 1

                # Calculate logarithm before conversion to float.
                # Avoid converting an extremely small p directly.

                with localcontext() as ctx:

                    ctx.prec = 35
                    neglog = float(-p.log10())

                if maximum is None or neglog > maximum:

                    maximum = neglog

        except (InvalidOperation, ValueError, OverflowError):

            qc["unparseable_probability"] += 1

        beta = None
        se = None
        z = None

        try:

            beta = float(row["beta"])
            se = float(row["standard_error"])

            if (
                math.isfinite(beta)
                and math.isfinite(se)
                and se > 0
            ):

                z = beta / se

                if not math.isfinite(z):
                    z = None

        except (ValueError, TypeError, ZeroDivisionError):

            pass

        if z is None:

            qc["unavailable_Wald_statistic"] += 1

        else:

            qc["available_Wald_statistic"] += 1

        mhc35 = chrom == 6 and 25000000 <= pos <= 35000000
        mhc34 = chrom == 6 and 25000000 <= pos <= 34000000

        qc["MHC_25_35Mb"] += int(mhc35)
        qc["MHC_25_34Mb"] += int(mhc34)

        record = {

            "source_row": i,

            "variant_id": row["variant_id"],

            "chromosome": chrom,

            "position": pos,

            "beta": beta if beta is not None else "NA",

            "SE": se if se is not None else "NA",

            "original_pvalue": raw_p,

            "reported_neglog10p":
                neglog if neglog is not None else "NA",

            "wald_Z":
                z if z is not None else "NA",

            "MHC_25_35Mb": int(mhc35),

            "MHC_25_34Mb": int(mhc34)

        }

        writer.writerow(record)

        if neglog is not None and neglog > 300:

            extreme.append(record)

        if i % 1000000 == 0:

            print("Processed source rows:", i, flush=True)

with (out / "tables/GWAS_probability_representation.tsv").open("w") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["metric", "value"])

    for key, value in sorted(qc.items()):

        w.writerow([key, value])

    w.writerow([
        "maximum_positive_reported_neglog10p",
        maximum if maximum is not None else "NA"
    ])

with (out / "tables/GWAS_chromosome_coverage.tsv").open("w") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["chromosome", "autosomal_records"])

    for c in range(1, 23):

        w.writerow([c, chromosomes[c]])

with (out / "local/extreme_reported_probabilities.tsv").open("w") as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(extreme)

print("\nGWAS SOURCE AUDIT")

for key, value in sorted(qc.items()):

    print(key, value)

print("Maximum reported -log10(p):", maximum)

print("PASS: Original probability strings preserved")
