# Synthetic Colocalisation Workflow

Requires a compatible Python 3.12 runtime, Snakemake 9,
R 4.6.0 and a complete 41-package R library matching
environments/r-coloc/renv.lock.

From the repository root, set ROOT to the repository's
absolute path, PY to the Python executable, RS to the Rscript
executable, LIB to the materialised R library and RUN to
a fresh ignored scratch directory.

Run:

    conda run --no-capture-output -n iga-snakemake \
        snakemake \
        --snakefile "$ROOT/workflows/snakemake/coloc/Snakefile" \
        --directory "$RUN" \
        --cores 2 \
        --resources mem_mb=4096 \
        --config root="$ROOT" out="$RUN" python="$PY" \
        rscript="$RS" r_library="$LIB"

Add --dry-run to inspect the execution plan, or --dag dot
to export the dependency graph.

The workflow uses synthetic fixtures only.
