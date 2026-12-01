#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

mkdir -p "$ROOT/scratch"

OUTPUT=$(mktemp -d "$ROOT/scratch/rnaseq-pilot.XXXXXX")

export IGA_ROOT="$ROOT"
export IGA_OUTPUT="$OUTPUT"

touch "$OUTPUT/warnings.txt"

(
    cd "$ROOT/environments/r"

    "${IGA_RSCRIPT:-Rscript}" --vanilla -e '
        withCallingHandlers({

            source("renv/activate.R")

            stopifnot(
                isTRUE(renv::status()$synchronized)
            )

            source(
                file.path(
                    Sys.getenv("IGA_ROOT"),
                    "src/R/transcriptomics/synthetic_de.R"
                )
            )

        }, warning = function(w) {

            msg <- gsub(
                "[\r\n]+",
                " ",
                conditionMessage(w)
            )

            cat(
                msg, "\n",
                file = file.path(
                    Sys.getenv("IGA_OUTPUT"),
                    "warnings.txt"
                ),
                append = TRUE,
                sep = ""
            )

            message("R WARNING: ", msg)

            invokeRestart("muffleWarning")
        })
    '
) 2>&1 | tee "$OUTPUT/analysis.log"

echo "$OUTPUT"
