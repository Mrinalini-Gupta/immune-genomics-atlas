#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 COMPLETE_R_LIBRARY OUTPUT_DIRECTORY"
    exit 2
fi

export IGA_ROOT="$ROOT"
export IGA_LIBRARY="$(cd "$1" && pwd)"

mkdir -p "$2"

export IGA_OUTPUT="$(cd "$2" && pwd)"

test -z "$(ls -A "$IGA_OUTPUT")"

export OPENBLAS_NUM_THREADS=2
export OMP_NUM_THREADS=2
export VECLIB_MAXIMUM_THREADS=2
export RENV_CONFIG_AUTO_SNAPSHOT=false

unset RENV_PROJECT

cd "$ROOT"

git check-ignore "$IGA_OUTPUT/synthetic_inputs.rds" >/dev/null

cd "$IGA_OUTPUT"

"${RSCRIPT_BIN:-/usr/local/bin/Rscript}" --vanilla - <<'RSCRIPT'
lib <- Sys.getenv("IGA_LIBRARY")
root <- Sys.getenv("IGA_ROOT")

.libPaths(
    c(lib, .Library),
    include.site = FALSE
)

lock <- renv::lockfile_read(
    file.path(root, "environments/r-susie/renv.lock")
)

stopifnot(
    getRversion() == package_version(lock$R$Version)
)

for (name in names(lock$Packages)) {

    path <- file.path(lib, name)

    stopifnot(
        file.exists(file.path(path, "DESCRIPTION")),
        packageVersion(name) ==
            package_version(lock$Packages[[name]]$Version),
        normalizePath(find.package(name)) ==
            normalizePath(path)
    )

    cat("PASS: Locked package", name, "\n")
}

source(file.path(
    root,
    "src/R/genetics/validate_susie_synthetic.R"
))

# Confirm that loaded non-base packages belong
# to the locked isolated library.

for (name in loadedNamespaces()) {

    if (name %in% names(lock$Packages)) {

        actual <- getNamespaceInfo(
            asNamespace(name), "path"
        )

        expected <- file.path(lib, name)

        stopifnot(
            normalizePath(actual) ==
            normalizePath(expected)
        )

    } else {

        priority <- packageDescription(name)$Priority

        if (!identical(priority, "base")) {
            stop("Unlocked namespace loaded: ", name)
        }
    }
}

cat("PASS: Loaded namespace isolation verified.\n")
RSCRIPT
