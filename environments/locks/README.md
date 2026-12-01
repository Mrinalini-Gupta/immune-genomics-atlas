# Exact Computational Environment Locks

These explicit Conda lockfiles record the resolved
package versions, build identifiers, download URLs
and MD5 checksums for the validated Apple Silicon
computational environments.

## Available locks

| Environment | Platform lockfile |
|---|---|
| iga-core | core-osx-arm64.lock.txt |
| iga-snakemake | snakemake-osx-arm64.lock.txt |
| iga-ngs | ngs-osx-arm64.lock.txt |
| iga-genetics | genetics-osx-arm64.lock.txt |

The R statistical genomics environment is managed
separately through environments/r/renv.lock.

## Validation

From the repository root:

    make validate-locks

The validator checks public repository URLs,
package checksums, platform compatibility and
exact build agreement with the installed environments.

The checksum validation is structural; it does
not redownload and independently hash every archive.

## Environment restoration

For example, to reconstruct the genetics environment:

    conda create --name iga-genetics-restored --file environments/locks/genetics-osx-arm64.lock.txt

Equivalent commands can be used for the other
three Conda environments.

## Regression tests

    make smoke
    make qc-smoke
    make genetics-smoke

These tests exercise the currently installed
computational environments using synthetic data.

## Limitations

These locks are specific to macOS ARM64.

Independent Conda lockfile restoration, Linux builds,
container execution and HPC compatibility remain
separate validation tasks.

Repository availability can affect future restoration.

No human genomic data are contained in these locks.
