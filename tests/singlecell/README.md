# Single-cell release tests

Activate the exact locked single-cell Conda environment.

Run the automated release tests from the repository root:

    python -B tests/singlecell/test_release.py

The tests verify source integrity, the frozen model,
package builds, historical outcomes, command-line behaviour,
overwrite protection and rejection of tampered sources.

These are release and integration checks, not comprehensive
unit tests of every historical analytical function.
