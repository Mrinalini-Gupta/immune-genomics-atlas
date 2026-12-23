"""Build a standalone Python archive without external dependencies."""

import argparse
import shutil
import tempfile
import zipapp

from pathlib import Path


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    args = parser.parse_args()

    source = (
        Path(__file__).resolve().parent
        / "iga_evidence"
    )

    output = args.output.resolve()

    if output.exists():
        raise RuntimeError(
            "Output already exists"
        )

    output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with tempfile.TemporaryDirectory() as directory:

        staging = Path(directory)

        shutil.copytree(
            source,
            staging / "iga_evidence",
            ignore=shutil.ignore_patterns(
                "__pycache__",
                "*.pyc"
            )
        )

        zipapp.create_archive(
            staging,
            target=output,
            main="iga_evidence.cli:main",
            compressed=True
        )

    print("Built:", output)


if __name__ == "__main__":
    main()
