from __future__ import annotations

import argparse
import hashlib
import json
import platform
import tempfile
from pathlib import Path

import networkx
import numpy
import pandas
import scipy

from validation_cases import run_all_validation_cases


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="drugremap_validation_") as tmp:
        results = run_all_validation_cases(Path(tmp))

    frame = pandas.DataFrame(
        [
            {
                "algorithm": item.algorithm,
                "case_id": item.case_id,
                "core_value": item.core_value,
                "independent_value": item.independent_value,
                "absolute_error": item.absolute_error,
                "tolerance": item.tolerance,
                "passed": item.passed,
                "independent_reference": item.independent_reference,
            }
            for item in results
        ]
    )
    result_path = args.output_dir / "algorithm_cross_validation_results.tsv"
    frame.to_csv(result_path, sep="\t", index=False)
    metadata = {
        "all_passed": bool(frame["passed"].all()),
        "n_cases": int(len(frame)),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
        "scipy": scipy.__version__,
        "networkx": networkx.__version__,
        "result_sha256": sha256(result_path),
    }
    (args.output_dir / "cross_validation_environment.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    if not metadata["all_passed"]:
        raise SystemExit("At least one cross-validation case failed")


if __name__ == "__main__":
    main()

