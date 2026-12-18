import os
from pathlib import Path

import pandas as pd


ROOT = (Path(__file__).resolve().parents[2] / 'work') / "arrayexpress/deg_work/geo_like_deg_results"
OUT_DIR = ROOT / "dataset_wide_tables"
OUT_DIR.mkdir(exist_ok=True)


def comparison_name_from_file(path: Path) -> str:
    name = path.stem
    if name.endswith("_DEG"):
        name = name[:-4]
    parts = name.split("__")
    if len(parts) >= 4:
        return "__".join(parts[1:])
    return name


def aggregate_dataset(dataset_dir: Path) -> tuple[str, int, int]:
    deg_files = sorted(p for p in dataset_dir.glob("*_DEG.tsv") if p.is_file())
    if not deg_files:
        return dataset_dir.name, 0, 0

    wide = None
    completed = 0
    for path in deg_files:
        comp_name = comparison_name_from_file(path)
        df = pd.read_csv(path, sep="\t", low_memory=False)
        keep_cols = ["feature_id", "log2FC", "FC", "P", "FDR", "mean_control", "mean_case"]
        keep_cols = [col for col in keep_cols if col in df.columns]
        df = df[keep_cols].copy()
        rename_map = {"feature_id": "feature_id"}
        for col in keep_cols:
            if col == "feature_id":
                continue
            rename_map[col] = f"{col}__{comp_name}"
        df = df.rename(columns=rename_map)
        wide = df if wide is None else wide.merge(df, on="feature_id", how="outer")
        completed += 1

    out_path = OUT_DIR / f"{dataset_dir.name}_DEG_WIDE.tsv"
    wide.to_csv(out_path, sep="\t", index=False)
    return dataset_dir.name, completed, len(wide)


def main():
    summary_rows = []
    for child in sorted(ROOT.iterdir()):
        if not child.is_dir():
            continue
        if child.name == "dataset_wide_tables":
            continue
        dataset_id, comparison_count, row_count = aggregate_dataset(child)
        if comparison_count:
            summary_rows.append(
                {
                    "dataset_id": dataset_id,
                    "comparison_count": comparison_count,
                    "row_count": row_count,
                }
            )

    summary = pd.DataFrame(summary_rows)
    summary_path = OUT_DIR / "dataset_wide_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)
    print("datasets", len(summary_rows))
    print("output_dir", OUT_DIR)
    print("summary", summary_path)


if __name__ == "__main__":
    main()
