"""Label ATAC-seq samples (GSE127277) with assay-appropriate biological metadata.

Reads:  Data/ATAC-seq/GSE127277_combined.csv
Writes: Data/ATAC-seq/labels/GSE127277_labeled.csv

Label columns inserted after `Title`:
  - experiment_type  : regeneration | body_map
  - time_hr          : 0, 2, 4, 6, 12, 24, 48 (regeneration only)
  - chromatin_phase  : baseline | early_remodeling | mid_remodeling | late_remodeling (regeneration only)
  - body_region      : body_column | budding_zone | foot | hypostome | tentacles (body_map only)
  - dissected_region : R2 (regeneration, per Murad et al. 2021 Methods p. 14) or adult body region
  - replicate        : 1 | 2
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = ROOT_DIR / "Data" / "ATAC-seq" / "GSE127277_combined.csv"
DEFAULT_OUTPUT = ROOT_DIR / "Data" / "ATAC-seq" / "labels" / "GSE127277_labeled.csv"

NEW_COLUMNS = [
    "experiment_type",
    "time_hr",
    "chromatin_phase",
    "body_region",
    "dissected_region",
    "replicate",
]

REG_PATTERN = re.compile(r"^Reg_ATAC_(\d+)hr_rep(\d+)$")
BODY_PATTERN = re.compile(r"^([A-Za-z]+)_ATAC_rep(\d+)$")

CHROMATIN_PHASE_BY_HOUR = {
    0: "baseline",
    2: "early_remodeling",
    4: "early_remodeling",
    6: "early_remodeling",
    12: "mid_remodeling",
    24: "late_remodeling",
    48: "late_remodeling",
}

BODY_REGION_MAP = {
    "BodyColumn": "body_column",
    "BuddingZone": "budding_zone",
    "Foot": "foot",
    "Hypostome": "hypostome",
    "Tentacles": "tentacles",
}


def derive_atac_labels(row: dict[str, str]) -> dict[str, str]:
    title = row["Title"].strip()

    match = REG_PATTERN.match(title)
    if match:
        hour = int(match.group(1))
        rep = match.group(2)
        if hour not in CHROMATIN_PHASE_BY_HOUR:
            raise ValueError(f"Unexpected ATAC-seq regeneration hour '{hour}' in Title '{title}'")
        return {
            "experiment_type": "regeneration",
            "time_hr": str(hour),
            "chromatin_phase": CHROMATIN_PHASE_BY_HOUR[hour],
            "body_region": "",
            "dissected_region": "R2",
            "replicate": rep,
        }

    match = BODY_PATTERN.match(title)
    if match and match.group(1) in BODY_REGION_MAP:
        region = BODY_REGION_MAP[match.group(1)]
        rep = match.group(2)
        return {
            "experiment_type": "body_map",
            "time_hr": "",
            "chromatin_phase": "",
            "body_region": region,
            "dissected_region": region,
            "replicate": rep,
        }

    raise ValueError(f"Unrecognized ATAC-seq sample Title: '{title}'")


def label_atac_seq(input_path: Path = DEFAULT_INPUT, output_path: Path = DEFAULT_OUTPUT) -> int:
    with input_path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError(f"Empty CSV file: {input_path}")
        orig_fields = list(reader.fieldnames)
        rows = list(reader)

    title_idx = orig_fields.index("Title") + 1
    out_fields = orig_fields[:title_idx] + NEW_COLUMNS + orig_fields[title_idx:]

    labeled_rows = []
    for row in rows:
        labels = derive_atac_labels(row)
        merged = dict(row)
        merged.update(labels)
        labeled_rows.append(merged)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields)
        writer.writeheader()
        writer.writerows(labeled_rows)

    return len(labeled_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Label Hydra ATAC-seq metadata (GSE127277).")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Input ATAC-seq CSV path")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output labeled CSV path")
    args = parser.parse_args()

    count = label_atac_seq(args.input, args.output)
    print(f"[ATAC-seq] Labeled {count} samples -> {args.output}")


if __name__ == "__main__":
    main()
