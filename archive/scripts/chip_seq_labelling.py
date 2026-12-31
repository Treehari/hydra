"""Label ChIP-seq samples (GSE127278) with assay-appropriate biological metadata.

Reads:  Data/ChIP-seq/GSE127278_combined.csv
Writes: Data/ChIP-seq/labels/GSE127278_labeled.csv

Label columns inserted after `Title`:
  - sample_role     : IP | input_control
  - histone_mark    : H3K27ac | H3K4me2 | H3K4me3 | none
  - mark_function   : active_regulatory | enhancer_and_promoter | promoter_enriched | background_control
  - experiment_type : regeneration | adult_reference
  - time_hr         : 0, 4, 6, 24 (regeneration only)
  - regen_phase     : baseline | early_injury | patterning (regeneration only)
  - tissue_scope    : regenerating_R2 | head | whole_animal
  - replicate       : 1 | 2 (blank for single ChIP_input control)
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = ROOT_DIR / "Data" / "ChIP-seq" / "GSE127278_combined.csv"
DEFAULT_OUTPUT = ROOT_DIR / "Data" / "ChIP-seq" / "labels" / "GSE127278_labeled.csv"

NEW_COLUMNS = [
    "sample_role",
    "histone_mark",
    "mark_function",
    "experiment_type",
    "time_hr",
    "regen_phase",
    "tissue_scope",
    "replicate",
]

REG_PATTERN = re.compile(r"^Reg_(H3K27ac|H3K4me2|H3K4me3)_(\d+)hr_rep(\d+)$")
ADULT_PATTERN = re.compile(r"^(Head|WholeHydra)_(H3K27ac|H3K4me2|H3K4me3)_rep(\d+)$")

MARK_FUNCTION_MAP = {
    "H3K27ac": "active_regulatory",
    "H3K4me2": "enhancer_and_promoter",
    "H3K4me3": "promoter_enriched",
}

REGEN_PHASE_BY_HOUR = {
    0: "baseline",
    4: "early_injury",
    6: "early_injury",
    24: "patterning",
}


def derive_chip_labels(row: dict[str, str]) -> dict[str, str]:
    title = row["Title"].strip()

    if title == "ChIP_input":
        return {
            "sample_role": "input_control",
            "histone_mark": "none",
            "mark_function": "background_control",
            "experiment_type": "adult_reference",
            "time_hr": "",
            "regen_phase": "",
            "tissue_scope": "whole_animal",
            "replicate": "",
        }

    match = REG_PATTERN.match(title)
    if match:
        mark = match.group(1)
        hour = int(match.group(2))
        rep = match.group(3)
        if hour not in REGEN_PHASE_BY_HOUR:
            raise ValueError(f"Unexpected ChIP-seq regeneration hour '{hour}' in Title '{title}'")
        return {
            "sample_role": "IP",
            "histone_mark": mark,
            "mark_function": MARK_FUNCTION_MAP[mark],
            "experiment_type": "regeneration",
            "time_hr": str(hour),
            "regen_phase": REGEN_PHASE_BY_HOUR[hour],
            "tissue_scope": "regenerating_R2",
            "replicate": rep,
        }

    match = ADULT_PATTERN.match(title)
    if match:
        scope = "head" if match.group(1) == "Head" else "whole_animal"
        mark = match.group(2)
        rep = match.group(3)
        return {
            "sample_role": "IP",
            "histone_mark": mark,
            "mark_function": MARK_FUNCTION_MAP[mark],
            "experiment_type": "adult_reference",
            "time_hr": "",
            "regen_phase": "",
            "tissue_scope": scope,
            "replicate": rep,
        }

    raise ValueError(f"Unrecognized ChIP-seq sample Title: '{title}'")


def label_chip_seq(input_path: Path = DEFAULT_INPUT, output_path: Path = DEFAULT_OUTPUT) -> int:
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
        labels = derive_chip_labels(row)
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
    parser = argparse.ArgumentParser(description="Label Hydra ChIP-seq metadata (GSE127278).")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Input ChIP-seq CSV path")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output labeled CSV path")
    args = parser.parse_args()

    count = label_chip_seq(args.input, args.output)
    print(f"[ChIP-seq] Labeled {count} samples -> {args.output}")


if __name__ == "__main__":
    main()
