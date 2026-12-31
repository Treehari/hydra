"""Label RNA-seq samples (GSE127279) with assay-appropriate biological metadata.

Reads:  Data/RNA-seq/GSE127279_combined.csv
Writes: Data/RNA-seq/labels/GSE127279_labeled.csv

Label columns inserted after `Title`:
  - experiment_type  : regeneration | budding | body_map
  - time_hr          : 0, 2, 4, 6, 12, 24, 48 (regeneration only)
  - regen_phase      : baseline | injury_response | organizer_establishment | patterning | differentiation (regeneration only)
  - bud_stage        : 1, 3, 4, 5, 6, 7, 8, 10 (budding only)
  - bud_phase        : evagination | elongation | tentacle_outgrowth | maturation_detachment (budding only)
  - body_region      : body_column | budding_zone | foot | hypostome | tentacles (body_map only)
  - dissected_region : R2-R3 (regeneration, per Murad et al. 2021 Methods p. 13), bud_head (budding), or adult body region
  - replicate        : 1 | 2
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = ROOT_DIR / "Data" / "RNA-seq" / "GSE127279_combined.csv"
DEFAULT_OUTPUT = ROOT_DIR / "Data" / "RNA-seq" / "labels" / "GSE127279_labeled.csv"

NEW_COLUMNS = [
    "experiment_type",
    "time_hr",
    "regen_phase",
    "bud_stage",
    "bud_phase",
    "body_region",
    "dissected_region",
    "replicate",
]

REG_PATTERN = re.compile(r"^Reg_RNA_(\d+)hr_rep(\d+)$")
BUD_PATTERN = re.compile(r"^Bud_RNA_Stage(\d+)_rep(\d+)$")
BODY_PATTERN = re.compile(r"^([A-Za-z]+)_RNA_rep(\d+)$")

REGEN_PHASE_BY_HOUR = {
    0: "baseline",
    2: "injury_response",
    4: "injury_response",
    6: "injury_response",
    12: "organizer_establishment",
    24: "patterning",
    48: "differentiation",
}

BUD_PHASE_BY_STAGE = {
    1: "evagination",
    3: "elongation",
    4: "elongation",
    5: "elongation",
    6: "tentacle_outgrowth",
    7: "tentacle_outgrowth",
    8: "maturation_detachment",
    10: "maturation_detachment",
}

BODY_REGION_MAP = {
    "BodyColumn": "body_column",
    "BuddingZone": "budding_zone",
    "Foot": "foot",
    "Hypostome": "hypostome",
    "Tentacles": "tentacles",
}


def derive_rna_labels(row: dict[str, str]) -> dict[str, str]:
    title = row["Title"].strip()

    match = REG_PATTERN.match(title)
    if match:
        hour = int(match.group(1))
        rep = match.group(2)
        if hour not in REGEN_PHASE_BY_HOUR:
            raise ValueError(f"Unexpected RNA-seq regeneration hour '{hour}' in Title '{title}'")
        return {
            "experiment_type": "regeneration",
            "time_hr": str(hour),
            "regen_phase": REGEN_PHASE_BY_HOUR[hour],
            "bud_stage": "",
            "bud_phase": "",
            "body_region": "",
            "dissected_region": "R2-R3",
            "replicate": rep,
        }

    match = BUD_PATTERN.match(title)
    if match:
        stage = int(match.group(1))
        rep = match.group(2)
        if stage not in BUD_PHASE_BY_STAGE:
            raise ValueError(f"Unexpected RNA-seq budding stage '{stage}' in Title '{title}'")
        return {
            "experiment_type": "budding",
            "time_hr": "",
            "regen_phase": "",
            "bud_stage": str(stage),
            "bud_phase": BUD_PHASE_BY_STAGE[stage],
            "body_region": "",
            "dissected_region": "bud_head",
            "replicate": rep,
        }

    match = BODY_PATTERN.match(title)
    if match and match.group(1) in BODY_REGION_MAP:
        region = BODY_REGION_MAP[match.group(1)]
        rep = match.group(2)
        return {
            "experiment_type": "body_map",
            "time_hr": "",
            "regen_phase": "",
            "bud_stage": "",
            "bud_phase": "",
            "body_region": region,
            "dissected_region": region,
            "replicate": rep,
        }

    raise ValueError(f"Unrecognized RNA-seq sample Title: '{title}'")


def label_rna_seq(input_path: Path = DEFAULT_INPUT, output_path: Path = DEFAULT_OUTPUT) -> int:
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
        labels = derive_rna_labels(row)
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
    parser = argparse.ArgumentParser(description="Label Hydra RNA-seq metadata (GSE127279).")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Input RNA-seq CSV path")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output labeled CSV path")
    args = parser.parse_args()

    count = label_rna_seq(args.input, args.output)
    print(f"[RNA-seq] Labeled {count} samples -> {args.output}")


if __name__ == "__main__":
    main()
