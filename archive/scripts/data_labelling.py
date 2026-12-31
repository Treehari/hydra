"""Run all Hydra -seq data labelling scripts (ATAC-seq, ChIP-seq, RNA-seq).

Each assay has its own standalone labelling script with assay-appropriate
metadata columns so no meaningless cross-assay labels are introduced:
  - scripts/atac_seq_labelling.py  -> Data/ATAC-seq/labels/GSE127277_labeled.csv
  - scripts/chip_seq_labelling.py  -> Data/ChIP-seq/labels/GSE127278_labeled.csv
  - scripts/rna_seq_labelling.py   -> Data/RNA-seq/labels/GSE127279_labeled.csv
"""

from __future__ import annotations

from atac_seq_labelling import DEFAULT_OUTPUT as ATAC_OUT, label_atac_seq
from chip_seq_labelling import DEFAULT_OUTPUT as CHIP_OUT, label_chip_seq
from rna_seq_labelling import DEFAULT_OUTPUT as RNA_OUT, label_rna_seq


def main() -> None:
    atac_n = label_atac_seq()
    print(f"[ATAC-seq] Labeled {atac_n} samples -> {ATAC_OUT}")

    chip_n = label_chip_seq()
    print(f"[ChIP-seq] Labeled {chip_n} samples -> {CHIP_OUT}")

    rna_n = label_rna_seq()
    print(f"[RNA-seq]  Labeled {rna_n} samples -> {RNA_OUT}")

    print(f"Done. Total labeled samples: {atac_n + chip_n + rna_n}")


if __name__ == "__main__":
    main()
