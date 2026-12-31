# Hydra `-seq` Dataset Label Guide

This document explains the assay-specific label columns added to the *Hydra vulgaris* sequencing metadata spreadsheets from **Murad et al. (2021)** ([evab221.pdf](../evab221.pdf), GEO SuperSeries `GSE127280`) and how each label was derived.

## Design Rationale

Rather than forcing a single unified label schema across all 101 samples, each `-seq` dataset has its own labelling script and column set tailored to **what samples exist in that assay** and **what biological quantity that assay measures**:

| Assay | Raw CSV | Labeled CSV | Labelling Script | Samples |
| :--- | :--- | :--- | :--- | ---: |
| **ATAC-seq** (`GSE127277`) | `Data/ATAC-seq/GSE127277_combined.csv` | `Data/ATAC-seq/labels/GSE127277_labeled.csv` | `scripts/atac_seq_labelling.py` | 24 |
| **ChIP-seq** (`GSE127278`) | `Data/ChIP-seq/GSE127278_combined.csv` | `Data/ChIP-seq/labels/GSE127278_labeled.csv` | `scripts/chip_seq_labelling.py` | 37 |
| **RNA-seq** (`GSE127279`) | `Data/RNA-seq/GSE127279_combined.csv` | `Data/RNA-seq/labels/GSE127279_labeled.csv` | `scripts/rna_seq_labelling.py` | 40 |

Run all three scripts together via:

```bash
python scripts/data_labelling.py
```

Or run any single assay script independently (each also supports `--input` and `--output` flags). All original GEO/SRA columns are preserved intact; derived label columns are inserted immediately after `Title`.

---

## 1. ATAC-seq (`Data/ATAC-seq/labels/GSE127277_labeled.csv` — 24 samples)

**What the data represents:** Genome-wide chromatin accessibility (open chromatin peaks) in regenerating head tissue (`R2`, 20 animals/replicate, antibiotic-treated + recovered prior to sampling) and five adult body-map tissues. **No budding samples, no whole-animal samples, and no combined `head` samples exist in ATAC-seq.**

| Column | Values | Meaning & Derivation |
| :--- | :--- | :--- |
| `experiment_type` | `regeneration` (14), `body_map` (10) | Parsed from `Title` prefix (`Reg_ATAC_*` vs. `<BodyPart>_ATAC_*`). |
| `time_hr` | `0`, `2`, `4`, `6`, `12`, `24`, `48` *(blank for `body_map`)* | Hours post-bisection at the R1/R2 boundary, parsed directly from `Title` (`Reg_ATAC_<N>hr_rep<R>`). |
| `chromatin_phase` | `baseline` (`0h`), `early_remodeling` (`2h, 4h, 6h`), `mid_remodeling` (`12h`), `late_remodeling` (`24h, 48h`) *(blank for `body_map`)* | Derived from `time_hr` based on chromatin accessibility milestones in Murad et al. (2021) (e.g., `Wnt3` promoter/enhancer opening by `4h`, p. 10; late Cluster 7 accessibility gain at `24–48h`, p. 10) and Cazet et al. (2021) (`0–8h` generic injury response vs. later oral patterning). |
| `body_region` | `body_column`, `budding_zone`, `foot`, `hypostome`, `tentacles` *(blank for `regeneration`)* | Standardized snake_case adult tissue name parsed from `Title` (`BodyColumn`, `BuddingZone`, `Foot`, `Hypostome`, `Tentacles`). |
| `dissected_region` | `R2` (regeneration) or adult `body_region` | Anatomical tissue harvested: `R2` for regenerating ATAC-seq samples (Murad et al. 2021 Methods, p. 14) or the corresponding adult body region. |
| `replicate` | `1`, `2` | Biological replicate number parsed from `_rep<R>` suffix in `Title`. |

---

## 2. ChIP-seq (`Data/ChIP-seq/labels/GSE127278_labeled.csv` — 37 samples)

**What the data represents:** Histone modification enrichment (`H3K27ac`, `H3K4me2`, `H3K4me3`) plus one whole-animal `ChIP_input` control (`GSM3633588`), used in Murad et al. (2021) to classify open-chromatin peaks as candidate promoters vs. enhancers. **Only 4 regeneration time points (`0, 4, 6, 24 hr`) exist** — `2h`, `12h`, `48h`, budding stages, and individual adult body-map tissues (foot, body column, budding zone, hypostome, tentacles) were not assayed by ChIP-seq.

| Column | Values | Meaning & Derivation |
| :--- | :--- | :--- |
| `sample_role` | `IP` (36), `input_control` (1) | Distinguishes immunoprecipitated histone samples from the single unenriched background control (`Title == "ChIP_input"`, `GSM3633588`, plotted in Fig. 1E of `evab221.pdf`). |
| `histone_mark` | `H3K27ac` (12), `H3K4me2` (12), `H3K4me3` (12), `none` (1) | Target histone modification parsed from `Title` (cross-checked against `chip antibody` column and Methods p. 15). |
| `mark_function` | `active_regulatory` (`H3K27ac`), `enhancer_and_promoter` (`H3K4me2`), `promoter_enriched` (`H3K4me3`), `background_control` (`none`) | Functional chromatin annotation per Murad et al. (2021, pp. 3, 8–9): high `H3K4me3` marks promoters, high `H3K4me2`/`H3K4me3` ratio marks candidate enhancers, and `H3K27ac` marks active regulatory regions. |
| `experiment_type` | `regeneration` (24), `adult_reference` (13) | `regeneration` for `Reg_*` samples; `adult_reference` for `Head_*`, `WholeHydra_*`, and `ChIP_input`. |
| `time_hr` | `0`, `4`, `6`, `24` *(blank for `adult_reference`)* | Hours post-bisection parsed from `Title` (`Reg_<Mark>_<N>hr_rep<R>`). |
| `regen_phase` | `baseline` (`0h`), `early_injury` (`4h, 6h`), `patterning` (`24h`) *(blank for `adult_reference`)* | Regeneration phase bins restricted to the 4 time points actually present in ChIP-seq (no `12h` organizer or `48h` differentiation classes). |
| `tissue_scope` | `regenerating_R2` (24), `head` (6), `whole_animal` (7) | Anatomical scope harvested per Methods (p. 14): regenerating `R2` from 20 animals, adult `head` (`hypostome + tentacles`) from 20 animals, or 10 `whole_animal` polyps (including `ChIP_input`). |
| `replicate` | `1`, `2`, *(blank for `ChIP_input`)* | Biological replicate number parsed from `_rep<R>` suffix in `Title`. |

---

## 3. RNA-seq (`Data/RNA-seq/labels/GSE127279_labeled.csv` — 40 samples)

**What the data represents:** Bulk transcriptomes (Smart-seq2, 1 animal/replicate) spanning **three biological contexts**: head regeneration (`0–48 hr`), asexual budding (`Stage 1–10`), and the 5-tissue adult body map. *(Note: although Fig. 1D of `evab221.pdf` shows `2` for `whole body` RNA-seq, no whole-body RNA-seq samples exist in `GSE127279`.)*

| Column | Values | Meaning & Derivation |
| :--- | :--- | :--- |
| `experiment_type` | `regeneration` (14), `budding` (16), `body_map` (10) | Parsed from `Title` prefix (`Reg_RNA_*`, `Bud_RNA_*`, `<BodyPart>_RNA_*`). |
| `time_hr` | `0`, `2`, `4`, `6`, `12`, `24`, `48` *(blank for `budding` / `body_map`)* | Hours post-bisection at the R1/R2 boundary, parsed from `Title`. |
| `regen_phase` | `baseline` (`0h`), `injury_response` (`2h, 4h, 6h`), `organizer_establishment` (`12h`), `patterning` (`24h`), `differentiation` (`48h`) *(blank for `budding` / `body_map`)* | Literature-derived head regeneration phases (Cazet et al. 2021; Petersen et al. 2015; Bode 2003, 2012) cross-checked against marker dynamics in Murad et al. (2021): `0h` baseline; `2–6h` generic wound/injury response; `12h` `Wnt3`/`cFos`/`Wnt9/10c` peak and organizer establishment; `24h` patterning transition; `48h` `Wnt1`/`ARX`/`Ks1-like` differentiation & head morphogenesis. |
| `bud_stage` | `1`, `3`, `4`, `5`, `6`, `7`, `8`, `10` *(blank for `regeneration` / `body_map`)* | Morphological asexual budding stage parsed from `Title` (`Bud_RNA_Stage<S>_rep<R>`), following **Otto & Campbell (1977)** (stages 2 and 9 were not sampled). |
| `bud_phase` | `evagination` (`S1`), `elongation` (`S3, S4, S5`), `tentacle_outgrowth` (`S6, S7`), `maturation_detachment` (`S8, S10`) *(blank for `regeneration` / `body_map`)* | Morphological budding phases from Otto & Campbell (1977) and Fig. 1C of Murad et al. (2021): initial outgrowth (`S1`), cylindrical elongation (`S3–S5`), tentacle rudiment emergence/outgrowth (`S6–S7`), and basal constriction/detachment (`S8, S10`). |
| `body_region` | `body_column`, `budding_zone`, `foot`, `hypostome`, `tentacles` *(blank for `regeneration` / `budding`)* | Standardized snake_case adult tissue name parsed from `Title`. |
| `dissected_region` | `R2-R3` (regeneration), `bud_head` (budding), or adult `body_region` | Exact tissue isolated for RNA extraction per Methods (p. 13): `R2–R3` region for regeneration, bisected bud head region for budding, or adult body part. |
| `replicate` | `1`, `2` | Biological replicate number parsed from `_rep<R>` suffix in `Title`. |

---

## Cross-Assay Overlap & Caveats

- **Shared conditions:**
  - **RNA-seq + ATAC-seq** share 12 conditions (5 adult body-map tissues + 7 regeneration time points `0, 2, 4, 6, 12, 24, 48 hr`), though regeneration RNA-seq sampled `R2–R3` from 1 animal/rep while ATAC-seq sampled `R2` from 20 antibiotic-treated animals/rep.
  - **All three assays** share 4 regeneration time points (`0, 4, 6, 24 hr`).
- **Approximate biological phases:** `regen_phase` and `chromatin_phase` group exact sampling hours (`time_hr`) into standard literature phases. Because regeneration kinetics can vary slightly across strains, temperatures, and bisection positions, keep `time_hr` for quantitative/time-series modeling and use phase columns for coarse categorical grouping.
- **Sexual reproduction not represented:** All 101 samples originate from 1-day starved **asexual** *Hydra vulgaris* HM strain polyps (Murad et al. 2021, pp. 10, 13–14).

## References

1. **Murad R, Macias-Muñoz A, Wong A, Ma X, Mortazavi A (2021).** *Coordinated Gene Expression and Chromatin Regulation during Hydra Head Regeneration.* Genome Biology and Evolution 13(12):evab221.
2. **Otto JJ, Campbell RD (1977).** *Budding in Hydra attenuata: bud stages and fate map.* Journal of Experimental Zoology 200(3):417–428.
3. **Cazet J, Cho A, Juliano C (2021).** *Generic injuries are sufficient to induce ectopic Wnt organizers in Hydra.* eLife 10:e60562.
4. **Petersen HO et al. (2015).** *A comprehensive transcriptomic and proteomic analysis of hydra head regeneration.* Molecular Biology and Evolution 32(8):1928–1947.
5. **Bode HR (2003, 2012).** *Head regeneration in Hydra* (Dev Dyn 226:225–236) & *The head organizer in Hydra* (Int J Dev Biol 56:473–478).
