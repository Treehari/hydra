# Hydra vulgaris Head Regeneration vs. Asexual Budding Dynamics

## Research Question

How can we **decouple generic injury response from de novo head-organizer genesis** in *Hydra vulgaris*, pinpoint **where head regeneration (`Reg 0–48 h`) and asexual budding (`Bud S1–S10`) truly converge vs. diverge**, and identify the **upstream chromatin triggers** that open DNA for healing vs. head commitment?

---

## Summary of Findings

### 1. True Convergence vs. Divergence (`K = 7` Unsupervised Co-Expression Modules)
Across all **3,103 dynamic, leak-free genes** in Murad et al. (2021) `GSE127279` (`1,615` annotated + `1,488` unannotated [`48%`]), Ward hierarchical clustering on z-scored 30-sample `log2(TPM+1)` profiles cleanly separates regeneration-only, budding-only, and shared programs:

| Module | Class | Timing / Role | Key Genes & Markers |
| :--- | :--- | :--- | :--- |
| **`M1–M3`** | `REG_ONLY` (`1,185` genes) | Early wound (`2 h`), trunk shutdown (`0→12 h`), mid-healing burst (`12 h`) | Early stress/injury response; flat or absent in budding |
| **`M6–M7`** | `BUD_ONLY` (`1,261` genes) | Bud-base/foot (`S1`) and early tentacle building (`S8`) | Bud-leading structural & regional programs |
| **`M4`** | `SHARED_CONVERGENT` (`192` genes) | **Core head organizer** — locks onto budding at **12–24 h** | `Wnt3`, `Brachyury`, `Wnt1_a`, `Wnt2b`, `SOX2`, `ARX`, `VENT1`, `RAX2` |
| **`M5`** | `SHARED_DELAYED_IN_REG` (`465` genes) | **Delayed tentacle/TRG** — catches up in healing at **48 h** | `OTX1B`, `TRG#1` (`g7130`) |

- Full-system convergence begins only at **48 h**, after `M1–M3` wind down and `M5` activates alongside `M4`.

### 2. Injury-Only vs. Head-Specific RNA Separation (Cazet & Juliano 2021 `GSE152994`)
Using independent head-cut vs. foot-cut + `iCRT14` Wnt-blockade raw RNA counts (`33,820` raw genes, **`18,077` active genes**, `42` samples, TMM-normalized):

- **3 hpa:** Head and foot wounds are **100% shared generic injury** (`ΔH vs ΔF = 0.000`).
- **8 → 12 hpa:** The head-vs-foot split opens (`0.516 → 0.622`) and collapses under `iCRT14` Wnt inhibition.
- **Gene classification:** **`1,076` `GENERIC_INJURY`** (`c-Fos`, `Jun/AP-1`, `DUSP7/16`, `Kunitz_KCP4`, `Antistasin`, `KS1`) vs. **`80` `HEAD_SPECIFIC`** + **`25` `TRANSIENT_INJURY_THEN_HEAD`** (`Wnt3`, `Wnt2b`, `Brachyury`, `SOX2`, `VENT1`, `ZIC4`, `PITX1`), with **`1,223` Wnt-dependent genes** (`29` `FOOT_SPECIFIC`, `1,150` `OTHER_DYNAMIC`, `15,717` `STATIC`).
- **13 curated GO pathways:** `Wnt_canonical` (`HEAD_SPECIFIC`, `FDR = 0.033`, Wnt-dependent) and `AP_patterning` (`TRANSIENT_INJURY_THEN_HEAD`, `FDR = 0.033`, Wnt-dependent) separate cleanly from **`7` `GENERIC_INJURY` pathways** (`Wnt_other`, `MAPK_cascade`, `MAPK_pos_reg`, `Innate_immune`, `Oxidative_stress`, `Proteolysis`, `GPCR_signaling`) and `4` `QUIET_THROUGH_12H` pathways (`MAPK_neg_reg`, `Endopeptidase_inhib`, `ECM_organization`, `K_ion_transport`).

### 3. Upstream Chromatin Triggers & Forensic ATAC Audit (`GSE152994` + JASPAR + Murad `evab221.pdf`)
Auditing Cazet ATAC-seq (**`71` replicates**, **`105,861` active peaks** of `115,968` raw, **`332` chromVAR motifs**):

- **4/4 forensic QC audits passed:** Raw ATAC `within r = 0.942`, `91.5%` nearest-neighbor same-condition (`65/71`), `0` `qsmooth` identical-vector locks; chromVAR `within r = 0.782`, `85.9%` nearest-neighbor same-condition (`61/71`), median motif `R²_between = 0.790`.
- **Peak classification:** **`4,609` `GENERIC_INJURY_PEAK`** (`32%` Wnt-dep), **`1,331` `HEAD_SPECIFIC_PEAK`** (`65%` Wnt-dep), **`207` `TRANSIENT_INJURY_THEN_HEAD_PEAK`** (`54%` Wnt-dep), **`544` `FOOT_SPECIFIC_PEAK`** (`9%` Wnt-dep), `6,652` `OTHER_DYNAMIC_PEAK`, `92,518` `STATIC_PEAK` (`4,442` Wnt-dependent peaks total).
- **Verified TF waves:**
  - **0–3 h generic injury:** `bZIP (CREB/AP-1)` and `ETS` motifs unlock wound-accessible chromatin.
  - **8–12 h Wnt-dependent head commitment:** `TCF/LEF (HMG)`, `Sox2 (HMG)`, and `TAAT`-homeobox (`ARX`/`VENT1`/`RAX2`) motifs drive head-specific opening — with triple agreement on **`Sox2`**, **`Zic`**, and **`Pax5`** against Murad et al. (2021) ([evab221.pdf](evab221.pdf)).

### 4. Published Data-Integrity Audit (`GSE127279`)
- Flagged **`160` genes** with linear `ComBat` leakage from `body_map`/`Reg` into `Bud` (`54` condition A, `156` condition B).
- Caught an exact published cross-condition `qsmooth` replicate lock/swap (**`Bud_RNA_Stage6_rep1 ↔ Bud_RNA_Stage7_rep2`** and **`Bud_RNA_Stage6_rep2 ↔ Bud_RNA_Stage7_rep1`**; `18/20` within-condition identical pairs on the raw `17,438`-gene matrix). In every swap/drop sensitivity mode, the apparent `Bud S7→S8` jump collapses (`3.06 → 1.01–1.38`).
- Documented significant `Reg` zero-count sequencing-depth drift (`rho = -0.666`, `p = 0.0093`) vs. none in `Bud` (`rho = 0.059`, `p = 0.829`).

### Explicitly Localized Public-Data Gaps
1. **No public `ATAC-seq`/`ChIP-seq` across budding stages `S1–S10`:** Neither Murad nor Cazet profiled chromatin accessibility across budding stages (only regeneration timepoints and static adult tissues exist), making `Bud S1–S10` ATAC-seq the concrete wet-lab follow-up justified by this study.
2. **Minute-0 physical triggers (`0–15 min`):** Instantaneous `Ca²⁺` waves, `ROS` bursts, and `pERK`/`pCREB` phosphorylation precede chromatin opening and RNA transcription; they require live imaging or phospho-proteomics/inhibitors (already established in *Hydra* literature, e.g., Wenger et al. 2014; Chera et al. 2009) rather than bulk sequencing.

---

## Key Figures & Simulations

- **Convergence vs. Divergence (`K = 7` Co-Expression Modules):**  
  ![Co-expression convergence vs divergence](Data/RNA-seq/coexpr_modules/figures/fig_coexpr_converge_vs_diverge.png)
- **Injury-Only vs. Head-Specific Validation (Cazet 2021 RNA-seq):**  
  ![Injury vs head RNA validation](Data/RNA-seq/cazet_validation/figures/fig_injury_vs_head_cazet2021.png)
- **Upstream Chromatin Triggers & Forensic ATAC Audit (Cazet 2021 ATAC-seq):**  
  ![ATAC triggers and audit](Data/ATAC-seq/cazet_triggers/figures/fig_atac_triggers_and_audit.png)
- **GSVA v3 QC, Leakage & Swap Sensitivity:**  
  ![GSVA v3 QC and sensitivity](Data/RNA-seq/gsva_v3/figures/fig_qc_and_sensitivity.png)
- **Dual-Clock & Pathway-Wave Animations:**
  - [sim1_dual_clock_gsva_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim1_dual_clock_gsva_simulation.gif) ([final frame](Data/RNA-seq/gsva_v3/figures/sim1_final_frame.png))
  - [sim2_pathway_wave_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim2_pathway_wave_simulation.gif) ([final frame](Data/RNA-seq/gsva_v3/figures/sim2_final_frame.png))

---

## Repository Structure

```text
.
├── README.md
├── evab221.pdf                                   # Murad et al. (2021) reference paper
├── .licenses/                                    # JASPAR & NCBI PubMed license notices
├── scripts/
│   ├── gsva_dynamics.py                          # Stage 1: GSVA v3, leakage/depth/swap audits
│   ├── gsva_simulation.py                        # Stage 2: Interactive & GIF dual-clock simulations
│   ├── cazet_injury_vs_head.py                   # Stage 3: Cazet RNA head-vs-foot + iCRT14 validation
│   ├── coexpr_modules_dynamics.py                # Stage 4: K=7 unsupervised signed co-expression modules
│   └── cazet_atac_triggers.py                    # Stage 5: Cazet ATAC forensic audit & TF motif triggers
├── Data/
│   ├── RNA-seq/
│   │   ├── gsva_v3/                              # run_metadata.json + figures/ (CSVs gitignored)
│   │   ├── cazet_validation/                     # cazet_metadata.json + figures/ (CSVs gitignored)
│   │   └── coexpr_modules/                       # coexpr_metadata.json + figures/ (CSVs gitignored)
│   └── ATAC-seq/
│       ├── cazet_GSE152994/                      # Raw downloaded ATAC matrices (gitignored)
│       └── cazet_triggers/                       # atac_metadata.json + figures/ (CSVs gitignored)
└── archive/                                      # Mirrored legacy labelling scripts & v1 prototype
    ├── scripts/                                  # *_labelling.py, data_labelling.py, pathway_dynamics.py
    └── Data/                                     # LABELS.md, legacy combined CSVs, pathway_dynamics figures
```

---

## Reproduction Pipeline

Run the active scripts in order (Python 3.11+ with `numpy`, `scipy`, `pandas`, `matplotlib`, `scikit-learn`, `Pillow`):

1. `python scripts/gsva_dynamics.py`
2. `python scripts/gsva_simulation.py` *(pass `--show` to open interactively paused at Frame 0)*
3. `python scripts/cazet_injury_vs_head.py`
4. `python scripts/coexpr_modules_dynamics.py`
5. `python scripts/cazet_atac_triggers.py`

### External Data Excluded from Git (`.gitignore`)

Large downloaded sequencing/reference files (`.gz`, `.obo`, `.tsv`) and regenerated `.csv` outputs are excluded from version control and must be placed in `Data/` before re-running:

- **Murad et al. (2021) RNA-seq (`GSE127279`):** `Data/RNA-seq/GSE127279_Hydra_TPM.txt.gz` and `Data/RNA-seq/GSE127279_combined.csv`
- **NHGRI *Hydra* 2.0 Blast2GO annotations:** `Data/RNA-seq/hydra2_blast2go_results.tsv`
- **Gene Ontology (`go-basic.obo`):** `Data/RNA-seq/go-basic.obo` (`releases/2026-07-26`, MD5 `26de643e50af9a1588f9a31062348cc4`)
- **Cazet & Juliano (2021) RNA-seq (`GSE152994`):** `Data/RNA-seq/GSE152994_RNA.counts.matrix.gz`
- **Cazet & Juliano (2021) ATAC-seq (`GSE152994`):** `Data/ATAC-seq/cazet_GSE152994/GSE152994_full_ATAC_Counts.csv.gz`, `GSE152994_full_deviations.csv.gz`, and `GSE152994_full_consensus_diffbind_labels.bed.gz`

Database usage notices are recorded in [`.licenses/jaspar_database_LICENSE.txt`](.licenses/jaspar_database_LICENSE.txt) and [`.licenses/pubmed_database_LICENSE.txt`](.licenses/pubmed_database_LICENSE.txt).

---

## Project Task Checklist

### Phase 0 — Data Discovery, Audit & Research Framing
- [x] Run initial labelling scripts ([archive/scripts/data_labelling.py](archive/scripts/data_labelling.py)) and diagnose blank entries across ATAC/ChIP/RNA CSVs
- [x] Audit root causes of empty raw GEO/SRA metadata columns in `Data/RNA-seq/GSE127279_combined.csv`
- [x] Review Murad et al. (2021) ([evab221.pdf](evab221.pdf)) and external literature (Cazet et al. 2021, Petersen et al. 2015, Wenger et al. 2019, Siebert et al. 2019)
- [x] Narrow scope to RNA-seq (`GSE127279`) — separating healing (`Reg 0–48 h`) vs. normal asexual budding (`Bud S1–S10`) as a dynamics problem
- [x] Complete initial 3-critic Swarm audit (`bio-critic`, `math-critic`, `data-critic`) uncovering the `R2/R1` `body_map` batch split, regeneration depth drift, and experimental confounders

### Phase 1 — Data & Ontology Ingestion
- [x] Download and align `Data/RNA-seq/GSE127279_Hydra_TPM.txt.gz` (`17,438` genes × `40` samples; `40/40` metadata match after normalizing `_RNA_` → `_`)
- [x] Download and verify archived NHGRI Hydra 2.0 `Data/RNA-seq/hydra2_blast2go_results.tsv` (`59.6%` gene coverage after stripping `.tN` suffixes)
- [x] Download and pin official `Data/RNA-seq/go-basic.obo` (`releases/2026-07-26`, `32.23 MB`, MD5 `26de643e50af9a1588f9a31062348cc4`)
- [x] Verify no public un-`ComBat`-ed raw count or TPM matrix exists on GEO, GitHub, or Wayback archives

### Phase 2 — Exploratory GSVA Dynamics & Simulations (Option 2 — Plan v3)
- [x] Build and run prototype [archive/scripts/pathway_dynamics.py](archive/scripts/pathway_dynamics.py) — uncovered linear `ComBat` flat leakage from `body_map`/`Reg` into `Bud`
- [x] Audit individual *Hydra* genes inside candidate GO terms (dropped 5 noisy terms; caught leaf-only GO tags and non-metazoan transfers)
- [x] Complete 3-round 4-specialist Swarm screening reaching unanimous `APPROVED` on Plan v3
- [x] Implement and run [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) — `17,064` active genes, `13` clean DAG-propagated metazoan GO pathways, `160` leakage-flagged genes, Ledoit–Wolf shrinkage, `17` CSVs + [run_metadata.json](Data/RNA-seq/gsva_v3/run_metadata.json) with zero NaNs
- [x] Build [scripts/gsva_simulation.py](scripts/gsva_simulation.py) and render [sim1_dual_clock_gsva_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim1_dual_clock_gsva_simulation.gif), [sim2_pathway_wave_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim2_pathway_wave_simulation.gif), and [fig_qc_and_sensitivity.png](Data/RNA-seq/gsva_v3/figures/fig_qc_and_sensitivity.png)
- [x] Complete independent Swarm post-run verification (`math-critic`, `bio-critic`) — caught the exact published `Bud S6_rep1 ↔ S7_rep2` cross-swap in `GSE127279_Hydra_TPM.txt.gz`
- [x] Update [scripts/gsva_simulation.py](scripts/gsva_simulation.py) so `--show` opens paused at Frame 0 with `Play`/`Pause`, `Reset`, `Frame` slider, keyboard stepping, and `--sim` / `--export` flags

### Phase 3 — Immediate Option 2 Refinements & Follow-Ups
- [x] Remove `UBE2O_MOUSE` (`Sc4wPfr_2936.g13549`) from `Endopeptidase_inhib` (`n = 16 → 15`, `n_manual_excluded = 18`); sharpened `Reg 6→12 h` (`4.84 → 4.94`) & `24→48 h` (`2.85 → 3.23`), nudged `Bud S1→S3` to `2.02` (reliable, skips missing `S2`), and re-exported simulations ([sim1_final_frame.png](Data/RNA-seq/gsva_v3/figures/sim1_final_frame.png), [fig_qc_and_sensitivity.png](Data/RNA-seq/gsva_v3/figures/fig_qc_and_sensitivity.png))
- [x] Run an explicitly labeled `Bud S6/S7` swap & drop sensitivity check (`sens_swap_bud_comparison.csv`, `sens_swap_cross_arm_distance.csv`, `sens_swap_dynamics_bud.csv`, `sens_swap_unannot_trg_track.csv`) — proved `Bud S7→S8` collapses (`3.06 → 1.01–1.38`) in every swap/drop mode while `Reg 6 h` (`0.420`) becomes the sole broad-pathway split outside noise under `swap_bio_S6r1_S7r2`
- [x] Inspect leading-edge genes in the top-separating pathways and `Unnamed_TRG_PC1` (`leading_edge_pathways.csv`, `leading_edge_trg_pc1.csv`, `top_discriminators_summary.csv`) — top 20 `+PC1` TRGs are 17/20 head/tentacle-specific (`12 Tentacles + 5 Hypostome`, `3 Foot`), while 12/20 `-PC1` TRGs are `BuddingZone`-specific
- [x] Fix the `qsmooth` identical-pair diagnostic in [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) to check the raw `17,438`-gene matrix — confirmed `18/20` identical within-condition pairs + the 2 exact `S6↔S7` cross-condition locks in [run_metadata.json](Data/RNA-seq/gsva_v3/run_metadata.json)

### Phase 4 — Gold-Standard Raw Data Confirmation (Option 1 — if needed for final claims)
- [ ] Inspect raw `SRP187047` FASTQ headers to recover true flowcell/lane batch IDs and verify `Bud S6`/`S7` sample identity
- [ ] Stream-quantify the 40 paired-end FASTQs with Salmon/kallisto against archived `hydra2.0_genemodels.nt.gz` (no `ComBat`, no `qsmooth`)
- [ ] Re-run [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) and [scripts/gsva_simulation.py](scripts/gsva_simulation.py) on clean raw counts / TMM-logCPM or VST

### Phase 5 — External Validation & Multi-Assay Extension
- [x] Replace coarse GO-pathway view with unsupervised `K = 7` signed co-expression modules across all `3,103` dynamic leak-free genes (`48%` unannotated) ([scripts/coexpr_modules_dynamics.py](scripts/coexpr_modules_dynamics.py), [fig_coexpr_converge_vs_diverge.png](Data/RNA-seq/coexpr_modules/figures/fig_coexpr_converge_vs_diverge.png), [coexpr_metadata.json](Data/RNA-seq/coexpr_modules/coexpr_metadata.json); CSVs `coexpr_module_summary.csv`, `coexpr_cross_arm_distance.csv`) — cleanly separates `M1–M3` (`REG_ONLY`), `M4` (`SHARED` core head organizer: `Wnt3`, `Brachyury`, `Wnt1_a`, `Wnt2b`), `M5` (`DELAYED` tentacle/TRG), and `M6–M7` (`BUD_ONLY`/`Bud`-leading)
- [x] Cross-validate regeneration-specific pathways and genes against Cazet et al. (2021) `GSE152994` head-vs-foot injury + `iCRT14` data ([scripts/cazet_injury_vs_head.py](scripts/cazet_injury_vs_head.py), [fig_injury_vs_head_cazet2021.png](Data/RNA-seq/cazet_validation/figures/fig_injury_vs_head_cazet2021.png), [cazet_metadata.json](Data/RNA-seq/cazet_validation/cazet_metadata.json); CSVs `cazet_pathway_divergence.csv`, `cazet_gene_classification.csv`, `cazet_markers_crossval.csv`) — separated `1,076` generic injury-only genes vs. `80` head-specific + `25` injury→head genes (`1,223` Wnt-dependent) and confirmed `Wnt_canonical` (`HEAD_SPECIFIC`, `FDR = 0.033`) & `AP_patterning` (`TRANSIENT_INJURY_THEN_HEAD`, `FDR = 0.033`) vs. `7` generic-injury pathways
- [x] Audit Murad `GSE127277`/`GSE127278` GEO holdings (bigWig-only, zero budding stages) and run 4 forensic audits on Cazet `GSE152994` ATAC-seq (`71` reps, `105,861` active peaks, `332` chromVAR motifs) + JASPAR/`evab221.pdf` verification ([scripts/cazet_atac_triggers.py](scripts/cazet_atac_triggers.py), [fig_atac_triggers_and_audit.png](Data/ATAC-seq/cazet_triggers/figures/fig_atac_triggers_and_audit.png), [atac_metadata.json](Data/ATAC-seq/cazet_triggers/atac_metadata.json); CSVs `tf_motif_triggers.csv`, `atac_multivariate_split.csv`) — verified `bZIP (CREB/AP-1)` & `ETS` early injury triggers (`0–3 h`), Wnt-dependent `TCF/LEF`, `Sox2`, and `TAAT`-homeobox (`ARX`/`VENT1`/`RAX2`) head triggers (`8–12 h`), and triple agreement on **`Sox2`** + **`Zic`** + **`Pax5`** with Murad `evab221.pdf`
- [ ] Build a `Hydra 2.0` ↔ `aepLRv2` ortholog map to cross-check organizer markers against Siebert et al. (2019) `GSE121617` single-cell data
- [ ] *(Optional)* Annotate top unannotated early-injury TRGs (`DIAMOND`/InterPro) and cross-reference ATAC-seq (`GSE127277`) / ChIP-seq (`GSE127278`) regulatory regions
