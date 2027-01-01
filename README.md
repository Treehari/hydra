# Hydra vulgaris Head Regeneration vs. Asexual Budding Dynamics

## Research Question

Decouple generic injury response from de novo head-organizer genesis in *Hydra vulgaris*, map where head regeneration (`Reg 0–48 h`) and asexual budding (`Bud S1–S10`) converge versus diverge, and identify the upstream chromatin accessibility triggers associated with injury response and head commitment.

---

## TL;DR — Head Regeneration vs. Budding (Step-by-Step)

**Overview:** Head regeneration and asexual budding initiate through distinct transcriptional programs. Regeneration activates an acute injury and body-column repression phase prior to organizer induction. Both processes converge on the shared Wnt head-organizer module (`M4`) at **12–24 h** (`Reg`) and **Stages 6–10** (`Bud`), while tentacle and neural differentiation programs (`M5`, `M7`) progress earlier in budding than in 48 h regenerates.

### Path A — Head Regeneration (`0 → 48 h`)
1. **0–3 h — Generic injury response and trunk repression *(divergent)*:** Head and foot amputations show equivalent responses at `3 hpa`. `CREB/AP-1` and `ETS` motifs gain accessibility alongside **`M1` (Early Wound: `c-Fos`, `Jun`)**, while **`M2` (Trunk Shutdown)** and **`TEAD`** motifs decrease in accessibility, downregulating mid-body column transcripts.
2. **6–12 h — Head commitment:** A regeneration-specific transcriptional wave (**`M3`**) peaks at `12 h`. Concurrently, **Wnt-dependent signaling** increases accessibility at head-associated motifs (**`TCF/LEF`**, **`Sox2`**, **`Zic`**) and initiates **`M4` (Core Head Organizer: `Wnt3`, `wnt7`, `wnt9/10c`, `brachyury1`, `prdl-a`, `sp5`, `tcf`)**.
3. **12–24 h — Organizer convergence *(convergent)*:** **`M4`** reaches expression levels matching mid-to-late buds (`Stages 6–10`).
4. **24–48 h — Injury resolution and tentacle initiation:** Regeneration-specific modules (`M1–M3`) decline toward baseline and **`M5` (Delayed Tentacle/TRG)** increases in expression.

### Path B — Asexual Budding (`Stages 1 → 10`)
1. **Stage 1 — Budding-zone initiation *(divergent — no injury wave)*:** Outgrowth begins in the lower body column with `M1–M3` remaining flat. **`M6` (Budding-Zone / Base)** starts high and declines as the bud elongates.
2. **Stages 3–6 — Head-organizer activation *(convergent)*:** The bud tip activates the **`M4` Core Head Organizer** shared with `12–24 h` regeneration.
3. **Stages 7–10 — Tentacle and nerve-net maturation:** **`M5`** and **`M7` (Tentacle & Nerve-Net)** peak by `Stage 8` as tentacles elongate and the bud separates from the parent.

| Phase | Relationship | Modules | Process Summary |
| :--- | :--- | :--- | :--- |
| **Early** (`0–12 h` vs `S1`) | **Divergent** | `M1–M3` vs `M6` | Regeneration activates injury response and represses trunk identity; budding initiates from the budding zone without an injury wave |
| **Middle** (`12–24 h` ↔ `S6–S10`) | **Convergent** | **`M4`** | Both processes activate the shared Wnt head-organizer module |
| **Late** (`48 h` ↔ `S8–S10`) | **Partial** | `M1–M3` down, `M5` up vs `M7` high | Injury modules resolve and tentacle genes initiate in regeneration; buds exhibit further tentacle, neural, and basal maturation |

**Two limits:**
- **No budding chromatin time series:** Public `ATAC-seq`/`ChIP-seq` datasets do not span budding stages `S1–S10`, so chromatin triggers are resolved for regeneration (`CREB/AP-1`, `ETS`, `TEAD`, `TCF/LEF`, `Sox2`, `Zic`) but not for uninjured budding initiation.
- **Tissue-composition differences in `M6–M7`:** Published bud samples contain a higher proportion of lower-body/foot and mature tentacle tissue than amputated regenerating tips; part of the `M6–M7` signal reflects sampling anatomy and developmental timing rather than distinct regulatory programs.

---

## Summary of Findings

### 1. Convergence vs. Divergence (`K = 7` Unsupervised Co-Expression Modules)
Across all **3,103 dynamic, leak-free genes** in Murad et al. (2021) `GSE127279` (`1,615` annotated + `1,488` unannotated [`48%`]), Ward hierarchical clustering on z-scored 30-sample `log2(TPM+1)` profiles separates regeneration-only, budding-only, and shared oral programs (with `169` non-metazoan/TE hits flagged and excluded from `top5_hub_genes`: `63` `TE_RETRO`, `63` `PLANT_FUNGI`, `36` `BACT_ARCHAEA`, `7` `VIRAL`):

| Module | Class | Timing / Role | Verified Markers & Clean Hubs |
| :--- | :--- | :--- | :--- |
| **`M1–M3`** | `REG_ONLY` (`1,185` genes) | Early wound (`2 h`), trunk shutdown (`0→12 h`), mid-healing burst (`12 h`) | `Jun/AP-1` (`g1450`), `CREB` (`g16491`), `ELK1` (`g12434`), `DUSP7` (`g22585`); note `PAX6` (`g31399`) drops monotonically in `M1` & `GREM2` (`g14229`) dips transiently in `M2` (`HEAD_SPECIFIC`, Wnt-dep) |
| **`M6–M7`** | `BUD_ONLY` (`1,261` genes) | Bud-base/foot (`S1`) and early tentacle building (`S8`) | `GPX1`, `NCKX4`, `DDR2` (`M6`); `NECX`, `WDR86`, `SC4AB` (`M7` nerve-net/sensory membrane genes) |
| **`M4`** | `SHARED_CONVERGENT` (`192` genes) | **Core head organizer** — oral-enriched (`4–24×` other modules), aligns with budding at **12–24 h** | `Wnt3` (`g28064`), **`wnt7` (`g29750`)**, **`wnt9/10c` (`g33373`)**, **`wnt5a` (`g28262`)**, **`Wls` (`g18842`)**, **`brachyury1` (`g24952`)**, **`prdl-a` (`g15226`)**, `ARX` (`g3222`), `SOX2` (`g12567`), `VENT1` (`g30386`), `ZIC4` (`g16165`) |
| **`M5`** | `SHARED_DELAYED_IN_REG` (`465` genes) | **Delayed tentacle/TRG** — rises in healing by **48 h** | `OTX1B` (`g33440`), `TRG#1` (`g7130`), `GLNA`, `CELR2`, `PKD2` |

- At `48 h`, `M4` and `M5` align with budding (`M1–M3` shut off), although full-transcriptome `Reg 48 h ↔ Bud S10` remains `77.5%` separated (see Caveats below).

### 2. Injury-Only vs. Head-Specific RNA Separation (Cazet & Juliano 2021 `GSE152994`)
Using independent head-cut vs. foot-cut + `iCRT14` Wnt-blockade raw RNA counts (`33,820` raw genes, **`18,077` active genes**, `42` samples, TMM-normalized):

- **3 hpa:** Head and foot wounds are statistically indistinguishable in this `n = 3` panel (raw Euclidean `ΔH vs ΔF = 0.355`; noise-clamped unbiased `0.000`; `p_perm = 1.00`).
- **8 → 12 hpa:** The head-vs-foot split opens (`0.516 → 0.622` unbiased; `p_perm = 0.50 → 0.20`) and collapses under `iCRT14` (`12H` shift `0.969`).
- **Gene classification (with explicit directionality & strict direct BH-FDR):**
  - **`1,076` `GENERIC_INJURY`** (`379` `OPEN_UP`, `697` `CLOSE_DOWN`): e.g. `c-Fos`, `Jun/AP-1`, `DUSP7/16`, `Kunitz_KCP4`, `Antistasin`, `KS1` (`g19812`).
  - **`80` `HEAD_SPECIFIC`** (`65` `OPEN_UP`, `14` `CLOSE_DOWN`, `1` `RETAIN_OTHER_CLOSE`) + **`25` `TRANSIENT_INJURY_THEN_HEAD`** (`21` `OPEN_UP`, `3` `CLOSE_DOWN`, `1` `RETAIN_OTHER_CLOSE`): incl. `Wnt3`, **`wnt7` (`g29750`)**, **`wnt9/10c` (`g33373`)**, **`brachyury1` (`g24952`)**, **`sp5` (`g33422`)**, **`tcf` (`g27364`)**, **`prdl-a` (`g15226`)**, `SOX2`, `VENT1`, `ZIC4`, `PITX1`.
  - **`29` `FOOT_SPECIFIC`** (`23` `OPEN_UP`, `6` `CLOSE_DOWN`, incl. `BMP7`-like `g32877`), `1,150` `OTHER_DYNAMIC`, `15,717` `STATIC`.
  - **Wnt-dependent genes:** **`151`** strict direct-verified (`q_direct_iCRT_H < 0.05`, `≥40%` reversal, `|direct| ≥ 0.5`; `79` also pre-shifted at `0iH`), vs. **`1,041`** double-difference BH-FDR (`wnt_dep_dd_fdr`). Note `brachyury1` (`d12 = -1.05, q = 0.0044`), `sp5` (`d12 = -0.78, q = 9.3e-5`), and `tcf` (`d12 = -0.89, q = 2.1e-7`) are all directly suppressed at `12 h` (`dd_fdr = True`, below the `40%` fractional threshold), whereas `Wnt3` (`+0.75`) and `g16698` (`+0.84`) rise under `iCRT14` (lost negative feedback per Cazet 2021).
- **13 curated GO pathways (bilaterian-transferred proxy terms):** `Wnt_canonical` (`HEAD_SPECIFIC`, `fdr_dd_12h = 0.033`, `fdr_dd_8h = 0.345`, direct `iCRT14` `FDR = 1.3e-5`) and `AP_patterning` (`TRANSIENT_INJURY_THEN_HEAD`, `fdr_dd_12h = 0.033`, `fdr_dd_8h = 0.345`, direct `iCRT14` `FDR = 4.5e-4`) separate from `7` `GENERIC_INJURY` pathways and `4` `QUIET_THROUGH_12H` pathways (`K_ion_transport` also meets strict direct `iCRT14` `FDR = 4.5e-4`).

### 3. Upstream Chromatin Triggers & Forensic ATAC Audit (`GSE152994` + JASPAR + Murad `evab221.pdf`)
Auditing Cazet ATAC-seq (**`71` replicates**, **`105,861` active peaks** of `115,968` raw, **`332` chromVAR motifs**):

- **4/4 forensic QC audits passed:** Raw ATAC `within r = 0.942`, `91.5%` nearest-neighbor same-condition (`65/71`), `0` `qsmooth` identical-vector locks; chromVAR `within r = 0.782`, `85.9%` nearest-neighbor same-condition (`61/71`), median motif `R²_between = 0.790`.
- **Peak classes & strict direct BH-FDR Wnt-dependence (`1,163` direct-verified vs. `2,916` `dd_fdr`; `0` `STATIC_PEAK` leaks):**
  - `4,609` `GENERIC_INJURY_PEAK` (`2,059` `OPEN_UP`, `2,550` `CLOSE_DOWN`; `4%` direct Wnt-dep)
  - `1,331` `HEAD_SPECIFIC_PEAK` (`1,041` `OPEN_UP`, `273` `CLOSE_DOWN`, `17` `RETAIN_OTHER_CLOSE`; **`35%` direct Wnt-dep**)
  - `207` `TRANSIENT_INJURY_THEN_HEAD_PEAK` (`146` `OPEN_UP`, `57` `CLOSE_DOWN`, `4` `RETAIN_OTHER_CLOSE`; `6%` direct Wnt-dep)
  - `544` `FOOT_SPECIFIC_PEAK` (`61` `OPEN_UP`, `483` `CLOSE_DOWN`; `5%` direct Wnt-dep), `6,652` `OTHER_DYNAMIC_PEAK`, `92,518` `STATIC_PEAK`.
- **Directional TF motif waves (`48` strict direct-verified Wnt-dep [`15` pre-shifted at `0iH`], vs. `107` `dd_fdr`):**
  - **0–3 h generic injury opening (`INJURY_TRIGGER_TF = 68`):** **`bZIP (CREB/AP-1)`** (`Atf1`, `JunD`, `Atf7`, `CRE`, `Atf2`), **`Egr1/2`**, and **`ETS`**.
  - **0–12 h chromatin closing (`CLOSING_INJURY_TF = 45`):** **`TEAD`/`TEAD2`** (Hippo/mechanical-tension reset), **`CRX`** (`K50`-homeobox/*Otx*-like), **`GATA`**, **`ZFX`**, **`RAR:RXR`**, **`Nkx3.1`**, and **`Rfx5`**.
  - **8–12 h head-opening (`HEAD_COMMITMENT_TF = 20`, `INJURY_TO_HEAD_TF = 26`):** Direct `iCRT14`-suppressed **`TCF/LEF (HMG)`** (`Tcf4`, `TCFL2`, `Tcf3`), **`Sox2 (HMG)`** (`g12567`), **`Zic (Zf)`** (`0i−0 = +0.18, 12i−12 = -2.87`, minimal pre-shift), and **`Phox2a (Homeobox)`** proxy (`TAAT` homeoboxes). `Lhx1` is excluded from `wnt_dependent` (`0i−0 = +5.14, 12i−12 = +0.15`), and **`Smad2/3/4`** are classified as **`HEAD_RETAINED_FOOT_CLOSE_TF` (`14` motifs)**. Corroborated against Murad `evab221.pdf` on **`Sox2`**, **`Zic`**, and **`Pax5`**.
  - **Foot-opening (`FOOT_SPECIFIC_TF = 21`):** **`Tcf12 (bHLH)`**, **`Sox6 (HMG)`**, **`Mef2c/Mef2d (MADS)`**, and **`T1ISRE (IRF)`**, separated from **`49` `FOOT_RETAINED_HEAD_CLOSE_TF` motifs** (incl. `BMAL1`, `CLOCK`, `CTCF`).

### 4. Published Data-Integrity Audit (`GSE127279`)
- Flagged **`160` genes** with linear `ComBat` leakage from `body_map`/`Reg` into `Bud` (`54` condition A, `156` condition B).
- Identified a published cross-condition `qsmooth` replicate swap (**`Bud_RNA_Stage6_rep1 ↔ Bud_RNA_Stage7_rep2`** and **`Bud_RNA_Stage6_rep2 ↔ Bud_RNA_Stage7_rep1`**; `18/20` within-condition identical pairs on the raw `17,438`-gene matrix). In every swap/drop sensitivity mode, the apparent `Bud S7→S8` jump collapses (`3.06 → 1.01–1.38`).
- Documented significant `Reg` zero-count sequencing-depth drift (`rho = -0.666`, `p = 0.0093`) vs. none in `Bud` (`rho = 0.059`, `p = 0.829`).

---

## Methodological & Biological Caveats

- **Ontology & Annotation Gap:** Live UniProt/QuickGO/OLS queries confirm *Hydra vulgaris* (`taxid 6087`) has only **`23 / 114,865` (`0.02%`) experimental GO annotations** and **`57` reviewed Swiss-Prot entries** (vs. `16.6–30.9%` in zebrafish, fly, worm, mouse, and human). `UBERON` + `CL` lack `hypostome` and `mesoglea` and falsely map `basal disc`/`budding`/`interstitial stem cell` to vertebrate terms; GO terms (`AP_patterning`, `somatodendritic compartment`, `Innate_immune`) must be read as **bilaterian-transferred proxies**. *Gene names above prioritize Cazet et al. (2021) curated* Hydra 2.0 *IDs (`wnt7`, `wnt9/10c`, `sp5`, `prdl-a`, `tcf`, `brachyury1`) over Blast2GO best-hits.*
- **Cazet `iCRT14` 2-h Pre-Incubation & Missing DMSO Sequencing Control:** `5 µM iCRT14` in `0.05% DMSO` was added **`2 h` before amputation**, and all sequencing libraries compared `iCRT14 + DMSO` vs. *untreated* (`–iCRT14`) polyps (`0iH − 0H` shifts `30.8%` of RNA genes & `88/332` chromVAR motifs `|Δ| ≥ 2.0`). Primary `wnt_dependent` calls therefore require **direct `(t_iH − t_H)` BH-FDR `< 0.05`** (while `dd_fdr` and `pre_shift_0iH_minus_0H` are preserved alongside).
- **Residual Tissue-Anatomy Confound & Bulk 3-Lineage Mixing (`GSE127279`):** Even after masking the `160` leaked genes, leak-free `Foot`-specific genes (`n = 54`) sit **~4× higher (`+2.0 log2`) in `Bud` (`3.10–3.71`) than `Reg` (`1.56–2.37`)**, while `Hypostome` genes (`n = 112`) start **`−2.1 log2` lower in `Bud S1` (`1.56`) than `Reg 0 h` (`3.66`)**. Bulk samples mix ectodermal, endodermal, and `i-cell` lineages; **mid-gastric bisection** (MAPK/RSK/CREB → apoptosis → `Wnt3` → proliferation) also differs from pure epithelial morphallaxis (decapitation).
- **`K = 7` Clustering Stability & Depth Collinearity:** Disjoint split-half (`rep1` vs. `rep2`) Ward stability is **`ARI = 0.298`** (`M4` Jaccard `0.145–0.227`, `M6` `0.839–0.843`), and `M4–M7` correlate strongly with `Reg` zero counts (`M4 ρ = −1.000`, `M5 −0.964`, `M6 +0.929`, `M7 −0.821`). `M4` alone validates strongly as oral-enriched in Cazet `≤12 h` (`9.6%` head vs. `0.4–2.9%` elsewhere), while `M5`/`M6`/`M7` are `79.6–84.1%` static at `≤12 h`.
- **Scaffold-Level ATAC Null:** `atac_scaffold_vs_coexpr_modules.csv` sits flat at genome-wide active-peak background (`4.35%` injury / `1.45%` head / `0.51%` foot) and is explicitly labeled `UNINFORMATIVE_SCAFFOLD_BACKGROUND_NULL` until nearest-TSS GFF3 mapping is added.

### Public-Data Gaps
1. **No public `ATAC-seq`/`ChIP-seq` across budding stages `S1–S10`:** Neither Murad nor Cazet profiled chromatin accessibility across budding stages (only regeneration timepoints and static adult tissues exist), making `Bud S1–S10` ATAC-seq the primary experimental gap for resolving budding initiation.
2. **Minute-0 physical triggers (`0–15 min`):** Instantaneous `Ca²⁺` waves, `ROS` bursts, and `pERK`/`pCREB` phosphorylation precede chromatin opening and RNA transcription; they require live imaging or phospho-proteomics/inhibitors (Wenger et al. 2014 `PMID 25086685`; Chera et al. 2009 `PMID 19686688`).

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
├── .licenses/                                    # Database license & citation notices
├── scripts/
│   ├── gsva_dynamics.py                          # Stage 1: GSVA v3, leakage/depth/swap audits
│   ├── gsva_simulation.py                        # Stage 2: Interactive & GIF dual-clock simulations
│   ├── cazet_injury_vs_head.py                   # Stage 3: Cazet RNA head-vs-foot + direct iCRT14 BH-FDR
│   ├── coexpr_modules_dynamics.py                # Stage 4: K=7 co-expression, contaminant & split-half audits
│   └── cazet_atac_triggers.py                    # Stage 5: Cazet ATAC audit, directional TF waves & direct iCRT14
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

Database usage notices are recorded in [`.licenses/`](.licenses/) (NCBI Taxonomy, UniProt, QuickGO, EMBL-EBI OLS4, InterPro, JASPAR, and NCBI PubMed).

---

## Project Task Checklist

### Phase 0 — Data Discovery, Audit & Research Framing
- [x] Run initial labelling scripts ([archive/scripts/data_labelling.py](archive/scripts/data_labelling.py)) and diagnose blank entries across ATAC/ChIP/RNA CSVs
- [x] Audit root causes of empty raw GEO/SRA metadata columns in `Data/RNA-seq/GSE127279_combined.csv`
- [x] Review Murad et al. (2021) ([evab221.pdf](evab221.pdf)) and external literature (Cazet et al. 2021, Petersen et al. 2015, Wenger et al. 2019 bioRxiv preprint `10.1101/587147`, Siebert et al. 2019)
- [x] Narrow scope to RNA-seq (`GSE127279`) — separating healing (`Reg 0–48 h`) vs. normal asexual budding (`Bud S1–S10`) as a dynamics problem
- [x] Complete initial 3-critic Swarm audit (`bio-critic`, `math-critic`, `data-critic`) uncovering the `R2/R1` `body_map` batch split, regeneration depth drift, and experimental confounders

### Phase 1 — Data & Ontology Ingestion
- [x] Download and align `Data/RNA-seq/GSE127279_Hydra_TPM.txt.gz` (`17,438` genes × `40` samples; `40/40` metadata match after normalizing `_RNA_` → `_`)
- [x] Download and verify archived NHGRI Hydra 2.0 `Data/RNA-seq/hydra2_blast2go_results.tsv` (`59.6%` gene coverage after stripping `.tN` suffixes)
- [x] Download and pin official `Data/RNA-seq/go-basic.obo` (`releases/2026-07-26`, `32.23 MB`, MD5 `26de643e50af9a1588f9a31062348cc4`)
- [x] Verify no public un-`ComBat`-ed raw count or TPM matrix exists on GEO, GitHub, or Wayback archives

### Phase 2 — Exploratory GSVA Dynamics & Simulations (Option 2 — Plan v3)
- [x] Build and run prototype [archive/scripts/pathway_dynamics.py](archive/scripts/pathway_dynamics.py) — uncovered linear `ComBat` flat leakage from `body_map`/`Reg` into `Bud`
- [x] Audit individual *Hydra* genes inside candidate GO terms (dropped 5 noisy terms; identified leaf-only GO tags and non-metazoan transfers)
- [x] Complete 3-round 4-specialist Swarm screening reaching unanimous `APPROVED` on Plan v3
- [x] Implement and run [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) — `17,064` active genes, `13` clean DAG-propagated metazoan GO pathways, `160` leakage-flagged genes, Ledoit–Wolf shrinkage, `17` CSVs + [run_metadata.json](Data/RNA-seq/gsva_v3/run_metadata.json) with zero NaNs
- [x] Build [scripts/gsva_simulation.py](scripts/gsva_simulation.py) and render [sim1_dual_clock_gsva_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim1_dual_clock_gsva_simulation.gif), [sim2_pathway_wave_simulation.gif](Data/RNA-seq/gsva_v3/figures/sim2_pathway_wave_simulation.gif), and [fig_qc_and_sensitivity.png](Data/RNA-seq/gsva_v3/figures/fig_qc_and_sensitivity.png)
- [x] Complete independent Swarm post-run verification (`math-critic`, `bio-critic`) — identified the published `Bud S6_rep1 ↔ S7_rep2` cross-swap in `GSE127279_Hydra_TPM.txt.gz`
- [x] Update [scripts/gsva_simulation.py](scripts/gsva_simulation.py) so `--show` opens paused at Frame 0 with `Play`/`Pause`, `Reset`, `Frame` slider, keyboard stepping, and `--sim` / `--export` flags

### Phase 3 — Immediate Option 2 Refinements & Follow-Ups
- [x] Remove `UBE2O_MOUSE` (`Sc4wPfr_2936.g13549`) from `Endopeptidase_inhib` (`n = 16 → 15`, `n_manual_excluded = 18`); sharpened `Reg 6→12 h` (`4.84 → 4.94`) & `24→48 h` (`2.85 → 3.23`), nudged `Bud S1→S3` to `2.02` (reliable, skips missing `S2`), and re-exported simulations ([sim1_final_frame.png](Data/RNA-seq/gsva_v3/figures/sim1_final_frame.png), [fig_qc_and_sensitivity.png](Data/RNA-seq/gsva_v3/figures/fig_qc_and_sensitivity.png))
- [x] Run an explicitly labeled `Bud S6/S7` swap & drop sensitivity check (`sens_swap_bud_comparison.csv`, `sens_swap_cross_arm_distance.csv`, `sens_swap_dynamics_bud.csv`, `sens_swap_unannot_trg_track.csv`) — proved `Bud S7→S8` collapses (`3.06 → 1.01–1.38`) in every swap/drop mode while `Reg 6 h` (`0.420`) becomes the sole broad-pathway split outside noise under `swap_bio_S6r1_S7r2`
- [x] Inspect leading-edge genes in the top-separating pathways and `Unnamed_TRG_PC1` (`leading_edge_pathways.csv`, `leading_edge_trg_pc1.csv`, `top_discriminators_summary.csv`) — top 20 `+PC1` TRGs are 17/20 head/tentacle-specific (`12 Tentacles + 5 Hypostome`, `3 Foot`), while 12/20 `-PC1` TRGs are `BuddingZone`-specific
- [x] Fix the `qsmooth` identical-pair diagnostic in [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) to check the raw `17,438`-gene matrix — confirmed `18/20` identical within-condition pairs + the 2 exact `S6↔S7` cross-condition locks in [run_metadata.json](Data/RNA-seq/gsva_v3/run_metadata.json)

### Phase 4 — Raw Data Confirmation (Option 1 — if needed for final claims)
- [ ] Inspect raw `SRP187047` FASTQ headers to recover true flowcell/lane batch IDs and verify `Bud S6`/`S7` sample identity
- [ ] Stream-quantify the 40 paired-end FASTQs with Salmon/kallisto against archived `hydra2.0_genemodels.nt.gz` (no `ComBat`, no `qsmooth`)
- [ ] Re-run [scripts/gsva_dynamics.py](scripts/gsva_dynamics.py) and [scripts/gsva_simulation.py](scripts/gsva_simulation.py) on clean raw counts / TMM-logCPM or VST

### Phase 5 — External Validation, Multi-Assay Extension & Post-Hoc Audit Corrections
- [x] Replace coarse GO-pathway view with unsupervised `K = 7` signed co-expression modules across all `3,103` dynamic leak-free genes (`48%` unannotated) ([scripts/coexpr_modules_dynamics.py](scripts/coexpr_modules_dynamics.py), [fig_coexpr_converge_vs_diverge.png](Data/RNA-seq/coexpr_modules/figures/fig_coexpr_converge_vs_diverge.png), [coexpr_metadata.json](Data/RNA-seq/coexpr_modules/coexpr_metadata.json); CSVs `coexpr_module_summary.csv`, `coexpr_cross_arm_distance.csv`)
- [x] Cross-validate regeneration-specific pathways and genes against Cazet et al. (2021) `GSE152994` head-vs-foot injury + `iCRT14` data ([scripts/cazet_injury_vs_head.py](scripts/cazet_injury_vs_head.py), [fig_injury_vs_head_cazet2021.png](Data/RNA-seq/cazet_validation/figures/fig_injury_vs_head_cazet2021.png), [cazet_metadata.json](Data/RNA-seq/cazet_validation/cazet_metadata.json); CSVs `cazet_pathway_divergence.csv`, `cazet_gene_classification.csv`, `cazet_markers_crossval.csv`)
- [x] Audit Murad `GSE127277`/`GSE127278` GEO holdings (bigWig-only, zero budding stages) and run 4 forensic audits on Cazet `GSE152994` ATAC-seq (`71` reps, `105,861` active peaks, `332` chromVAR motifs) + JASPAR/`evab221.pdf` verification ([scripts/cazet_atac_triggers.py](scripts/cazet_atac_triggers.py), [fig_atac_triggers_and_audit.png](Data/ATAC-seq/cazet_triggers/figures/fig_atac_triggers_and_audit.png), [atac_metadata.json](Data/ATAC-seq/cazet_triggers/atac_metadata.json); CSVs `tf_motif_triggers.csv`, `atac_multivariate_split.csv`)
- [x] Complete comparative *Hydra vulgaris* ontology/proteome profile (UniProt, QuickGO, EMBL-EBI OLS4, InterPro) & apply all P0–P2 Swarm post-hoc audit corrections (direct `iCRT14` BH-FDR, `0iH` pre-shift flags, `_OPEN`/`_CLOSE`/`_RETAIN` splits, `Tcf3(HMG)` ortholog guard, `M1–M7` contaminant-filtered hubs & split-half stability, scaffold null label, verified Cazet gene names, and `README.md` caveats)
- [ ] Build a `Hydra 2.0` ↔ `aepLRv2` ortholog map to cross-check organizer markers against Siebert et al. (2019) `GSE121617` single-cell data
- [ ] *(Optional)* Annotate top unannotated early-injury TRGs (`DIAMOND`/InterPro) and replace scaffold-level ATAC overlap with nearest-TSS (`±2–5 kb`) GFF3 peak-to-gene linkage
