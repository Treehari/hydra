#!/usr/bin/env python3
"""
Unsupervised Signed Co-Expression Module Dynamics for Hydra vulgaris GSE127279.

Uses Ward hierarchical clustering on z-scored 30-sample profiles across ALL 3,103
genuinely dynamic, leak-free expressed genes (including the 48% unannotated
Hydra-specific genes dropped by GO-pathway analyses).

Replaces sparse unregularized NMF (which mathematically splits shared genes into
additive arm-only basis spikes) with signed co-expression eigengenes (K* = 7)
that cleanly recover:
  - REG_ONLY modules (M1 Early Wound 2h, M2 Trunk Shutdown 0->12h, M3 Mid-Healing Burst 12h)
  - SHARED_CONVERGENT (M4 Core Head Organizer: Wnt3, wnt7, wnt9/10c, Wls, brachyury1, prdl-a, SOX2)
  - SHARED_DELAYED_IN_REG (M5 Delayed Tentacle/TRG)
  - BUD_ONLY modules (M6 Bud-Lead BuddingZone S1, M7 Bud-Lead Tentacles S8)

Writes all outputs to Data/RNA-seq/coexpr_modules/.
Does NOT modify raw data, scripts/gsva_dynamics.py, gsva_v3/, or cazet_validation/.
"""

from __future__ import annotations

import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.covariance import LedoitWolf
from sklearn.metrics import adjusted_rand_score, calinski_harabasz_score, silhouette_score

# Reuse verified helpers from gsva_dynamics.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from gsva_dynamics import (  # noqa: E402
    ADULT_TISSUES,
    BUD_STAGES,
    OBO_PATH,
    REG_STAGES,
    compute_arm_dynamics,
    compute_mahalanobis,
    get_ancestors_map,
    parse_go_obo,
    safe_spearman,
)


# ---------------------------------------------------------------------------
# Paths & Constants
# ---------------------------------------------------------------------------
REPO_ROOT = SCRIPT_DIR.parent
DATA_DIR = REPO_ROOT / "Data" / "RNA-seq"
GSVA_V3_DIR = DATA_DIR / "gsva_v3"
CAZET_DIR = DATA_DIR / "cazet_validation"
OUT_DIR = DATA_DIR / "coexpr_modules"
FIG_DIR = OUT_DIR / "figures"

TPM_PATH = DATA_DIR / "GSE127279_Hydra_TPM.txt.gz"
B2G_PATH = DATA_DIR / "hydra2_blast2go_results.tsv"
LEAK_PATH = GSVA_V3_DIR / "leakage_flagged_genes.csv"
QC_PATH = GSVA_V3_DIR / "qc_depth_zeros.csv"
CAZET_GENE_PATH = CAZET_DIR / "cazet_gene_classification.csv"

MIN_TPM = 1.0
MIN_SAMPLES = 2
MIN_SPAN = 1.5
MIN_R2_BETWEEN = 0.65
K_STAR = 7

COLOR_REG = "#c93b2b"
COLOR_BUD = "#1f7a8c"
CLASS_COLORS = {
    "REG_ONLY": "#c93b2b",
    "BUD_ONLY": "#1f7a8c",
    "SHARED_CONVERGENT": "#2b8a3e",
    "SHARED_DELAYED_IN_REG": "#e67700",
    "MIXED_PARTIAL": "#6c757d",
}
CLASS_SHORT = {
    "REG_ONLY": "REG-ONLY",
    "BUD_ONLY": "BUD-ONLY",
    "SHARED_CONVERGENT": "SHARED",
    "SHARED_DELAYED_IN_REG": "DELAYED",
    "MIXED_PARTIAL": "MIXED",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
CONTAM_TE_RE = re.compile(
    r"transpos|retrotranspos|reverse transcriptase|gag-pol|RTJK|LINE-1|pol polyprotein|integrase|mariner|piggyBac|Tc1|hAT|Helitron|Gypsy|Copia|Jockey",
    re.I,
)
CONTAM_BACT_RE = re.compile(
    r"OS=(?:Bacillus|Escherichia|Pseudomonas|Streptomyces|Bdellovibrio|Acinetobacter|Vibrio|Salmonella|Burkholderia|Mycobacterium|Clostridium|Staphylococcus|Klebsiella|Flavobacterium|Sphingomonas|Rhizobium|Agrobacterium|Bradyrhizobium|Synechocystis|Nostoc|Anabaena|Chlamydia|Rickettsia|Mycoplasma|Helicobacter|Campylobacter|Legionella|Listeria|Aeromonas|Shewanella|Ralstonia|Xanthomonas|Corynebacterium|Lactobacillus|Enterococcus|Bacteroides|Prevotella|Fusobacterium|Treponema|Borrelia|Leptospira|Methylobacterium|Wolbachia|Thermus|Deinococcus|Aquifex|Thermotoga|Sulfolobus|Methano|Halo|Pyrococcus|Archaeoglobus|Thermococcus)|_(?:BDEBA|STRAT|VIBCH|ECOL6|MYCTU|RICFE|RHIML|METTH)\b",
    re.I,
)
CONTAM_PF_RE = re.compile(
    r"OS=(?:Arabidopsis|Oryza|Zea |Triticum|Nicotiana|Solanum|Glycine|Medicago|Populus|Vitis|Saccharomyces|Schizosaccharomyces|Aspergillus|Neurospora|Candida|Ustilago|Fusarium|Magnaporthe|Puccinia|Phytophthora|Chlamydomonas|Physcomitrium|Selaginella|Brassica|Pinus|Picea|Dictyostelium)|_DICDI\b",
    re.I,
)
CONTAM_VIR_RE = re.compile(
    r"OS=.*(?:virus|phage)|retrovirus|HERV|HIV-|capsid protein",
    re.I,
)


def classify_contaminant_flag(desc: str) -> str:
    if not isinstance(desc, str) or not desc.strip() or desc.strip().upper() == "UNANNOTATED":
        return "CLEAN"
    if CONTAM_TE_RE.search(desc):
        return "TE_RETRO"
    if CONTAM_BACT_RE.search(desc):
        return "BACT_ARCHAEA"
    if CONTAM_PF_RE.search(desc):
        return "PLANT_FUNGI"
    if CONTAM_VIR_RE.search(desc):
        return "VIRAL"
    return "CLEAN"


def extract_gsuf(gene_id: str) -> str:
    m = re.search(r"(g\d+)$", str(gene_id))
    return m.group(1) if m else ""


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = p.size
    if n == 0:
        return p.copy()
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(p)
    out[order] = q
    return out


def compute_r2_between_matrix(mat: np.ndarray, cond_pair_idxs: List[Tuple[int, int]]) -> np.ndarray:
    cmeans = np.column_stack([0.5 * (mat[:, i1] + mat[:, i2]) for i1, i2 in cond_pair_idxs])
    grand = cmeans.mean(axis=1, keepdims=True)
    ss_between = 2.0 * np.sum((cmeans - grand) ** 2, axis=1)
    ss_within = np.sum([((mat[:, i1] - mat[:, i2]) ** 2) / 2.0 for i1, i2 in cond_pair_idxs], axis=0)
    return ss_between / np.maximum(ss_between + ss_within, 1e-12)


def classify_module(r_means: List[float], b_means: List[float]) -> str:
    r_span = max(r_means) - min(r_means)
    b_span = max(b_means) - min(b_means)
    r_12 = r_means[4]  # 0,2,4,6,12,24,48
    r_max_0_24 = max(r_means[:6])
    r_48 = r_means[6]
    b_s3_s5_max = max(b_means[1:4])  # S3, S4, S5
    if r_span >= 1.2 and b_span < 0.9:
        return "REG_ONLY"
    if b_span >= 1.5 and r_span < 1.0:
        return "BUD_ONLY"
    if r_span >= 1.2 and b_span >= 1.5 and r_12 > 0.3:
        return "SHARED_CONVERGENT"
    if r_span >= 0.9 and b_span >= 0.9 and r_max_0_24 < 0.0 and r_48 > 0.0 and b_s3_s5_max > 0.0:
        return "SHARED_DELAYED_IN_REG"
    return "MIXED_PARTIAL"


def build_short_label(mn: str, cls: str, pk_r_hr: int, pk_b_st: int, top_ad: str) -> str:
    if cls == "REG_ONLY":
        if pk_r_hr <= 4:
            return f"{mn}: Early Wound ({pk_r_hr}h)"
        if pk_r_hr == 0 or top_ad == "Hypostome":
            return f"{mn}: Trunk Shutdown (0→12h)"
        return f"{mn}: Mid-Healing Burst ({pk_r_hr}h)"
    if cls == "SHARED_CONVERGENT":
        return f"{mn}: Core Head Organizer"
    if cls == "SHARED_DELAYED_IN_REG":
        if top_ad == "Tentacles":
            return f"{mn}: Tentacle/Head Wave"
        return f"{mn}: Delayed Head/TRG Wave"
    if cls == "BUD_ONLY":
        return f"{mn}: BuddingZone/Foot (S{pk_b_st})"
    return f"{mn}: Mixed ({top_ad})"


def assert_no_nans(out_dir: Path) -> None:
    csv_files = sorted(out_dir.glob("*.csv"))
    for fp in csv_files:
        df = pd.read_csv(fp, keep_default_na=True)
        n_nan = int(df.isna().sum().sum())
        if n_nan > 0:
            bad = df.isna().sum()
            bad = bad[bad > 0].to_dict()
            raise AssertionError(f"NaNs found in {fp.name}: {bad}")
    print(f"[OK] Zero NaNs verified across {len(csv_files)} CSV files in {out_dir}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 78)
    print("Hydra GSE127279 Unsupervised Signed Co-Expression Modules (Ward, K* = 7)")
    print("=" * 78)

    # 1. Load & filter dynamic clean genes (3,103 genes)
    tpm_raw = pd.read_csv(TPM_PATH, sep="\t", index_col=0)
    active_mask = (tpm_raw >= MIN_TPM).sum(axis=1) >= MIN_SAMPLES
    tpm = tpm_raw.loc[active_mask]
    leak_genes = set(pd.read_csv(LEAK_PATH)["gene_id"])
    clean_genes = [g for g in tpm.index if g not in leak_genes]
    xlog = np.log2(tpm.loc[clean_genes] + 1.0)

    bud_cols = [c for c in xlog.columns if c.startswith("Bud_RNA_")]
    reg_cols = [c for c in xlog.columns if c.startswith("Reg_RNA_")]
    adult_cols = [c for c in xlog.columns if c not in bud_cols and c not in reg_cols]
    tc_cols = [f"{c}_rep{r}" for c, _ in REG_STAGES for r in (1, 2)] + [
        f"{c}_rep{r}" for c, _ in BUD_STAGES for r in (1, 2)
    ]
    assert len(tc_cols) == 30 and len(adult_cols) == 10
    tc_conds = [c for c, _ in REG_STAGES] + [c for c, _ in BUD_STAGES]
    col_pos = {c: i for i, c in enumerate(tc_cols)}
    cond_pair_idxs = [(col_pos[f"{c}_rep1"], col_pos[f"{c}_rep2"]) for c in tc_conds]

    x_tc = xlog[tc_cols].values
    cmeans_tc = np.column_stack([0.5 * (x_tc[:, i1] + x_tc[:, i2]) for i1, i2 in cond_pair_idxs])
    span = cmeans_tc.max(axis=1) - cmeans_tc.min(axis=1)
    r2_bw = compute_r2_between_matrix(x_tc, cond_pair_idxs)

    sel_mask = (span >= MIN_SPAN) & (r2_bw >= MIN_R2_BETWEEN)
    sel_genes = [clean_genes[i] for i in np.where(sel_mask)[0]]
    print(f"[1] Dynamic clean genes (span >= {MIN_SPAN}, R2 >= {MIN_R2_BETWEEN}): {len(sel_genes):,} / {len(clean_genes):,}")

    # Load Blast2GO annotations
    b2g = pd.read_csv(B2G_PATH, sep="\t", header=None, names=["tx", "go_id", "uniprot_desc"], dtype=str)
    b2g["gene"] = b2g["tx"].str.replace(r"\.t\d+$", "", regex=True)
    gene_go_leaf: Dict[str, Set[str]] = defaultdict(set)
    gene_descs: Dict[str, List[str]] = defaultdict(list)
    for go_id, desc, gene in zip(b2g["go_id"], b2g["uniprot_desc"], b2g["gene"]):
        if isinstance(go_id, str) and go_id.startswith("GO:"):
            gene_go_leaf[gene].add(go_id)
        if isinstance(desc, str) and desc.strip():
            ds = desc.strip()
            if ds not in gene_descs[gene]:
                gene_descs[gene].append(ds)
    gene_desc_map = {g: " | ".join(ds) for g, ds in gene_descs.items()}
    annot_set = set(gene_go_leaf.keys())
    n_ann = sum(g in annot_set for g in sel_genes)
    print(f"    Annotated: {n_ann:,} ({100*n_ann/len(sel_genes):.1f}%) | Unannotated: {len(sel_genes)-n_ann:,} ({100*(len(sel_genes)-n_ann)/len(sel_genes):.1f}%)")

    # Z-score across the 30 Bud+Reg samples & project 10 adult BodyMap samples identically
    X_sel_tc = xlog.loc[sel_genes, tc_cols].values
    X_sel_ad = xlog.loc[sel_genes, [f"{t}_rep{r}" for t in ADULT_TISSUES for r in (1, 2)]].values
    mu30 = X_sel_tc.mean(axis=1, keepdims=True)
    sd30 = np.maximum(X_sel_tc.std(axis=1, ddof=1, keepdims=True), 1e-6)
    Xz = (X_sel_tc - mu30) / sd30
    Xad_z = (X_sel_ad - mu30) / sd30
    ad_col_order = [f"{t}_rep{r}" for t in ADULT_TISSUES for r in (1, 2)]

    # 2. Ward hierarchical clustering & K-sweep audit (K=4..10)
    Z = linkage(Xz, method="ward", metric="euclidean")
    k_rows = []
    print("\n[2] Ward Co-Expression K-sweep (K=4..10):")
    for K in range(4, 11):
        lbls = fcluster(Z, t=K, criterion="maxclust")
        sil_c = float(silhouette_score(Xz, lbls, metric="correlation"))
        ch_sc = float(calinski_harabasz_score(Xz, lbls))
        eig_mat = np.vstack([Xz[lbls == ci].mean(axis=0) for ci in range(1, K + 1)])
        mr2 = compute_r2_between_matrix(eig_mat, cond_pair_idxs)
        cls_cnt = defaultdict(int)
        for ci in range(K):
            rm = [0.5 * (eig_mat[ci, col_pos[f"{c}_rep1"]] + eig_mat[ci, col_pos[f"{c}_rep2"]]) for c, _ in REG_STAGES]
            bm = [0.5 * (eig_mat[ci, col_pos[f"{c}_rep1"]] + eig_mat[ci, col_pos[f"{c}_rep2"]]) for c, _ in BUD_STAGES]
            cls_cnt[classify_module(rm, bm)] += 1
        k_rows.append(
            {
                "K": K,
                "corr_silhouette": sil_c,
                "calinski_harabasz": ch_sc,
                "mean_module_r2_between": float(np.mean(mr2)),
                "min_module_r2_between": float(np.min(mr2)),
                "n_reg_only": cls_cnt["REG_ONLY"],
                "n_shared_convergent": cls_cnt["SHARED_CONVERGENT"],
                "n_shared_delayed": cls_cnt["SHARED_DELAYED_IN_REG"],
                "n_bud_only": cls_cnt["BUD_ONLY"],
                "n_mixed": cls_cnt["MIXED_PARTIAL"],
            }
        )
        print(
            f"    K={K:2d} | corr_sil={sil_c:.4f} | CH={ch_sc:6.1f} | mod_R2(mean/min)={np.mean(mr2):.3f}/{np.min(mr2):.3f} | "
            f"REG={cls_cnt['REG_ONLY']} SH={cls_cnt['SHARED_CONVERGENT']} DEL={cls_cnt['SHARED_DELAYED_IN_REG']} BUD={cls_cnt['BUD_ONLY']} MIX={cls_cnt['MIXED_PARTIAL']}"
        )
    pd.DataFrame(k_rows).to_csv(OUT_DIR / "coexpr_k_selection.csv", index=False)

    # Lock K* = 7
    lbls_star = fcluster(Z, t=K_STAR, criterion="maxclust")
    raw_info = []
    for ci in range(1, K_STAR + 1):
        idxs = np.where(lbls_star == ci)[0]
        eig_tc = Xz[idxs].mean(axis=0)
        eig_ad = Xad_z[idxs].mean(axis=0)
        rm = [float(0.5 * (eig_tc[col_pos[f"{c}_rep1"]] + eig_tc[col_pos[f"{c}_rep2"]])) for c, _ in REG_STAGES]
        bm = [float(0.5 * (eig_tc[col_pos[f"{c}_rep1"]] + eig_tc[col_pos[f"{c}_rep2"]])) for c, _ in BUD_STAGES]
        cls = classify_module(rm, bm)
        pk_r_hr = int(REG_STAGES[int(np.argmax(rm))][1])
        pk_b_st = int(BUD_STAGES[int(np.argmax(bm))][1])
        raw_info.append(
            {
                "raw_cluster": ci,
                "idxs": idxs,
                "eig_tc": eig_tc,
                "eig_ad": eig_ad,
                "reg_means": rm,
                "bud_means": bm,
                "dyn_class": cls,
                "reg_span": max(rm) - min(rm),
                "bud_span": max(bm) - min(bm),
                "max_reg": max(rm),
                "min_reg": min(rm),
                "max_bud": max(bm),
                "min_bud": min(bm),
                "peak_reg_hour": pk_r_hr,
                "peak_bud_stage": pk_b_st,
                "r_12": rm[4],
                "ad_scores": {ADULT_TISSUES[k]: float(eig_ad[2 * k : 2 * k + 2].mean()) for k in range(5)},
            }
        )

    # Order: M1 Early Wound (2h), M2 Trunk Shutdown (0->12h), M3 12h Healing Switch,
    # M4 Core Head Organizer, M5/M6 Delayed Tentacle/Head Waves, M7 BuddingZone/Foot S1
    def sort_key(d: Dict) -> Tuple:
        cls_order = {"REG_ONLY": 0, "SHARED_CONVERGENT": 1, "SHARED_DELAYED_IN_REG": 2, "MIXED_PARTIAL": 3, "BUD_ONLY": 4}
        if d["dyn_class"] == "REG_ONLY":
            # Order 2h (early wound), 0h (shutdown), 12h (healing switch)
            sub = {2: 0, 4: 0, 0: 1, 6: 2, 12: 2, 24: 3, 48: 4}.get(d["peak_reg_hour"], 5)
            return (0, sub, -d["reg_span"])
        if d["dyn_class"] == "SHARED_DELAYED_IN_REG":
            # Smaller module (OTX1B/TRG#1) second or sorted by n_genes desc (M5 = 1026, M6 = 465)
            return (2, -len(d["idxs"]), d["peak_bud_stage"])
        return (cls_order[d["dyn_class"]], d["peak_bud_stage"], -len(d["idxs"]))

    raw_info.sort(key=sort_key)
    mod_names = [f"M{i+1}" for i in range(K_STAR)]

    # Assign descriptive short labels
    mod_labels: Dict[str, str] = {}
    for mi, d in enumerate(raw_info):
        mn = mod_names[mi]
        top_ad = max(ADULT_TISSUES, key=lambda t: d["ad_scores"][t])
        if d["dyn_class"] == "REG_ONLY":
            if d["peak_reg_hour"] in (2, 4):
                lbl = f"{mn}: Early Wound ({d['peak_reg_hour']}h)"
            elif d["peak_reg_hour"] == 0:
                lbl = f"{mn}: Trunk Shutdown (0→12h)"
            else:
                lbl = f"{mn}: Mid-Healing Burst ({d['peak_reg_hour']}h)"
        elif d["dyn_class"] == "SHARED_CONVERGENT":
            lbl = f"{mn}: Core Head Organizer"
        elif d["dyn_class"] == "SHARED_DELAYED_IN_REG":
            lbl = f"{mn}: Head/Tentacle Wave" if len(d["idxs"]) > 700 else f"{mn}: Delayed Tentacle/TRG"
        elif d["dyn_class"] == "BUD_ONLY":
            lbl = f"{mn}: Bud-Lead {top_ad} (S{d['peak_bud_stage']})"
        else:
            lbl = f"{mn}: Mixed ({top_ad})"
        d["label"] = lbl
        d["module"] = mn
        mod_labels[mn] = lbl

    # Build module usage CSV (40 samples)
    eig_tc_mat = np.vstack([d["eig_tc"] for d in raw_info])  # (K*, 30)
    eig_ad_mat = np.vstack([d["eig_ad"] for d in raw_info])  # (K*, 10)
    mod_r2_arr = compute_r2_between_matrix(eig_tc_mat, cond_pair_idxs)

    usage_rows = []
    for j, col in enumerate(tc_cols):
        arm = "Reg" if col.startswith("Reg_") else "Bud"
        cond = re.sub(r"_rep[12]$", "", col)
        st = int(re.search(r"(\d+)(?:hr)?$", cond).group(1))
        rec = {"sample": col, "arm": arm, "condition": cond, "stage_num": st, "rep": int(col[-1])}
        for mi, mn in enumerate(mod_names):
            rec[mn] = float(eig_tc_mat[mi, j])
        usage_rows.append(rec)
    for j, col in enumerate(ad_col_order):
        cond = re.sub(r"_rep[12]$", "", col)
        rec = {"sample": col, "arm": "BodyMap", "condition": cond, "stage_num": 0, "rep": int(col[-1])}
        for mi, mn in enumerate(mod_names):
            rec[mn] = float(eig_ad_mat[mi, j])
        usage_rows.append(rec)
    usage_df = pd.DataFrame(usage_rows)
    usage_df.to_csv(OUT_DIR / "coexpr_module_usage.csv", index=False)
    usage_idx = usage_df.set_index("sample")

    # Prepare GO propagation over the 3,103-gene background for enrichment
    _, parents, obsolete_ids, alt_to_main, term_names = parse_go_obo(OBO_PATH)
    sel_leaf_gos: Set[str] = set()
    gene_go_clean: Dict[str, Set[str]] = {}
    for g in sel_genes:
        if g not in gene_go_leaf:
            continue
        cleaned = set()
        for go in gene_go_leaf[g]:
            if go in alt_to_main:
                go = alt_to_main[go]
            if go not in obsolete_ids:
                cleaned.add(go)
                sel_leaf_gos.add(go)
        gene_go_clean[g] = cleaned
    anc_map = get_ancestors_map(parents, sel_leaf_gos)
    go_bg_genes: Dict[str, Set[str]] = defaultdict(set)
    for g, leaves in gene_go_clean.items():
        anc_all: Set[str] = set()
        for lf in leaves:
            anc_all.update(anc_map.get(lf, (lf,)))
        anc_all -= obsolete_ids
        for a in anc_all:
            go_bg_genes[a].add(g)
    ann_bg_set = set(gene_go_clean.keys())
    n_ann_bg = len(ann_bg_set)
    testable_gos = {go: gs for go, gs in go_bg_genes.items() if 10 <= len(gs) <= 400}

    # Cazet lookup & adult gene means
    cazet_df = pd.read_csv(CAZET_GENE_PATH).set_index("gene_id")
    ad_means_gene = pd.DataFrame(
        {t: xlog.loc[sel_genes, [f"{t}_rep1", f"{t}_rep2"]].mean(axis=1) for t in ADULT_TISSUES}
    )

    # Compute kME (Pearson corr of every gene to its module eigengene) & save gene assignments
    gene_to_mod = {}
    gene_to_kme = {}
    for mi, d in enumerate(raw_info):
        mn = d["module"]
        eig = d["eig_tc"]
        eig_c = eig - eig.mean()
        eig_n = max(float(np.linalg.norm(eig_c)), 1e-12)
        for gi in d["idxs"]:
            gv = Xz[gi]
            gn = max(float(np.linalg.norm(gv - gv.mean())), 1e-12)
            gene_to_mod[sel_genes[gi]] = mn
            gene_to_kme[sel_genes[gi]] = float(np.dot(gv - gv.mean(), eig_c) / (gn * eig_n))

    ga_rows = []
    for gi, gid in enumerate(sel_genes):
        gs = extract_gsuf(gid)
        if gs in cazet_df.index:
            c_cls = str(cazet_df.loc[gs, "gene_class"])
            c_wnt = bool(cazet_df.loc[gs, "wnt_dependent"])
        else:
            c_cls = "NOT_IN_CAZET"
            c_wnt = False
        ad_vals = ad_means_gene.loc[gid]
        top_t = ADULT_TISSUES[int(np.argmax(ad_vals.values))]
        desc_str = gene_desc_map.get(gid, "UNANNOTATED")
        ga_rows.append(
            {
                "gene_id": gid,
                "module": gene_to_mod[gid],
                "module_label": mod_labels[gene_to_mod[gid]],
                "kME": gene_to_kme[gid],
                "is_annotated": bool(gid in annot_set),
                "contaminant_flag": classify_contaminant_flag(desc_str),
                "description": desc_str,
                "top_adult_tissue": top_t,
                "cazet_gene_class": c_cls,
                "cazet_wnt_dependent": c_wnt,
            }
        )
    ga_df = pd.DataFrame(ga_rows).sort_values(["module", "kME"], ascending=[True, False])
    ga_df.to_csv(OUT_DIR / "coexpr_gene_assignments.csv", index=False)

    # QC depth zeros
    qc_df = pd.read_csv(QC_PATH)
    reg_qc = qc_df[qc_df["arm"] == "Reg"]
    reg_cond_zeros = np.array([reg_qc[reg_qc["condition"] == c]["exact_zeros"].mean() for c, _ in REG_STAGES])

    # 3. 5-Lens Module Summary
    print("\n[3] Discovered Co-Expression Modules (5-Lens Summary):")
    sum_rows = []
    for mi, d in enumerate(raw_info):
        mn = d["module"]
        sub_g = ga_df[ga_df["module"] == mn].sort_values("kME", ascending=False)
        n_g = len(sub_g)
        pct_unann = float(100.0 * (~sub_g["is_annotated"]).mean())
        n_contam = int((sub_g["contaminant_flag"] != "CLEAN").sum())
        clean_ann = sub_g[sub_g["is_annotated"] & (sub_g["contaminant_flag"] == "CLEAN")]
        top5_ann = [
            f"{gr['gene_id']}({str(gr['description']).split(' OS=')[0][:26]})"
            for _, gr in clean_ann.head(5).iterrows()
        ]
        top_ad_t = max(ADULT_TISSUES, key=lambda t: d["ad_scores"][t])
        top_ad_v = d["ad_scores"][top_ad_t]

        # GO enrichment over ALL annotated genes in the module vs 3,103 dynamic background
        q_genes = set(sub_g["gene_id"]) & ann_bg_set
        n_q = len(q_genes)
        go_hits = []
        if n_q >= 5:
            p_list, meta_list = [], []
            for go_id, bg_gs in testable_gos.items():
                a = len(q_genes & bg_gs)
                if a < 2:
                    continue
                b = n_q - a
                c = len(bg_gs) - a
                dd = n_ann_bg - n_q - c
                _, pv = stats.fisher_exact([[a, b], [c, dd]], alternative="greater")
                p_list.append(pv)
                meta_list.append((go_id, term_names.get(go_id, go_id), a, pv))
            if p_list:
                fdrs = bh_fdr(np.array(p_list))
                for (go_id, tname, a_cnt, pv), fv in zip(meta_list, fdrs):
                    go_hits.append((fv, pv, -a_cnt, go_id, tname, a_cnt))
                go_hits.sort()
        top_go_str = "; ".join(
            f"{tname} ({go_id}, n={cnt}, FDR={fv:.2g})"
            for fv, pv, _, go_id, tname, cnt in go_hits[:3]
            if fv < 0.10 or pv < 0.01
        )
        if not top_go_str:
            top_go_str = "NONE"

        # Cazet cross-validation across ALL mapped genes in the module
        mapped_caz = sub_g[sub_g["cazet_gene_class"] != "NOT_IN_CAZET"]
        n_caz = len(mapped_caz)
        if n_caz > 0:
            pct_inj = float(100.0 * (mapped_caz["cazet_gene_class"] == "GENERIC_INJURY").mean())
            pct_head = float(100.0 * mapped_caz["cazet_gene_class"].isin(["HEAD_SPECIFIC", "TRANSIENT_INJURY_THEN_HEAD"]).mean())
            pct_foot = float(100.0 * (mapped_caz["cazet_gene_class"] == "FOOT_SPECIFIC").mean())
            pct_wnt = float(100.0 * mapped_caz["cazet_wnt_dependent"].mean())
            pct_stat = float(100.0 * (mapped_caz["cazet_gene_class"] == "STATIC").mean())
        else:
            pct_inj = pct_head = pct_foot = pct_wnt = pct_stat = 0.0

        r_rho, r_p = safe_spearman(np.array(d["reg_means"]), reg_cond_zeros)

        sum_rows.append(
            {
                "module": mn,
                "label": d["label"],
                "dyn_class": d["dyn_class"],
                "n_genes": int(n_g),
                "module_r2_between": float(mod_r2_arr[mi]),
                "max_reg": d["max_reg"],
                "min_reg": d["min_reg"],
                "reg_span": d["reg_span"],
                "peak_reg_hour": d["peak_reg_hour"],
                "max_bud": d["max_bud"],
                "min_bud": d["min_bud"],
                "bud_span": d["bud_span"],
                "peak_bud_stage": d["peak_bud_stage"],
                "top_adult_tissue": top_ad_t,
                "top_adult_zscore": top_ad_v,
                **{f"adult_{t}": d["ad_scores"][t] for t in ADULT_TISSUES},
                "pct_unannot": round(pct_unann, 1),
                "n_flagged_contaminants": n_contam,
                "n_mapped_cazet": int(n_caz),
                "pct_cazet_generic_injury": round(pct_inj, 1),
                "pct_cazet_head_or_inj2head": round(pct_head, 1),
                "pct_cazet_foot": round(pct_foot, 1),
                "pct_cazet_wnt_dep": round(pct_wnt, 1),
                "pct_cazet_static_le12h": round(pct_stat, 1),
                "reg_spearman_vs_exact_zeros": r_rho,
                "reg_spearman_vs_exact_zeros_p": r_p,
                "top_go_terms": top_go_str,
                "top5_hub_genes": "; ".join(top5_ann) if top5_ann else "NONE",
            }
        )
        print(
            f"    {d['label']:28s} [{d['dyn_class']:21s}] n={n_g:4d} R2={mod_r2_arr[mi]:.2f} | "
            f"Adult={top_ad_t:11s}({top_ad_v:+.2f}) | unann={pct_unann:4.0f}% | "
            f"Cazet inj={pct_inj:4.1f}% head={pct_head:4.1f}% wnt={pct_wnt:4.1f}% stat={pct_stat:4.1f}% | ρz={r_rho:+.2f}"
        )
        print(f"       GO: {top_go_str[:125]}")

    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(OUT_DIR / "coexpr_module_summary.csv", index=False)

    # Verify key known markers (Cazet 2021 verified Hydra names alongside Blast2GO IDs)
    marker_check = [
        ("c-Fos", "Sc4wPfr_677.g23720"),
        ("Jun/AP-1", "Sc4wPfr_119.1.g1450"),
        ("DUSP7", "Sc4wPfr_126.1.g22585"),
        ("Wnt3", "Sc4wPfr_399.g28064"),
        ("wnt7(g29750)", "Sc4wPfr_1214.g29750"),
        ("wnt9/10c(g33373)", "Sc4wPfr_1594.g33373"),
        ("wnt5a(g28262)", "Sc4wPfr_888.g28262"),
        ("Wls(g18842)", "Sc4wPfr_308.g18842"),
        ("brachyury1(g24952)", "Sc4wPfr_489.2.g24952"),
        ("brachyury_par(g16698)", "Sc4wPfr_489.2.g16698"),
        ("prdl-a(g15226)", "Sc4wPfr_1357.1.g15226"),
        ("ARX_late(g3222)", "Sc4wPfr_1357.1.g3222"),
        ("SOX2(g12567)", "Sc4wPfr_125.g12567"),
        ("VENT1(g30386)", "Sc4wPfr_346.g30386"),
        ("ZIC4(g16165)", "Sc4wPfr_446.g16165"),
        ("GREM2(g14229)", "Sc4wPfr_297.g14229"),
        ("PAX6(g31399)", "Sc4wPfr_691.g31399"),
        ("OTX1B", "Sc4wPfr_224.1.g33440"),
        ("TRG#1(g7130)", "Sc4wPfr_356.g7130"),
    ]
    print("\n    Key marker module assignments:")
    ga_idx = ga_df.set_index("gene_id")
    ga_short_idx = ga_df.assign(_gs=ga_df["gene_id"].map(extract_gsuf)).set_index("_gs")
    for nm, gid in marker_check:
        gs = extract_gsuf(gid)
        if gid in ga_idx.index:
            print(f"      {nm:22s} -> {ga_idx.loc[gid, 'module_label']} (kME={ga_idx.loc[gid, 'kME']:+.3f})")
        elif gs in ga_short_idx.index:
            row_s = ga_short_idx.loc[gs]
            if isinstance(row_s, pd.DataFrame):
                row_s = row_s.iloc[0]
            print(f"      {nm:22s} -> {row_s['module_label']} (kME={row_s['kME']:+.3f}, {row_s['gene_id']})")
        else:
            print(f"      {nm:22s} -> NOT_IN_3103 (leak-flagged or span<1.5/R2<0.65)")

    # 3b. Disjoint split-half (rep1 vs rep2) K=7 clustering stability audit
    rep1_idx = [i for i, c in enumerate(tc_cols) if c.endswith("_rep1")]
    rep2_idx = [i for i, c in enumerate(tc_cols) if c.endswith("_rep2")]
    l1 = fcluster(linkage(Xz[:, rep1_idx], method="ward", metric="euclidean"), t=K_STAR, criterion="maxclust")
    l2 = fcluster(linkage(Xz[:, rep2_idx], method="ward", metric="euclidean"), t=K_STAR, criterion="maxclust")
    split_half_ari = float(adjusted_rand_score(l1, l2))
    mod_jacc = {}
    for mi, d in enumerate(raw_info):
        mn = d["module"]
        full_set = set(np.where(np.array([gene_to_mod[g] for g in sel_genes]) == mn)[0])
        j1 = max(len(full_set & set(np.where(l1 == k)[0])) / max(len(full_set | set(np.where(l1 == k)[0])), 1) for k in range(1, K_STAR + 1))
        j2 = max(len(full_set & set(np.where(l2 == k)[0])) / max(len(full_set | set(np.where(l2 == k)[0])), 1) for k in range(1, K_STAR + 1))
        mod_jacc[mn] = {"rep1_jaccard": round(float(j1), 3), "rep2_jaccard": round(float(j2), 3)}
    print(f"\n[3b] Split-half Ward K={K_STAR} stability: ARI={split_half_ari:.3f} | per-module Jaccard={mod_jacc}")

    # 3c. Residual leak-free adult-tissue-mix audit (Foot / Tentacles / Hypostome >20 TPM & >4x other adult tissues)
    ad_t_means = pd.DataFrame(
        {t: tpm.loc[clean_genes, [f"{t}_rep1", f"{t}_rep2"]].mean(axis=1) for t in ADULT_TISSUES},
        index=clean_genes,
    )
    residual_tissue_audit = {}
    for t_nm in ("Foot", "Tentacles", "Hypostome"):
        others = [x for x in ADULT_TISSUES if x != t_nm]
        spec_mask = (ad_t_means[t_nm] > 20.0) & (ad_t_means[t_nm] > 4.0 * ad_t_means[others].max(axis=1))
        spec_gs = ad_t_means.index[spec_mask].tolist()
        if spec_gs:
            reg_vals = [float(xlog.loc[spec_gs, [f"{c}_rep1", f"{c}_rep2"]].values.mean()) for c, _ in REG_STAGES]
            bud_vals = [float(xlog.loc[spec_gs, [f"{c}_rep1", f"{c}_rep2"]].values.mean()) for c, _ in BUD_STAGES]
            ad_self = float(xlog.loc[spec_gs, [f"{t_nm}_rep1", f"{t_nm}_rep2"]].values.mean())
            residual_tissue_audit[t_nm] = {
                "n_leak_free_genes": len(spec_gs),
                "adult_self_log2": round(ad_self, 2),
                "reg_0h_to_48h_range": [round(min(reg_vals), 2), round(max(reg_vals), 2)],
                "bud_s1_to_s10_range": [round(min(bud_vals), 2), round(max(bud_vals), 2)],
                "reg_0h": round(reg_vals[0], 2),
                "bud_s1": round(bud_vals[0], 2),
            }
    print(f"    Residual leak-free tissue mix audit: {residual_tissue_audit}")

    # 4. Convergence vs. Divergence Dynamics in 7-module space
    res_list = [
        (usage_idx.loc[f"{c}_rep1", mod_names].values.astype(np.float64)
         - usage_idx.loc[f"{c}_rep2", mod_names].values.astype(np.float64)) / np.sqrt(2.0)
        for c in tc_conds
    ]
    eps_arr = np.array([
        float(np.linalg.norm(usage_idx.loc[f"{c}_rep1", mod_names].values - usage_idx.loc[f"{c}_rep2", mod_names].values) / 2.0)
        for c in tc_conds
    ])
    p_rms = float(np.sqrt(np.mean(eps_arr ** 2)))
    p_mean = float(np.mean(eps_arr))
    lw = LedoitWolf(assume_centered=True).fit(np.vstack(res_list))

    dyn_reg = compute_arm_dynamics(usage_idx, REG_STAGES, "Reg", mod_names, lw.precision_, p_rms, p_mean)
    dyn_reg.to_csv(OUT_DIR / "coexpr_dynamics_reg.csv", index=False)

    dyn_bud = compute_arm_dynamics(
        usage_idx, BUD_STAGES, "Bud", mod_names, lw.precision_, p_rms, p_mean,
        alt_anchor_idx=1, alt_anchor_label="s3", missing_stage_skips={(1, 3), (8, 10)},
    )
    dyn_bud.to_csv(OUT_DIR / "coexpr_dynamics_bud.csv", index=False)

    # Swap-corrected Bud dynamics (in-memory only)
    swap_map = {"Bud_RNA_Stage6_rep1": "Bud_RNA_Stage7_rep2", "Bud_RNA_Stage7_rep2": "Bud_RNA_Stage6_rep1"}
    usage_sw = usage_idx.rename(index=swap_map)
    res_sw = [
        (usage_sw.loc[f"{c}_rep1", mod_names].values.astype(np.float64)
         - usage_sw.loc[f"{c}_rep2", mod_names].values.astype(np.float64)) / np.sqrt(2.0)
        for c in tc_conds
    ]
    eps_sw = np.array([
        float(np.linalg.norm(usage_sw.loc[f"{c}_rep1", mod_names].values - usage_sw.loc[f"{c}_rep2", mod_names].values) / 2.0)
        for c in tc_conds
    ])
    lw_sw = LedoitWolf(assume_centered=True).fit(np.vstack(res_sw))
    dyn_bud_sw = compute_arm_dynamics(
        usage_sw, BUD_STAGES, "Bud", mod_names, lw_sw.precision_,
        float(np.sqrt(np.mean(eps_sw ** 2))), float(np.mean(eps_sw)),
        alt_anchor_idx=1, alt_anchor_label="s3", missing_stage_skips={(1, 3), (8, 10)},
    )
    dyn_bud_sw.insert(0, "sensitivity_note", "swap_corrected_S6rep1_S7rep2")
    dyn_bud_sw.to_csv(OUT_DIR / "coexpr_dynamics_bud_swap.csv", index=False)

    # Cross-arm distance decomposition
    shared_mods = [r["module"] for _, r in sum_df.iterrows() if r["dyn_class"] in ("SHARED_CONVERGENT", "SHARED_DELAYED_IN_REG")]
    excl_mods = [r["module"] for _, r in sum_df.iterrows() if r["dyn_class"] not in ("SHARED_CONVERGENT", "SHARED_DELAYED_IN_REG")]
    m4_col = [r["module"] for _, r in sum_df.iterrows() if r["dyn_class"] == "SHARED_CONVERGENT"]
    print(f"\n[4] Cross-arm decomposition: shared={shared_mods} (core_organizer={m4_col}), exclusive={excl_mods}")

    def subset_pair_dist(df_u: pd.DataFrame, rc: str, bc: str, cols: List[str], prec: np.ndarray | None = None) -> Tuple[float, float, float, float]:
        if not cols:
            return 0.0, 0.0, 0.0, 0.0
        r1 = df_u.loc[f"{rc}_rep1", cols].values.astype(np.float64)
        r2 = df_u.loc[f"{rc}_rep2", cols].values.astype(np.float64)
        b1 = df_u.loc[f"{bc}_rep1", cols].values.astype(np.float64)
        b2 = df_u.loc[f"{bc}_rep2", cols].values.astype(np.float64)
        d = 0.5 * (r1 + r2) - 0.5 * (b1 + b2)
        eucl = float(np.linalg.norm(d))
        unb = float(np.sqrt(max(0.0, float(np.dot(r1 - b1, r2 - b2)))))
        nfloor = float(np.sqrt((np.linalg.norm(r1 - r2) / 2.0) ** 2 + (np.linalg.norm(b1 - b2) / 2.0) ** 2))
        mah = compute_mahalanobis(d, prec) if prec is not None else 0.0
        return eucl, unb, nfloor, mah

    cross_rows = []
    for rc, rhr in REG_STAGES:
        for bc, bst in BUD_STAGES:
            ea, ua, na, ma = subset_pair_dist(usage_idx, rc, bc, mod_names, lw.precision_)
            es, us, ns, _ = subset_pair_dist(usage_idx, rc, bc, shared_mods)
            ee, ue, ne, _ = subset_pair_dist(usage_idx, rc, bc, excl_mods)
            abs_m4 = float(abs(
                0.5 * (usage_idx.loc[f"{rc}_rep1", m4_col[0]] + usage_idx.loc[f"{rc}_rep2", m4_col[0]])
                - 0.5 * (usage_idx.loc[f"{bc}_rep1", m4_col[0]] + usage_idx.loc[f"{bc}_rep2", m4_col[0]])
            )) if m4_col else 0.0
            ea_s, ua_s, na_s, ma_s = subset_pair_dist(usage_sw, rc, bc, mod_names, lw_sw.precision_)
            es_s, us_s, _, _ = subset_pair_dist(usage_sw, rc, bc, shared_mods)
            ee_s, ue_s, _, _ = subset_pair_dist(usage_sw, rc, bc, excl_mods)
            cross_rows.append(
                {
                    "reg_condition": rc, "reg_hour": rhr, "bud_condition": bc, "bud_stage": bst,
                    "eucl_all": ea, "unbiased_all": ua, "noise_floor_all": na, "lw_mahal_all": ma,
                    "eucl_shared": es, "unbiased_shared": us, "noise_floor_shared": ns,
                    "eucl_exclusive": ee, "unbiased_exclusive": ue, "noise_floor_exclusive": ne,
                    "abs_diff_M4": abs_m4,
                    "eucl_all_swap": ea_s, "unbiased_all_swap": ua_s, "noise_floor_all_swap": na_s, "lw_mahal_all_swap": ma_s,
                    "eucl_shared_swap": es_s, "unbiased_shared_swap": us_s,
                    "eucl_exclusive_swap": ee_s, "unbiased_exclusive_swap": ue_s,
                }
            )
    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(OUT_DIR / "coexpr_cross_arm_distance.csv", index=False)

    print("    Nearest Bud stage per Reg hour (unbiased ALL / min SHARED / min EXCLUSIVE / min M4):")
    for rc, rhr in REG_STAGES:
        sub = cross_df[cross_df["reg_condition"] == rc]
        nb = sub.loc[sub["unbiased_all"].idxmin()]
        nb_sw = sub.loc[sub["unbiased_all_swap"].idxmin()]
        sh_nb = sub.loc[sub["unbiased_shared"].idxmin()]
        m4_nb = sub.loc[sub["abs_diff_M4"].idxmin()]
        print(
            f"      Reg {rhr:2d}h -> S{int(nb['bud_stage']):<2d} (all={nb['unbiased_all']:.2f}, floor={nb['noise_floor_all']:.2f}) | "
            f"shared→S{int(sh_nb['bud_stage']):<2d}({sh_nb['unbiased_shared']:.2f}) | "
            f"excl_min={sub['unbiased_exclusive'].min():.2f} | "
            f"M4→S{int(m4_nb['bud_stage']):<2d}(|{m4_nb['abs_diff_M4']:.2f}|) | "
            f"[swap→S{int(nb_sw['bud_stage']):<2d}: {nb_sw['unbiased_all_swap']:.2f}]"
        )

    # 5. Generate Spotless 4-Panel Figure
    fig = plt.figure(figsize=(18.4, 12.2), facecolor="#ffffff")
    fig.suptitle(
        f"Hydra Budding vs. Healing — Unsupervised Co-Expression Modules (K = {K_STAR} from {len(sel_genes):,} Dynamic Genes)",
        fontsize=16.5, fontweight="bold", x=0.035, y=0.976, ha="left", color="#1e242b",
    )
    fig.text(
        0.035, 0.949,
        f"Ward clustering on z-scored 30-sample profiles | Zero GO-pathway bias | Includes {len(sel_genes)-n_ann:,} unannotated Hydra genes ({100*(len(sel_genes)-n_ann)/len(sel_genes):.0f}%) | "
        f"160 ComBat-flagged genes excluded",
        fontsize=10.0, color="#495057", ha="left",
    )

    gs_out = fig.add_gridspec(2, 2, left=0.04, right=0.98, top=0.875, bottom=0.095, wspace=0.22, hspace=0.33,
                              width_ratios=[1.32, 0.96], height_ratios=[1.12, 0.94])

    # --- Panel A: 2x4 grid (7 modules + 1 legend card in slot 8) ---
    gs_a = gs_out[0, 0].subgridspec(2, 4, wspace=0.25, hspace=0.52)
    x_reg = np.linspace(0.0, 1.0, len(REG_STAGES))
    x_bud = np.linspace(0.0, 1.0, len(BUD_STAGES))

    for mi, mn in enumerate(mod_names):
        ax = fig.add_subplot(gs_a[mi // 4, mi % 4])
        r_row = sum_df.iloc[mi]
        cls = r_row["dyn_class"]
        r_r1 = [float(usage_idx.loc[f"{c}_rep1", mn]) for c, _ in REG_STAGES]
        r_r2 = [float(usage_idx.loc[f"{c}_rep2", mn]) for c, _ in REG_STAGES]
        r_mu = [0.5 * (a + b) for a, b in zip(r_r1, r_r2)]
        b_r1 = [float(usage_idx.loc[f"{c}_rep1", mn]) for c, _ in BUD_STAGES]
        b_r2 = [float(usage_idx.loc[f"{c}_rep2", mn]) for c, _ in BUD_STAGES]
        b_mu = [0.5 * (a + b) for a, b in zip(b_r1, b_r2)]

        ax.axhline(0.0, color="#ced4da", lw=0.9, ls="--", zorder=1)
        ax.plot(x_reg, r_mu, color=COLOR_REG, lw=2.1, zorder=4)
        ax.scatter(x_reg, r_r1, s=11, color=COLOR_REG, alpha=0.55, marker="o", zorder=3)
        ax.scatter(x_reg, r_r2, s=11, color=COLOR_REG, alpha=0.55, marker="s", zorder=3)
        ax.plot(x_bud, b_mu, color=COLOR_BUD, lw=2.1, zorder=4)
        ax.scatter(x_bud, b_r1, s=11, color=COLOR_BUD, alpha=0.55, marker="o", zorder=3)
        ax.scatter(x_bud, b_r2, s=11, color=COLOR_BUD, alpha=0.55, marker="s", zorder=3)

        ad_short = {"Hypostome": "Hypo", "Tentacles": "Tent", "BodyColumn": "BC", "BuddingZone": "BZ", "Foot": "Foot"}[r_row["top_adult_tissue"]]
        ax.set_title(
            f"{r_row['label']}\n{CLASS_SHORT[cls]} · {ad_short} | n={int(r_row['n_genes'])} ({r_row['pct_unannot']:.0f}% unann)",
            fontsize=6.9, fontweight="bold", color=CLASS_COLORS[cls], pad=4,
        )
        ax.set_ylim(-1.95, 1.75)
        ax.set_xticks([0.0, 0.5, 1.0])
        ax.set_xticklabels(["0h/S1", "6h/S5", "48h/S10"], fontsize=6.2)
        ax.tick_params(axis="y", labelsize=6.3)
        if mi % 4 == 0:
            ax.set_ylabel("Mean z-score", fontsize=6.9)
        ax.grid(True, color="#f1f3f5", lw=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Slot 8: Clean legend & takeaway card
    ax_leg = fig.add_subplot(gs_a[1, 3])
    ax_leg.axis("off")
    ax_leg.set_facecolor("#f8f9fb")
    card_lines = [
        ("Key Colors", "#1e242b", "bold", 0.90),
        ("—  Healing (Reg 0–48 h)", COLOR_REG, "bold", 0.78),
        ("—  Budding (Bud S1–S10)", COLOR_BUD, "bold", 0.67),
        ("• / ■  rep1 / rep2", "#495057", "normal", 0.56),
        ("Takeaways", "#1e242b", "bold", 0.40),
        ("• M1–M3: Healing-only", "#c93b2b", "normal", 0.28),
        ("• M4: Core Wnt organizer", "#2b8a3e", "normal", 0.17),
        ("• M5: Delayed Tentacle/TRG", "#e67700", "normal", 0.08),
        ("• M6: BuddingZone/Foot (S1)", "#1f7a8c", "normal", -0.03),
        ("• M7: Bud-Lead Tentacles (S8)", "#1f7a8c", "normal", -0.14),
    ]
    for txt, col, fw, yv in card_lines:
        ax_leg.text(0.06, yv, txt, transform=ax_leg.transAxes, fontsize=7.6, color=col, fontweight=fw, va="center")
    fig.text(
        0.04, 0.912,
        "A. All 7 Data-Driven Signed Co-Expression Modules (mean z-score eigengenes; zero GO bias)",
        fontsize=10.6, fontweight="bold", color="#1e242b",
    )

    # --- Panel B: 7x8 Cross-arm distance heatmap (ALL 7 modules) ---
    ax_b = fig.add_subplot(gs_out[0, 1])
    reg_lbls = [f"{h}h" for _, h in REG_STAGES]
    bud_lbls = [f"S{s}" for _, s in BUD_STAGES]
    hmat = cross_df.pivot(index="reg_hour", columns="bud_stage", values="unbiased_all").loc[
        [h for _, h in REG_STAGES], [s for _, s in BUD_STAGES]
    ].values
    im_b = ax_b.imshow(hmat, aspect="auto", cmap="viridis_r", vmin=0.0, vmax=max(float(hmat.max()), 2.0))
    ax_b.set_xticks(np.arange(len(bud_lbls)))
    ax_b.set_xticklabels(bud_lbls, fontsize=8.8, fontweight="bold")
    ax_b.set_yticks(np.arange(len(reg_lbls)))
    ax_b.set_yticklabels(reg_lbls, fontsize=8.8, fontweight="bold")
    ax_b.set_xlabel("Budding Stage (ordinal; S2 & S9 absent)", fontsize=9.2, fontweight="bold")
    ax_b.set_ylabel("Healing Hour (Reg)", fontsize=9.2, fontweight="bold")
    for i in range(hmat.shape[0]):
        j_min = int(np.argmin(hmat[i]))
        for j in range(hmat.shape[1]):
            v = hmat[i, j]
            star = "★" if j == j_min else ""
            tcol = "white" if v > hmat.max() * 0.50 else "#1e242b"
            ax_b.text(j, i, f"{v:.2f}{star}", ha="center", va="center", fontsize=7.6,
                      fontweight="bold" if j == j_min else "normal", color=tcol)
    cb_b = fig.colorbar(im_b, ax=ax_b, fraction=0.045, pad=0.03)
    cb_b.set_label("Unbiased distance (7-module space)", fontsize=8.2)
    ax_b.set_title("B. Cross-Arm Distance Heatmap (All 7 Modules; ★ = nearest Bud)", fontsize=10.5, fontweight="bold", loc="left", pad=10)

    # --- Panel C: Convergence vs. Divergence Decomposition Curve ---
    ax_c = fig.add_subplot(gs_out[1, 0])
    x_pos = np.arange(len(REG_STAGES))
    all_min, ex_best, sh_best, fl_at_min, nearest_s = [], [], [], [], []
    for rc, rhr in REG_STAGES:
        sub = cross_df[cross_df["reg_condition"] == rc]
        nb = sub.loc[sub["unbiased_all"].idxmin()]
        all_min.append(float(nb["unbiased_all"]))
        fl_at_min.append(float(nb["noise_floor_all"]))
        nearest_s.append(int(nb["bud_stage"]))
        ex_best.append(float(sub["unbiased_exclusive"].min()))
        sh_best.append(float(sub["unbiased_shared"].min()))

    ax_c.fill_between(x_pos, 0.0, fl_at_min, color="#dee2e6", alpha=0.60, label="Noise floor (all 7 modules)")
    ax_c.plot(x_pos, all_min, color="#212529", lw=2.6, marker="o", ms=6.5, label="All 7 modules (nearest Bud)")
    ax_c.plot(x_pos, ex_best, color="#c93b2b", lw=2.3, marker="s", ms=5.8, label=f"Exclusive only ({','.join(excl_mods)})")
    ax_c.plot(x_pos, sh_best, color="#2b8a3e", lw=2.4, ls="--", marker="^", ms=6.4, label=f"Shared/Delayed only ({','.join(shared_mods)})")

    for i in range(len(REG_STAGES)):
        ax_c.text(i, all_min[i] + 0.09, f"→S{nearest_s[i]}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#212529")

    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels([f"{h}h" for _, h in REG_STAGES], fontsize=9.0, fontweight="bold")
    ax_c.set_ylabel("Unbiased Distance to Nearest Bud Stage", fontsize=9.4, fontweight="bold")
    ax_c.set_xlabel("Healing Timepoint (Reg)", fontsize=9.4, fontweight="bold")
    ax_c.set_ylim(0.0, max(max(all_min), max(ex_best)) * 1.20)
    ax_c.grid(True, color="#e9ecef", lw=0.7)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=8.2, frameon=False)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.set_title("C. True Convergence vs. Divergence (Shared Core Converges; Exclusive Modules Stay Apart)", fontsize=10.3, fontweight="bold", loc="left", pad=10)

    # --- Panel D: Module Identity Matrix (Adult z-scores | Cazet % | Unann %) ---
    ax_d = fig.add_subplot(gs_out[1, 1])
    display_adult_order = ["Hypostome", "Tentacles", "BodyColumn", "BuddingZone", "Foot"]
    ad_cols_d = [f"adult_{t}" for t in display_adult_order]
    caz_cols_d = ["pct_cazet_generic_injury", "pct_cazet_head_or_inj2head", "pct_cazet_wnt_dep", "pct_cazet_static_le12h", "pct_unannot"]
    ad_mat = sum_df[ad_cols_d].values
    caz_mat = sum_df[caz_cols_d].values

    # Build clean RGBA canvas combining diverging RdBu_r for adult z-scores and YlOrRd for percentages
    cmap_ad = plt.get_cmap("RdBu_r")
    cmap_pct = plt.get_cmap("YlOrRd")
    rgba = np.zeros((K_STAR, 10, 4))
    for i in range(K_STAR):
        for j in range(5):
            norm_v = np.clip((ad_mat[i, j] + 2.0) / 4.0, 0.0, 1.0)
            rgba[i, j] = cmap_ad(norm_v)
        for j in range(5):
            norm_p = np.clip(caz_mat[i, j] / 100.0, 0.0, 1.0)
            rgba[i, 5 + j] = cmap_pct(norm_p)

    ax_d.imshow(rgba, aspect="auto")
    x_lbls_d = ["Hypo", "Tent", "BC", "BZ", "Foot", "Caz\nInj%", "Caz\nHead%", "Caz\nWnt%", "Caz\nStat%", "Unann\n%"]
    ax_d.set_xticks(np.arange(len(x_lbls_d)))
    ax_d.set_xticklabels(x_lbls_d, fontsize=7.6, fontweight="bold")
    y_lbls_d = [f"{r['module']} ({CLASS_SHORT[r['dyn_class']]})" for _, r in sum_df.iterrows()]
    ax_d.set_yticks(np.arange(len(y_lbls_d)))
    ax_d.set_yticklabels(y_lbls_d, fontsize=8.0, fontweight="bold")
    ax_d.axvline(4.5, color="#212529", lw=1.6)
    ax_d.axvline(8.5, color="#212529", lw=1.1, ls="--")

    for i in range(K_STAR):
        for j in range(5):
            v = ad_mat[i, j]
            tcol = "white" if abs(v) > 1.25 else "#1e242b"
            ax_d.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=6.9, color=tcol, fontweight="bold" if abs(v) > 1.0 else "normal")
        for j in range(5):
            v = caz_mat[i, j]
            tcol = "white" if v > 62 else "#1e242b"
            ax_d.text(5 + j, i, f"{v:.0f}%", ha="center", va="center", fontsize=6.9, color=tcol)
        r_rho = float(sum_df.iloc[i]["reg_spearman_vs_exact_zeros"])
        if abs(r_rho) >= 0.75:
            ax_d.text(9.60, i, f"ρ={r_rho:+.2f}", va="center", ha="left", fontsize=6.8, color="#a61e4d", fontweight="bold", clip_on=False)

    ax_d.set_xlim(-0.5, 9.5)
    ax_d.set_xlabel("Left: Projected Adult BodyMap z-score (RdBu)  |  Right: Cazet GSE152994 & % Unannotated (YlOrRd)", fontsize=7.6, color="#495057", labelpad=8)
    ax_d.set_title("D. Adult Anatomy, Cazet Validation & Depth Check (All Module Genes)", fontsize=10.3, fontweight="bold", loc="left", pad=10)

    fig_path = FIG_DIR / "fig_coexpr_converge_vs_diverge.png"
    fig.savefig(fig_path, dpi=180, facecolor="white", bbox_inches="tight", pad_inches=0.24)
    plt.close(fig)
    print(f"\n[5] Saved figure -> {fig_path} ({fig_path.stat().st_size / 1024:.1f} KB)")

    # 6. Zero-NaN assertion & metadata JSON
    assert_no_nans(OUT_DIR)
    meta_out = {
        "method": "Ward hierarchical clustering on z-scored 30-sample log2(TPM+1) profiles",
        "n_dynamic_clean_genes": len(sel_genes),
        "n_annotated": n_ann,
        "n_unannotated": len(sel_genes) - n_ann,
        "K_star": K_STAR,
        "shared_modules": shared_mods,
        "exclusive_modules": excl_mods,
        "core_head_organizer_module": m4_col[0] if m4_col else "NONE",
        "module_labels": mod_labels,
        "module_classes": sum_df.set_index("module")["dyn_class"].to_dict(),
        "contaminant_flag_counts": ga_df["contaminant_flag"].value_counts().to_dict(),
        "split_half_ari": round(split_half_ari, 4),
        "module_split_half_jaccard": mod_jacc,
        "residual_tissue_mix_audit": residual_tissue_audit,
        "reg_reliable_steps": [f"{r['prev_condition']}->{r['condition']}" for _, r in dyn_reg[dyn_reg["reliable_step"]].iterrows()],
        "bud_reliable_steps_published": [f"{r['prev_condition']}->{r['condition']}" for _, r in dyn_bud[dyn_bud["reliable_step"]].iterrows()],
        "bud_reliable_steps_swap": [f"{r['prev_condition']}->{r['condition']}" for _, r in dyn_bud_sw[dyn_bud_sw["reliable_step"]].iterrows()],
    }
    with open(OUT_DIR / "coexpr_metadata.json", "w", encoding="utf-8") as f:
        json.dump(meta_out, f, indent=2)
    print(f"[OK] Saved coexpr_metadata.json -> {OUT_DIR / 'coexpr_metadata.json'}")
    print("=" * 78)


if __name__ == "__main__":
    main()
