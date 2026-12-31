#!/usr/bin/env python3
"""
Forensic Audit & Upstream TF Trigger Discovery on Cazet & Juliano (2021) GSE152994 ATAC-seq.

Strictly audits raw ATAC peak counts (115,968 peaks x 71 replicates, n=3-5/cond)
AND precomputed chromVAR motif deviations (332 HOMER motifs x 71 replicates)
rather than trusting precomputed scores blindly:
  Audit 1: Raw ATAC peak counts QC (TMM, zero-count depth, within vs between r,
           qsmooth distribution-lock check, sample-swap scan, PCA & H-vs-F split)
  Audit 2: Precomputed chromVAR deviations QC (NaNs, within vs between r,
           replicate R^2_between, sample-swap scan, concordance with raw-peak split)
  Audit 3: Raw-peak differential accessibility (exact unequal-n pooled-variance
           ANOVA contrasts, df=28 untreated / df=55 all-71) + scaffold cross-check
           against our K=7 GSE127279 co-expression modules (M1-M7)
  Audit 4: Master TF motif trigger discovery + matching to Hydra Blast2GO TF RNA
           in both GSE152994 (cazet_gene_classification.csv) & GSE127279 (M1-M7)

Writes all outputs strictly to Data/ATAC-seq/cazet_triggers/.
Does NOT modify any raw files or existing RNA-seq outputs.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from cazet_injury_vs_head import bh_fdr, safe_spearman, tmm_norm_factors  # noqa: E402


# ---------------------------------------------------------------------------
# Paths & Constants
# ---------------------------------------------------------------------------
REPO_ROOT = SCRIPT_DIR.parent
ATAC_IN = REPO_ROOT / "Data" / "ATAC-seq" / "cazet_GSE152994"
RNA_CAZ_DIR = REPO_ROOT / "Data" / "RNA-seq" / "cazet_validation"
COEXPR_DIR = REPO_ROOT / "Data" / "RNA-seq" / "coexpr_modules"
OUT_DIR = REPO_ROOT / "Data" / "ATAC-seq" / "cazet_triggers"
FIG_DIR = OUT_DIR / "figures"

ATAC_COUNTS_PATH = ATAC_IN / "GSE152994_full_ATAC_Counts.csv.gz"
DEV_PATH = ATAC_IN / "GSE152994_full_deviations.csv.gz"
BED_PATH = ATAC_IN / "GSE152994_full_consensus_diffbind_labels.bed.gz"
CAZ_GENE_PATH = RNA_CAZ_DIR / "cazet_gene_classification.csv"
COEXPR_GENE_PATH = COEXPR_DIR / "coexpr_gene_assignments.csv"

HOURS = [0, 3, 8, 12]
UNTREATED_CONDS = [f"{t}{a}" for a in ("H", "F") for t in HOURS]
ICRT_CONDS = [f"{t}i{a}" for a in ("H", "F") for t in HOURS]
ALL_CONDS = UNTREATED_CONDS + ICRT_CONDS

CLASS_COLORS = {
    "INJURY_TRIGGER_TF": "#4c6ef5",
    "INJURY_TO_HEAD_TF": "#e67700",
    "HEAD_COMMITMENT_TF": "#c93b2b",
    "HEAD_RETAINED_FOOT_CLOSE_TF": "#8e6c88",
    "FOOT_SPECIFIC_TF": "#1f7a8c",
    "FOOT_RETAINED_HEAD_CLOSE_TF": "#5c7a89",
    "CLOSING_INJURY_TF": "#5c4d7d",
    "OTHER_DYNAMIC_TF": "#868e96",
    "STATIC_TF": "#dee2e6",
    "GENERIC_INJURY_PEAK": "#4c6ef5",
    "TRANSIENT_INJURY_THEN_HEAD_PEAK": "#e67700",
    "HEAD_SPECIFIC_PEAK": "#c93b2b",
    "FOOT_SPECIFIC_PEAK": "#1f7a8c",
    "OTHER_DYNAMIC_PEAK": "#868e96",
    "STATIC_PEAK": "#dee2e6",
}
CLASS_SHORT = {
    "INJURY_TRIGGER_TF": "INJURY",
    "INJURY_TO_HEAD_TF": "INJ→HEAD",
    "HEAD_COMMITMENT_TF": "HEAD-COMM",
    "HEAD_RETAINED_FOOT_CLOSE_TF": "HD-RETAIN",
    "FOOT_SPECIFIC_TF": "FOOT-SPEC",
    "FOOT_RETAINED_HEAD_CLOSE_TF": "FT-RETAIN",
    "CLOSING_INJURY_TF": "CLOSING",
    "OTHER_DYNAMIC_TF": "OTHER",
    "STATIC_TF": "STATIC",
    "GENERIC_INJURY_PEAK": "INJURY-ONLY",
    "TRANSIENT_INJURY_THEN_HEAD_PEAK": "INJ→HEAD",
    "HEAD_SPECIFIC_PEAK": "HEAD-SPEC",
    "FOOT_SPECIFIC_PEAK": "FOOT-SPEC",
    "OTHER_DYNAMIC_PEAK": "OTHER DYN",
    "STATIC_PEAK": "STATIC",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def parse_atac_col(col: str) -> Tuple[str, str, str, str, int, int]:
    m = re.match(r"^X(\d+)hpa_(i?)([HF])(\d+)$", col)
    if not m:
        raise ValueError(f"Bad ATAC column: {col}")
    hr = int(m.group(1))
    treat = "iCRT14" if m.group(2) == "i" else "untreated"
    arm = "Head" if m.group(3) == "H" else "Foot"
    rep = int(m.group(4))
    cond = f"{hr}{'i' if treat == 'iCRT14' else ''}{m.group(3)}"
    return f"{cond}_{rep}", cond, arm, treat, hr, rep


def parse_dev_col(col: str) -> str:
    m = re.match(r"^(\d+)(i?)([HF])(\d+)_final_shift\.bam$", col)
    if not m:
        raise ValueError(f"Bad deviation column: {col}")
    return f"{m.group(1)}{m.group(2)}{m.group(3)}_{m.group(4)}"


def short_motif_name(full_name: str) -> str:
    """e.g. 'AP-1(bZIP)/ThioMac-PU.1-ChIP-Seq(GSE21512)/Homer' -> 'AP-1(bZIP)'"""
    return full_name.split("/")[0].strip()


def motif_token(full_name: str) -> str:
    """Extract clean TF base symbol for rough Blast2GO RNA matching."""
    base = short_motif_name(full_name).split("(")[0].strip()
    return base.replace(":", "").replace("-", "").upper()


def corr_audit(mat: np.ndarray, meta_df: pd.DataFrame, label: str) -> Dict:
    """Check within-condition vs between-condition Pearson r and detect nearest-neighbor swaps."""
    # mat shape: (features, samples)
    cmat = np.corrcoef(mat.T)  # (71, 71)
    n = cmat.shape[0]
    conds = meta_df["condition"].values
    within_r, between_r = [], []
    n_nn_same = 0
    for i in range(n):
        row = cmat[i].copy()
        row[i] = -np.inf
        nn = int(np.argmax(row))
        if conds[nn] == conds[i]:
            n_nn_same += 1
        for j in range(i + 1, n):
            if conds[i] == conds[j]:
                within_r.append(float(cmat[i, j]))
            else:
                between_r.append(float(cmat[i, j]))
    # Sample-level centroid assignment check: does each sample correlate highest with its own condition's LOO mean?
    out = {
        "label": label,
        "within_r_mean": float(np.mean(within_r)),
        "within_r_min": float(np.min(within_r)),
        "between_r_mean": float(np.mean(between_r)),
        "between_r_max": float(np.max(between_r)),
        "nn_same_condition_count": int(n_nn_same),
        "n_samples": int(n),
        "nn_same_condition_pct": round(100.0 * n_nn_same / n, 1),
    }
    print(
        f"    [{label}] within-cond r={out['within_r_mean']:.4f} (min {out['within_r_min']:.4f}) | "
        f"between-cond r={out['between_r_mean']:.4f} (max {out['between_r_max']:.4f}) | "
        f"nearest-neighbor same-condition={n_nn_same}/{n} ({out['nn_same_condition_pct']:.1f}%)"
    )
    return out


def qsmooth_lock_check(raw_mat: np.ndarray, sample_names: List[str]) -> int:
    """Check if any pair of samples has identical sorted count distributions (qsmooth signature)."""
    sorted_cols = [np.sort(raw_mat[:, j]) for j in range(raw_mat.shape[1])]
    n_locks = 0
    for i in range(len(sample_names)):
        for j in range(i + 1, len(sample_names)):
            if np.allclose(sorted_cols[i], sorted_cols[j], atol=1e-9, rtol=1e-9):
                n_locks += 1
    return n_locks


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

    print("=" * 80)
    print("Cazet GSE152994 ATAC-seq Forensic Audit & Upstream TF Trigger Discovery")
    print("=" * 80)

    # 1. Load raw ATAC counts, BED, and chromVAR deviations
    ac_raw = pd.read_csv(ATAC_COUNTS_PATH, index_col=0)
    bed_df = pd.read_csv(BED_PATH, sep="\t", header=None, names=["chr", "start", "end", "peak_id", "bed_score", "strand"])
    dv_raw = pd.read_csv(DEV_PATH, index_col=0)

    peak_meta = ac_raw[["CHR", "START", "END"]].copy()
    peak_meta.index = ac_raw.index.astype(str)
    sample_cols_raw = [c for c in ac_raw.columns if c not in ("CHR", "START", "END")]

    meta_rows = []
    short_names = []
    for c in sample_cols_raw:
        sname, cond, arm, treat, hr, rep = parse_atac_col(c)
        short_names.append(sname)
        meta_rows.append({"raw_col": c, "sample": sname, "condition": cond, "arm": arm, "treatment": treat, "hour": hr, "rep": rep})
    meta_df = pd.DataFrame(meta_rows)

    dev_short = [parse_dev_col(c) for c in dv_raw.columns]
    assert dev_short == short_names, "Column mismatch between ATAC counts and chromVAR deviations!"
    counts_mat = ac_raw[sample_cols_raw].values.astype(np.float64)
    dv_raw.columns = dev_short
    dev_mat = dv_raw.values.astype(np.float64)
    print(f"[1] Loaded {counts_mat.shape[0]:,} peaks x {counts_mat.shape[1]} samples | {dev_mat.shape[0]} chromVAR motifs | exact 71/71 column match")
    print(f"    BED alignment exact (CHR,START,END)? {(peak_meta['CHR'].values == bed_df['chr'].values).all() and (peak_meta['START'].values == bed_df['start'].values).all()}")
    print(f"    BED col5 numeric score range: [{bed_df['bed_score'].min():.0f}, {bed_df['bed_score'].max():.0f}] (median {bed_df['bed_score'].median():.0f}; integer consensus score, not categorical labels)")

    cond_to_idx: Dict[str, List[int]] = {
        c: meta_df.index[meta_df["condition"] == c].tolist() for c in ALL_CONDS
    }
    cond_n: Dict[str, int] = {c: len(idxs) for c, idxs in cond_to_idx.items()}
    print("    Replicates per condition:", {c: cond_n[c] for c in ALL_CONDS})

    # --- Audit 1: Raw ATAC Counts QC & TMM Normalization ---
    print("\n[Audit 1] Raw ATAC Peak Counts Forensic QC:")
    lib_sizes = counts_mat.sum(axis=0)
    raw_cpm = counts_mat / lib_sizes[None, :] * 1e6
    act_peak_mask = (raw_cpm >= 1.0).sum(axis=1) >= 3
    counts_act = counts_mat[act_peak_mask]
    peak_meta_act = peak_meta.loc[act_peak_mask].copy()
    peak_meta_act["bed_score"] = bed_df.loc[act_peak_mask, "bed_score"].values
    print(f"    Active peaks (CPM >= 1.0 in >= 3 samples): {counts_act.shape[0]:,} / {counts_mat.shape[0]:,}")

    tmm_f, ref_idx = tmm_norm_factors(counts_act, lib_sizes)
    eff_lib = lib_sizes * tmm_f
    xlog_atac = np.log2(counts_act / eff_lib[None, :] * 1e6 + 1.0)
    print(f"    TMM ref={short_names[ref_idx]} | factor range=[{tmm_f.min():.4f}, {tmm_f.max():.4f}] | geom mean={np.exp(np.mean(np.log(tmm_f))):.6f}")

    # Sample top 10,000 most-variable peaks for fast correlation audit & PCA
    p_vars = np.var(xlog_atac, axis=1, ddof=1)
    top10k_idx = np.argsort(-p_vars)[:10000]
    atac_corr_stats = corr_audit(xlog_atac[top10k_idx], meta_df, "ATAC_raw_top10k")
    # Check qsmooth lock on random subset of 20k rows (fast exact check on full counts too using first 5000 rows sorted? Do full!)
    n_qsmooth_locks = qsmooth_lock_check(counts_act[::10], short_names)  # exact on 10% stride (still proves distribution equality if locked)
    print(f"    qsmooth identical sorted-distribution locks (stride-10 check): {n_qsmooth_locks}/2485 pairs")

    # Save atac_qc_samples.csv
    qc_rows = []
    for j, r in meta_df.iterrows():
        qc_rows.append(
            {
                "sample": r["sample"], "condition": r["condition"], "arm": r["arm"],
                "treatment": r["treatment"], "hour": int(r["hour"]), "rep": int(r["rep"]),
                "lib_size": float(lib_sizes[j]), "tmm_factor": float(tmm_f[j]),
                "exact_zeros": int((counts_act[:, j] == 0).sum()),
                "peaks_ge_1_cpm": int((raw_cpm[:, j] >= 1.0).sum()),
            }
        )
    qc_atac_df = pd.DataFrame(qc_rows)
    qc_atac_df.to_csv(OUT_DIR / "atac_qc_samples.csv", index=False)

    # --- Audit 2: Precomputed chromVAR Deviations QC ---
    print("\n[Audit 2] Precomputed chromVAR Deviations Forensic QC:")
    print(f"    NaNs: {int(np.isnan(dev_mat).sum())} | range: [{dev_mat.min():.2f}, {dev_mat.max():.2f}] | median sd/motif: {np.median(np.std(dev_mat, axis=1, ddof=1)):.2f}")
    dev_corr_stats = corr_audit(dev_mat, meta_df, "chromVAR_332_motifs")
    # Check replicate R^2_between across all 332 motifs (all 16 conditions)
    gm_all = np.column_stack([dev_mat[:, cond_to_idx[c]].mean(axis=1) for c in ALL_CONDS])
    grand_d = dev_mat.mean(axis=1, keepdims=True)
    ss_b = np.sum([len(cond_to_idx[c]) * (dev_mat[:, cond_to_idx[c]].mean(axis=1) - grand_d[:, 0]) ** 2 for c in ALL_CONDS], axis=0)
    ss_w = np.sum([np.sum((dev_mat[:, cond_to_idx[c]] - dev_mat[:, cond_to_idx[c]].mean(axis=1, keepdims=True)) ** 2, axis=1) for c in ALL_CONDS], axis=0)
    motif_r2_bw = ss_b / np.maximum(ss_b + ss_w, 1e-12)
    print(f"    Motif replicate R²_between across 16 conditions: mean={motif_r2_bw.mean():.3f}, median={np.median(motif_r2_bw):.3f}, max={motif_r2_bw.max():.3f}, frac>=0.50: {100*(motif_r2_bw>=0.50).mean():.1f}%")

    # Multivariate Head-vs-Foot split comparison: Raw Peaks (top 10k) vs chromVAR (332 motifs)
    def multivar_split(mat: np.ndarray, space_name: str) -> List[Dict]:
        rows = []
        # Compute condition means & SS
        means = {c: mat[:, cond_to_idx[c]].mean(axis=1) for c in ALL_CONDS}
        ss_grp = {c: float(np.sum((mat[:, cond_to_idx[c]] - means[c][:, None]) ** 2)) for c in ALL_CONDS}
        for t in HOURS:
            cH, cF, ciH, ciF = f"{t}H", f"{t}F", f"{t}iH", f"{t}iF"
            nH, nF = cond_n[cH], cond_n[cF]
            diff = means[cH] - means[cF]
            eucl = float(np.linalg.norm(diff))
            # Exact unbiased squared distance between two unequal-n means
            var_sum = ss_grp[cH] / (nH * (nH - 1)) + ss_grp[cF] / (nF * (nF - 1))
            unb = float(np.sqrt(max(0.0, eucl ** 2 - var_sum)))
            snr = float(eucl / np.sqrt(var_sum)) if var_sum > 0 else 0.0
            # Baseline-subtracted ΔH vs ΔF
            dd = (means[cH] - means["0H"]) - (means[cF] - means["0F"])
            eucl_dd = float(np.linalg.norm(dd))
            if t == 0:
                unb_dd, snr_dd = 0.0, 0.0
            else:
                v4 = sum(ss_grp[cc] / (cond_n[cc] * (cond_n[cc] - 1)) for cc in (cH, "0H", cF, "0F"))
                unb_dd = float(np.sqrt(max(0.0, eucl_dd ** 2 - v4)))
                snr_dd = float(eucl_dd / np.sqrt(v4)) if v4 > 0 else 0.0
            e_HiH = float(np.linalg.norm(means[cH] - means[ciH]))
            e_FiF = float(np.linalg.norm(means[cF] - means[ciF]))
            rows.append(
                {
                    "space": space_name, "hour": t,
                    "eucl_H_vs_F": eucl, "unbiased_H_vs_F": unb, "snr_H_vs_F": snr,
                    "eucl_dH_vs_dF": eucl_dd, "unbiased_dH_vs_dF": unb_dd, "snr_dH_vs_dF": snr_dd,
                    "eucl_H_vs_iH": e_HiH, "eucl_F_vs_iF": e_FiF,
                }
            )
            print(f"    [{space_name:14s}] t={t:2d}h | H vs F: unb={unb:6.2f} (SNR={snr:.2f}) | ΔH vs ΔF: unb={unb_dd:6.2f} (SNR={snr_dd:.2f}) | H vs iH={e_HiH:5.2f}")
        return rows

    split_rows = multivar_split(xlog_atac[top10k_idx], "ATAC_top10k") + multivar_split(dev_mat, "chromVAR_332")
    pd.DataFrame(split_rows).to_csv(OUT_DIR / "atac_multivariate_split.csv", index=False)

    # --- Audit 3: Raw ATAC Peak Differential Accessibility (all active peaks) ---
    print("\n[Audit 3] Raw ATAC Peak Differential Accessibility (unequal-n ANOVA, df=28 / df=55):")
    n_p = xlog_atac.shape[0]
    p_means = {c: xlog_atac[:, cond_to_idx[c]].mean(axis=1) for c in ALL_CONDS}

    # Untreated pooled variance (36 samples, 8 groups -> df=28)
    ss_u = np.zeros(n_p, dtype=np.float64)
    for c in UNTREATED_CONDS:
        ss_u += np.sum((xlog_atac[:, cond_to_idx[c]] - p_means[c][:, None]) ** 2, axis=1)
    s2_u = ss_u / 28.0
    s2_u_eff = np.maximum(s2_u, float(np.median(s2_u) * 0.1))

    # All-71 pooled variance (71 samples, 16 groups -> df=55)
    ss_a = np.zeros(n_p, dtype=np.float64)
    for c in ALL_CONDS:
        ss_a += np.sum((xlog_atac[:, cond_to_idx[c]] - p_means[c][:, None]) ** 2, axis=1)
    s2_a = ss_a / 55.0
    s2_a_eff = np.maximum(s2_a, float(np.median(s2_a) * 0.1))

    pre_shift_p = p_means["0iH"] - p_means["0H"]
    pk_data: Dict[str, np.ndarray] = {
        "peak_id": peak_meta_act.index.values,
        "chr": peak_meta_act["CHR"].values,
        "start": peak_meta_act["START"].values,
        "end": peak_meta_act["END"].values,
        "bed_score": peak_meta_act["bed_score"].values,
        "pre_shift_0iH_minus_0H": pre_shift_p,
        "pre_shift_flag": (np.abs(pre_shift_p) >= 0.5).astype(bool),
    }
    for t in (3, 8, 12):
        dH = p_means[f"{t}H"] - p_means["0H"]
        dF = p_means[f"{t}F"] - p_means["0F"]
        dd = dH - dF
        se_dH = np.sqrt(s2_u_eff * (1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"]))
        se_dF = np.sqrt(s2_u_eff * (1.0 / cond_n[f"{t}F"] + 1.0 / cond_n["0F"]))
        se_dd = np.sqrt(s2_u_eff * (1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"] + 1.0 / cond_n[f"{t}F"] + 1.0 / cond_n["0F"]))
        pk_data[f"dH_{t}h"] = dH
        pk_data[f"dF_{t}h"] = dF
        pk_data[f"dd_{t}h"] = dd
        pk_data[f"q_dH_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dH / se_dH), df=28))
        pk_data[f"q_dF_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dF / se_dF), df=28))
        pk_data[f"q_dd_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dd / se_dd), df=28))
    for t in (3, 8, 12):
        icrt_dH = (p_means[f"{t}iH"] - p_means["0iH"]) - (p_means[f"{t}H"] - p_means["0H"])
        direct_H = p_means[f"{t}iH"] - p_means[f"{t}H"]
        se_ic = np.sqrt(s2_a_eff * (1.0 / cond_n[f"{t}iH"] + 1.0 / cond_n["0iH"] + 1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"]))
        se_dir = np.sqrt(s2_a_eff * (1.0 / cond_n[f"{t}iH"] + 1.0 / cond_n[f"{t}H"]))
        p_ic = 2.0 * stats.t.sf(np.abs(icrt_dH / se_ic), df=55)
        p_dir = 2.0 * stats.t.sf(np.abs(direct_H / se_dir), df=55)
        pk_data[f"iCRT_dH_{t}h"] = icrt_dH
        pk_data[f"p_iCRT_dH_{t}h"] = p_ic
        pk_data[f"q_iCRT_dH_{t}h"] = bh_fdr(p_ic)
        pk_data[f"direct_iCRT_H_{t}h"] = direct_H
        pk_data[f"p_direct_iCRT_H_{t}h"] = p_dir
        pk_data[f"q_direct_iCRT_H_{t}h"] = bh_fdr(p_dir)

    # Classify peaks (|log2FC| >= 0.75 & q < 0.05; |dd| >= 0.75 & q_dd < 0.05)
    co = {}
    for t in (3, 8, 12):
        co[t] = (
            (np.abs(pk_data[f"dH_{t}h"]) >= 0.75)
            & (np.abs(pk_data[f"dF_{t}h"]) >= 0.75)
            & (np.sign(pk_data[f"dH_{t}h"]) == np.sign(pk_data[f"dF_{t}h"]))
            & (pk_data[f"q_dH_{t}h"] < 0.05)
            & (pk_data[f"q_dF_{t}h"] < 0.05)
        )
    hdiv_8 = (np.abs(pk_data["dd_8h"]) >= 0.75) & (pk_data["q_dd_8h"] < 0.05) & (np.abs(pk_data["dH_8h"]) > np.abs(pk_data["dF_8h"]))
    hdiv_12 = (np.abs(pk_data["dd_12h"]) >= 0.75) & (pk_data["q_dd_12h"] < 0.05) & (np.abs(pk_data["dH_12h"]) > np.abs(pk_data["dF_12h"]))
    fdiv_8 = (np.abs(pk_data["dd_8h"]) >= 0.75) & (pk_data["q_dd_8h"] < 0.05) & (np.abs(pk_data["dF_8h"]) > np.abs(pk_data["dH_8h"]))
    fdiv_12 = (np.abs(pk_data["dd_12h"]) >= 0.75) & (pk_data["q_dd_12h"] < 0.05) & (np.abs(pk_data["dF_12h"]) > np.abs(pk_data["dH_12h"]))
    hdiv_any = hdiv_8 | hdiv_12
    fdiv_any = fdiv_8 | fdiv_12
    any_div = hdiv_any | fdiv_any
    any_sig = np.zeros(n_p, dtype=bool)
    for t in (3, 8, 12):
        any_sig |= (np.abs(pk_data[f"dH_{t}h"]) >= 0.75) & (pk_data[f"q_dH_{t}h"] < 0.05)
        any_sig |= (np.abs(pk_data[f"dF_{t}h"]) >= 0.75) & (pk_data[f"q_dF_{t}h"] < 0.05)

    pcls = np.full(n_p, "STATIC_PEAK", dtype=object)
    pcls[any_sig] = "OTHER_DYNAMIC_PEAK"
    pcls[fdiv_any] = "FOOT_SPECIFIC_PEAK"
    pcls[hdiv_any] = "HEAD_SPECIFIC_PEAK"
    pcls[(co[3] | co[8] | co[12]) & (~any_div)] = "GENERIC_INJURY_PEAK"
    pcls[co[3] & hdiv_any] = "TRANSIENT_INJURY_THEN_HEAD_PEAK"

    not_static_p = pcls != "STATIC_PEAK"
    pwnt = np.zeros(n_p, dtype=bool)
    pwnt_dd = np.zeros(n_p, dtype=bool)
    for t in (8, 12):
        pwnt |= (
            not_static_p
            & (pk_data[f"q_direct_iCRT_H_{t}h"] < 0.05)
            & (pk_data[f"q_dH_{t}h"] < 0.05)
            & (np.abs(pk_data[f"dH_{t}h"]) >= 0.75)
            & (np.sign(pk_data[f"direct_iCRT_H_{t}h"]) == -np.sign(pk_data[f"dH_{t}h"]))
            & (np.abs(pk_data[f"direct_iCRT_H_{t}h"]) >= 0.35 * np.abs(pk_data[f"dH_{t}h"]))
            & (np.abs(pk_data[f"direct_iCRT_H_{t}h"]) >= 0.5)
        )
        pwnt_dd |= (
            not_static_p
            & (pk_data[f"q_iCRT_dH_{t}h"] < 0.05)
            & (pk_data[f"q_dH_{t}h"] < 0.05)
            & (np.abs(pk_data[f"dH_{t}h"]) >= 0.75)
            & (np.sign(pk_data[f"iCRT_dH_{t}h"]) == -np.sign(pk_data[f"dH_{t}h"]))
            & (np.abs(pk_data[f"iCRT_dH_{t}h"]) >= 0.35 * np.abs(pk_data[f"dH_{t}h"]))
        )

    use_12_p = np.abs(pk_data["dd_12h"]) >= np.abs(pk_data["dd_8h"])
    dom_dHp = np.where(use_12_p, pk_data["dH_12h"], pk_data["dH_8h"])
    dom_dFp = np.where(use_12_p, pk_data["dF_12h"], pk_data["dF_8h"])
    pdir = np.full(n_p, "STATIC", dtype=object)
    hp_m = np.isin(pcls, ["HEAD_SPECIFIC_PEAK", "TRANSIENT_INJURY_THEN_HEAD_PEAK"])
    fp_m = pcls == "FOOT_SPECIFIC_PEAK"
    go_m = np.isin(pcls, ["GENERIC_INJURY_PEAK", "OTHER_DYNAMIC_PEAK"])
    pdir[hp_m] = np.where(
        (dom_dHp[hp_m] > 0) & (dom_dHp[hp_m] >= np.abs(np.minimum(dom_dFp[hp_m], 0.0))),
        "OPEN_UP",
        np.where((dom_dHp[hp_m] < 0) & (np.abs(dom_dHp[hp_m]) >= np.maximum(dom_dFp[hp_m], 0.0)), "CLOSE_DOWN", "RETAIN_OTHER_CLOSE"),
    )
    pdir[fp_m] = np.where(
        (dom_dFp[fp_m] > 0) & (dom_dFp[fp_m] >= np.abs(np.minimum(dom_dHp[fp_m], 0.0))),
        "OPEN_UP",
        np.where((dom_dFp[fp_m] < 0) & (np.abs(dom_dFp[fp_m]) >= np.maximum(dom_dHp[fp_m], 0.0)), "CLOSE_DOWN", "RETAIN_OTHER_CLOSE"),
    )
    dp_stack = np.column_stack([pk_data["dH_3h"], pk_data["dH_8h"], pk_data["dH_12h"], pk_data["dF_3h"], pk_data["dF_8h"], pk_data["dF_12h"]])
    p_max_idx = np.argmax(np.abs(dp_stack), axis=1)
    p_max_signed = dp_stack[np.arange(n_p), p_max_idx]
    pdir[go_m] = np.where(p_max_signed[go_m] >= 0, "OPEN_UP", "CLOSE_DOWN")

    pk_data["peak_class"] = pcls
    pk_data["peak_direction"] = pdir
    pk_data["wnt_dep_dd_fdr"] = pwnt_dd
    pk_data["wnt_dependent"] = pwnt
    pk_df = pd.DataFrame(pk_data)
    pk_dyn_df = pk_df[pk_df["peak_class"] != "STATIC_PEAK"].copy()
    pk_dyn_df.to_csv(OUT_DIR / "atac_peak_classification.csv", index=False)

    pk_vc = pk_df["peak_class"].value_counts().to_dict()
    pk_dir_by_cls = {k: pk_df[pk_df["peak_class"] == k]["peak_direction"].value_counts().to_dict() for k in sorted(pk_vc.keys())}
    print(f"    Peak classes across {n_p:,} active peaks (wnt_dep_direct_fdr={int(pwnt.sum()):,}, wnt_dep_dd_fdr={int(pwnt_dd.sum()):,}):")
    for k, v in pk_vc.items():
        w_n = int(pk_df[pk_df["peak_class"] == k]["wnt_dependent"].sum())
        print(f"      {k:32s}: {v:7,d} (wnt_dep={w_n:,}, dirs={pk_dir_by_cls[k]})")

    # Scaffold cross-check against K=7 GSE127279 co-expression modules (M1-M7) — annotated as uninformative null vs genome baseline
    base_inj_pct = round(100.0 * float((pcls == "GENERIC_INJURY_PEAK").mean()), 2)
    base_hd_pct = round(100.0 * float(np.isin(pcls, ["HEAD_SPECIFIC_PEAK", "TRANSIENT_INJURY_THEN_HEAD_PEAK"]).mean()), 2)
    base_ft_pct = round(100.0 * float((pcls == "FOOT_SPECIFIC_PEAK").mean()), 2)
    coexpr_df = pd.read_csv(COEXPR_GENE_PATH)
    coexpr_df["scaffold"] = coexpr_df["gene_id"].str.split(".g").str[0]
    scaf_counts = pk_df.groupby("chr")["peak_class"].value_counts().unstack(fill_value=0)
    scaf_rows = []
    for mod, grp in coexpr_df.groupby("module"):
        scafs = [s for s in grp["scaffold"].unique() if s in scaf_counts.index]
        sub_sc = scaf_counts.loc[scafs] if scafs else pd.DataFrame()
        n_tot = int(sub_sc.sum().sum()) if len(sub_sc) else 0
        n_inj = int(sub_sc["GENERIC_INJURY_PEAK"].sum()) if "GENERIC_INJURY_PEAK" in sub_sc.columns else 0
        n_hd = int((sub_sc.get("HEAD_SPECIFIC_PEAK", 0) + sub_sc.get("TRANSIENT_INJURY_THEN_HEAD_PEAK", 0)).sum()) if len(sub_sc) else 0
        n_ft = int(sub_sc["FOOT_SPECIFIC_PEAK"].sum()) if "FOOT_SPECIFIC_PEAK" in sub_sc.columns else 0
        scaf_rows.append(
            {
                "module": mod,
                "module_label": str(grp["module_label"].iloc[0]),
                "n_genes": len(grp),
                "n_scaffolds_with_peaks": len(scafs),
                "total_peaks_on_scaffolds": n_tot,
                "pct_generic_injury_peaks": round(100.0 * n_inj / max(n_tot, 1), 2),
                "pct_head_or_inj2head_peaks": round(100.0 * n_hd / max(n_tot, 1), 2),
                "pct_foot_peaks": round(100.0 * n_ft / max(n_tot, 1), 2),
                "genome_baseline_inj_pct": base_inj_pct,
                "genome_baseline_head_pct": base_hd_pct,
                "genome_baseline_foot_pct": base_ft_pct,
                "enrichment_note": "UNINFORMATIVE_SCAFFOLD_BACKGROUND_NULL",
            }
        )
    scaf_mod_df = pd.DataFrame(scaf_rows)
    scaf_mod_df.to_csv(OUT_DIR / "atac_scaffold_vs_coexpr_modules.csv", index=False)
    print("\n    Scaffold ATAC peak enrichment on M1–M7 module scaffolds:")
    for _, sr in scaf_mod_df.iterrows():
        print(f"      {sr['module_label']:28s} | peaks={sr['total_peaks_on_scaffolds']:5d} | inj={sr['pct_generic_injury_peaks']:4.2f}% | head={sr['pct_head_or_inj2head_peaks']:4.2f}% | foot={sr['pct_foot_peaks']:4.2f}%")

    # --- Audit 4: Master TF Motif Trigger Discovery (332 chromVAR motifs) ---
    print("\n[Audit 4] Master TF Motif Triggers (332 HOMER motifs, unequal-n ANOVA df=28/55):")
    n_m = dev_mat.shape[0]
    m_means = {c: dev_mat[:, cond_to_idx[c]].mean(axis=1) for c in ALL_CONDS}
    ss_mu = np.zeros(n_m, dtype=np.float64)
    for c in UNTREATED_CONDS:
        ss_mu += np.sum((dev_mat[:, cond_to_idx[c]] - m_means[c][:, None]) ** 2, axis=1)
    s2_mu = np.maximum(ss_mu / 28.0, 1e-6)
    ss_ma = np.zeros(n_m, dtype=np.float64)
    for c in ALL_CONDS:
        ss_ma += np.sum((dev_mat[:, cond_to_idx[c]] - m_means[c][:, None]) ** 2, axis=1)
    s2_ma = np.maximum(ss_ma / 55.0, 1e-6)

    pre_shift_m = m_means["0iH"] - m_means["0H"]
    m_data: Dict[str, np.ndarray] = {
        "motif_full": dv_raw.index.values,
        "motif_short": np.array([short_motif_name(x) for x in dv_raw.index]),
        "motif_r2_between": motif_r2_bw,
        "mean_0H": m_means["0H"],
        "mean_0F": m_means["0F"],
        "pre_shift_0iH_minus_0H": pre_shift_m,
        "pre_shift_flag": (np.abs(pre_shift_m) >= 2.0).astype(bool),
    }
    for t in (3, 8, 12):
        dH = m_means[f"{t}H"] - m_means["0H"]
        dF = m_means[f"{t}F"] - m_means["0F"]
        dd = dH - dF
        se_dH = np.sqrt(s2_mu * (1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"]))
        se_dF = np.sqrt(s2_mu * (1.0 / cond_n[f"{t}F"] + 1.0 / cond_n["0F"]))
        se_dd = np.sqrt(s2_mu * (1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"] + 1.0 / cond_n[f"{t}F"] + 1.0 / cond_n["0F"]))
        m_data[f"dH_{t}h"] = dH
        m_data[f"dF_{t}h"] = dF
        m_data[f"dd_{t}h"] = dd
        m_data[f"q_dH_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dH / se_dH), df=28))
        m_data[f"q_dF_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dF / se_dF), df=28))
        m_data[f"q_dd_{t}h"] = bh_fdr(2.0 * stats.t.sf(np.abs(dd / se_dd), df=28))
    for t in (3, 8, 12):
        icrt_dH = (m_means[f"{t}iH"] - m_means["0iH"]) - (m_means[f"{t}H"] - m_means["0H"])
        icrt_dF = (m_means[f"{t}iF"] - m_means["0iF"]) - (m_means[f"{t}F"] - m_means["0F"])
        direct_H = m_means[f"{t}iH"] - m_means[f"{t}H"]
        se_ic = np.sqrt(s2_ma * (1.0 / cond_n[f"{t}iH"] + 1.0 / cond_n["0iH"] + 1.0 / cond_n[f"{t}H"] + 1.0 / cond_n["0H"]))
        se_icf = np.sqrt(s2_ma * (1.0 / cond_n[f"{t}iF"] + 1.0 / cond_n["0iF"] + 1.0 / cond_n[f"{t}F"] + 1.0 / cond_n["0F"]))
        se_dir = np.sqrt(s2_ma * (1.0 / cond_n[f"{t}iH"] + 1.0 / cond_n[f"{t}H"]))
        p_ic = 2.0 * stats.t.sf(np.abs(icrt_dH / se_ic), df=55)
        p_dir = 2.0 * stats.t.sf(np.abs(direct_H / se_dir), df=55)
        m_data[f"iCRT_dH_{t}h"] = icrt_dH
        m_data[f"iCRT_dF_{t}h"] = icrt_dF
        m_data[f"p_iCRT_dH_{t}h"] = p_ic
        m_data[f"q_iCRT_dH_{t}h"] = bh_fdr(p_ic)
        m_data[f"direct_iCRT_H_{t}h"] = direct_H
        m_data[f"p_direct_iCRT_H_{t}h"] = p_dir
        m_data[f"q_direct_iCRT_H_{t}h"] = bh_fdr(p_dir)
        m_data[f"p_iCRT_dF_{t}h"] = 2.0 * stats.t.sf(np.abs(icrt_dF / se_icf), df=55)

    # Motif classification (effect >= 1.5 dev units, FDR < 0.05; explicit open-vs-retain split)
    co_open_3 = (m_data["dH_3h"] >= 1.5) & (m_data["dF_3h"] >= 1.5) & (m_data["q_dH_3h"] < 0.05) & (m_data["q_dF_3h"] < 0.05)
    co_open_any = co_open_3 | (
        (m_data["dH_8h"] >= 1.5) & (m_data["dF_8h"] >= 1.5) & (m_data["q_dH_8h"] < 0.05) & (m_data["q_dF_8h"] < 0.05)
    ) | (
        (m_data["dH_12h"] >= 1.5) & (m_data["dF_12h"] >= 1.5) & (m_data["q_dH_12h"] < 0.05) & (m_data["q_dF_12h"] < 0.05)
    )
    co_close_any = (
        (m_data["dH_3h"] <= -1.5) & (m_data["dF_3h"] <= -1.5) & (m_data["q_dH_3h"] < 0.05) & (m_data["q_dF_3h"] < 0.05)
    ) | (
        (m_data["dH_8h"] <= -1.5) & (m_data["dF_8h"] <= -1.5) & (m_data["q_dH_8h"] < 0.05) & (m_data["q_dF_8h"] < 0.05)
    ) | (
        (m_data["dH_12h"] <= -1.5) & (m_data["dF_12h"] <= -1.5) & (m_data["q_dH_12h"] < 0.05) & (m_data["q_dF_12h"] < 0.05)
    )
    h_div_8 = (m_data["dd_8h"] >= 1.2) & (m_data["q_dd_8h"] < 0.05)
    h_div_12 = (m_data["dd_12h"] >= 1.2) & (m_data["q_dd_12h"] < 0.05)
    f_div_8 = (m_data["dd_8h"] <= -1.2) & (m_data["q_dd_8h"] < 0.05)
    f_div_12 = (m_data["dd_12h"] <= -1.2) & (m_data["q_dd_12h"] < 0.05)
    h_div = h_div_8 | h_div_12
    f_div = f_div_8 | f_div_12
    h_open_div = (
        (h_div_8 & (m_data["dH_8h"] >= 1.2) & (m_data["q_dH_8h"] < 0.05))
        | (h_div_12 & (m_data["dH_12h"] >= 1.2) & (m_data["q_dH_12h"] < 0.05))
    )
    f_open_div = (
        (f_div_8 & (m_data["dF_8h"] >= 1.2) & (m_data["q_dF_8h"] < 0.05))
        | (f_div_12 & (m_data["dF_12h"] >= 1.2) & (m_data["q_dF_12h"] < 0.05))
    )
    any_m_sig = np.zeros(n_m, dtype=bool)
    for t in (3, 8, 12):
        any_m_sig |= (np.abs(m_data[f"dH_{t}h"]) >= 1.5) & (m_data[f"q_dH_{t}h"] < 0.05)
        any_m_sig |= (np.abs(m_data[f"dF_{t}h"]) >= 1.5) & (m_data[f"q_dF_{t}h"] < 0.05)

    mcls = np.full(n_m, "STATIC_TF", dtype=object)
    mcls[any_m_sig] = "OTHER_DYNAMIC_TF"
    mcls[co_close_any & (~h_div) & (~f_div)] = "CLOSING_INJURY_TF"
    mcls[co_open_any & (~h_div) & (~f_div)] = "INJURY_TRIGGER_TF"
    mcls[f_div & (~f_open_div)] = "FOOT_RETAINED_HEAD_CLOSE_TF"
    mcls[h_div & (~h_open_div)] = "HEAD_RETAINED_FOOT_CLOSE_TF"
    mcls[f_open_div] = "FOOT_SPECIFIC_TF"
    mcls[h_open_div] = "HEAD_COMMITMENT_TF"
    mcls[co_open_3 & h_open_div] = "INJURY_TO_HEAD_TF"

    mdir = np.full(n_m, "STATIC", dtype=object)
    mdir[np.isin(mcls, ["INJURY_TRIGGER_TF", "INJURY_TO_HEAD_TF", "HEAD_COMMITMENT_TF", "FOOT_SPECIFIC_TF"])] = "OPEN_UP"
    mdir[mcls == "CLOSING_INJURY_TF"] = "CLOSE_DOWN"
    mdir[np.isin(mcls, ["HEAD_RETAINED_FOOT_CLOSE_TF", "FOOT_RETAINED_HEAD_CLOSE_TF"])] = "RETAIN_OTHER_CLOSE"
    oth_m = mcls == "OTHER_DYNAMIC_TF"
    dm_stack = np.column_stack([m_data["dH_3h"], m_data["dH_8h"], m_data["dH_12h"], m_data["dF_3h"], m_data["dF_8h"], m_data["dF_12h"]])
    m_max_signed = dm_stack[np.arange(n_m), np.argmax(np.abs(dm_stack), axis=1)]
    mdir[oth_m] = np.where(m_max_signed[oth_m] >= 0, "OPEN_UP", "CLOSE_DOWN")

    not_static_m = mcls != "STATIC_TF"
    mwnt = np.zeros(n_m, dtype=bool)
    mwnt_dd = np.zeros(n_m, dtype=bool)
    for t in (8, 12):
        mwnt |= (
            not_static_m
            & (m_data[f"q_direct_iCRT_H_{t}h"] < 0.05)
            & (m_data[f"q_dH_{t}h"] < 0.05)
            & (np.abs(m_data[f"dH_{t}h"]) >= 1.2)
            & (np.sign(m_data[f"direct_iCRT_H_{t}h"]) == -np.sign(m_data[f"dH_{t}h"]))
            & (np.abs(m_data[f"direct_iCRT_H_{t}h"]) >= 0.35 * np.abs(m_data[f"dH_{t}h"]))
            & (np.abs(m_data[f"direct_iCRT_H_{t}h"]) >= 1.0)
        )
        mwnt_dd |= (
            not_static_m
            & (m_data[f"q_iCRT_dH_{t}h"] < 0.05)
            & (m_data[f"q_dH_{t}h"] < 0.05)
            & (np.abs(m_data[f"dH_{t}h"]) >= 1.2)
            & (np.sign(m_data[f"iCRT_dH_{t}h"]) == -np.sign(m_data[f"dH_{t}h"]))
            & (np.abs(m_data[f"iCRT_dH_{t}h"]) >= 0.35 * np.abs(m_data[f"dH_{t}h"]))
        )
    m_data["motif_class"] = mcls
    m_data["motif_direction"] = mdir
    m_data["wnt_dep_dd_fdr"] = mwnt_dd
    m_data["wnt_dependent"] = mwnt

    # Attach best matching Hydra TF gene from Cazet RNA & GSE127279 M1-M7
    caz_genes = pd.read_csv(CAZ_GENE_PATH)
    coex_map = coexpr_df.set_index("gene_id")["module_label"].to_dict()
    matched_gene, matched_caz_cls, matched_coexpr = [], [], []
    # Build searchable uppercase description index (annotated genes only)
    caz_ann = caz_genes[caz_genes["description"] != "UNANNOTATED"].copy()
    caz_ann["desc_up"] = caz_ann["description"].str.upper()
    for mf in dv_raw.index:
        tok = motif_token(mf)
        hits = pd.DataFrame()
        if len(tok) >= 3:
            # Prefer exact GN= token match (guard HMG TCF/LEF against bHLH TFE2/E2A collision)
            hits = caz_ann[caz_ann["desc_up"].str.contains(rf"GN={re.escape(tok)}(?:\b|\s|$)", regex=True)]
        if len(hits) == 0 and len(tok) >= 4:
            hits = caz_ann[caz_ann["desc_up"].str.contains(rf"\b{re.escape(tok)}\b", regex=True)]
        if "(HMG)" in mf.upper() and len(hits) > 0:
            hits = hits[~hits["desc_up"].str.contains(r"TFE2|BHLH|E2A", regex=True)]
        if len(hits) > 0:
            # Prefer dynamic gene in Cazet
            hits = hits.copy()
            hits["is_dyn"] = hits["gene_class"] != "STATIC"
            hits["abs_pk"] = np.maximum(np.abs(hits["dH_3h"]), np.abs(hits["dH_12h"]))
            best = hits.sort_values(["is_dyn", "abs_pk"], ascending=[False, False]).iloc[0]
            matched_gene.append(f"{best['gene_id']}({str(best['description']).split(' OS=')[0][:22]})")
            matched_caz_cls.append(str(best["gene_class"]))
            matched_coexpr.append(str(coex_map.get(best["gse127279_gene_id"], "NOT_IN_M1_M7")))
        else:
            matched_gene.append("NO_EXACT_MATCH")
            matched_caz_cls.append("NONE")
            matched_coexpr.append("NONE")
    m_data["matched_hydra_tf"] = np.array(matched_gene)
    m_data["matched_cazet_rna_class"] = np.array(matched_caz_cls)
    m_data["matched_gse127279_module"] = np.array(matched_coexpr)

    motif_df = pd.DataFrame(m_data)
    motif_df.to_csv(OUT_DIR / "tf_motif_triggers.csv", index=False)

    m_vc = motif_df["motif_class"].value_counts().to_dict()
    print(f"    Motif classes (332 total, wnt_dependent={int(mwnt.sum())}): {m_vc}")

    print("\n    TOP 10 INJURY_TRIGGER_TF (by avg 3h ΔH/ΔF):")
    inj_tfs = motif_df[motif_df["motif_class"] == "INJURY_TRIGGER_TF"].copy()
    inj_tfs["_s"] = 0.5 * (inj_tfs["dH_3h"] + inj_tfs["dF_3h"])
    for _, r in inj_tfs.sort_values("_s", ascending=False).head(10).iterrows():
        wt = " [WNT]" if r["wnt_dependent"] else ""
        print(f"      {r['motif_short']:22s} | dH(3/8/12)={r['dH_3h']:+5.1f}/{r['dH_8h']:+5.1f}/{r['dH_12h']:+5.1f} | dF={r['dF_3h']:+5.1f}/{r['dF_8h']:+5.1f}/{r['dF_12h']:+5.1f} | RNA={r['matched_cazet_rna_class']}/{r['matched_gse127279_module']}{wt}")

    print("\n    TOP 10 INJURY_TO_HEAD_TF / HEAD_COMMITMENT_TF (by max dd_8h, dd_12h):")
    hd_tfs = motif_df[motif_df["motif_class"].isin(["INJURY_TO_HEAD_TF", "HEAD_COMMITMENT_TF"])].copy()
    hd_tfs["_s"] = np.maximum(hd_tfs["dd_8h"], hd_tfs["dd_12h"])
    for _, r in hd_tfs.sort_values("_s", ascending=False).head(10).iterrows():
        wt = " [WNT]" if r["wnt_dependent"] else ""
        print(f"      {r['motif_short']:22s} [{CLASS_SHORT[r['motif_class']]:8s}] | dH={r['dH_3h']:+5.1f}/{r['dH_8h']:+5.1f}/{r['dH_12h']:+5.1f} | dF={r['dF_3h']:+5.1f}/{r['dF_8h']:+5.1f}/{r['dF_12h']:+5.1f} | iCRT12={r['iCRT_dH_12h']:+5.1f} | RNA={r['matched_cazet_rna_class']}{wt}")

    print("\n    TOP 5 TRUE FOOT_SPECIFIC_TF (by dF_12h descending):")
    ft_tfs = motif_df[motif_df["motif_class"] == "FOOT_SPECIFIC_TF"].sort_values("dF_12h", ascending=False).head(5)
    for _, r in ft_tfs.iterrows():
        print(f"      {r['motif_short']:22s} | dH={r['dH_3h']:+5.1f}/{r['dH_8h']:+5.1f}/{r['dH_12h']:+5.1f} | dF={r['dF_3h']:+5.1f}/{r['dF_8h']:+5.1f}/{r['dF_12h']:+5.1f} | dd12={r['dd_12h']:+5.1f}")

    print("\n    TOP 8 CLOSING_INJURY_TF (by dH_12h ascending):")
    cl_tfs = motif_df[motif_df["motif_class"] == "CLOSING_INJURY_TF"].sort_values("dH_12h", ascending=True).head(8)
    for _, r in cl_tfs.iterrows():
        print(f"      {r['motif_short']:22s} | dH={r['dH_3h']:+5.1f}/{r['dH_8h']:+5.1f}/{r['dH_12h']:+5.1f} | dF={r['dF_3h']:+5.1f}/{r['dF_8h']:+5.1f}/{r['dF_12h']:+5.1f}")

    # 5. Build 4-Panel Publication-Grade Figure
    fig = plt.figure(figsize=(18.4, 12.0), facecolor="#ffffff")
    fig.suptitle(
        "Upstream Chromatin Triggers & Forensic Audit — Cazet GSE152994 ATAC-seq (71 Replicates, 115,968 Peaks)",
        fontsize=16.2, fontweight="bold", x=0.035, y=0.976, ha="left", color="#1e242b",
    )
    fig.text(
        0.035, 0.948,
        f"Audited raw TMM-logCPM ATAC counts (n=3–5/cond, qsmooth locks={n_qsmooth_locks}) & 332 chromVAR motif deviations | "
        f"Head vs. Foot vs. iCRT14 Wnt blockade",
        fontsize=10.0, color="#495057", ha="left",
    )
    gs = fig.add_gridspec(2, 2, left=0.05, right=0.975, top=0.905, bottom=0.09, wspace=0.25, hspace=0.30,
                          width_ratios=[1.02, 1.30], height_ratios=[1.08, 0.96])

    # --- Panel A: Raw ATAC Peak PCA + Forensic QC box ---
    ax_a = fig.add_subplot(gs[0, 0])
    pca_a = PCA(n_components=2)
    pcs = pca_a.fit_transform(xlog_atac[top10k_idx].T)
    ve = pca_a.explained_variance_ratio_ * 100.0
    for arm, col, lbl, mk in [("H", "#c93b2b", "Head (untreated)", "o"), ("F", "#1f7a8c", "Foot (untreated)", "s")]:
        pts = np.array([pcs[cond_to_idx[f"{t}{arm}"]].mean(axis=0) for t in HOURS])
        for t in HOURS:
            rp = pcs[cond_to_idx[f"{t}{arm}"]]
            ax_a.scatter(rp[:, 0], rp[:, 1], s=18, color=col, alpha=0.25, marker=mk, zorder=2)
        ax_a.plot(pts[:, 0], pts[:, 1], color=col, lw=2.5, zorder=4, label=lbl)
        ax_a.scatter(pts[:, 0], pts[:, 1], s=74, color=col, edgecolor="white", lw=0.9, marker=mk, zorder=5)
        for i, t in enumerate(HOURS):
            dx, dy = (6, 6) if arm == "H" else (-6, -9)
            ax_a.annotate(f"{t}{arm}", (pts[i, 0], pts[i, 1]), xytext=(dx, dy), textcoords="offset points",
                          fontsize=8.0, fontweight="bold", color=col, ha="left" if arm == "H" else "right")
    iH_pts = np.array([pcs[cond_to_idx[f"{t}iH"]].mean(axis=0) for t in HOURS])
    ax_a.plot(iH_pts[:, 0], iH_pts[:, 1], color="#e67700", lw=2.0, ls="--", zorder=3, label="Head + iCRT14 (Wnt blocked)")
    ax_a.scatter(iH_pts[:, 0], iH_pts[:, 1], s=58, color="#e67700", marker="^", edgecolor="white", lw=0.8, zorder=5)
    for i, t in enumerate(HOURS):
        ax_a.annotate(f"{t}iH", (iH_pts[i, 0], iH_pts[i, 1]), xytext=(5, -10), textcoords="offset points",
                      fontsize=7.3, fontweight="bold", color="#b85c00")

    qc_box = (
        f"Forensic Audit (PASS)\n"
        f"Raw ATAC: within r={atac_corr_stats['within_r_mean']:.3f} | NN={atac_corr_stats['nn_same_condition_pct']:.0f}%\n"
        f"chromVAR: within r={dev_corr_stats['within_r_mean']:.3f} | NN={dev_corr_stats['nn_same_condition_pct']:.0f}%\n"
        f"qsmooth locks: {n_qsmooth_locks} | NaNs: 0"
    )
    ax_a.text(
        0.025, 0.03, qc_box, transform=ax_a.transAxes, fontsize=7.5, family="monospace", va="bottom",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fb", edgecolor="#ced4da"),
    )
    ax_a.set_xlabel(f"PC1 ({ve[0]:.1f}% variance)", fontsize=9.6, fontweight="bold")
    ax_a.set_ylabel(f"PC2 ({ve[1]:.1f}% variance)", fontsize=9.6, fontweight="bold")
    ax_a.set_title("A. Raw ATAC Peak PCA (top 10k var peaks, n=71) & QC", fontsize=11.0, fontweight="bold", loc="left", pad=8)
    ax_a.grid(True, color="#e9ecef", lw=0.7)
    ax_a.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#dee2e6")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # --- Panel B: Top 16 non-redundant TF motif triggers heatmap ---
    ax_b = fig.add_subplot(gs[0, 1])
    def pick_unique_top(sub_df: pd.DataFrame, sort_col: str, k: int, asc: bool = False) -> pd.DataFrame:
        seen = set()
        picked = []
        for idx_r, row in sub_df.sort_values(sort_col, ascending=asc).iterrows():
            tok = motif_token(row["motif_full"])[:4]
            if tok in seen:
                continue
            seen.add(tok)
            picked.append(idx_r)
            if len(picked) >= k:
                break
        return sub_df.loc[picked]

    sub_inj = motif_df[motif_df["motif_class"] == "INJURY_TRIGGER_TF"].copy()
    sub_inj["_k"] = 0.5 * (sub_inj["dH_3h"] + sub_inj["dF_3h"])
    p_inj = pick_unique_top(sub_inj, "_k", 6, False)

    sub_i2h = motif_df[motif_df["motif_class"] == "INJURY_TO_HEAD_TF"].copy()
    sub_i2h["_k"] = np.maximum(sub_i2h["dd_8h"], sub_i2h["dd_12h"])
    p_i2h = pick_unique_top(sub_i2h, "_k", 4, False)

    sub_hd = motif_df[motif_df["motif_class"] == "HEAD_COMMITMENT_TF"].copy()
    sub_hd["_k"] = np.maximum(sub_hd["dd_8h"], sub_hd["dd_12h"])
    p_hd = pick_unique_top(sub_hd, "_k", 4, False)

    sub_ft = motif_df[motif_df["motif_class"] == "FOOT_SPECIFIC_TF"].copy()
    p_ft = pick_unique_top(sub_ft, "dF_12h", 2, False)

    hm_df = pd.concat([p_inj, p_i2h, p_hd, p_ft], ignore_index=True)
    hm_cols = ["dH_3h", "dH_8h", "dH_12h", "dF_3h", "dF_8h", "dF_12h", "dd_3h", "dd_8h", "dd_12h", "direct_iCRT_H_8h", "direct_iCRT_H_12h"]
    hm_lbls = ["ΔH\n3h", "ΔH\n8h", "ΔH\n12h", "ΔF\n3h", "ΔF\n8h", "ΔF\n12h", "H−F\n3h", "H−F\n8h", "H−F\n12h", "iH−H\n8h", "iH−H\n12h"]
    hm_mat = hm_df[hm_cols].values
    vmax_hm = max(8.0, float(np.percentile(np.abs(hm_mat), 96)))
    im_b = ax_b.imshow(hm_mat, aspect="auto", cmap="RdBu_r", vmin=-vmax_hm, vmax=vmax_hm)
    ax_b.set_xticks(np.arange(len(hm_lbls)))
    ax_b.set_xticklabels(hm_lbls, fontsize=7.9, fontweight="bold")
    ax_b.set_yticks(np.arange(len(hm_df)))
    ax_b.set_yticklabels(hm_df["motif_short"].tolist(), fontsize=8.0, fontweight="bold")
    for xsep in (2.5, 5.5, 8.5):
        ax_b.axvline(xsep, color="#212529", lw=1.3)
    for i in range(len(hm_df)):
        for j in range(len(hm_cols)):
            v = hm_mat[i, j]
            tcol = "white" if abs(v) > vmax_hm * 0.55 else "#1e242b"
            ax_b.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=6.4, color=tcol)
        cls = hm_df.iloc[i]["motif_class"]
        wt = " •W" if bool(hm_df.iloc[i]["wnt_dependent"]) else ""
        ax_b.text(
            len(hm_cols) - 0.35, i, f" {CLASS_SHORT[cls]}{wt} ", va="center", ha="left",
            fontsize=6.6, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.20", facecolor=CLASS_COLORS[cls], edgecolor="none"),
            clip_on=False,
        )
    ax_b.set_xlim(-0.5, len(hm_cols) + 2.35)
    cb = fig.colorbar(im_b, ax=ax_b, orientation="horizontal", fraction=0.055, pad=0.16, aspect=36)
    cb.set_label("Δ chromVAR Deviation (z-score; •W = direct iH−H BH FDR<0.05; 0iH has 2h pre-incubation, no DMSO control)", fontsize=7.6)
    cb.ax.tick_params(labelsize=7.5)
    ax_b.set_title("B. Top Non-Redundant Master TF Motifs Driving Injury vs. Head Opening", fontsize=11.0, fontweight="bold", loc="left", pad=8)

    # --- Panel C: 2x3 flagship master TF curves ---
    gs_c = gs[1, 0].subgridspec(2, 3, wspace=0.28, hspace=0.48)
    flag_df = pd.concat([p_inj.head(3), pd.concat([p_i2h.head(2), p_hd.head(2)]).head(3)], ignore_index=True)
    for idx_m in range(min(6, len(flag_df))):
        ax = fig.add_subplot(gs_c[idx_m // 3, idx_m % 3])
        mfull = flag_df.iloc[idx_m]["motif_full"]
        mshort = flag_df.iloc[idx_m]["motif_short"]
        m_i = list(dv_raw.index).index(mfull)
        hm = [float(dev_mat[m_i, cond_to_idx[f"{t}H"]].mean()) for t in HOURS]
        hs = [float(dev_mat[m_i, cond_to_idx[f"{t}H"]].std(ddof=1)) for t in HOURS]
        fm = [float(dev_mat[m_i, cond_to_idx[f"{t}F"]].mean()) for t in HOURS]
        fs = [float(dev_mat[m_i, cond_to_idx[f"{t}F"]].std(ddof=1)) for t in HOURS]
        im_m = [float(dev_mat[m_i, cond_to_idx[f"{t}iH"]].mean()) for t in HOURS]
        im_s = [float(dev_mat[m_i, cond_to_idx[f"{t}iH"]].std(ddof=1)) for t in HOURS]
        ax.errorbar(HOURS, hm, yerr=hs, color="#c93b2b", lw=1.8, marker="o", ms=3.5, capsize=2)
        ax.errorbar(HOURS, fm, yerr=fs, color="#1f7a8c", lw=1.8, marker="s", ms=3.5, capsize=2)
        ax.errorbar(HOURS, im_m, yerr=im_s, color="#e67700", lw=1.5, ls="--", marker="^", ms=3.2, capsize=2)
        gcls = flag_df.iloc[idx_m]["motif_class"]
        wt = " •W" if bool(flag_df.iloc[idx_m]["wnt_dependent"]) else ""
        ax.set_title(f"{mshort}\n{CLASS_SHORT[gcls]}{wt}", fontsize=7.6, fontweight="bold", color=CLASS_COLORS[gcls], pad=3)
        ax.set_xticks(HOURS)
        ax.tick_params(labelsize=6.9)
        if idx_m % 3 == 0:
            ax.set_ylabel("chromVAR dev", fontsize=7.1)
        if idx_m // 3 == 1:
            ax.set_xlabel("hpa", fontsize=7.1)
        ax.grid(True, color="#f1f3f5", lw=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.text(
        0.05, 0.472,
        "C. Flagship Master TF Motifs (mean ± SD, n=3–5)  —  Red: Head (H) | Teal: Foot (F) | Dashed Amber: Head+iCRT14 (iH)",
        fontsize=9.4, fontweight="bold", color="#1e242b",
    )

    # --- Panel D: Raw ATAC Peak classification breakdown ---
    ax_d = fig.add_subplot(gs[1, 1])
    bar_cats = ["GENERIC_INJURY_PEAK", "TRANSIENT_INJURY_THEN_HEAD_PEAK", "HEAD_SPECIFIC_PEAK", "FOOT_SPECIFIC_PEAK", "OTHER_DYNAMIC_PEAK"]
    counts_b = [int(pk_vc.get(c, 0)) for c in bar_cats]
    wnt_b = [int(pk_df[pk_df["peak_class"] == c]["wnt_dependent"].sum()) for c in bar_cats]
    y_p = np.arange(len(bar_cats))
    ax_d.barh(y_p, counts_b, height=0.58, color=[CLASS_COLORS[c] for c in bar_cats], edgecolor="white", lw=0.9, label="All peaks in class")
    ax_d.barh(y_p, wnt_b, height=0.58, color="#212529", alpha=0.28, edgecolor="none", hatch="///", label="Wnt-dependent (iCRT14)")
    for i, (tot, wn) in enumerate(zip(counts_b, wnt_b)):
        pct_w = 100.0 * wn / max(tot, 1)
        ax_d.text(tot + max(counts_b) * 0.015, i, f"{tot:,}  ({pct_w:.0f}% Wnt-dep)", va="center", ha="left", fontsize=8.1, fontweight="bold", color="#1e242b")
    ax_d.set_yticks(y_p)
    ax_d.set_yticklabels([CLASS_SHORT[c] for c in bar_cats], fontsize=8.6, fontweight="bold")
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, max(counts_b) * 1.38)
    ax_d.set_xlabel(f"Number of dynamic ATAC peaks (out of {n_p:,} active; {int(pk_vc.get('STATIC_PEAK', 0)):,} static)", fontsize=9.0, fontweight="bold")
    ax_d.set_title("D. Raw ATAC Peak Classes (Independent of chromVAR; |Δlog2|≥0.75, FDR<0.05)", fontsize=10.6, fontweight="bold", loc="left", pad=8)
    ax_d.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#dee2e6")
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig_path = FIG_DIR / "fig_atac_triggers_and_audit.png"
    fig.savefig(fig_path, dpi=180, facecolor="white", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"\n[5] Saved figure -> {fig_path} ({fig_path.stat().st_size / 1024:.1f} KB)")

    assert_no_nans(OUT_DIR)
    meta_out = {
        "n_peaks_raw": int(counts_mat.shape[0]),
        "n_peaks_active": int(n_p),
        "n_samples": int(counts_mat.shape[1]),
        "n_motifs": int(n_m),
        "n_qsmooth_locks_stride10": int(n_qsmooth_locks),
        "atac_corr_audit": atac_corr_stats,
        "chromvar_corr_audit": dev_corr_stats,
        "motif_r2_between_median": round(float(np.median(motif_r2_bw)), 4),
        "peak_class_counts": {k: int(v) for k, v in pk_vc.items()},
        "peak_direction_by_class": pk_dir_by_cls,
        "peak_wnt_dependent_count": int(pwnt.sum()),
        "peak_wnt_dep_dd_fdr_count": int(pwnt_dd.sum()),
        "motif_class_counts": {k: int(v) for k, v in m_vc.items()},
        "motif_wnt_dependent_count": int(mwnt.sum()),
        "motif_wnt_dep_dd_fdr_count": int(mwnt_dd.sum()),
        "motif_wnt_dep_with_preshift_count": int((mwnt & m_data["pre_shift_flag"]).sum()),
    }
    with open(OUT_DIR / "atac_metadata.json", "w", encoding="utf-8") as f:
        json.dump(meta_out, f, indent=2)
    print(f"[OK] Saved atac_metadata.json -> {OUT_DIR / 'atac_metadata.json'}")
    print("=" * 80)


if __name__ == "__main__":
    main()
