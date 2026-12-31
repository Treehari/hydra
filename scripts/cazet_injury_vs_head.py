#!/usr/bin/env python3
"""
Cross-validation of Hydra vulgaris GSE127279 findings against Cazet & Juliano (2021)
GSE152994 (Head vs. Foot regeneration + iCRT14 Wnt-inhibitor RNA-seq, n=3/condition,
raw RSEM expected counts on the same Hydra 2.0 Augustus g\\d+ gene models).

Definitively separates:
  - GENERIC_INJURY (shared Head + Foot wound response)
  - TRANSIENT_INJURY_THEN_HEAD (co-induced at 3h, diverges toward Head at 8-12h)
  - HEAD_SPECIFIC (Head-driven divergence at 8-12h)
  - FOOT_SPECIFIC (Foot-driven divergence at 8-12h)
  - WNT-DEPENDENT (suppressed/reversed by iCRT14 beta-catenin/TCF inhibition)

Writes all outputs to Data/RNA-seq/cazet_validation/.
Does NOT modify raw data files, scripts/gsva_dynamics.py, or Data/RNA-seq/gsva_v3/.
"""

from __future__ import annotations

import itertools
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
from sklearn.covariance import LedoitWolf
from sklearn.decomposition import PCA

# Reuse exact Hanzelmann et al. (2013) Gaussian GSVA implementation
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from gsva_dynamics import gsva_gaussian  # noqa: E402


# ---------------------------------------------------------------------------
# Paths & Constants
# ---------------------------------------------------------------------------
REPO_ROOT = SCRIPT_DIR.parent
DATA_DIR = REPO_ROOT / "Data" / "RNA-seq"
GSVA_V3_DIR = DATA_DIR / "gsva_v3"
OUT_DIR = DATA_DIR / "cazet_validation"
FIG_DIR = OUT_DIR / "figures"

COUNTS_PATH = DATA_DIR / "GSE152994_RNA.counts.matrix.gz"
TPM_127279_PATH = DATA_DIR / "GSE127279_Hydra_TPM.txt.gz"
B2G_PATH = DATA_DIR / "hydra2_blast2go_results.tsv"

PATHWAY_ORDER: List[str] = [
    "Wnt_canonical",
    "Wnt_other",
    "AP_patterning",
    "MAPK_cascade",
    "MAPK_pos_reg",
    "MAPK_neg_reg",
    "Innate_immune",
    "Oxidative_stress",
    "Endopeptidase_inhib",
    "ECM_organization",
    "Proteolysis",
    "K_ion_transport",
    "GPCR_signaling",
]

UNTREATED_HOURS = [0, 3, 8, 12]
ICRT_HOURS = [0, 8, 12]

CLASS_COLORS = {
    "GENERIC_INJURY": "#4c6ef5",
    "TRANSIENT_INJURY_THEN_HEAD": "#e67700",
    "HEAD_SPECIFIC": "#c93b2b",
    "FOOT_SPECIFIC": "#1f7a8c",
    "QUIET_THROUGH_12H": "#adb5bd",
    "OTHER_DYNAMIC": "#868e96",
    "STATIC": "#dee2e6",
}

CLASS_SHORT = {
    "GENERIC_INJURY": "INJURY-ONLY",
    "TRANSIENT_INJURY_THEN_HEAD": "INJURY→HEAD",
    "HEAD_SPECIFIC": "HEAD-SPEC",
    "FOOT_SPECIFIC": "FOOT-SPEC",
    "QUIET_THROUGH_12H": "QUIET ≤12h",
    "OTHER_DYNAMIC": "OTHER DYN",
    "STATIC": "STATIC",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def extract_gsuf(gene_id: str) -> str:
    m = re.search(r"(g\d+)$", str(gene_id))
    if not m:
        raise ValueError(f"Could not extract g\\d+ suffix from {gene_id}")
    return m.group(1)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment (vectorized, preserves shape)."""
    p = np.asarray(pvals, dtype=np.float64)
    flat = p.ravel()
    n = flat.size
    if n == 0:
        return p.copy()
    order = np.argsort(flat)
    ranked = flat[order]
    q_ranked = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.clip(q_ranked, 0.0, 1.0)
    out = np.empty_like(flat)
    out[order] = q_ranked
    return out.reshape(p.shape)


def tmm_norm_factors(
    counts: np.ndarray,
    lib_sizes: np.ndarray,
    logratio_trim: float = 0.30,
    sum_trim: float = 0.05,
    do_weight: bool = True,
) -> Tuple[np.ndarray, int]:
    """
    Exact Robinson & Oshlack (2010) TMM normalization factors matching edgeR::calcNormFactors.
    Returns (factors normalized to geometric mean 1.0, reference_column_index).
    """
    y = np.asarray(counts, dtype=np.float64)
    n_genes, n_samples = y.shape
    N = np.asarray(lib_sizes, dtype=np.float64)

    # Reference column: sample whose 75th percentile of (positive counts / lib_size) is closest to mean
    q75 = np.zeros(n_samples, dtype=np.float64)
    for j in range(n_samples):
        pos = y[:, j] > 0
        if np.any(pos):
            q75[j] = float(np.quantile(y[pos, j] / N[j], 0.75))
    mean_q75 = float(np.mean(q75))
    ref_idx = int(np.argmin(np.abs(q75 - mean_q75)))

    yr = y[:, ref_idx]
    nr = N[ref_idx]

    raw_factors = np.ones(n_samples, dtype=np.float64)
    for j in range(n_samples):
        if j == ref_idx:
            raw_factors[j] = 1.0
            continue
        yk = y[:, j]
        nk = N[j]
        valid = (yk > 0) & (yr > 0)
        if valid.sum() < 10:
            raw_factors[j] = 1.0
            continue
        pk = yk[valid] / nk
        pr = yr[valid] / nr
        logR = np.log2(pk / pr)
        absE = 0.5 * np.log2(pk * pr)
        # Asymptotic variance of log2 fold-change under binomial sampling
        v = (nk - yk[valid]) / (nk * yk[valid]) + (nr - yr[valid]) / (nr * yr[valid])

        fin = np.isfinite(logR) & np.isfinite(absE) & np.isfinite(v) & (v > 0)
        logR, absE, v = logR[fin], absE[fin], v[fin]
        m = logR.size
        if m == 0:
            raw_factors[j] = 1.0
            continue

        # Double-trim M (top/bottom logratio_trim) and A (top/bottom sum_trim)
        lo_M, hi_M = np.quantile(logR, [logratio_trim, 1.0 - logratio_trim])
        lo_A, hi_A = np.quantile(absE, [sum_trim, 1.0 - sum_trim])
        keep = (logR >= lo_M) & (logR <= hi_M) & (absE >= lo_A) & (absE <= hi_A)
        if keep.sum() < 5:
            keep = np.ones(m, dtype=bool)
        if do_weight:
            w = 1.0 / v[keep]
            log2_f = float(np.sum(w * logR[keep]) / np.sum(w))
        else:
            log2_f = float(np.mean(logR[keep]))
        raw_factors[j] = 2.0 ** log2_f

    # Normalize factors so geometric mean equals 1.0
    geom_mean = float(np.exp(np.mean(np.log(raw_factors))))
    return raw_factors / geom_mean, ref_idx


def safe_spearman(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    if np.std(a) == 0.0 or np.std(b) == 0.0:
        return 0.0, 1.0
    r, p = stats.spearmanr(a, b)
    if np.isnan(r) or np.isnan(p):
        return 0.0, 1.0
    return float(r), float(p)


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

    print("=" * 74)
    print("Cazet & Juliano (2021) GSE152994: Injury-Only vs. Head-Specific Validation")
    print("=" * 74)

    # 1. Load counts & parse sample metadata
    counts_raw = pd.read_csv(COUNTS_PATH, sep="\t", index_col=0)
    counts_raw.index = counts_raw.index.astype(str).str.strip().str.strip('"')
    counts_raw.columns = [str(c).strip().strip('"') for c in counts_raw.columns]
    assert counts_raw.isna().sum().sum() == 0, "NaNs in raw counts matrix!"
    print(f"[1] Loaded GSE152994 counts: {counts_raw.shape[0]:,} genes x {counts_raw.shape[1]} samples")

    pat = re.compile(r"^(\d+)(i?)([HF])([123])_RNA\.genes\.results$")
    meta_rows = []
    for col in counts_raw.columns:
        m = pat.match(col)
        if not m:
            raise ValueError(f"Unexpected column name: {col}")
        hr = int(m.group(1))
        treat = "iCRT14" if m.group(2) == "i" else "untreated"
        arm = "Head" if m.group(3) == "H" else "Foot"
        rep = int(m.group(4))
        cond = f"{hr}{'i' if treat == 'iCRT14' else ''}{m.group(3)}"
        sample_short = f"{cond}_{rep}"
        meta_rows.append(
            {
                "raw_col": col,
                "sample": sample_short,
                "condition": cond,
                "arm": arm,
                "treatment": treat,
                "hour": hr,
                "rep": rep,
            }
        )
    meta_df = pd.DataFrame(meta_rows)
    counts_raw.columns = meta_df["sample"].tolist()

    # Load GSE127279 gene ID map, Blast2GO descriptions, leak flags
    tpm_127279 = pd.read_csv(TPM_127279_PATH, sep="\t", index_col=0)
    gsuf_to_127279: Dict[str, str] = {extract_gsuf(g): g for g in tpm_127279.index}

    b2g = pd.read_csv(
        B2G_PATH, sep="\t", header=None, names=["tx", "go_id", "uniprot_desc"], dtype=str
    )
    b2g["gene"] = b2g["tx"].str.replace(r"\.t\d+$", "", regex=True)
    b2g["gsuf"] = b2g["gene"].apply(extract_gsuf)
    gsuf_to_desc: Dict[str, str] = {}
    for gs, grp in b2g.dropna(subset=["uniprot_desc"]).groupby("gsuf"):
        uniq = []
        for d in grp["uniprot_desc"]:
            ds = str(d).strip()
            if ds and ds not in uniq:
                uniq.append(ds)
        if uniq:
            gsuf_to_desc[gs] = " | ".join(uniq)

    leak_df = pd.read_csv(GSVA_V3_DIR / "leakage_flagged_genes.csv")
    leak_gsufs = {extract_gsuf(g) for g in leak_df["gene_id"]}

    # 2. TMM Normalization & QC
    lib_sizes = counts_raw.sum(axis=0).values.astype(np.float64)
    raw_cpm = counts_raw.values / lib_sizes[None, :] * 1e6
    active_mask = (raw_cpm >= 1.0).sum(axis=1) >= 3
    counts_act = counts_raw.loc[active_mask].copy()
    print(f"[2] Active genes (raw CPM >= 1.0 in >= 3 samples): {counts_act.shape[0]:,}")

    tmm_f, ref_idx = tmm_norm_factors(counts_act.values, lib_sizes)
    eff_lib = lib_sizes * tmm_f
    tmm_cpm = counts_act.values / eff_lib[None, :] * 1e6
    xlog = pd.DataFrame(
        np.log2(tmm_cpm + 1.0), index=counts_act.index, columns=counts_act.columns
    )
    print(
        f"    TMM ref sample: {meta_df.iloc[ref_idx]['sample']} | "
        f"factor range: [{tmm_f.min():.4f}, {tmm_f.max():.4f}] | "
        f"geom mean: {np.exp(np.mean(np.log(tmm_f))):.6f}"
    )

    qc_rows = []
    for j, r in meta_df.iterrows():
        v = counts_act.iloc[:, j].values
        qc_rows.append(
            {
                "sample": r["sample"],
                "condition": r["condition"],
                "arm": r["arm"],
                "treatment": r["treatment"],
                "hour": int(r["hour"]),
                "rep": int(r["rep"]),
                "lib_size": float(lib_sizes[j]),
                "tmm_factor": float(tmm_f[j]),
                "exact_zeros": int((v == 0.0).sum()),
                "genes_ge_1_cpm": int((raw_cpm[:, j] >= 1.0).sum()),
            }
        )
    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "qc_cazet_samples.csv", index=False)

    u_head_qc = qc_df[(qc_df["treatment"] == "untreated") & (qc_df["arm"] == "Head")]
    u_foot_qc = qc_df[(qc_df["treatment"] == "untreated") & (qc_df["arm"] == "Foot")]
    h_rho, h_p = safe_spearman(u_head_qc["lib_size"].values, u_head_qc["exact_zeros"].values)
    f_rho, f_p = safe_spearman(u_foot_qc["lib_size"].values, u_foot_qc["exact_zeros"].values)
    print(f"    Untreated Head (n=12) Spearman(lib_size, zeros): rho={h_rho:+.3f}, p={h_p:.4g}")
    print(f"    Untreated Foot (n=12) Spearman(lib_size, zeros): rho={f_rho:+.3f}, p={f_p:.4g}")

    def cond_cols(cond: str) -> List[str]:
        return [f"{cond}_{r}" for r in (1, 2, 3)]

    # 3. Mandatory Marker Biology Verification Gate
    gate_markers = [
        ("c-Fos", "g23720"),
        ("Jun/AP-1", "g1450"),
        ("Wnt3", "g28064"),
        ("Brachyury", "g16698"),
        ("Kunitz_KCP4", "g15630"),
        ("DUSP7", "g22585"),
    ]
    all_conds_print = ["0H", "3H", "8H", "12H", "0F", "3F", "8F", "12F", "0iH", "8iH", "12iH", "0iF", "8iF", "12iF"]
    print("\n[3] Marker Biology Verification Gate (mean log2(TMM-CPM + 1)):")
    hdr = f"    {'Marker':12s} {'ID':8s} " + " ".join(f"{c:>5s}" for c in all_conds_print)
    print(hdr)
    gate_vals: Dict[str, Dict[str, float]] = {}
    for m_name, gid in gate_markers:
        assert gid in xlog.index, f"Gate marker {m_name} ({gid}) missing from active GSE152994!"
        vals = {c: float(xlog.loc[gid, cond_cols(c)].mean()) for c in all_conds_print}
        gate_vals[gid] = vals
        print(f"    {m_name:12s} {gid:8s} " + " ".join(f"{vals[c]:5.2f}" for c in all_conds_print))

    assert gate_vals["g23720"]["3H"] > gate_vals["g23720"]["0H"] + 2.0, "GATE FAIL: c-Fos 3H did not surge >2 log2 over 0H!"
    assert gate_vals["g23720"]["3F"] > gate_vals["g23720"]["0F"] + 2.0, "GATE FAIL: c-Fos 3F did not surge >2 log2 over 0F!"
    assert gate_vals["g28064"]["12H"] > gate_vals["g28064"]["12F"] + 1.0, "GATE FAIL: Wnt3 12H not > 12F + 1.0 log2!"
    print("    [PASS] Biology gate passed: c-Fos surges in BOTH 3H & 3F; Wnt3 enriches in 12H >> 12F.\n")

    # 4. Run Exact Gaussian GSVA on the same 13 audited GO pathways
    mem = pd.read_csv(GSVA_V3_DIR / "pathway_membership_v3.csv")
    mem_kept = mem[mem["kept_for_gsva"]].copy()
    mem_kept["gsuf"] = mem_kept["gene_id"].apply(extract_gsuf)
    active_set = set(xlog.index)
    gene_index_all = {g: i for i, g in enumerate(xlog.index)}

    pw_sets: Dict[str, List[str]] = {}
    pw_cov: Dict[str, Dict] = {}
    print("[4] Pathway mapping coverage (GSE127279 -> GSE152994 active genes):")
    for pw in PATHWAY_ORDER:
        orig = sorted(mem_kept[mem_kept["pathway"] == pw]["gsuf"].unique())
        mapped = [g for g in orig if g in active_set]
        pw_sets[pw] = mapped
        pw_cov[pw] = {"orig": len(orig), "mapped": len(mapped), "pct": round(100.0 * len(mapped) / len(orig), 1)}
        print(f"    {pw:22s}: {len(mapped):3d}/{len(orig):3d} ({pw_cov[pw]['pct']:5.1f}%)")

    untreated_conds = [f"{t}{a}" for a in ("H", "F") for t in UNTREATED_HOURS]
    untreated_cols = [s for c in untreated_conds for s in cond_cols(c)]
    all42_cols = list(xlog.columns)

    gsva_u24 = gsva_gaussian(xlog[untreated_cols].values, gene_index_all, pw_sets, tau=1.0)
    gsva_u24.index = untreated_cols
    gsva_u24.index.name = "sample"
    gsva_u24.to_csv(OUT_DIR / "cazet_gsva_untreated24.csv")

    gsva_a42 = gsva_gaussian(xlog[all42_cols].values, gene_index_all, pw_sets, tau=1.0)
    gsva_a42.index = all42_cols
    gsva_a42.index.name = "sample"
    gsva_a42.to_csv(OUT_DIR / "cazet_gsva_all42.csv")
    print(f"    Saved cazet_gsva_untreated24.csv {gsva_u24.shape} & cazet_gsva_all42.csv {gsva_a42.shape}")

    # 5. Multivariate Head vs. Foot Split Timeline
    res_list = []
    for c in untreated_conds:
        mat = gsva_u24.loc[cond_cols(c), PATHWAY_ORDER].values  # (3, 13)
        mu_c = mat.mean(axis=0)
        for r_i in range(3):
            res_list.append((mat[r_i] - mu_c) * np.sqrt(3.0 / 2.0))
    lw = LedoitWolf(assume_centered=True).fit(np.vstack(res_list))
    lw_prec = lw.precision_
    lw_shrinkage = float(lw.shrinkage_)
    lw_cond = float(np.linalg.cond(lw.covariance_))
    print(f"\n[5] Multivariate Head vs Foot split (LW shrinkage={lw_shrinkage:.4f}, cond={lw_cond:.2f}):")

    def group_stats(df_g: pd.DataFrame, cond: str) -> Tuple[np.ndarray, np.ndarray, float]:
        mat = df_g.loc[cond_cols(cond), PATHWAY_ORDER].values
        mu = mat.mean(axis=0)
        ss = float(np.sum((mat - mu) ** 2))  # sum of squared deviations (3 reps)
        return mat, mu, ss

    mat_H0, mu_H0, ss_H0 = group_stats(gsva_u24, "0H")
    mat_F0, mu_F0, ss_F0 = group_stats(gsva_u24, "0F")

    split_rows = []
    for t in UNTREATED_HOURS:
        mat_Ht, mu_Ht, ss_Ht = group_stats(gsva_u24, f"{t}H")
        mat_Ft, mu_Ft, ss_Ft = group_stats(gsva_u24, f"{t}F")
        diff_HF = mu_Ht - mu_Ft
        eucl_HF = float(np.linalg.norm(diff_HF))
        # Exact unbiased estimator for squared distance between two n=3 means
        var_sum = (ss_Ht + ss_Ft) / (3.0 * 2.0)  # sum ||x - mu||^2 / (n*(n-1))
        unb_HF = float(np.sqrt(max(0.0, eucl_HF ** 2 - var_sum)))
        # Mahalanobis distance between two n=3 means: Cov(mu_H - mu_F) = (2/3) * Sigma
        mah_HF = float(np.sqrt(max(0.0, float(diff_HF @ ((3.0 / 2.0) * lw_prec) @ diff_HF))))
        snr_HF = float(eucl_HF / np.sqrt(var_sum)) if var_sum > 0 else 0.0

        # Exact permutation test over all C(6,3)=20 partitions of the 6 samples at time t
        pooled6 = np.vstack([mat_Ht, mat_Ft])  # (6, 13)
        n_ge = 0
        for idx_a in itertools.combinations(range(6), 3):
            mask_a = np.zeros(6, dtype=bool)
            mask_a[list(idx_a)] = True
            d_perm = float(np.linalg.norm(pooled6[mask_a].mean(axis=0) - pooled6[~mask_a].mean(axis=0)))
            if d_perm >= eucl_HF - 1e-12:
                n_ge += 1
        p_perm = n_ge / 20.0

        # Baseline-subtracted deltaH(t) vs deltaF(t)
        dd_t = (mu_Ht - mu_H0) - (mu_Ft - mu_F0)
        eucl_dd = float(np.linalg.norm(dd_t))
        if t == 0:
            unb_dd = 0.0
            snr_dd = 0.0
        else:
            var_sum_4 = (ss_Ht + ss_H0 + ss_Ft + ss_F0) / (3.0 * 2.0)
            unb_dd = float(np.sqrt(max(0.0, eucl_dd ** 2 - var_sum_4)))
            snr_dd = float(eucl_dd / np.sqrt(var_sum_4)) if var_sum_4 > 0 else 0.0

        # Wnt-inhibitor shift from all42 GSVA
        icrt_avail = t in ICRT_HOURS
        if icrt_avail:
            _, mu_aH, _ = group_stats(gsva_a42, f"{t}H")
            _, mu_aiH, _ = group_stats(gsva_a42, f"{t}iH")
            _, mu_aF, _ = group_stats(gsva_a42, f"{t}F")
            _, mu_aiF, _ = group_stats(gsva_a42, f"{t}iF")
            e_H_iH = float(np.linalg.norm(mu_aH - mu_aiH))
            e_F_iF = float(np.linalg.norm(mu_aF - mu_aiF))
        else:
            e_H_iH = 0.0
            e_F_iF = 0.0

        split_rows.append(
            {
                "hour": t,
                "eucl_H_vs_F": eucl_HF,
                "unbiased_H_vs_F": unb_HF,
                "lw_mahal_H_vs_F": mah_HF,
                "snr_H_vs_F": snr_HF,
                "p_perm_two_sided": p_perm,
                "eucl_dH_vs_dF": eucl_dd,
                "unbiased_dH_vs_dF": unb_dd,
                "snr_dH_vs_dF": snr_dd,
                "icrt14_measured": bool(icrt_avail),
                "eucl_H_vs_iH": e_H_iH,
                "eucl_F_vs_iF": e_F_iF,
            }
        )
        print(
            f"    t={t:2d}h | H vs F: eucl={eucl_HF:.3f} unb={unb_HF:.3f} mahal={mah_HF:.2f} "
            f"SNR={snr_HF:.2f} p_perm={p_perm:.2f} | ΔH vs ΔF: eucl={eucl_dd:.3f} unb={unb_dd:.3f} SNR={snr_dd:.2f} "
            f"| iCRT H/F={e_H_iH:.3f}/{e_F_iF:.3f}"
        )
    split_df = pd.DataFrame(split_rows)
    split_df.to_csv(OUT_DIR / "cazet_multivariate_split.csv", index=False)

    # 6. Pathway-Level Classification (pooled variance ANOVA-style contrasts)
    pw_rows = []
    # Precompute pooled variances for u24 (df=16) and a42 (df=28)
    all14_conds = untreated_conds + [f"{t}i{a}" for a in ("H", "F") for t in ICRT_HOURS]
    for pw in PATHWAY_ORDER:
        # u24 pooled within-group variance
        ss_u = 0.0
        means_u = {}
        for c in untreated_conds:
            vals = gsva_u24.loc[cond_cols(c), pw].values
            means_u[c] = float(vals.mean())
            ss_u += float(np.sum((vals - means_u[c]) ** 2))
        s2_u = max(ss_u / 16.0, 1e-12)
        se_d = float(np.sqrt(2.0 * s2_u / 3.0))
        se_dd = float(np.sqrt(4.0 * s2_u / 3.0))

        # a42 pooled within-group variance
        ss_a = 0.0
        means_a = {}
        for c in all14_conds:
            vals = gsva_a42.loc[cond_cols(c), pw].values
            means_a[c] = float(vals.mean())
            ss_a += float(np.sum((vals - means_a[c]) ** 2))
        s2_a = max(ss_a / 28.0, 1e-12)
        se_icrt = float(np.sqrt(4.0 * s2_a / 3.0))
        se_icrt_dir = float(np.sqrt(2.0 * s2_a / 3.0))

        rec = {"pathway": pw, "n_genes_mapped": pw_cov[pw]["mapped"], "pct_mapped": pw_cov[pw]["pct"]}
        rec["baseline_H0_minus_F0"] = means_u["0H"] - means_u["0F"]
        rec["pre_shift_0iH_minus_0H"] = means_a["0iH"] - means_a["0H"]
        rec["pre_shift_flag"] = bool(abs(rec["pre_shift_0iH_minus_0H"]) >= 0.15)
        for t in (3, 8, 12):
            dH = means_u[f"{t}H"] - means_u["0H"]
            dF = means_u[f"{t}F"] - means_u["0F"]
            dd = dH - dF
            rec[f"dH_{t}h"] = dH
            rec[f"dF_{t}h"] = dF
            rec[f"dd_{t}h"] = dd
            rec[f"p_dH_{t}h"] = float(2.0 * stats.t.sf(abs(dH / se_d), df=16))
            rec[f"p_dF_{t}h"] = float(2.0 * stats.t.sf(abs(dF / se_d), df=16))
            rec[f"p_dd_{t}h"] = float(2.0 * stats.t.sf(abs(dd / se_dd), df=16))

        for t in (8, 12):
            icrt_dH = (means_a[f"{t}iH"] - means_a["0iH"]) - (means_a[f"{t}H"] - means_a["0H"])
            icrt_dF = (means_a[f"{t}iF"] - means_a["0iF"]) - (means_a[f"{t}F"] - means_a["0F"])
            direct_H = means_a[f"{t}iH"] - means_a[f"{t}H"]
            rec[f"iCRT_dH_{t}h"] = icrt_dH
            rec[f"iCRT_dF_{t}h"] = icrt_dF
            rec[f"direct_iCRT_H_{t}h"] = direct_H
            rec[f"p_iCRT_dH_{t}h"] = float(2.0 * stats.t.sf(abs(icrt_dH / se_icrt), df=28))
            rec[f"p_iCRT_dF_{t}h"] = float(2.0 * stats.t.sf(abs(icrt_dF / se_icrt), df=28))
            rec[f"p_direct_iCRT_H_{t}h"] = float(2.0 * stats.t.sf(abs(direct_H / se_icrt_dir), df=28))

        # Classification
        co_3h = (
            abs(rec["dH_3h"]) >= 0.12
            and abs(rec["dF_3h"]) >= 0.12
            and np.sign(rec["dH_3h"]) == np.sign(rec["dF_3h"])
            and rec["p_dH_3h"] < 0.05
            and rec["p_dF_3h"] < 0.05
        )
        head_div_8_12 = any(
            abs(rec[f"dd_{t}h"]) >= 0.15
            and rec[f"p_dd_{t}h"] < 0.05
            and abs(rec[f"dH_{t}h"]) > abs(rec[f"dF_{t}h"])
            for t in (8, 12)
        )
        foot_div_8_12 = any(
            abs(rec[f"dd_{t}h"]) >= 0.15
            and rec[f"p_dd_{t}h"] < 0.05
            and abs(rec[f"dF_{t}h"]) > abs(rec[f"dH_{t}h"])
            for t in (8, 12)
        )
        any_co = any(
            abs(rec[f"dH_{t}h"]) >= 0.12
            and abs(rec[f"dF_{t}h"]) >= 0.12
            and np.sign(rec[f"dH_{t}h"]) == np.sign(rec[f"dF_{t}h"])
            and rec[f"p_dH_{t}h"] < 0.05
            and rec[f"p_dF_{t}h"] < 0.05
            for t in (3, 8, 12)
        )
        if co_3h and head_div_8_12:
            cls = "TRANSIENT_INJURY_THEN_HEAD"
        elif head_div_8_12:
            cls = "HEAD_SPECIFIC"
        elif foot_div_8_12:
            cls = "FOOT_SPECIFIC"
        elif any_co:
            cls = "GENERIC_INJURY"
        else:
            cls = "QUIET_THROUGH_12H"

        rec["pathway_class"] = cls
        rec["wnt_dep_dd_fdr"] = False
        rec["wnt_dependent"] = False
        pw_rows.append(rec)

    pw_div_df = pd.DataFrame(pw_rows)
    for col_p in [c for c in pw_div_df.columns if c.startswith("p_")]:
        fdr_col = col_p.replace("p_", "fdr_", 1)
        pw_div_df[fdr_col] = bh_fdr(pw_div_df[col_p].values)
    # Apply strict BH-FDR Wnt-dependence (direct 12iH-12H / 8iH-8H primary; dd_iCRT logged alongside)
    pw_div_df["wnt_dep_dd_fdr"] = [
        bool(
            any(
                row[f"fdr_iCRT_dH_{t}h"] < 0.05
                and abs(row[f"iCRT_dH_{t}h"]) >= 0.15
                and np.sign(row[f"iCRT_dH_{t}h"]) == -np.sign(row[f"dH_{t}h"])
                for t in (8, 12)
            )
        )
        for _, row in pw_div_df.iterrows()
    ]
    pw_div_df["wnt_dependent"] = [
        bool(
            any(
                row[f"fdr_direct_iCRT_H_{t}h"] < 0.05
                and abs(row[f"direct_iCRT_H_{t}h"]) >= 0.15
                and abs(row[f"dH_{t}h"]) >= 0.12
                and np.sign(row[f"direct_iCRT_H_{t}h"]) == -np.sign(row[f"dH_{t}h"])
                for t in (8, 12)
            )
        )
        for _, row in pw_div_df.iterrows()
    ]
    pw_div_df.to_csv(OUT_DIR / "cazet_pathway_divergence.csv", index=False)

    print("\n[6] Pathway-level Injury-Only vs. Head-Specific Classification:")
    for _, r in pw_div_df.iterrows():
        wnt_tag = " [WNT-DEP]" if r["wnt_dependent"] else ""
        print(
            f"    {r['pathway']:20s} | dH(3/8/12)={r['dH_3h']:+.2f}/{r['dH_8h']:+.2f}/{r['dH_12h']:+.2f} "
            f"| dF(3/8/12)={r['dF_3h']:+.2f}/{r['dF_8h']:+.2f}/{r['dF_12h']:+.2f} "
            f"| dd12={r['dd_12h']:+.2f}(p={r['p_dd_12h']:.3g}) | iCRT12={r['iCRT_dH_12h']:+.2f} "
            f"| {r['pathway_class']}{wnt_tag}"
        )

    # 7. Vectorized Gene-Level Classification across ALL active genes
    n_act = xlog.shape[0]
    g_means_u: Dict[str, np.ndarray] = {}
    ss_u_g = np.zeros(n_act, dtype=np.float64)
    for c in untreated_conds:
        mat = xlog[cond_cols(c)].values
        m = mat.mean(axis=1)
        g_means_u[c] = m
        ss_u_g += np.sum((mat - m[:, None]) ** 2, axis=1)
    s2_u_g = ss_u_g / 16.0
    floor_u = float(np.median(s2_u_g) * 0.1)
    s2_u_eff = np.maximum(s2_u_g, floor_u)
    se_d_g = np.sqrt(2.0 * s2_u_eff / 3.0)
    se_dd_g = np.sqrt(4.0 * s2_u_eff / 3.0)

    g_means_a: Dict[str, np.ndarray] = {}
    ss_a_g = np.zeros(n_act, dtype=np.float64)
    for c in all14_conds:
        mat = xlog[cond_cols(c)].values
        m = mat.mean(axis=1)
        g_means_a[c] = m
        ss_a_g += np.sum((mat - m[:, None]) ** 2, axis=1)
    s2_a_g = ss_a_g / 28.0
    floor_a = float(np.median(s2_a_g) * 0.1)
    s2_a_eff = np.maximum(s2_a_g, floor_a)
    se_icrt_g = np.sqrt(4.0 * s2_a_eff / 3.0)
    se_icrt_dir_g = np.sqrt(2.0 * s2_a_eff / 3.0)

    pre_shift_g = g_means_a["0iH"] - g_means_a["0H"]
    gene_data: Dict[str, np.ndarray] = {
        "gene_id": xlog.index.values,
        "gse127279_gene_id": np.array([gsuf_to_127279.get(g, "NOT_IN_GSE127279") for g in xlog.index]),
        "is_gse127279_leak_flagged": np.array([g in leak_gsufs for g in xlog.index]),
        "description": np.array([gsuf_to_desc.get(g, "UNANNOTATED") for g in xlog.index]),
        "mean_log2_0H": g_means_u["0H"],
        "mean_log2_0F": g_means_u["0F"],
        "pre_shift_0iH_minus_0H": pre_shift_g,
        "pre_shift_flag": (np.abs(pre_shift_g) >= 0.5).astype(bool),
    }
    for t in (3, 8, 12):
        dH = g_means_u[f"{t}H"] - g_means_u["0H"]
        dF = g_means_u[f"{t}F"] - g_means_u["0F"]
        dd = dH - dF
        pH = 2.0 * stats.t.sf(np.abs(dH / se_d_g), df=16)
        pF = 2.0 * stats.t.sf(np.abs(dF / se_d_g), df=16)
        pdd = 2.0 * stats.t.sf(np.abs(dd / se_dd_g), df=16)
        gene_data[f"dH_{t}h"] = dH
        gene_data[f"dF_{t}h"] = dF
        gene_data[f"dd_{t}h"] = dd
        gene_data[f"q_dH_{t}h"] = bh_fdr(pH)
        gene_data[f"q_dF_{t}h"] = bh_fdr(pF)
        gene_data[f"q_dd_{t}h"] = bh_fdr(pdd)

    for t in (8, 12):
        icrt_dH = (g_means_a[f"{t}iH"] - g_means_a["0iH"]) - (g_means_a[f"{t}H"] - g_means_a["0H"])
        icrt_dF = (g_means_a[f"{t}iF"] - g_means_a["0iF"]) - (g_means_a[f"{t}F"] - g_means_a["0F"])
        direct_H = g_means_a[f"{t}iH"] - g_means_a[f"{t}H"]
        p_icrt_H = 2.0 * stats.t.sf(np.abs(icrt_dH / se_icrt_g), df=28)
        p_dir_H = 2.0 * stats.t.sf(np.abs(direct_H / se_icrt_dir_g), df=28)
        gene_data[f"iCRT_dH_{t}h"] = icrt_dH
        gene_data[f"iCRT_dF_{t}h"] = icrt_dF
        gene_data[f"p_iCRT_dH_{t}h"] = p_icrt_H
        gene_data[f"q_iCRT_dH_{t}h"] = bh_fdr(p_icrt_H)
        gene_data[f"direct_iCRT_H_{t}h"] = direct_H
        gene_data[f"p_direct_iCRT_H_{t}h"] = p_dir_H
        gene_data[f"q_direct_iCRT_H_{t}h"] = bh_fdr(p_dir_H)

    # Vectorized classification
    co_3 = (
        (np.abs(gene_data["dH_3h"]) >= 1.0)
        & (np.abs(gene_data["dF_3h"]) >= 1.0)
        & (np.sign(gene_data["dH_3h"]) == np.sign(gene_data["dF_3h"]))
        & (gene_data["q_dH_3h"] < 0.05)
        & (gene_data["q_dF_3h"] < 0.05)
    )
    co_8 = (
        (np.abs(gene_data["dH_8h"]) >= 1.0)
        & (np.abs(gene_data["dF_8h"]) >= 1.0)
        & (np.sign(gene_data["dH_8h"]) == np.sign(gene_data["dF_8h"]))
        & (gene_data["q_dH_8h"] < 0.05)
        & (gene_data["q_dF_8h"] < 0.05)
    )
    co_12 = (
        (np.abs(gene_data["dH_12h"]) >= 1.0)
        & (np.abs(gene_data["dF_12h"]) >= 1.0)
        & (np.sign(gene_data["dH_12h"]) == np.sign(gene_data["dF_12h"]))
        & (gene_data["q_dH_12h"] < 0.05)
        & (gene_data["q_dF_12h"] < 0.05)
    )
    hdiv_8 = (np.abs(gene_data["dd_8h"]) >= 1.0) & (gene_data["q_dd_8h"] < 0.05) & (np.abs(gene_data["dH_8h"]) > np.abs(gene_data["dF_8h"]))
    hdiv_12 = (np.abs(gene_data["dd_12h"]) >= 1.0) & (gene_data["q_dd_12h"] < 0.05) & (np.abs(gene_data["dH_12h"]) > np.abs(gene_data["dF_12h"]))
    fdiv_8 = (np.abs(gene_data["dd_8h"]) >= 1.0) & (gene_data["q_dd_8h"] < 0.05) & (np.abs(gene_data["dF_8h"]) > np.abs(gene_data["dH_8h"]))
    fdiv_12 = (np.abs(gene_data["dd_12h"]) >= 1.0) & (gene_data["q_dd_12h"] < 0.05) & (np.abs(gene_data["dF_12h"]) > np.abs(gene_data["dH_12h"]))

    hdiv_any = hdiv_8 | hdiv_12
    fdiv_any = fdiv_8 | fdiv_12
    any_div = hdiv_any | fdiv_any
    any_sig = np.zeros(n_act, dtype=bool)
    for t in (3, 8, 12):
        any_sig |= ((np.abs(gene_data[f"dH_{t}h"]) >= 1.0) & (gene_data[f"q_dH_{t}h"] < 0.05))
        any_sig |= ((np.abs(gene_data[f"dF_{t}h"]) >= 1.0) & (gene_data[f"q_dF_{t}h"] < 0.05))

    cls_arr = np.full(n_act, "STATIC", dtype=object)
    cls_arr[any_sig] = "OTHER_DYNAMIC"
    cls_arr[fdiv_any] = "FOOT_SPECIFIC"
    cls_arr[hdiv_any] = "HEAD_SPECIFIC"
    cls_arr[(co_3 | co_8 | co_12) & (~any_div)] = "GENERIC_INJURY"
    cls_arr[co_3 & hdiv_any] = "TRANSIENT_INJURY_THEN_HEAD"

    # Strict direct-verified + BH-FDR Wnt-dependence (excludes STATIC genes & 0iH-only artifacts)
    wnt_dep_8 = (
        (gene_data["q_direct_iCRT_H_8h"] < 0.05)
        & (gene_data["q_dH_8h"] < 0.05)
        & (np.abs(gene_data["dH_8h"]) >= 1.0)
        & (np.sign(gene_data["direct_iCRT_H_8h"]) == -np.sign(gene_data["dH_8h"]))
        & (np.abs(gene_data["direct_iCRT_H_8h"]) >= 0.40 * np.abs(gene_data["dH_8h"]))
        & (np.abs(gene_data["direct_iCRT_H_8h"]) >= 0.5)
    )
    wnt_dep_12 = (
        (gene_data["q_direct_iCRT_H_12h"] < 0.05)
        & (gene_data["q_dH_12h"] < 0.05)
        & (np.abs(gene_data["dH_12h"]) >= 1.0)
        & (np.sign(gene_data["direct_iCRT_H_12h"]) == -np.sign(gene_data["dH_12h"]))
        & (np.abs(gene_data["direct_iCRT_H_12h"]) >= 0.40 * np.abs(gene_data["dH_12h"]))
        & (np.abs(gene_data["direct_iCRT_H_12h"]) >= 0.5)
    )
    wnt_dd_8 = (
        (gene_data["q_iCRT_dH_8h"] < 0.05)
        & (gene_data["q_dH_8h"] < 0.05)
        & (np.abs(gene_data["dH_8h"]) >= 1.0)
        & (np.sign(gene_data["iCRT_dH_8h"]) == -np.sign(gene_data["dH_8h"]))
        & (np.abs(gene_data["iCRT_dH_8h"]) >= 0.40 * np.abs(gene_data["dH_8h"]))
    )
    wnt_dd_12 = (
        (gene_data["q_iCRT_dH_12h"] < 0.05)
        & (gene_data["q_dH_12h"] < 0.05)
        & (np.abs(gene_data["dH_12h"]) >= 1.0)
        & (np.sign(gene_data["iCRT_dH_12h"]) == -np.sign(gene_data["dH_12h"]))
        & (np.abs(gene_data["iCRT_dH_12h"]) >= 0.40 * np.abs(gene_data["dH_12h"]))
    )
    not_static = cls_arr != "STATIC"

    # Explicit gene direction (OPEN_UP / CLOSE_DOWN / RETAIN_OTHER_CLOSE / STATIC)
    use_12 = np.abs(gene_data["dd_12h"]) >= np.abs(gene_data["dd_8h"])
    dom_dH = np.where(use_12, gene_data["dH_12h"], gene_data["dH_8h"])
    dom_dF = np.where(use_12, gene_data["dF_12h"], gene_data["dF_8h"])
    dir_arr = np.full(n_act, "STATIC", dtype=object)
    head_mask = np.isin(cls_arr, ["HEAD_SPECIFIC", "TRANSIENT_INJURY_THEN_HEAD"])
    foot_mask = cls_arr == "FOOT_SPECIFIC"
    gen_oth_mask = np.isin(cls_arr, ["GENERIC_INJURY", "OTHER_DYNAMIC"])
    dir_arr[head_mask] = np.where(
        (dom_dH[head_mask] > 0) & (dom_dH[head_mask] >= np.abs(np.minimum(dom_dF[head_mask], 0.0))),
        "OPEN_UP",
        np.where(
            (dom_dH[head_mask] < 0) & (np.abs(dom_dH[head_mask]) >= np.maximum(dom_dF[head_mask], 0.0)),
            "CLOSE_DOWN",
            "RETAIN_OTHER_CLOSE",
        ),
    )
    dir_arr[foot_mask] = np.where(
        (dom_dF[foot_mask] > 0) & (dom_dF[foot_mask] >= np.abs(np.minimum(dom_dH[foot_mask], 0.0))),
        "OPEN_UP",
        np.where(
            (dom_dF[foot_mask] < 0) & (np.abs(dom_dF[foot_mask]) >= np.maximum(dom_dH[foot_mask], 0.0)),
            "CLOSE_DOWN",
            "RETAIN_OTHER_CLOSE",
        ),
    )
    # Dominant timepoint across 3/8/12h for GENERIC_INJURY / OTHER_DYNAMIC
    d_stack = np.column_stack([gene_data["dH_3h"], gene_data["dH_8h"], gene_data["dH_12h"], gene_data["dF_3h"], gene_data["dF_8h"], gene_data["dF_12h"]])
    max_idx = np.argmax(np.abs(d_stack), axis=1)
    max_signed = d_stack[np.arange(n_act), max_idx]
    dir_arr[gen_oth_mask] = np.where(max_signed[gen_oth_mask] >= 0, "OPEN_UP", "CLOSE_DOWN")

    gene_data["gene_class"] = cls_arr
    gene_data["gene_direction"] = dir_arr
    gene_data["wnt_dep_dd_fdr"] = ((wnt_dd_8 | wnt_dd_12) & not_static).astype(bool)
    gene_data["wnt_dependent"] = ((wnt_dep_8 | wnt_dep_12) & not_static).astype(bool)

    gene_df = pd.DataFrame(gene_data)
    gene_df.to_csv(OUT_DIR / "cazet_gene_classification.csv", index=False)
    gene_lookup = gene_df.set_index("gene_id")

    vc_all = gene_df["gene_class"].value_counts().to_dict()
    vc_wnt = int(gene_df["wnt_dependent"].sum())
    vc_wnt_dd = int(gene_df["wnt_dep_dd_fdr"].sum())
    vc_wnt_pre = int((gene_df["wnt_dependent"] & gene_df["pre_shift_flag"]).sum())
    dir_by_cls = {
        k: gene_df[gene_df["gene_class"] == k]["gene_direction"].value_counts().to_dict()
        for k in sorted(vc_all.keys())
    }
    print(f"\n[7] Gene-level classification across {n_act:,} active genes (wnt_dep_direct_fdr={vc_wnt:,}, wnt_dep_dd_fdr={vc_wnt_dd:,}, wnt_dep_with_preshift={vc_wnt_pre:,}):")
    for k, v in vc_all.items():
        print(f"    {k:28s}: {v:6,d} | dirs={dir_by_cls[k]}")

    # Cross-validate 19 verified markers + 74 top_discriminators_summary genes
    mp_unique = pd.read_csv(GSVA_V3_DIR / "marker_panel_data.csv")[
        ["marker_name", "gene_id", "is_leak_flagged"]
    ].drop_duplicates()
    disc_df = pd.read_csv(GSVA_V3_DIR / "top_discriminators_summary.csv")

    cv_rows = []
    def build_cv_row(src_tbl: str, src_label: str, g_127279: str, display_name: str, is_leak: bool) -> Dict:
        gs = extract_gsuf(g_127279)
        if gs in gene_lookup.index:
            gr = gene_lookup.loc[gs]
            return {
                "source_table": src_tbl,
                "source_label": src_label,
                "display_name": display_name,
                "gse127279_gene_id": g_127279,
                "cazet_gene_id": gs,
                "in_cazet_active": True,
                "is_gse127279_leak_flagged": bool(is_leak),
                "gene_class": str(gr["gene_class"]),
                "gene_direction": str(gr["gene_direction"]),
                "wnt_dependent": bool(gr["wnt_dependent"]),
                "wnt_dep_dd_fdr": bool(gr["wnt_dep_dd_fdr"]),
                "pre_shift_0iH_minus_0H": float(gr["pre_shift_0iH_minus_0H"]),
                "dH_3h": float(gr["dH_3h"]),
                "dF_3h": float(gr["dF_3h"]),
                "dH_8h": float(gr["dH_8h"]),
                "dF_8h": float(gr["dF_8h"]),
                "dH_12h": float(gr["dH_12h"]),
                "dF_12h": float(gr["dF_12h"]),
                "dd_12h": float(gr["dd_12h"]),
                "q_dd_12h": float(gr["q_dd_12h"]),
                "iCRT_dH_8h": float(gr["iCRT_dH_8h"]),
                "iCRT_dH_12h": float(gr["iCRT_dH_12h"]),
                "p_iCRT_dH_12h": float(gr["p_iCRT_dH_12h"]),
                "direct_iCRT_H_12h": float(gr["direct_iCRT_H_12h"]),
                "q_direct_iCRT_H_12h": float(gr["q_direct_iCRT_H_12h"]),
                "description": str(gr["description"]),
            }
        return {
            "source_table": src_tbl,
            "source_label": src_label,
            "display_name": display_name,
            "gse127279_gene_id": g_127279,
            "cazet_gene_id": gs,
            "in_cazet_active": False,
            "is_gse127279_leak_flagged": bool(is_leak),
            "gene_class": "LOW_EXPR_FILTERED",
            "gene_direction": "LOW_EXPR_FILTERED",
            "wnt_dependent": False,
            "wnt_dep_dd_fdr": False,
            "pre_shift_0iH_minus_0H": 0.0,
            "dH_3h": 0.0,
            "dF_3h": 0.0,
            "dH_8h": 0.0,
            "dF_8h": 0.0,
            "dH_12h": 0.0,
            "dF_12h": 0.0,
            "dd_12h": 0.0,
            "q_dd_12h": 1.0,
            "iCRT_dH_8h": 0.0,
            "iCRT_dH_12h": 0.0,
            "p_iCRT_dH_12h": 1.0,
            "direct_iCRT_H_12h": 0.0,
            "q_direct_iCRT_H_12h": 1.0,
            "description": gsuf_to_desc.get(gs, "UNANNOTATED"),
        }

    for _, r in mp_unique.iterrows():
        cv_rows.append(build_cv_row("verified_marker_panel", "Marker_Panel", r["gene_id"], r["marker_name"], bool(r["is_leak_flagged"])))
    for _, r in disc_df.iterrows():
        cv_rows.append(build_cv_row("top_discriminators_summary", r["phase_group"], r["gene_id"], r["source_pathway"], bool(r["is_leak_flagged"])))

    cv_df = pd.DataFrame(cv_rows)
    cv_df.to_csv(OUT_DIR / "cazet_markers_crossval.csv", index=False)

    print("\n    === 19 Verified GSE127279 Markers in GSE152994 ===")
    mp_cv = cv_df[cv_df["source_table"] == "verified_marker_panel"]
    for _, r in mp_cv.iterrows():
        lk = "[LEAK]" if r["is_gse127279_leak_flagged"] else "      "
        wt = "[WNT-DEP]" if r["wnt_dependent"] else ""
        print(
            f"    {r['display_name']:18s} {lk} {r['cazet_gene_id']:7s} | "
            f"dH={r['dH_3h']:+.1f}/{r['dH_8h']:+.1f}/{r['dH_12h']:+.1f} "
            f"dF={r['dF_3h']:+.1f}/{r['dF_8h']:+.1f}/{r['dF_12h']:+.1f} "
            f"iCRT12={r['iCRT_dH_12h']:+.1f} | {r['gene_class']:26s} {wt}"
        )

    # Breakdown of 160 ComBat-flagged genes
    leak_in_cazet = gene_df[gene_df["is_gse127279_leak_flagged"]]
    leak_vc = leak_in_cazet["gene_class"].value_counts().to_dict()
    print(f"\n    ComBat-flagged genes mapped in Cazet ({len(leak_in_cazet)}/160): {leak_vc}")

    # 8. Build Publication-Grade 4-Panel Summary Figure
    fig = plt.figure(figsize=(17.6, 11.4), facecolor="#ffffff")
    fig.suptitle(
        "Injury-Only vs. Head-Specific Validation — Cazet & Juliano (2021) GSE152994",
        fontsize=17, fontweight="bold", x=0.035, y=0.975, ha="left", color="#1e242b",
    )
    fig.text(
        0.035, 0.946,
        "Raw RSEM counts (no ComBat, no qsmooth) | TMM-logCPM | n = 3 replicates/condition | Same Hydra 2.0 gene IDs & 13 GO pathways as GSE127279",
        fontsize=10.2, color="#495057", ha="left",
    )

    gs_outer = fig.add_gridspec(2, 2, left=0.05, right=0.975, top=0.905, bottom=0.095, wspace=0.25, hspace=0.30,
                                width_ratios=[1.0, 1.32], height_ratios=[1.06, 1.0])

    # --- Panel A: 13-pathway PCA trajectory ---
    ax_a = fig.add_subplot(gs_outer[0, 0])
    pca = PCA(n_components=2)
    pcs_u = pca.fit_transform(gsva_u24[PATHWAY_ORDER].values)
    ve = pca.explained_variance_ratio_ * 100.0
    pcs_u_df = pd.DataFrame(pcs_u, index=gsva_u24.index, columns=["PC1", "PC2"])
    pcs_a = pca.transform(gsva_a42[PATHWAY_ORDER].values)
    pcs_a_df = pd.DataFrame(pcs_a, index=gsva_a42.index, columns=["PC1", "PC2"])

    for arm, col, label_pfx, marker in [("H", "#c93b2b", "Head", "o"), ("F", "#1f7a8c", "Foot", "s")]:
        pts = np.array([pcs_u_df.loc[cond_cols(f"{t}{arm}"), ["PC1", "PC2"]].mean(axis=0).values for t in UNTREATED_HOURS])
        # Individual reps faded
        for t in UNTREATED_HOURS:
            rm = pcs_u_df.loc[cond_cols(f"{t}{arm}"), ["PC1", "PC2"]].values
            ax_a.scatter(rm[:, 0], rm[:, 1], s=26, color=col, alpha=0.28, marker=marker, zorder=2)
        ax_a.plot(pts[:, 0], pts[:, 1], color=col, lw=2.6, zorder=4, label=f"{label_pfx} (untreated)")
        ax_a.scatter(pts[:, 0], pts[:, 1], s=78, color=col, edgecolor="white", lw=1.0, marker=marker, zorder=5)
        for i, t in enumerate(UNTREATED_HOURS):
            dx, dy = (0.04, 0.04) if arm == "H" else (-0.04, -0.065)
            ha = "left" if arm == "H" else "right"
            ax_a.text(pts[i, 0] + dx, pts[i, 1] + dy, f"{t}{arm}", fontsize=8.3, fontweight="bold", color=col, ha=ha)

    # Project iCRT14 Head (dashed amber)
    iH_pts = np.array([pcs_a_df.loc[cond_cols(f"{t}iH"), ["PC1", "PC2"]].mean(axis=0).values for t in ICRT_HOURS])
    ax_a.plot(iH_pts[:, 0], iH_pts[:, 1], color="#e67700", lw=2.0, ls="--", zorder=3, label="Head + iCRT14 (Wnt blocked)")
    ax_a.scatter(iH_pts[:, 0], iH_pts[:, 1], s=58, color="#e67700", marker="^", edgecolor="white", lw=0.8, zorder=5)
    for i, t in enumerate(ICRT_HOURS):
        ax_a.text(iH_pts[i, 0] + 0.03, iH_pts[i, 1] - 0.055, f"{t}iH", fontsize=7.6, color="#b85c00", fontweight="bold")

    # Small box with ΔH vs ΔF unbiased distance summary
    txt_lines = ["ΔH vs ΔF (unbiased):"]
    for _, sr in split_df[split_df["hour"] > 0].iterrows():
        txt_lines.append(f"  {int(sr['hour']):2d}h: {sr['unbiased_dH_vs_dF']:.2f} (SNR {sr['snr_dH_vs_dF']:.1f})")
    ax_a.text(
        0.025, 0.03, "\n".join(txt_lines), transform=ax_a.transAxes,
        fontsize=8.0, family="monospace", va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fb", edgecolor="#ced4da"),
    )
    ax_a.set_xlabel(f"PC1 ({ve[0]:.1f}% variance)", fontsize=9.8, fontweight="bold")
    ax_a.set_ylabel(f"PC2 ({ve[1]:.1f}% variance)", fontsize=9.8, fontweight="bold")
    ax_a.set_title("A. 13-Pathway PCA Trajectory (Head vs. Foot vs. iCRT14)", fontsize=11.2, fontweight="bold", loc="left", pad=8)
    ax_a.grid(True, color="#e9ecef", lw=0.7)
    ax_a.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#dee2e6")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    # --- Panel B: 13-pathway heatmap ---
    ax_b = fig.add_subplot(gs_outer[0, 1])
    hm_cols = ["dH_3h", "dH_8h", "dH_12h", "dF_3h", "dF_8h", "dF_12h", "dd_3h", "dd_8h", "dd_12h", "iCRT_dH_8h", "iCRT_dH_12h"]
    hm_labels = ["ΔH\n3h", "ΔH\n8h", "ΔH\n12h", "ΔF\n3h", "ΔF\n8h", "ΔF\n12h", "H−F\n3h", "H−F\n8h", "H−F\n12h", "iCRT\n8h", "iCRT\n12h"]
    hm_mat = pw_div_df.set_index("pathway").loc[PATHWAY_ORDER, hm_cols].values
    im = ax_b.imshow(hm_mat, aspect="auto", cmap="RdBu_r", vmin=-0.55, vmax=0.55)
    ax_b.set_xticks(np.arange(len(hm_labels)))
    ax_b.set_xticklabels(hm_labels, fontsize=8.0, fontweight="bold")
    ax_b.set_yticks(np.arange(len(PATHWAY_ORDER)))
    ax_b.set_yticklabels(PATHWAY_ORDER, fontsize=8.8)

    # Group dividers
    for xsep in (2.5, 5.5, 8.5):
        ax_b.axvline(xsep, color="#212529", lw=1.4)

    # Annotate values + significance star
    p_cols_map = {
        "dH_3h": "p_dH_3h", "dH_8h": "p_dH_8h", "dH_12h": "p_dH_12h",
        "dF_3h": "p_dF_3h", "dF_8h": "p_dF_8h", "dF_12h": "p_dF_12h",
        "dd_3h": "p_dd_3h", "dd_8h": "p_dd_8h", "dd_12h": "p_dd_12h",
        "iCRT_dH_8h": "p_iCRT_dH_8h", "iCRT_dH_12h": "p_iCRT_dH_12h",
    }
    pw_idx_df = pw_div_df.set_index("pathway").loc[PATHWAY_ORDER]
    for i in range(len(PATHWAY_ORDER)):
        for j, cname in enumerate(hm_cols):
            val = hm_mat[i, j]
            pv = pw_idx_df.iloc[i][p_cols_map[cname]]
            star = "*" if pv < 0.05 else ""
            tcol = "white" if abs(val) > 0.30 else "#1e242b"
            ax_b.text(j, i, f"{val:+.2f}{star}", ha="center", va="center", fontsize=6.5, color=tcol, fontweight="bold" if star else "normal")

    # Right-side classification badge column
    for i, pw in enumerate(PATHWAY_ORDER):
        cls = pw_idx_df.loc[pw, "pathway_class"]
        wnt = bool(pw_idx_df.loc[pw, "wnt_dependent"])
        lbl = CLASS_SHORT[cls] + (" •W" if wnt else "")
        bcol = CLASS_COLORS[cls]
        ax_b.text(
            len(hm_cols) - 0.35, i, f" {lbl} ", va="center", ha="left",
            fontsize=6.9, fontweight="bold", color="white" if cls != "QUIET_THROUGH_12H" else "#1e242b",
            bbox=dict(boxstyle="round,pad=0.22", facecolor=bcol, edgecolor="none"),
            clip_on=False,
        )
    ax_b.set_xlim(-0.5, len(hm_cols) + 2.35)
    cbar = fig.colorbar(im, ax=ax_b, orientation="horizontal", fraction=0.055, pad=0.17, aspect=36)
    cbar.set_label("ΔGSVA Score  (* p < 0.05; •W = direct iCRT14 BH FDR<0.05; note 0iH has 2h pre-incubation, no DMSO RNA control)", fontsize=7.6)
    cbar.ax.tick_params(labelsize=7.5)
    ax_b.set_title("B. Pathway Dynamics & Automated Classification (13 GO Pathways)", fontsize=11.2, fontweight="bold", loc="left", pad=8)

    # --- Panel C: 2x4 verified markers ---
    gs_c = gs_outer[1, 0].subgridspec(2, 4, wspace=0.28, hspace=0.45)
    show_markers = [
        ("c-Fos", "g23720"), ("Jun/AP-1", "g1450"), ("DUSP7", "g22585"), ("Kunitz_KCP4", "g15630"),
        ("Wnt3", "g28064"), ("wnt7 (g29750)", "g29750"), ("brachyury1 (g24952)", "g24952"), ("KS1", "g19812"),
    ]
    for idx_m, (m_name, gid) in enumerate(show_markers):
        ax = fig.add_subplot(gs_c[idx_m // 4, idx_m % 4])
        # Head
        hm = [float(xlog.loc[gid, cond_cols(f"{t}H")].mean()) for t in UNTREATED_HOURS]
        hs = [float(xlog.loc[gid, cond_cols(f"{t}H")].std(ddof=1)) for t in UNTREATED_HOURS]
        fm = [float(xlog.loc[gid, cond_cols(f"{t}F")].mean()) for t in UNTREATED_HOURS]
        fs = [float(xlog.loc[gid, cond_cols(f"{t}F")].std(ddof=1)) for t in UNTREATED_HOURS]
        im_m = [float(xlog.loc[gid, cond_cols(f"{t}iH")].mean()) for t in ICRT_HOURS]
        im_s = [float(xlog.loc[gid, cond_cols(f"{t}iH")].std(ddof=1)) for t in ICRT_HOURS]

        ax.errorbar(UNTREATED_HOURS, hm, yerr=hs, color="#c93b2b", lw=1.8, marker="o", ms=3.5, capsize=2, label="H")
        ax.errorbar(UNTREATED_HOURS, fm, yerr=fs, color="#1f7a8c", lw=1.8, marker="s", ms=3.5, capsize=2, label="F")
        ax.errorbar(ICRT_HOURS, im_m, yerr=im_s, color="#e67700", lw=1.5, ls="--", marker="^", ms=3.3, capsize=2, label="iH")

        gcls = str(gene_lookup.loc[gid, "gene_class"])
        wnt_flag = bool(gene_lookup.loc[gid, "wnt_dependent"])
        badge = CLASS_SHORT[gcls] + (" •W" if wnt_flag else "")
        ax.set_title(f"{m_name}\n{badge}", fontsize=7.6, fontweight="bold",
                     color=CLASS_COLORS[gcls] if gcls not in ("QUIET_THROUGH_12H", "OTHER_DYNAMIC", "STATIC") else "#495057", pad=3)
        ax.set_xticks([0, 3, 8, 12])
        ax.tick_params(labelsize=6.8)
        if idx_m % 4 == 0:
            ax.set_ylabel("log2(CPM+1)", fontsize=7.0)
        if idx_m // 4 == 1:
            ax.set_xlabel("hpa", fontsize=7.0)
        ax.grid(True, color="#f1f3f5", lw=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Shared mini legend inside first subplot or Panel C title area
    fig.text(
        0.05, 0.482,
        "C. Key Verified Markers in Clean GSE152994 Data (mean ± SD, n=3)  —  Red: Head (H) | Teal: Foot (F) | Dashed Amber: Head+iCRT14 (iH)",
        fontsize=9.6, fontweight="bold", color="#1e242b",
    )

    # --- Panel D: Stacked horizontal bar breakdown ---
    ax_d = fig.add_subplot(gs_outer[1, 1])
    cat_order = ["GENERIC_INJURY", "TRANSIENT_INJURY_THEN_HEAD", "HEAD_SPECIFIC", "FOOT_SPECIFIC", "OTHER_DYNAMIC", "STATIC"]
    groups_def = [
        ("All Dynamic GSE152994\nGenes (excl. static)", gene_df[gene_df["gene_class"] != "STATIC"]["gene_class"]),
        ("GSE127279 ComBat-Flagged\nGenes (in Cazet)", gene_df[gene_df["is_gse127279_leak_flagged"]]["gene_class"]),
        ("GSE127279 Reg 6→12 h\nTop Leading-Edge", cv_df[(cv_df["source_label"] == "Reg_6h_to_12h_leap") & (cv_df["in_cazet_active"])]["gene_class"]),
        ("GSE127279 Reg 24→48 h\nTop Leading-Edge", cv_df[(cv_df["source_label"] == "Reg_24h_to_48h_leap") & (cv_df["in_cazet_active"])]["gene_class"]),
        ("Unnamed_TRG_PC1\nTop 30 Genes (±PC1)", cv_df[(cv_df["source_label"].isin(["Unnamed_TRG_PC1_pos", "Unnamed_TRG_PC1_neg"])) & (cv_df["in_cazet_active"])]["gene_class"]),
    ]

    y_pos = np.arange(len(groups_def))
    for yi, (glbl, series) in enumerate(groups_def):
        n_tot = len(series)
        left = 0.0
        counts_s = series.value_counts()
        for cat in cat_order:
            cnt = int(counts_s.get(cat, 0))
            pct = 100.0 * cnt / n_tot if n_tot > 0 else 0.0
            if pct > 0:
                ax_d.barh(yi, pct, left=left, height=0.60, color=CLASS_COLORS[cat], edgecolor="white", lw=0.8)
                if pct >= 7.5:
                    tcol = "white" if cat not in ("STATIC", "OTHER_DYNAMIC") else "#212529"
                    ax_d.text(left + pct / 2.0, yi, f"{pct:.0f}%", ha="center", va="center", fontsize=7.6, fontweight="bold", color=tcol)
                left += pct
        ax_d.text(101.2, yi, f"n={n_tot:,}", va="center", ha="left", fontsize=7.6, color="#495057", fontweight="bold")

    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels([g[0] for g in groups_def], fontsize=8.4, fontweight="bold")
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, 114)
    ax_d.set_xlabel("Percent of genes in group (%)", fontsize=9.5, fontweight="bold")
    ax_d.set_title("D. Injury-Only vs. Head-Specific Share Across Gene Cohorts", fontsize=11.2, fontweight="bold", loc="left", pad=8)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    leg_patches = [mpatches.Patch(color=CLASS_COLORS[c], label=CLASS_SHORT[c]) for c in cat_order]
    ax_d.legend(handles=leg_patches, loc="upper center", bbox_to_anchor=(0.48, -0.19), ncol=3, fontsize=7.9, frameon=False)

    fig_path = FIG_DIR / "fig_injury_vs_head_cazet2021.png"
    fig.savefig(fig_path, dpi=180, facecolor="white", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"\n[8] Saved figure -> {fig_path} ({fig_path.stat().st_size / 1024:.1f} KB)")

    # 9. Verify zero NaNs across all CSVs & write metadata JSON
    assert_no_nans(OUT_DIR)
    meta_out = {
        "source_dataset": "GSE152994 (Cazet & Juliano 2021, eLife 10:e60562)",
        "n_raw_genes": int(counts_raw.shape[0]),
        "n_active_genes": int(n_act),
        "n_samples": int(counts_raw.shape[1]),
        "tmm_ref_sample": str(meta_df.iloc[ref_idx]["sample"]),
        "tmm_factor_range": [round(float(tmm_f.min()), 4), round(float(tmm_f.max()), 4)],
        "untreated_head_lib_zeros_rho": round(h_rho, 4),
        "untreated_head_lib_zeros_p": h_p,
        "untreated_foot_lib_zeros_rho": round(f_rho, 4),
        "untreated_foot_lib_zeros_p": f_p,
        "lw_shrinkage": round(lw_shrinkage, 6),
        "lw_cond": round(lw_cond, 4),
        "pathway_coverage": pw_cov,
        "pathway_classes": pw_div_df.set_index("pathway")["pathway_class"].to_dict(),
        "pathway_wnt_dependent": pw_div_df.set_index("pathway")["wnt_dependent"].to_dict(),
        "gene_class_counts_all_active": {k: int(v) for k, v in vc_all.items()},
        "gene_direction_by_class": dir_by_cls,
        "gene_wnt_dependent_count": vc_wnt,
        "gene_wnt_dep_dd_fdr_count": vc_wnt_dd,
        "gene_wnt_dep_with_preshift_count": vc_wnt_pre,
        "combat_flagged_in_cazet_counts": {k: int(v) for k, v in leak_vc.items()},
        "biology_gate_passed": True,
    }
    with open(OUT_DIR / "cazet_metadata.json", "w", encoding="utf-8") as f:
        json.dump(meta_out, f, indent=2)
    print(f"[OK] Saved cazet_metadata.json -> {OUT_DIR / 'cazet_metadata.json'}")
    print("=" * 74)


if __name__ == "__main__":
    main()
