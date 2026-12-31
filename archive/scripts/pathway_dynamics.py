"""Evaluate pathway-level expression dynamics comparing Hydra head regeneration
(GSE127279: Reg 0-48 h) vs. asexual budding (Bud S1-S10).

Reads:
  - Data/RNA-seq/GSE127279_Hydra_TPM.txt.gz      (17,438 genes x 40 samples)
  - Data/RNA-seq/hydra2_blast2go_results.tsv       (NHGRI Hydra 2.0 Blast2GO/Swiss-Prot)
  - Data/RNA-seq/GSE127279_combined.csv            (SRA metadata / fastq_bytes QC)

Writes (under Data/RNA-seq/pathway_dynamics/):
  - pathway_gene_membership.csv
  - pathway_scores_z_trimmed.csv
  - pathway_scores_rank.csv
  - pathway_divergence_summary.csv
  - discernibility_timeline.csv
  - figures/fig1_all_pathways_trajectories.png
  - figures/fig2_discernibility_timeline.png
  - figures/fig3_organizer_vs_injury_phase_portrait.png
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, rankdata, trim_mean

ROOT_DIR = Path(__file__).resolve().parent.parent
TPM_PATH = ROOT_DIR / "Data" / "RNA-seq" / "GSE127279_Hydra_TPM.txt.gz"
ANN_PATH = ROOT_DIR / "Data" / "RNA-seq" / "hydra2_blast2go_results.tsv"
META_PATH = ROOT_DIR / "Data" / "RNA-seq" / "GSE127279_combined.csv"
OUT_DIR = ROOT_DIR / "Data" / "RNA-seq" / "pathway_dynamics"
FIG_DIR = OUT_DIR / "figures"

REG_HOURS = [0, 2, 4, 6, 12, 24, 48]
BUD_STAGES = [1, 3, 4, 5, 6, 7, 8, 10]
ADULT_TISSUES = ["BodyColumn", "BuddingZone", "Foot", "Hypostome", "Tentacles"]

PATHWAY_REGEXES: dict[str, str] = {
    "wnt_ligands": r"\bwnt[- ]?\d|\bwnt\b|wingless",
    "wnt_core_signaling": r"\btcf[- ]?|\blef[- ]?1|beta-catenin|catenin beta|\bfrizzled|secreted frizzled|\baxin\b|dishevelled|\bgsk-?3|\bapc\b|adenomatous polyposis",
    "organizer_tfs": r"brachyury|\btbxt\b|goosecoid|\bsp5\b|\botx\b|orthodenticle",
    "head_patterning_tfs": r"aristaless|\barx\b|forkhead box m1|\bfoxm1\b|coup-?tf|\bnr2f|\bzic\b|\bsox2\b|\bsoxb|\bks1\b|hyalx|\bpitx",
    "notch_signaling": r"\bnotch\b|\bdelta-like|\bjagged|\bhes\b|\bhey\b|presenilin|\brbpj\b|suppressor of hairless",
    "immediate_early_bzip": r"\bc-?fos\b|\bfos\b|fos-like|\bfosb\b|\bfosl|kayak|\bjun\b|\bc-?jun\b|\bjunb\b|\bcreb\b|\batf[- ]?\d|\begr[- ]?\d|early growth response",
    "mapk_kinases": r"\bmapk\b|mitogen-activated protein kinase(?!.*phosphatase)|\berk\b|\bjnk\b|\bp38\b|\bmap2k|\bmap3k|\bmek\d",
    "mapk_phosphatases_dusp": r"dual specificity (?:protein )?phosphatase|\bdusp\b|map kinase.*phosphatase",
    "protease_inhibitors": r"endopeptidase inhibitor|protease inhibitor|peptidase inhibitor|\bserpin\b|\bkunitz\b|\bkazal\b|\bcystatin\b|\btimp\b|antistasin|\breck\b|metalloproteinase inhibitor",
    "innate_immunity_amp": r"periculin|hydramacin|arminin|defensin|lysozyme|toll-like|myeloid differentiation primary response|myd88|nf-kappa-?b|complement component|antimicrobial",
    "ros_oxidative_stress": r"superoxide dismutase|catalase|glutathione peroxidase|glutathione s-transferase|peroxiredoxin|thioredoxin|oxidative stress|nadph oxidase|\bnox\d",
    "heat_shock_chaperones": r"heat shock|\bhsp\d|\bhspa|\bhspb|\bhsp90|\bdnaj\b|chaperonin",
    "apoptosis_cell_death": r"\bcaspase|\bbcl-?2\b|\bbax\b|\bbak\b|\bbirc\b|inhibitor of apoptosis|apoptotic|apoptosis|tp53bp|tumor necrosis factor receptor|death domain",
    "metalloproteases_ecm": r"metalloprotease|metalloproteinase|zinc metallo|\bnas-\d|\bmmp-?\d|\badam\d|\badamts|astacin|collagen|laminin|fibronectin|\bintegrin\b|\bmucin\b",
    "cell_cycle_proliferation": r"\bcyclin\b|\bcdk\d|\bmcm\d|\bpcna\b|aurora kinase|polo-like kinase|\bcdc\d|topoisomerase ii",
    "potassium_channels": r"potassium channel|voltage-gated potassium|\bkcn",
    "neurogenesis_synapse": r"neuropeptide|synaptotagmin|synapsin|neurotransmitter|neurogenic|neuronal|\baxon\b|synaptic|g-protein coupled receptor|g protein-coupled receptor|\bopsin\b",
}

ORGANIZER_SUBSET = [
    "wnt_ligands",
    "wnt_core_signaling",
    "organizer_tfs",
    "head_patterning_tfs",
    "ref_hypostome_organizer",
]


def strip_isoform(transcript_id: str) -> str:
    return re.sub(r"\.t\d+$", "", transcript_id.strip())


def load_tpm_matrix(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        df = pd.read_csv(f, sep="\t", index_col=0)
    return df


def load_annotations(path: Path) -> tuple[dict[str, str], dict[str, set[str]]]:
    gene_desc: dict[str, str] = {}
    gene_gos: dict[str, set[str]] = defaultdict(set)
    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            gid = strip_isoform(row[0])
            if len(row) > 1 and row[1].strip():
                gene_gos[gid].add(row[1].strip())
            if len(row) > 2 and row[2].strip() and gid not in gene_desc:
                gene_desc[gid] = row[2].strip()
    return gene_desc, gene_gos


def load_metadata(path: Path, sample_cols: list[str]) -> pd.DataFrame:
    meta_raw = pd.read_csv(path, encoding="utf-8-sig")
    by_norm = {}
    for _, row in meta_raw.iterrows():
        norm = str(row["Title"]).strip().replace("_RNA_", "_")
        by_norm[norm] = row

    records = []
    for col in sample_cols:
        norm = col.replace("_RNA_", "_")
        row = by_norm[norm]
        b1, b2 = [float(x) for x in str(row["sra:fastq_bytes"]).split(";")]
        m_reg = re.match(r"^Reg_RNA_(\d+)hr_rep(\d+)$", col)
        m_bud = re.match(r"^Bud_RNA_Stage(\d+)_rep(\d+)$", col)
        m_body = re.match(r"^([A-Za-z]+)_rep(\d+)$", col)
        if m_reg:
            arm = "regeneration"
            cond = f"Reg_{int(m_reg.group(1))}hr"
            time_hr = int(m_reg.group(1))
            bud_stage = np.nan
            rep = int(m_reg.group(2))
        elif m_bud:
            arm = "budding"
            cond = f"Bud_S{int(m_bud.group(1))}"
            time_hr = np.nan
            bud_stage = int(m_bud.group(1))
            rep = int(m_bud.group(2))
        elif m_body:
            arm = "body_map"
            cond = m_body.group(1)
            time_hr = np.nan
            bud_stage = np.nan
            rep = int(m_body.group(2))
        else:
            raise ValueError(f"Unrecognized TPM sample column: {col}")

        records.append(
            {
                "sample": col,
                "gsm": row["Sample"],
                "srr": row["sra:run_accession"],
                "arm": arm,
                "condition": cond,
                "time_hr": time_hr,
                "bud_stage": bud_stage,
                "replicate": rep,
                "fastq_mb_total": (b1 + b2) / 1e6,
                "fastq_r2_r1_ratio": b2 / b1,
            }
        )
    return pd.DataFrame(records).set_index("sample")


def build_adult_reference_modules(
    Xlog: pd.DataFrame, meta: pd.DataFrame, top_k: int = 50, min_margin: float = 1.0
) -> dict[str, list[str]]:
    """Define reference modules strictly from the 10 adult body_map samples."""
    t_means = {}
    for t in ADULT_TISSUES:
        cols = meta.index[meta["condition"] == t].tolist()
        t_means[t] = Xlog[cols].mean(axis=1)
    t_df = pd.DataFrame(t_means)

    specs = {
        "ref_hypostome_organizer": (["Hypostome"], ["BodyColumn", "BuddingZone", "Foot", "Tentacles"]),
        "ref_tentacle_control": (["Tentacles"], ["BodyColumn", "BuddingZone", "Foot", "Hypostome"]),
        "ref_trunk_baseline": (["BodyColumn", "BuddingZone"], ["Hypostome", "Tentacles", "Foot"]),
        "ref_foot_aboral": (["Foot"], ["BodyColumn", "BuddingZone", "Hypostome", "Tentacles"]),
    }

    modules: dict[str, list[str]] = {}
    for name, (targets, others) in specs.items():
        tgt_mean = t_df[targets].mean(axis=1)
        oth_max = t_df[others].max(axis=1)
        margin = tgt_mean - oth_max
        eligible = margin[margin > min_margin].sort_values(ascending=False)
        modules[name] = eligible.index[:top_k].tolist()
    return modules


def aggregate_trimmed_mean(mat: np.ndarray, trim_frac: float = 0.1) -> np.ndarray:
    """Aggregate genes (axis=0) -> samples (axis=1) with 10% trimmed mean."""
    if mat.shape[0] >= 10:
        return trim_mean(mat, proportiontocut=trim_frac, axis=0)
    return mat.mean(axis=0)


def unbiased_sq_dist(r1: np.ndarray, r2: np.ndarray, b1: np.ndarray, b2: np.ndarray) -> float:
    """Cross-replicate unbiased estimator of ||mu_reg - mu_bud||^2."""
    return float(np.dot(r1 - b1, r2 - b2))


def pooled_replicate_noise_norm(scores: pd.DataFrame, meta: pd.DataFrame, cols: list[str]) -> float:
    """RMS within-condition replicate noise norm across the 15 time-course pairs."""
    tc_conds = [f"Reg_{h}hr" for h in REG_HOURS] + [f"Bud_S{s}" for s in BUD_STAGES]
    sq_diffs = []
    for cond in tc_conds:
        s1 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 1)][0]
        s2 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 2)][0]
        v1 = scores.loc[s1, cols].to_numpy(dtype=np.float64)
        v2 = scores.loc[s2, cols].to_numpy(dtype=np.float64)
        sq_diffs.append(np.sum((v1 - v2) ** 2) / 2.0)
    return float(np.sqrt(np.mean(sq_diffs)))


def compute_scores(
    Xlog: pd.DataFrame,
    meta: pd.DataFrame,
    feature_genes: dict[str, list[str]],
    unannot_top200: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    tc_samples = meta.index[meta["arm"].isin(["regeneration", "budding"])].tolist()
    all_samples = Xlog.columns.tolist()

    # Method 1: z_trimmed (standardized strictly on 30 time-course samples)
    tc_mean = Xlog[tc_samples].mean(axis=1)
    tc_std = Xlog[tc_samples].std(axis=1, ddof=0).replace(0.0, 1.0)
    Z = Xlog.sub(tc_mean, axis=0).div(tc_std, axis=0)

    z_scores = pd.DataFrame(index=all_samples, dtype=np.float64)
    for fname, genes in feature_genes.items():
        z_scores[fname] = aggregate_trimmed_mean(Z.loc[genes, all_samples].to_numpy(), 0.1)

    # Unsupervised PCA on top 200 variable unannotated genes (fit on 30 TC samples only)
    U_tc = Z.loc[unannot_top200, tc_samples].to_numpy().T  # (30, 200)
    U_tc_centered = U_tc - U_tc.mean(axis=0, keepdims=True)
    _, _, Vt_u = np.linalg.svd(U_tc_centered, full_matrices=False)
    U_all = Z.loc[unannot_top200, all_samples].to_numpy().T - U_tc.mean(axis=0, keepdims=True)
    u_pcs = U_all @ Vt_u[:2].T
    # Orient sign deterministically so Reg_6hr mean > 0 on PC1 if applicable
    for k, cname in enumerate(["unannot_pc1", "unannot_pc2"]):
        v = u_pcs[:, k]
        mu = v[[all_samples.index(s) for s in tc_samples]].mean()
        sd = v[[all_samples.index(s) for s in tc_samples]].std(ddof=0)
        z_scores[cname] = (v - mu) / (sd if sd > 0 else 1.0)

    # Method 2: rank_score (within-sample percentile rank, then pathway mean, TC z-scaled)
    R = pd.DataFrame(index=Xlog.index, columns=all_samples, dtype=np.float64)
    n_genes = Xlog.shape[0]
    for col in all_samples:
        R[col] = rankdata(Xlog[col].to_numpy(), method="average") / float(n_genes)

    r_scores = pd.DataFrame(index=all_samples, dtype=np.float64)
    for fname, genes in feature_genes.items():
        raw_mean = R.loc[genes, all_samples].mean(axis=0)
        mu = raw_mean.loc[tc_samples].mean()
        sd = raw_mean.loc[tc_samples].std(ddof=0)
        r_scores[fname] = (raw_mean - mu) / (sd if sd > 0 else 1.0)

    # Rank-based PCA on same 200 unannotated genes (fit on 30 TC samples only)
    Ur_tc = R.loc[unannot_top200, tc_samples].to_numpy().T
    Ur_tc_mean = Ur_tc.mean(axis=0, keepdims=True)
    Ur_tc_std = Ur_tc.std(axis=0, ddof=0, keepdims=True)
    Ur_tc_std[Ur_tc_std == 0] = 1.0
    Ur_tc_z = (Ur_tc - Ur_tc_mean) / Ur_tc_std
    _, _, Vt_ur = np.linalg.svd(Ur_tc_z, full_matrices=False)
    Ur_all_z = (R.loc[unannot_top200, all_samples].to_numpy().T - Ur_tc_mean) / Ur_tc_std
    ur_pcs = Ur_all_z @ Vt_ur[:2].T
    for k, cname in enumerate(["unannot_pc1", "unannot_pc2"]):
        v = ur_pcs[:, k]
        mu = v[[all_samples.index(s) for s in tc_samples]].mean()
        sd = v[[all_samples.index(s) for s in tc_samples]].std(ddof=0)
        r_scores[cname] = (v - mu) / (sd if sd > 0 else 1.0)

    # Also return raw Z matrix for unannotated-space distance diagnostic
    return z_scores, r_scores, Z


def compute_divergence_summary(
    z_scores: pd.DataFrame,
    r_scores: pd.DataFrame,
    meta: pd.DataFrame,
    feature_groups: dict[str, str],
    feature_counts: dict[str, int],
) -> pd.DataFrame:
    tc_samples = meta.index[meta["arm"].isin(["regeneration", "budding"])].tolist()
    tc_conds = [f"Reg_{h}hr" for h in REG_HOURS] + [f"Bud_S{s}" for s in BUD_STAGES]

    rows = []
    for fname in z_scores.columns:
        zs = z_scores[fname]
        rs = r_scores[fname]
        corr_zr, _ = pearsonr(zs.loc[tc_samples], rs.loc[tc_samples])

        # Pooled replicate noise SD across 15 TC pairs (z_trimmed & rank)
        z_sq = []
        r_sq = []
        for cond in tc_conds:
            s1 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 2)][0]
            z_sq.append(((zs.loc[s1] - zs.loc[s2]) ** 2) / 2.0)
            r_sq.append(((rs.loc[s1] - rs.loc[s2]) ** 2) / 2.0)
        z_noise = float(np.sqrt(np.mean(z_sq)))
        r_noise = float(np.sqrt(np.mean(r_sq)))

        reg_means_z = {h: float(zs.loc[meta.index[meta["condition"] == f"Reg_{h}hr"]].mean()) for h in REG_HOURS}
        bud_means_z = {s: float(zs.loc[meta.index[meta["condition"] == f"Bud_S{s}"]].mean()) for s in BUD_STAGES}
        reg_means_r = {h: float(rs.loc[meta.index[meta["condition"] == f"Reg_{h}hr"]].mean()) for h in REG_HOURS}
        bud_means_r = {s: float(rs.loc[meta.index[meta["condition"] == f"Bud_S{s}"]].mean()) for s in BUD_STAGES}

        # Minimum absolute gap from each Reg(h) to ANY Bud(s) (clock-mismatch-safe!)
        best_h_z, best_gap_z, best_signed_z, best_s_z = None, -1.0, 0.0, None
        for h in REG_HOURS:
            nearest_s = min(BUD_STAGES, key=lambda s: abs(reg_means_z[h] - bud_means_z[s]))
            signed = reg_means_z[h] - bud_means_z[nearest_s]
            if abs(signed) > best_gap_z:
                best_gap_z = abs(signed)
                best_signed_z = signed
                best_h_z = h
                best_s_z = nearest_s

        best_gap_r = max(
            min(abs(reg_means_r[h] - bud_means_r[s]) for s in BUD_STAGES) for h in REG_HOURS
        )
        best_h_r = max(
            REG_HOURS,
            key=lambda h: min(abs(reg_means_r[h] - bud_means_r[s]) for s in BUD_STAGES),
        )

        # Max raw signed Reg > Bud and Bud > Reg differences
        reg_peak_hr = max(REG_HOURS, key=lambda h: reg_means_z[h])
        reg_min_hr = min(REG_HOURS, key=lambda h: reg_means_z[h])
        bud_peak_st = max(BUD_STAGES, key=lambda s: bud_means_z[s])
        bud_min_st = min(BUD_STAGES, key=lambda s: bud_means_z[s])

        rows.append(
            {
                "feature": fname,
                "group": feature_groups[fname],
                "n_genes": feature_counts[fname],
                "z_vs_rank_corr": round(float(corr_zr), 4),
                "rep_noise_sd_z": round(z_noise, 4),
                "reg_peak_hr": reg_peak_hr,
                "reg_min_hr": reg_min_hr,
                "reg_span_z": round(reg_means_z[reg_peak_hr] - reg_means_z[reg_min_hr], 4),
                "bud_peak_stage": bud_peak_st,
                "bud_min_stage": bud_min_st,
                "bud_span_z": round(bud_means_z[bud_peak_st] - bud_means_z[bud_min_st], 4),
                "peak_divergence_hr_z": best_h_z,
                "nearest_bud_at_peak_z": f"S{best_s_z}",
                "signed_gap_at_peak_z": round(best_signed_z, 4),
                "direction_at_peak": "Reg>Bud" if best_signed_z >= 0 else "Reg<Bud",
                "max_abs_gap_z": round(best_gap_z, 4),
                "max_abs_gap_snr_z": round(best_gap_z / z_noise if z_noise > 0 else np.nan, 3),
                "peak_divergence_hr_rank": best_h_r,
                "max_abs_gap_snr_rank": round(best_gap_r / r_noise if r_noise > 0 else np.nan, 3),
                "hypostome_mean_z": round(float(zs.loc[meta.index[meta["condition"] == "Hypostome"]].mean()), 4),
                "body_column_mean_z": round(float(zs.loc[meta.index[meta["condition"] == "BodyColumn"]].mean()), 4),
                "budding_zone_mean_z": round(float(zs.loc[meta.index[meta["condition"] == "BuddingZone"]].mean()), 4),
                "tentacles_mean_z": round(float(zs.loc[meta.index[meta["condition"] == "Tentacles"]].mean()), 4),
                "foot_mean_z": round(float(zs.loc[meta.index[meta["condition"] == "Foot"]].mean()), 4),
            }
        )
    df = pd.DataFrame(rows).sort_values("max_abs_gap_snr_z", ascending=False).reset_index(drop=True)
    return df


def compute_discernibility_timeline(
    z_scores: pd.DataFrame,
    r_scores: pd.DataFrame,
    Z_genes: pd.DataFrame,
    unannot_top200: list[str],
    meta: pd.DataFrame,
    pw_cols: list[str],
) -> pd.DataFrame:
    noise_z = pooled_replicate_noise_norm(z_scores, meta, pw_cols)
    noise_r = pooled_replicate_noise_norm(r_scores, meta, pw_cols)
    noise_org = pooled_replicate_noise_norm(z_scores, meta, ORGANIZER_SUBSET)

    # Unannotated-space replicate noise norm
    tc_conds = [f"Reg_{h}hr" for h in REG_HOURS] + [f"Bud_S{s}" for s in BUD_STAGES]
    u_sq = []
    for cond in tc_conds:
        s1 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 1)][0]
        s2 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 2)][0]
        v1 = Z_genes.loc[unannot_top200, s1].to_numpy()
        v2 = Z_genes.loc[unannot_top200, s2].to_numpy()
        u_sq.append(np.sum((v1 - v2) ** 2) / 2.0)
    noise_u = float(np.sqrt(np.mean(u_sq)))

    def get_reps(df: pd.DataFrame, cond: str, cols: list[str]):
        s1 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 1)][0]
        s2 = meta.index[(meta["condition"] == cond) & (meta["replicate"] == 2)][0]
        return df.loc[s1, cols].to_numpy(dtype=np.float64), df.loc[s2, cols].to_numpy(dtype=np.float64)

    rows = []
    for h in REG_HOURS:
        rcond = f"Reg_{h}hr"
        r1z, r2z = get_reps(z_scores, rcond, pw_cols)
        r1r, r2r = get_reps(r_scores, rcond, pw_cols)
        r1o, r2o = get_reps(z_scores, rcond, ORGANIZER_SUBSET)

        # Nearest budding stage by cross-replicate unbiased squared distance
        best_sz, best_sq_z = None, float("inf")
        for s in BUD_STAGES:
            b1, b2 = get_reps(z_scores, f"Bud_S{s}", pw_cols)
            sq = unbiased_sq_dist(r1z, r2z, b1, b2)
            if sq < best_sq_z:
                best_sq_z, best_sz = sq, s
        b1z, b2z = get_reps(z_scores, f"Bud_S{best_sz}", pw_cols)
        raw_dist_z = float(np.linalg.norm(0.5 * (r1z + r2z) - 0.5 * (b1z + b2z)))
        unb_dist_z = float(np.sqrt(max(0.0, best_sq_z)))

        best_sr, best_sq_r = None, float("inf")
        for s in BUD_STAGES:
            b1, b2 = get_reps(r_scores, f"Bud_S{s}", pw_cols)
            sq = unbiased_sq_dist(r1r, r2r, b1, b2)
            if sq < best_sq_r:
                best_sq_r, best_sr = sq, s
        b1r, b2r = get_reps(r_scores, f"Bud_S{best_sr}", pw_cols)
        raw_dist_r = float(np.linalg.norm(0.5 * (r1r + r2r) - 0.5 * (b1r + b2r)))
        unb_dist_r = float(np.sqrt(max(0.0, best_sq_r)))

        # Organizer-only 5-feature nearest budding stage
        best_so, best_sq_o = None, float("inf")
        for s in BUD_STAGES:
            b1, b2 = get_reps(z_scores, f"Bud_S{s}", ORGANIZER_SUBSET)
            sq = unbiased_sq_dist(r1o, r2o, b1, b2)
            if sq < best_sq_o:
                best_sq_o, best_so = sq, s
        unb_dist_o = float(np.sqrt(max(0.0, best_sq_o)))

        # Unannotated top-200 space
        su1 = meta.index[(meta["condition"] == rcond) & (meta["replicate"] == 1)][0]
        su2 = meta.index[(meta["condition"] == rcond) & (meta["replicate"] == 2)][0]
        ru1 = Z_genes.loc[unannot_top200, su1].to_numpy()
        ru2 = Z_genes.loc[unannot_top200, su2].to_numpy()
        best_su, best_sq_u = None, float("inf")
        for s in BUD_STAGES:
            bs1 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 1)][0]
            bs2 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 2)][0]
            bu1 = Z_genes.loc[unannot_top200, bs1].to_numpy()
            bu2 = Z_genes.loc[unannot_top200, bs2].to_numpy()
            sq = unbiased_sq_dist(ru1, ru2, bu1, bu2)
            if sq < best_sq_u:
                best_sq_u, best_su = sq, s
        unb_dist_u = float(np.sqrt(max(0.0, best_sq_u)))

        # Sensitivity: Reg_6hr_rep2 excluded (use rep1 only at 6h)
        if h == 6:
            bud_mean_at_s = 0.5 * (b1z + b2z)
            sens_raw = float(np.linalg.norm(r1z - bud_mean_at_s))
            sens_snr = sens_raw / noise_z
        else:
            sens_raw = np.nan
            sens_snr = np.nan

        # Top 3 contributing pathways at this hour (signed Reg - Bud(s*))
        diff_vec = 0.5 * (r1z + r2z) - 0.5 * (b1z + b2z)
        top3_idx = np.argsort(np.abs(diff_vec))[::-1][:3]
        top3_str = "; ".join(f"{pw_cols[i]}({diff_vec[i]:+.2f})" for i in top3_idx)

        rows.append(
            {
                "time_hr": h,
                "nearest_bud_stage_z": f"S{best_sz}",
                "raw_dist_z": round(raw_dist_z, 4),
                "unbiased_dist_z": round(unb_dist_z, 4),
                "rep_noise_norm_z": round(noise_z, 4),
                "discernibility_snr_z": round(unb_dist_z / noise_z, 3),
                "nearest_bud_stage_rank": f"S{best_sr}",
                "raw_dist_rank": round(raw_dist_r, 4),
                "unbiased_dist_rank": round(unb_dist_r, 4),
                "rep_noise_norm_rank": round(noise_r, 4),
                "discernibility_snr_rank": round(unb_dist_r / noise_r, 3),
                "reg6_rep1_only_raw_dist_z": round(sens_raw, 4) if not np.isnan(sens_raw) else "",
                "reg6_rep1_only_snr_z": round(sens_snr, 3) if not np.isnan(sens_snr) else "",
                "nearest_bud_stage_org5": f"S{best_so}",
                "org5_snr_z": round(unb_dist_o / noise_org, 3),
                "nearest_bud_stage_unannot200": f"S{best_su}",
                "unannot200_snr_z": round(unb_dist_u / noise_u, 3),
                "top3_divergent_pathways_z": top3_str,
            }
        )
    return pd.DataFrame(rows)


def make_figures(
    z_scores: pd.DataFrame,
    r_scores: pd.DataFrame,
    meta: pd.DataFrame,
    summary_df: pd.DataFrame,
    timeline_df: pd.DataFrame,
    pw_cols: list[str],
) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 8.5,
            "axes.titlesize": 9.2,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.2,
            "ytick.labelsize": 7.2,
            "figure.facecolor": "white",
            "axes.facecolor": "#fafafa",
            "axes.edgecolor": "#cccccc",
            "axes.grid": True,
            "grid.alpha": 0.3,
        }
    )

    c_reg = "#c93b2b"
    c_bud = "#1f7a8c"
    c_hypo = "#7b2cbf"
    c_bc = "#5c6b73"
    c_tent = "#d99100"

    # --- Figure 1: All 17 pathways + 4 ref modules (21 panels: 7 x 3) ---
    ordered_features = (
        summary_df[summary_df["group"] == "pathway"]["feature"].tolist()
        + ["ref_hypostome_organizer", "ref_tentacle_control", "ref_trunk_baseline", "ref_foot_aboral"]
    )
    n_feat = len(ordered_features)
    ncols = 3
    nrows = int(np.ceil(n_feat / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(15.5, nrows * 2.55), squeeze=False)

    # Plot both on normalized ordinal index 0..1 (Reg tick positions mapped evenly for visual comparison,
    # keeping exact hour / stage labels on twin top/bottom x-axes)
    x_reg = np.linspace(0, 1, len(REG_HOURS))
    x_bud = np.linspace(0, 1, len(BUD_STAGES))

    for i, feat in enumerate(ordered_features):
        ax = axes[i // ncols, i % ncols]
        row_info = summary_df[summary_df["feature"] == feat].iloc[0]

        # Adult reference lines (qualitative)
        ax.axhline(row_info["hypostome_mean_z"], color=c_hypo, ls="--", lw=1.0, alpha=0.8, label="Adult Hypostome")
        ax.axhline(row_info["body_column_mean_z"], color=c_bc, ls=":", lw=1.0, alpha=0.8, label="Adult BodyCol")
        if feat == "ref_tentacle_control":
            ax.axhline(row_info["tentacles_mean_z"], color=c_tent, ls="-.", lw=1.0, alpha=0.8, label="Adult Tentacles")

        # Regeneration replicates + mean
        reg_m, reg_r1, reg_r2 = [], [], []
        for h in REG_HOURS:
            s1 = meta.index[(meta["condition"] == f"Reg_{h}hr") & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == f"Reg_{h}hr") & (meta["replicate"] == 2)][0]
            v1, v2 = float(z_scores.loc[s1, feat]), float(z_scores.loc[s2, feat])
            reg_r1.append(v1)
            reg_r2.append(v2)
            reg_m.append(0.5 * (v1 + v2))
        ax.scatter(x_reg, reg_r1, color=c_reg, s=16, alpha=0.55, zorder=3)
        ax.scatter(x_reg, reg_r2, color=c_reg, s=16, alpha=0.55, zorder=3)
        ax.plot(x_reg, reg_m, color=c_reg, lw=2.0, label="Reg (0–48 h)", zorder=4)

        # Budding replicates + mean
        bud_m, bud_r1, bud_r2 = [], [], []
        for s in BUD_STAGES:
            s1 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 2)][0]
            v1, v2 = float(z_scores.loc[s1, feat]), float(z_scores.loc[s2, feat])
            bud_r1.append(v1)
            bud_r2.append(v2)
            bud_m.append(0.5 * (v1 + v2))
        ax.scatter(x_bud, bud_r1, color=c_bud, s=16, marker="s", alpha=0.55, zorder=3)
        ax.scatter(x_bud, bud_r2, color=c_bud, s=16, marker="s", alpha=0.55, zorder=3)
        ax.plot(x_bud, bud_m, color=c_bud, lw=2.0, ls="-", label="Bud (S1–S10)", zorder=4)

        tag = "REF" if feat.startswith("ref_") else f"SNR={row_info['max_abs_gap_snr_z']:.1f}"
        ax.set_title(
            f"{feat}  (n={int(row_info['n_genes'])}, {tag}, pk={int(row_info['peak_divergence_hr_z'])}h)",
            fontweight="bold",
        )
        ax.set_xticks(x_reg)
        ax.set_xticklabels([f"{h}h" for h in REG_HOURS], color=c_reg)
        ax_top = ax.twiny()
        ax_top.set_xlim(ax.get_xlim())
        ax_top.set_xticks(x_bud)
        ax_top.set_xticklabels([f"S{s}" for s in BUD_STAGES], color=c_bud, fontsize=6.6)
        ax_top.grid(False)
        if i % ncols == 0:
            ax.set_ylabel("z_trimmed score")

    for j in range(n_feat, nrows * ncols):
        axes[j // ncols, j % ncols].axis("off")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 0.996), frameon=True, fontsize=9)
    fig.suptitle(
        "Hydra RNA-seq (GSE127279): All 17 Pathways + 4 Held-Out Adult Reference Modules (Sorted by Healing vs. Budding SNR)",
        y=1.012,
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.978])
    fig.savefig(FIG_DIR / "fig1_all_pathways_trajectories.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # --- Figure 2: Discernibility timeline + signed deviation heatmap ---
    fig = plt.figure(figsize=(14.8, 6.8))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.35], wspace=0.38)

    ax1 = fig.add_subplot(gs[0])
    xi = np.arange(len(REG_HOURS))
    ax1.plot(xi, timeline_df["discernibility_snr_z"], "-o", color=c_reg, lw=2.3, ms=7, label="17 pathways (z_trimmed)")
    ax1.plot(xi, timeline_df["discernibility_snr_rank"], "--s", color="#1f7a8c", lw=2.0, ms=6, label="17 pathways (rank_score)")
    ax1.plot(xi, timeline_df["unannot200_snr_z"], ":^", color="#6c757d", lw=1.8, ms=6, label="Top 200 unannotated genes")
    ax1.axhline(1.0, color="black", ls="--", lw=1.1, alpha=0.75, label="Noise floor (SNR = 1.0)")

    # Plot Reg_6hr_rep1-only sensitivity marker
    r6_sens = timeline_df.loc[timeline_df["time_hr"] == 6, "reg6_rep1_only_snr_z"].values[0]
    if r6_sens != "":
        idx6 = REG_HOURS.index(6)
        ax1.scatter([idx6], [float(r6_sens)], color="#f59f00", s=85, zorder=5, edgecolor="black", lw=0.8, label="6h rep1 only (excl. rep2)")

    for i, row in timeline_df.iterrows():
        ax1.annotate(
            f"→{row['nearest_bud_stage_z']}",
            (xi[i], row["discernibility_snr_z"]),
            textcoords="offset points",
            xytext=(0, 8),
            ha="center",
            fontsize=7.3,
            color=c_reg,
            fontweight="bold",
        )

    ax1.set_xticks(xi)
    ax1.set_xticklabels([f"{h}h" for h in REG_HOURS])
    ax1.set_xlabel("Head Regeneration Time (hours post-bisection)")
    ax1.set_ylabel("Unbiased Distance / Replicate Noise Norm (SNR)")
    ax1.set_title("When Do Regeneration & Budding Become Discernible?\n(Nearest budding stage annotated above each point)", fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True)

    # Right: heatmap of signed deviation Reg(t) - Bud(s*(t)) for all 17 pathways
    ax2 = fig.add_subplot(gs[1])
    pw_sorted = summary_df[summary_df["group"] == "pathway"]["feature"].tolist()
    heat = np.zeros((len(pw_sorted), len(REG_HOURS)))
    for j, h in enumerate(REG_HOURS):
        ns = timeline_df.loc[j, "nearest_bud_stage_z"]
        reg_m = z_scores.loc[meta.index[meta["condition"] == f"Reg_{h}hr"], pw_sorted].mean(axis=0)
        bud_m = z_scores.loc[meta.index[meta["condition"] == f"Bud_{ns}"], pw_sorted].mean(axis=0)
        heat[:, j] = (reg_m - bud_m).to_numpy()

    vmax = np.max(np.abs(heat))
    im = ax2.imshow(heat, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax2.set_yticks(np.arange(len(pw_sorted)))
    ax2.set_yticklabels(pw_sorted, fontsize=8.0)
    ax2.set_xticks(np.arange(len(REG_HOURS)))
    ax2.set_xticklabels([f"{h}h\n({timeline_df.loc[j, 'nearest_bud_stage_z']})" for j, h in enumerate(REG_HOURS)])
    ax2.set_xlabel("Regeneration Time (nearest Budding stage in parens)")
    ax2.set_title("Signed Pathway Deviation: Reg(t) − Bud(s*(t))\n(Red = higher in healing, Blue = higher in budding)", fontweight="bold")
    ax2.grid(False)
    for r in range(heat.shape[0]):
        for c in range(heat.shape[1]):
            val = heat[r, c]
            txt_color = "white" if abs(val) > 0.58 * vmax else "#222222"
            ax2.text(c, r, f"{val:+.2f}", ha="center", va="center", fontsize=6.4, color=txt_color)
    cbar = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.03)
    cbar.set_label("z_trimmed difference")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_discernibility_timeline.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # --- Figure 3: 2D phase portrait (Head Organizer vs Top Healing-Divergent Pathways) ---
    top_reg_div = (
        summary_df[(summary_df["group"] == "pathway") & (summary_df["direction_at_peak"] == "Reg>Bud")]["feature"]
        .head(4)
        .tolist()
    )
    if len(top_reg_div) < 3:
        top_reg_div = summary_df[summary_df["group"] == "pathway"]["feature"].head(4).tolist()

    org_axis = z_scores[ORGANIZER_SUBSET].mean(axis=1)
    inj_axis = z_scores[top_reg_div].mean(axis=1)

    fig, ax = plt.subplots(figsize=(9.2, 6.8))
    # Individual replicates
    reg_idx = meta.index[meta["arm"] == "regeneration"]
    bud_idx = meta.index[meta["arm"] == "budding"]
    ax.scatter(org_axis.loc[reg_idx], inj_axis.loc[reg_idx], color=c_reg, s=26, alpha=0.38, zorder=2)
    ax.scatter(org_axis.loc[bud_idx], inj_axis.loc[bud_idx], color=c_bud, s=26, marker="s", alpha=0.38, zorder=2)

    # Mean trajectories with arrows
    reg_pts = np.array([[org_axis.loc[meta.index[meta["condition"] == f"Reg_{h}hr"]].mean(),
                         inj_axis.loc[meta.index[meta["condition"] == f"Reg_{h}hr"]].mean()] for h in REG_HOURS])
    bud_pts = np.array([[org_axis.loc[meta.index[meta["condition"] == f"Bud_S{s}"]].mean(),
                         inj_axis.loc[meta.index[meta["condition"] == f"Bud_S{s}"]].mean()] for s in BUD_STAGES])

    ax.plot(reg_pts[:, 0], reg_pts[:, 1], "-o", color=c_reg, lw=2.3, ms=7, label="Regeneration (0 → 48 h)", zorder=4)
    for i in range(len(REG_HOURS) - 1):
        ax.annotate("", xy=reg_pts[i + 1], xytext=reg_pts[i], arrowprops=dict(arrowstyle="->", color=c_reg, lw=1.4, shrinkA=5, shrinkB=5))
    for i, h in enumerate(REG_HOURS):
        ax.annotate(f"{h}h", reg_pts[i], xytext=(6, 5), textcoords="offset points", color=c_reg, fontsize=8.0, fontweight="bold")

    ax.plot(bud_pts[:, 0], bud_pts[:, 1], "-s", color=c_bud, lw=2.3, ms=7, label="Budding (S1 → S10)", zorder=4)
    for i in range(len(BUD_STAGES) - 1):
        ax.annotate("", xy=bud_pts[i + 1], xytext=bud_pts[i], arrowprops=dict(arrowstyle="->", color=c_bud, lw=1.4, shrinkA=5, shrinkB=5))
    for i, s in enumerate(BUD_STAGES):
        ax.annotate(f"S{s}", bud_pts[i], xytext=(6, -9), textcoords="offset points", color=c_bud, fontsize=8.0, fontweight="bold")

    # Adult reference anchors (qualitative)
    adult_style = {
        "Hypostome": (c_hypo, "*", 210),
        "BodyColumn": (c_bc, "D", 90),
        "BuddingZone": ("#2a9d8f", "^", 105),
        "Tentacles": (c_tent, "P", 120),
        "Foot": ("#6d597a", "v", 95),
    }
    for t, (col, mk, sz) in adult_style.items():
        idxs = meta.index[meta["condition"] == t]
        px, py = float(org_axis.loc[idxs].mean()), float(inj_axis.loc[idxs].mean())
        ax.scatter([px], [py], color=col, marker=mk, s=sz, edgecolor="black", lw=0.8, zorder=5, label=f"Adult {t} (ref)")
        ax.annotate(t, (px, py), xytext=(7, 5), textcoords="offset points", color=col, fontsize=7.8, fontweight="bold")

    ax.set_xlabel("Head Organizer Composite\n(mean z_trimmed: wnt_ligands, wnt_core, organizer_tfs, head_patterning_tfs, ref_hypostome)")
    ax.set_ylabel("Top Reg>Bud Divergent Composite\n(" + ", ".join(top_reg_div) + ")")
    ax.set_title("Phase Portrait: Head-Organizer Progression vs. Healing-Divergent Pathways", fontweight="bold", fontsize=11)
    ax.legend(loc="best", fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_organizer_vs_injury_phase_portrait.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading data...")
    tpm = load_tpm_matrix(TPM_PATH)
    gene_desc, gene_gos = load_annotations(ANN_PATH)
    meta = load_metadata(META_PATH, tpm.columns.tolist())
    Xlog = np.log2(tpm + 1.0)

    print(f"TPM matrix: {tpm.shape[0]:,} genes x {tpm.shape[1]} samples | Meta matched: {len(meta)}/{tpm.shape[1]}")

    # Check annotation vs unannotated stats
    ann_genes = [g for g in tpm.index if g in gene_desc]
    unann_genes = [g for g in tpm.index if g not in gene_desc]
    tc_samples = meta.index[meta["arm"].isin(["regeneration", "budding"])].tolist()
    reg_samples = meta.index[meta["arm"] == "regeneration"].tolist()
    bud_samples = meta.index[meta["arm"] == "budding"].tolist()

    tc_var = Xlog[tc_samples].var(axis=1)
    reg_rng = Xlog[reg_samples].max(axis=1) - Xlog[reg_samples].min(axis=1)
    bud_rng = Xlog[bud_samples].max(axis=1) - Xlog[bud_samples].min(axis=1)
    top500_var = set(tc_var.sort_values(ascending=False).head(500).index)
    top300_reg = set((reg_rng - bud_rng).sort_values(ascending=False).head(300).index)
    top300_shr = set(np.minimum(reg_rng, bud_rng).sort_values(ascending=False).head(300).index)

    print("\n=== ANNOTATED vs. UNANNOTATED GENE DIAGNOSTIC ===")
    for label, gset in [("Annotated", ann_genes), ("Unannotated", unann_genes)]:
        m_vals = Xlog.loc[gset, tc_samples].mean(axis=1)
        print(
            f"  {label:12s}: n={len(gset):6,} ({len(gset)/len(tpm)*100:4.1f}%) | "
            f"log2(TPM+1) median={m_vals.median():.2f}, mean={m_vals.mean():.2f}, q90={m_vals.quantile(0.9):.2f} | "
            f"in top500_var={sum(g in top500_var for g in gset):3d}/500 | "
            f"in top300_reg_dom={sum(g in top300_reg for g in gset):3d}/300 | "
            f"in top300_shared={sum(g in top300_shr for g in gset):3d}/300"
        )

    # Diagnostic: KS1 raw TPM across all 20 conditions
    print("\n=== KS1 EXPRESSION DIAGNOSTIC (TPM, mean [rep1, rep2]) ===")
    for gid in ["Sc4wPfr_661.g19812", "Sc4wPfr_661.g19814"]:
        if gid not in tpm.index:
            continue
        print(f"  {gid} ({gene_desc.get(gid, '')[:60]}):")
        parts = []
        for h in REG_HOURS:
            s1 = meta.index[(meta["condition"] == f"Reg_{h}hr") & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == f"Reg_{h}hr") & (meta["replicate"] == 2)][0]
            v1, v2 = tpm.loc[gid, s1], tpm.loc[gid, s2]
            parts.append(f"{h}h:{0.5*(v1+v2):.1f}")
        print("    Reg:  " + "  ".join(parts))
        parts = []
        for s in BUD_STAGES:
            s1 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == f"Bud_S{s}") & (meta["replicate"] == 2)][0]
            v1, v2 = tpm.loc[gid, s1], tpm.loc[gid, s2]
            parts.append(f"S{s}:{0.5*(v1+v2):.1f}")
        print("    Bud:  " + "  ".join(parts))
        parts = []
        for t in ADULT_TISSUES:
            s1 = meta.index[(meta["condition"] == t) & (meta["replicate"] == 1)][0]
            s2 = meta.index[(meta["condition"] == t) & (meta["replicate"] == 2)][0]
            v1, v2 = tpm.loc[gid, s1], tpm.loc[gid, s2]
            parts.append(f"{t}:{0.5*(v1+v2):.1f}")
        print("    Body: " + "  ".join(parts))

    # Build gene memberships
    feature_genes: dict[str, list[str]] = {}
    feature_groups: dict[str, str] = {}
    membership_rows = []

    print("\n=== PATHWAY MEMBERSHIP COUNTS ===")
    for pname, pattern in PATHWAY_REGEXES.items():
        rx = re.compile(pattern, re.IGNORECASE)
        hits = [g for g in ann_genes if rx.search(gene_desc[g])]
        feature_genes[pname] = hits
        feature_groups[pname] = "pathway"
        print(f"  {pname:26s}: {len(hits):4d} genes")
        if len(hits) < 4:
            print(f"    WARNING: fewer than 4 genes matched for {pname}!")
        for g in hits:
            membership_rows.append(
                {
                    "feature": pname,
                    "group": "pathway",
                    "gene_id": g,
                    "annotation": gene_desc.get(g, ""),
                }
            )

    ref_modules = build_adult_reference_modules(Xlog, meta, top_k=50, min_margin=1.0)
    print("\n=== HELD-OUT ADULT REFERENCE MODULES (adult body_map only) ===")
    for rname, hits in ref_modules.items():
        feature_genes[rname] = hits
        feature_groups[rname] = "adult_ref"
        print(f"  {rname:26s}: {len(hits):4d} genes")
        for g in hits:
            membership_rows.append(
                {
                    "feature": rname,
                    "group": "adult_ref",
                    "gene_id": g,
                    "annotation": gene_desc.get(g, "(unannotated)"),
                }
            )

    unannot_top200 = tc_var.loc[unann_genes].sort_values(ascending=False).head(200).index.tolist()
    feature_groups["unannot_pc1"] = "unannotated_pca"
    feature_groups["unannot_pc2"] = "unannotated_pca"
    for g in unannot_top200:
        membership_rows.append(
            {
                "feature": "unannot_top200_pca",
                "group": "unannotated_pca",
                "gene_id": g,
                "annotation": "(unannotated)",
            }
        )

    pd.DataFrame(membership_rows).to_csv(OUT_DIR / "pathway_gene_membership.csv", index=False)

    # Compute dual scores
    z_scores, r_scores, Z_genes = compute_scores(Xlog, meta, feature_genes, unannot_top200)
    z_out = meta.join(z_scores)
    r_out = meta.join(r_scores)
    z_out.to_csv(OUT_DIR / "pathway_scores_z_trimmed.csv")
    r_out.to_csv(OUT_DIR / "pathway_scores_rank.csv")

    assert not z_scores.isna().any().any(), "NaNs found in z_scores!"
    assert not r_scores.isna().any().any(), "NaNs found in r_scores!"

    feature_counts = {k: len(v) for k, v in feature_genes.items()}
    feature_counts["unannot_pc1"] = 200
    feature_counts["unannot_pc2"] = 200

    pw_cols = list(PATHWAY_REGEXES.keys())
    summary_df = compute_divergence_summary(z_scores, r_scores, meta, feature_groups, feature_counts)
    summary_df.to_csv(OUT_DIR / "pathway_divergence_summary.csv", index=False)

    timeline_df = compute_discernibility_timeline(z_scores, r_scores, Z_genes, unannot_top200, meta, pw_cols)
    timeline_df.to_csv(OUT_DIR / "discernibility_timeline.csv", index=False)

    # QC: correlation of top pathway PCs (17 pathways, 30 TC samples) with fastq depth and R2/R1
    P_tc = z_scores.loc[tc_samples, pw_cols].to_numpy()
    P_c = P_tc - P_tc.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(P_c, full_matrices=False)
    ve = (S ** 2) / np.sum(S ** 2)
    pcs = U * S
    depths = meta.loc[tc_samples, "fastq_mb_total"].to_numpy()
    ratios = meta.loc[tc_samples, "fastq_r2_r1_ratio"].to_numpy()
    print("\n=== PATHWAY-SPACE QC (17 pathways, 30 TC samples) ===")
    for k in range(3):
        rd = pearsonr(pcs[:, k], depths)[0]
        rr = pearsonr(pcs[:, k], ratios)[0]
        print(f"  Pathway PC{k+1} ({ve[k]*100:4.1f}%): r(fastq_MB)={rd:+.3f}, r(R2/R1)={rr:+.3f}")

    # Check exact Reg_0hr vs BuddingZone / BodyColumn & pathway summary
    print("\n=== PATHWAY DIVERGENCE SUMMARY (sorted by max_abs_gap_snr_z) ===")
    cols_show = [
        "feature",
        "group",
        "n_genes",
        "max_abs_gap_snr_z",
        "max_abs_gap_snr_rank",
        "peak_divergence_hr_z",
        "nearest_bud_at_peak_z",
        "direction_at_peak",
        "z_vs_rank_corr",
    ]
    print(summary_df[cols_show].to_string(index=False))

    print("\n=== DISCERNIBILITY TIMELINE (17-pathway space) ===")
    t_show = [
        "time_hr",
        "nearest_bud_stage_z",
        "discernibility_snr_z",
        "nearest_bud_stage_rank",
        "discernibility_snr_rank",
        "reg6_rep1_only_snr_z",
        "nearest_bud_stage_org5",
        "unannot200_snr_z",
        "top3_divergent_pathways_z",
    ]
    print(timeline_df[t_show].to_string(index=False))

    make_figures(z_scores, r_scores, meta, summary_df, timeline_df, pw_cols)
    print(f"\nSaved CSVs to {OUT_DIR} and figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
