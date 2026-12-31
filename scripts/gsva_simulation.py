"""Animated GSVA v3 Dual-Clock Simulations & Static QC/Sensitivity Figure.

Generates strictly from Data/RNA-seq/gsva_v3/ (read-only):
  1. sim1_dual_clock_gsva_simulation.gif  (+ sim1_final_frame.png)
  2. sim2_pathway_wave_simulation.gif     (+ sim2_final_frame.png)
  3. fig_qc_and_sensitivity.png

Usage:
  python scripts/gsva_simulation.py                  # headless export via PillowWriter
  python scripts/gsva_simulation.py --show           # open paused interactive windows (skips re-export if files exist)
  python scripts/gsva_simulation.py --show --sim 1   # open only Simulation 1 (paused at Frame 0)
  python scripts/gsva_simulation.py --show --export  # force re-export GIFs/PNGs and open paused windows
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
import numpy as np
import pandas as pd

# Only force Agg if not running with --show (decided inside main before pyplot import)


# ---------------------------------------------------------------------------
# Constants & visual palette
# ---------------------------------------------------------------------------
BASE_DIR = Path(__file__).resolve().parents[1] / "Data" / "RNA-seq" / "gsva_v3"
FIG_DIR = BASE_DIR / "figures"

COLOR_REG = "#c93b2b"       # crimson
COLOR_REG_SOFT = "#f4c9c4"
COLOR_BUD = "#1f7a8c"       # teal
COLOR_BUD_SOFT = "#c4e2e8"
COLOR_NOISE = "#495057"     # slate gray
COLOR_RELIABLE = "#e67700"  # amber-orange
COLOR_LEAK = "#a61e4d"      # deep magenta-rust for leak tags
COLOR_TRG = "#5c4d7d"       # muted plum-slate for Unnamed TRG track
COLOR_GRID = "#e6eaef"
COLOR_CARD = "#f8f9fb"
COLOR_TEXT = "#1e242b"
COLOR_MUTED = "#6c757d"

# Biological ordering for the 13 kept pathways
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

# Horizontal group separators (indices after which a subtle divider sits, top-to-bottom)
PATHWAY_GROUPS: List[Tuple[str, List[str]]] = [
    ("Patterning", ["Wnt_canonical", "Wnt_other", "AP_patterning"]),
    ("MAPK", ["MAPK_cascade", "MAPK_pos_reg", "MAPK_neg_reg"]),
    ("Immune / Stress", ["Innate_immune", "Oxidative_stress"]),
    ("Matrix / Protease", ["Endopeptidase_inhib", "ECM_organization", "Proteolysis"]),
    ("Multi-tissue", ["K_ion_transport", "GPCR_signaling"]),
]

SPARK_MARKERS: List[str] = [
    "c-Fos",
    "Jun/AP-1",
    "Wnt3",
    "Wnt1_a",
    "Brachyury",
    "ARX",
    "DUSP7",
    "Kunitz_KCP4",
    "KS1",
]

ADULT_TISSUES: List[str] = [
    "Hypostome",
    "BodyColumn",
    "BuddingZone",
    "Tentacles",
    "Foot",
]

BUD_STAGE_LABELS: Dict[int, str] = {s: f"S{s}" for s in range(1, 11)}
REG_HOURS_ALL = [0, 2, 4, 6, 12, 24, 48]
BUD_STAGES_PRESENT = [1, 3, 4, 5, 6, 7, 8, 10]
BUD_STAGES_MISSING = [2, 9]

# Curated label offsets (dx, dy in data coords) for PCA Panel 1 to avoid overlaps
PCA_LABEL_OFFSETS: Dict[Tuple[str, int], Tuple[float, float, str, str]] = {
    ("Reg", 0):  (0.06, -0.10, "left", "top"),
    ("Reg", 2):  (-0.14,  0.07, "right", "bottom"),
    ("Reg", 4):  (-0.08, -0.14, "center", "top"),
    ("Reg", 6):  (-0.11, -0.10, "right", "top"),
    ("Reg", 12): (0.01, -0.17, "center", "top"),
    ("Reg", 24): (-0.12,  0.14, "right", "bottom"),
    ("Reg", 48): (0.10,  0.12, "left", "bottom"),
    ("Bud", 1):  (-0.08,  0.15, "center", "bottom"),
    ("Bud", 3):  (0.11,  0.13, "left", "bottom"),
    ("Bud", 4):  (0.07, -0.11, "left", "top"),
    ("Bud", 5):  (0.08, -0.09, "left", "top"),
    ("Bud", 6):  (0.08,  0.20, "left", "bottom"),
    ("Bud", 7):  (0.07,  0.12, "center", "bottom"),
    ("Bud", 8):  (0.06, -0.13, "center", "top"),
    ("Bud", 10): (-0.14, -0.22, "right", "top"),
}


# ---------------------------------------------------------------------------
# Data loading & validation
# ---------------------------------------------------------------------------
def load_all_data() -> Dict[str, object]:
    """Read and join all saved gsva_v3 outputs strictly read-only."""
    with open(BASE_DIR / "run_metadata.json", "r", encoding="utf-8") as f:
        meta = json.load(f)

    kept = list(meta["kept_pathways"])
    pathways = [p for p in PATHWAY_ORDER if p in kept]
    assert len(pathways) == len(kept) == 13, f"Expected 13 pathways, got {len(pathways)}"

    pca = pd.read_csv(BASE_DIR / "pca_bud_reg.csv")
    gsva_pooled = pd.read_csv(BASE_DIR / "gsva_pooled.csv")
    gsva_arm = pd.read_csv(BASE_DIR / "gsva_arm_separate.csv")
    gsva_mask = pd.read_csv(BASE_DIR / "gsva_leak_masked.csv")
    audit = pd.read_csv(BASE_DIR / "pathway_audit_summary.csv")
    dyn_reg = pd.read_csv(BASE_DIR / "dynamics_reg.csv").sort_values("stage_num").reset_index(drop=True)
    dyn_bud = pd.read_csv(BASE_DIR / "dynamics_bud.csv").sort_values("stage_num").reset_index(drop=True)
    cross_dist = pd.read_csv(BASE_DIR / "cross_arm_distance.csv")
    sens = pd.read_csv(BASE_DIR / "sensitivity_summary.csv")
    adult = pd.read_csv(BASE_DIR / "adult_ref_panel.csv")
    qc = pd.read_csv(BASE_DIR / "qc_depth_zeros.csv")
    markers = pd.read_csv(BASE_DIR / "marker_panel_data.csv")
    trg = pd.read_csv(BASE_DIR / "unannot_trg_track.csv")

    # Join sample metadata onto gsva_pooled (inner merge keeps the 30 Bud+Reg samples)
    gsva_br = pca[["sample", "arm", "condition", "stage_num", "rep"]].merge(
        gsva_pooled, on="sample", how="inner"
    )
    assert len(gsva_br) == 30, f"Expected 30 Bud+Reg rows, got {len(gsva_br)}"

    # Leak percentage lookup
    leak_pct_map = dict(zip(sens["pathway"], sens["pct_leak_flagged"]))

    # Mean & replicate arrays per arm sorted by stage_num
    reg_df = gsva_br[gsva_br["arm"] == "Reg"].sort_values(["stage_num", "rep"]).reset_index(drop=True)
    bud_df = gsva_br[gsva_br["arm"] == "Bud"].sort_values(["stage_num", "rep"]).reset_index(drop=True)

    reg_pca_c = (
        pca[pca["arm"] == "Reg"]
        .groupby(["condition", "stage_num"], as_index=False)[["PC1", "PC2"]]
        .mean()
        .sort_values("stage_num")
        .reset_index(drop=True)
    )
    bud_pca_c = (
        pca[pca["arm"] == "Bud"]
        .groupby(["condition", "stage_num"], as_index=False)[["PC1", "PC2"]]
        .mean()
        .sort_values("stage_num")
        .reset_index(drop=True)
    )

    trg_reg = trg[trg["arm"] == "Reg"].sort_values("stage_num").reset_index(drop=True)
    trg_bud = trg[trg["arm"] == "Bud"].sort_values("stage_num").reset_index(drop=True)

    return {
        "meta": meta,
        "pathways": pathways,
        "pca": pca,
        "reg_pca_c": reg_pca_c,
        "bud_pca_c": bud_pca_c,
        "gsva_br": gsva_br,
        "gsva_arm": gsva_arm,
        "gsva_mask": gsva_mask,
        "reg_df": reg_df,
        "bud_df": bud_df,
        "audit": audit,
        "dyn_reg": dyn_reg,
        "dyn_bud": dyn_bud,
        "cross_dist": cross_dist,
        "sens": sens,
        "leak_pct_map": leak_pct_map,
        "adult": adult,
        "qc": qc,
        "markers": markers,
        "trg_reg": trg_reg,
        "trg_bud": trg_bud,
    }


def interp_series(values: np.ndarray, pos: float) -> float:
    """Linearly interpolate a 1D array at continuous index pos in [0, len-1]."""
    n = len(values)
    pos = float(np.clip(pos, 0.0, n - 1))
    lo = int(np.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return float((1.0 - frac) * values[lo] + frac * values[hi])


def partial_polyline(xs: np.ndarray, ys: np.ndarray, pos: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return polyline coordinates truncated smoothly at continuous index pos."""
    n = len(xs)
    pos = float(np.clip(pos, 0.0, n - 1))
    lo = int(np.floor(pos))
    frac = pos - lo
    if lo >= n - 1 or frac == 0.0:
        return xs[: lo + 1], ys[: lo + 1]
    x_end = (1.0 - frac) * xs[lo] + frac * xs[lo + 1]
    y_end = (1.0 - frac) * ys[lo] + frac * ys[lo + 1]
    return np.append(xs[: lo + 1], x_end), np.append(ys[: lo + 1], y_end)


def fmt_leak_label(pw: str, pct: float) -> str:
    """Format pathway label with % leak badge."""
    if pct <= 0.0:
        return f"{pw} (0%)"
    # Show rounded int if close to prompt style (e.g. 1.8% -> 2% or keep 1 decimal for precision)
    return f"{pw} ({pct:.1f}%)"


def apply_clean_style(plt_mod) -> None:
    plt_mod.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.6,
        "axes.edgecolor": "#adb5bd",
        "axes.linewidth": 0.9,
        "xtick.color": COLOR_TEXT,
        "ytick.color": COLOR_TEXT,
        "text.color": COLOR_TEXT,
        "figure.facecolor": "#ffffff",
        "axes.facecolor": "#ffffff",
        "legend.frameon": True,
        "legend.facecolor": "#ffffff",
        "legend.edgecolor": "#dee2e6",
        "legend.fontsize": 8.0,
    })


# ---------------------------------------------------------------------------
# Interactive paused-start playback controls (used only with --show)
# ---------------------------------------------------------------------------
def _attach_interactive_controls(fig, update_fn, total_frames: int, fps: int = 12):
    """Attach Play/Pause, Reset, Frame slider, and keyboard controls starting PAUSED at Frame 0."""
    from matplotlib.widgets import Button, Slider

    interval_ms = int(round(1000.0 / fps))
    state = {
        "frame": 0,
        "playing": False,
        "syncing": False,
        "total_frames": total_frames,
    }

    # Control strip axes at very bottom of figure (well clear of lifted subplot bottoms)
    ax_play = fig.add_axes([0.055, 0.022, 0.072, 0.032])
    ax_reset = fig.add_axes([0.137, 0.022, 0.066, 0.032])
    ax_slider = fig.add_axes([0.260, 0.026, 0.435, 0.024])

    btn_play = Button(ax_play, "Play", color="#e9ecef", hovercolor="#dee2e6")
    btn_reset = Button(ax_reset, "Reset", color="#e9ecef", hovercolor="#dee2e6")
    btn_play.label.set_fontsize(9.0)
    btn_play.label.set_fontweight("bold")
    btn_play.label.set_color(COLOR_TEXT)
    btn_reset.label.set_fontsize(9.0)
    btn_reset.label.set_color(COLOR_TEXT)

    slider = Slider(
        ax_slider, "Frame", 0, max(total_frames - 1, 1),
        valinit=0, valstep=1, color=COLOR_BUD, track_color="#e9ecef",
    )
    slider.label.set_fontsize(8.6)
    slider.label.set_color(COLOR_TEXT)
    slider.valtext.set_fontsize(8.4)
    slider.valtext.set_color(COLOR_TEXT)

    hint_text = fig.text(
        0.975, 0.038,
        "PAUSED — Click Play or Space  |  ←/→ step  |  R reset",
        fontsize=8.2, color=COLOR_MUTED, ha="right", va="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9fa", edgecolor="#dee2e6", lw=0.8),
    )

    timer = fig.canvas.new_timer(interval=interval_ms)

    def _update_status_labels():
        if state["playing"]:
            btn_play.label.set_text("Pause")
            hint_text.set_text("PLAYING — Click Pause or Space  |  ←/→ step  |  R reset")
        else:
            btn_play.label.set_text("Play")
            hint_text.set_text("PAUSED — Click Play or Space  |  ←/→ step  |  R reset")

    def set_frame(idx: int, sync_slider: bool = True):
        clamped = int(max(0, min(total_frames - 1, idx)))
        state["frame"] = clamped
        update_fn(clamped)
        if sync_slider and int(round(slider.val)) != clamped:
            state["syncing"] = True
            try:
                slider.set_val(clamped)
            finally:
                state["syncing"] = False
        fig.canvas.draw_idle()

    def pause():
        if state["playing"]:
            timer.stop()
            state["playing"] = False
            _update_status_labels()
            fig.canvas.draw_idle()

    def play():
        if not state["playing"]:
            if state["frame"] >= total_frames - 1:
                set_frame(0, sync_slider=True)
            state["playing"] = True
            _update_status_labels()
            timer.start()
            fig.canvas.draw_idle()

    def toggle_play(_event=None):
        if state["playing"]:
            pause()
        else:
            play()

    def reset(_event=None):
        timer.stop()
        state["playing"] = False
        _update_status_labels()
        set_frame(0, sync_slider=True)

    def step(delta: int):
        pause()
        set_frame(state["frame"] + delta, sync_slider=True)

    def _on_timer():
        if not state["playing"]:
            return
        nxt = state["frame"] + 1
        if nxt >= total_frames:
            nxt = 0
        set_frame(nxt, sync_slider=True)

    def _on_slider(val):
        if state["syncing"]:
            return
        set_frame(int(round(val)), sync_slider=False)

    def on_key(event):
        if event.key == " ":
            toggle_play()
        elif event.key == "left":
            step(-1)
        elif event.key == "right":
            step(1)
        elif event.key in ("r", "R"):
            reset()

    timer.add_callback(_on_timer)
    btn_play.on_clicked(toggle_play)
    btn_reset.on_clicked(reset)
    slider.on_changed(_on_slider)
    cid_key = fig.canvas.mpl_connect("key_press_event", on_key)

    # Render Frame 0 cleanly and keep timer STOPPED until user presses Play/Space
    state["frame"] = 0
    update_fn(0)
    _update_status_labels()

    # Keep strong references on figure so GC never collects widgets/timer
    state.update({
        "timer": timer,
        "btn_play": btn_play,
        "btn_reset": btn_reset,
        "slider": slider,
        "hint_text": hint_text,
        "cid_key": cid_key,
        "set_frame": set_frame,
        "toggle_play": toggle_play,
        "play": play,
        "pause": pause,
        "reset": reset,
        "step": step,
        "on_key": on_key,
    })
    fig._interactive_state = state
    return state


# ---------------------------------------------------------------------------
# SIM 1: 4-Panel Dual-Clock GSVA Simulation
# ---------------------------------------------------------------------------
def build_sim1(
    data: Dict[str, object],
    show: bool = False,
    export: bool = True,
    _display: bool = True,
) -> Tuple[Path, Path, int]:
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.lines import Line2D
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    meta = data["meta"]
    pathways: List[str] = data["pathways"]
    pca: pd.DataFrame = data["pca"]
    reg_pca_c: pd.DataFrame = data["reg_pca_c"]
    bud_pca_c: pd.DataFrame = data["bud_pca_c"]
    reg_df: pd.DataFrame = data["reg_df"]
    bud_df: pd.DataFrame = data["bud_df"]
    dyn_reg: pd.DataFrame = data["dyn_reg"]
    dyn_bud: pd.DataFrame = data["dyn_bud"]
    leak_pct_map: Dict[str, float] = data["leak_pct_map"]
    markers_df: pd.DataFrame = data["markers"]
    trg_reg: pd.DataFrame = data["trg_reg"]
    trg_bud: pd.DataFrame = data["trg_bud"]

    pc1_var = float(meta["pca_var_exp"][0])
    pc2_var = float(meta["pca_var_exp"][1])
    trg_pc1_var = float(meta["trg_pca_var_exp"][0])

    n_reg = len(dyn_reg)   # 7
    n_bud = len(dyn_bud)   # 8

    # Precompute Reg & Bud arrays for pathways
    reg_mean_pw = np.zeros((len(pathways), n_reg))
    bud_mean_pw = np.zeros((len(pathways), n_bud))
    reg_rep1_pw = np.zeros((len(pathways), n_reg))
    reg_rep2_pw = np.zeros((len(pathways), n_reg))
    bud_rep1_pw = np.zeros((len(pathways), n_bud))
    bud_rep2_pw = np.zeros((len(pathways), n_bud))

    for pi, pw in enumerate(pathways):
        for ri, st in enumerate(dyn_reg["stage_num"].values):
            sub = reg_df[reg_df["stage_num"] == st].sort_values("rep")
            vals = sub[pw].values
            reg_rep1_pw[pi, ri] = vals[0]
            reg_rep2_pw[pi, ri] = vals[1]
            reg_mean_pw[pi, ri] = vals.mean()
        for bi, st in enumerate(dyn_bud["stage_num"].values):
            sub = bud_df[bud_df["stage_num"] == st].sort_values("rep")
            vals = sub[pw].values
            bud_rep1_pw[pi, bi] = vals[0]
            bud_rep2_pw[pi, bi] = vals[1]
            bud_mean_pw[pi, bi] = vals.mean()

    bar_xmin = float(min(reg_rep1_pw.min(), reg_rep2_pw.min(), bud_rep1_pw.min(), bud_rep2_pw.min())) - 0.08
    bar_xmax = float(max(reg_rep1_pw.max(), reg_rep2_pw.max(), bud_rep1_pw.max(), bud_rep2_pw.max())) + 0.08

    # Precompute PCA coordinates
    rx_c = reg_pca_c["PC1"].values
    ry_c = reg_pca_c["PC2"].values
    bx_c = bud_pca_c["PC1"].values
    by_c = bud_pca_c["PC2"].values

    reg_pca_r1 = pca[(pca["arm"] == "Reg") & (pca["rep"] == 1)].sort_values("stage_num")
    reg_pca_r2 = pca[(pca["arm"] == "Reg") & (pca["rep"] == 2)].sort_values("stage_num")
    bud_pca_r1 = pca[(pca["arm"] == "Bud") & (pca["rep"] == 1)].sort_values("stage_num")
    bud_pca_r2 = pca[(pca["arm"] == "Bud") & (pca["rep"] == 2)].sort_values("stage_num")

    # Precompute Panel 3 x-coords & values
    reg_x_log = np.log2(dyn_reg["stage_num"].values.astype(float) + 2.0)
    reg_disp = dyn_reg["cum_disp_unbiased_dot"].values.astype(float)
    reg_band = dyn_reg["t0_noise_band_exact"].values.astype(float)
    reg_snr = dyn_reg["step_snr"].values.astype(float)
    reg_rel = dyn_reg["reliable_step"].values.astype(bool)

    bud_x_ord = dyn_bud["stage_num"].values.astype(float)
    bud_disp = dyn_bud["cum_disp_unbiased_dot"].values.astype(float)
    bud_band = dyn_bud["t0_noise_band_exact"].values.astype(float)
    bud_snr = dyn_bud["step_snr"].values.astype(float)
    bud_rel = dyn_bud["reliable_step"].values.astype(bool)

    # Precompute Panel 4 sparkline tracks (joint 0-1 min-max across all Bud+Reg samples per track)
    spark_tracks = []
    reg_hours_arr = dyn_reg["stage_num"].values
    bud_stages_arr = dyn_bud["stage_num"].values
    reg_u_x = (reg_x_log - reg_x_log[0]) / (reg_x_log[-1] - reg_x_log[0])
    bud_u_x = np.linspace(0.0, 1.0, n_bud)

    for mname in SPARK_MARKERS:
        msub = markers_df[(markers_df["marker_name"] == mname) & (markers_df["arm"].isin(["Reg", "Bud"]))]
        is_leak = bool(msub["is_leak_flagged"].iloc[0])
        label = f"{mname} [LEAK]" if is_leak else mname

        vmin = float(msub["log2_TPM_p1"].min())
        vmax = float(msub["log2_TPM_p1"].max())
        span = vmax - vmin if vmax > vmin else 1.0

        def _extract(arm_name: str, conds: pd.Series):
            means, lows, highs = [], [], []
            for c in conds:
                vals = msub[(msub["arm"] == arm_name) & (msub["condition"] == c)]["log2_TPM_p1"].values
                nvals = (vals - vmin) / span
                means.append(nvals.mean())
                lows.append(nvals.min())
                highs.append(nvals.max())
            return np.array(means), np.array(lows), np.array(highs)

        rm, rl, rh = _extract("Reg", dyn_reg["condition"])
        bm, bl, bh = _extract("Bud", dyn_bud["condition"])
        spark_tracks.append({
            "label": label,
            "is_leak": is_leak,
            "is_trg": False,
            "rm": rm, "rl": rl, "rh": rh,
            "bm": bm, "bl": bl, "bh": bh,
        })

    # Add Unnamed_TRG_PC1 (joint min-max across Reg & Bud PC1)
    all_trg = np.concatenate([trg_reg["PC1"].values, trg_bud["PC1"].values])
    tvmin, tvmax = float(all_trg.min()), float(all_trg.max())
    tspan = tvmax - tvmin if tvmax > tvmin else 1.0
    rt = (trg_reg["PC1"].values - tvmin) / tspan
    bt = (trg_bud["PC1"].values - tvmin) / tspan
    spark_tracks.append({
        "label": f"Unnamed_TRG_PC1 ({trg_pc1_var:.0f}%)",
        "is_leak": False,
        "is_trg": True,
        "rm": rt, "rl": rt, "rh": rt,
        "bm": bt, "bl": bt, "bh": bt,
    })

    # ------------------------------------------------------------------
    # Figure layout
    # ------------------------------------------------------------------
    fig = plt.figure(figsize=(16.5, 10.4), facecolor="#ffffff")
    outer = fig.add_gridspec(
        2, 2,
        left=0.055, right=0.975, top=0.875, bottom=0.118 if show else 0.068,
        wspace=0.31, hspace=0.32 if show else 0.31,
        width_ratios=[1.05, 1.05], height_ratios=[1.05, 1.0],
    )

    ax_pca = fig.add_subplot(outer[0, 0])
    ax_bar = fig.add_subplot(outer[0, 1])

    gs_disp = outer[1, 0].subgridspec(2, 1, hspace=0.52)
    ax_dreg = fig.add_subplot(gs_disp[0, 0])
    ax_dbud = fig.add_subplot(gs_disp[1, 0])
    ax_dreg_r = ax_dreg.twinx()
    ax_dbud_r = ax_dbud.twinx()

    ax_spk = fig.add_subplot(outer[1, 1])

    # Top title banner
    fig.text(
        0.055, 0.960,
        "Hydra Head Regeneration vs. Budding — GSVA v3 Dual-Clock Simulation",
        fontsize=16.5, fontweight="bold", color=COLOR_TEXT, va="top",
    )
    fig.text(
        0.055, 0.923,
        "Independent Clocks — Bud stages are ordinal (missing S2, S9), not hours  |  Exploratory pass on ComBat TPM",
        fontsize=10.3, color=COLOR_MUTED, va="top",
    )

    # Live status pill top-right
    status_text = fig.text(
        0.975, 0.946,
        "", fontsize=10.0, fontweight="bold", color=COLOR_TEXT,
        ha="right", va="center",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#f1f3f5", edgecolor="#ced4da", lw=1.0),
    )

    # ------------------------------------------------------------------
    # Panel 1: 2D PCA Trajectory Portrait (static framing)
    # ------------------------------------------------------------------
    ax_pca.set_title("1. Pathway Trajectory Portrait (Bud+Reg PCA)", loc="left", pad=8)
    ax_pca.set_xlabel(f"PC1 ({pc1_var:.2f}% variance)")
    ax_pca.set_ylabel(f"PC2 ({pc2_var:.2f}% variance)")
    ax_pca.grid(True, color=COLOR_GRID, lw=0.7, zorder=0)
    ax_pca.axhline(0, color="#ced4da", lw=0.8, zorder=0)
    ax_pca.axvline(0, color="#ced4da", lw=0.8, zorder=0)
    ax_pca.spines["top"].set_visible(False)
    ax_pca.spines["right"].set_visible(False)

    ax_pca.set_xlim(-0.98, 1.24)
    ax_pca.set_ylim(-0.78, 1.02)

    # Faint full-path guide lines
    ax_pca.plot(rx_c, ry_c, color=COLOR_REG, alpha=0.17, lw=1.3, ls="--", zorder=1)
    ax_pca.plot(bx_c, by_c, color=COLOR_BUD, alpha=0.17, lw=1.3, ls="--", zorder=1)

    # Corner note about adult refs
    ax_pca.text(
        0.02, 0.025,
        "Cross-batch adult references shown separately in fig_qc_and_sensitivity.png",
        transform=ax_pca.transAxes, fontsize=7.6, color=COLOR_MUTED, style="italic",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#ffffff", edgecolor="#e9ecef", alpha=0.92),
        zorder=8,
    )

    # Legend
    pca_legend_handles = [
        Line2D([0], [0], color=COLOR_REG, lw=2.8, label="Reg (0–48h)"),
        Line2D([0], [0], color=COLOR_BUD, lw=2.8, label="Bud (S1–S10)"),
        Line2D([0], [0], color=COLOR_NOISE, lw=2.6, marker=">", markersize=5, label="Reliable (SNR>2)"),
        Line2D([0], [0], color=COLOR_NOISE, lw=1.2, ls="--", label="Below SNR 2.0"),
        Line2D([0], [0], color=COLOR_NOISE, marker="o", ls="", markersize=4.5, alpha=0.65, label="rep1 / rep2 (○/□)"),
    ]
    ax_pca.legend(handles=pca_legend_handles, loc="upper left", ncol=2, fontsize=7.3,
                  handlelength=2.0, columnspacing=1.0, borderpad=0.4)

    # Dynamic PCA artists
    pca_reg_reps1 = ax_pca.scatter([], [], s=24, marker="o", color=COLOR_REG, alpha=0.38, edgecolors="white", linewidths=0.4, zorder=2)
    pca_reg_reps2 = ax_pca.scatter([], [], s=24, marker="s", color=COLOR_REG, alpha=0.38, edgecolors="white", linewidths=0.4, zorder=2)
    pca_bud_reps1 = ax_pca.scatter([], [], s=24, marker="o", color=COLOR_BUD, alpha=0.38, edgecolors="white", linewidths=0.4, zorder=2)
    pca_bud_reps2 = ax_pca.scatter([], [], s=24, marker="s", color=COLOR_BUD, alpha=0.38, edgecolors="white", linewidths=0.4, zorder=2)

    pca_reg_pts = ax_pca.scatter([], [], s=46, marker="o", color=COLOR_REG, edgecolors="white", linewidths=0.8, zorder=5)
    pca_bud_pts = ax_pca.scatter([], [], s=46, marker="o", color=COLOR_BUD, edgecolors="white", linewidths=0.8, zorder=5)

    pca_reg_cursor, = ax_pca.plot([], [], marker="o", markersize=11.5, color=COLOR_REG, markeredgecolor="white", markeredgewidth=1.6, zorder=7)
    pca_bud_cursor, = ax_pca.plot([], [], marker="o", markersize=11.5, color=COLOR_BUD, markeredgecolor="white", markeredgewidth=1.6, zorder=7)
    pca_reg_trail, = ax_pca.plot([], [], color=COLOR_REG, lw=3.0, alpha=0.35, zorder=4)
    pca_bud_trail, = ax_pca.plot([], [], color=COLOR_BUD, lw=3.0, alpha=0.35, zorder=4)

    # Keep track of dynamic segment patches/lines/labels so we can rebuild cleanly per frame
    pca_dynamic_artists: List = []

    # ------------------------------------------------------------------
    # Panel 2: Live Horizontal Pathway GSVA Bars (13 kept pathways)
    # ------------------------------------------------------------------
    ax_bar.set_title("2. Live Pathway GSVA Scores (13 Kept Pathways)", loc="left", pad=8)
    ax_bar.set_xlabel("Pooled GSVA Enrichment Score  (bars = mean, ○ rep1 / □ rep2)")
    y_pos = np.arange(len(pathways))[::-1].astype(float)  # top = Wnt_canonical
    bar_h = 0.36

    bars_reg = ax_bar.barh(y_pos + bar_h / 2, np.zeros(len(pathways)), height=bar_h, color=COLOR_REG, alpha=0.82, label="Reg", zorder=3)
    bars_bud = ax_bar.barh(y_pos - bar_h / 2, np.zeros(len(pathways)), height=bar_h, color=COLOR_BUD, alpha=0.82, label="Bud", zorder=3)

    sc_bar_r1 = ax_bar.scatter(np.zeros(len(pathways)), y_pos + bar_h / 2, s=22, marker="o", facecolor="white", edgecolor=COLOR_REG, linewidths=1.1, zorder=5)
    sc_bar_r2 = ax_bar.scatter(np.zeros(len(pathways)), y_pos + bar_h / 2, s=22, marker="s", facecolor="white", edgecolor=COLOR_REG, linewidths=1.1, zorder=5)
    sc_bar_b1 = ax_bar.scatter(np.zeros(len(pathways)), y_pos - bar_h / 2, s=22, marker="o", facecolor="white", edgecolor=COLOR_BUD, linewidths=1.1, zorder=5)
    sc_bar_b2 = ax_bar.scatter(np.zeros(len(pathways)), y_pos - bar_h / 2, s=22, marker="s", facecolor="white", edgecolor=COLOR_BUD, linewidths=1.1, zorder=5)

    ylabels = [fmt_leak_label(pw, leak_pct_map[pw]) for pw in pathways]
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(ylabels, fontsize=8.4)
    for tick_lbl, pw in zip(ax_bar.get_yticklabels(), pathways):
        if leak_pct_map[pw] > 0:
            tick_lbl.set_color(COLOR_LEAK)
            tick_lbl.set_fontweight("bold")

    # Subtle biological group dividers
    grp_boundaries = [2.5, 5.5, 7.5, 10.5]
    for gb in grp_boundaries:
        yy = (len(pathways) - 1) - gb
        ax_bar.axhline(yy, color="#dee2e6", lw=0.9, ls="-", zorder=1)

    ax_bar.axvline(0, color="#6c757d", lw=0.9, zorder=2)
    ax_bar.set_xlim(bar_xmin, bar_xmax)
    ax_bar.set_ylim(-0.7, len(pathways) - 0.3)
    ax_bar.grid(True, axis="x", color=COLOR_GRID, lw=0.7, zorder=0)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.legend(loc="upper left", ncol=2, fontsize=7.8, bbox_to_anchor=(0.01, 0.995))

    bar_note = ax_bar.text(
        0.99, 1.01, "labels show (% leak flagged)",
        transform=ax_bar.transAxes, fontsize=7.6, color=COLOR_LEAK, ha="right", va="bottom",
    )

    # ------------------------------------------------------------------
    # Panel 3A (Top sub-axis): Reg Cumulative Displacement & Step-SNR
    # ------------------------------------------------------------------
    ax_dreg.set_title("3. Cumulative Unbiased Displacement & Step-SNR", loc="left", pad=11)
    ax_dreg.fill_between(reg_x_log, 0, reg_band, color="#dee2e6", alpha=0.65, label="t0 noise band", zorder=1)
    ax_dreg.plot(reg_x_log, reg_band, color=COLOR_NOISE, lw=0.9, ls=":", zorder=1)
    ax_dreg.plot(reg_x_log, reg_disp, color=COLOR_REG, alpha=0.18, lw=1.4, ls="--", zorder=2)

    ax_dreg.set_xticks(reg_x_log)
    ax_dreg.set_xticklabels([f"{int(h)}h" for h in reg_hours_arr], fontsize=8.3)
    ax_dreg.set_xlim(reg_x_log[0] - 0.25, reg_x_log[-1] + 0.30)
    ax_dreg.set_ylim(0, max(reg_disp.max(), reg_band.max()) * 1.32)
    ax_dreg.set_ylabel("Reg disp.", color=COLOR_REG, fontsize=8.8, fontweight="bold")
    ax_dreg.tick_params(axis="y", colors=COLOR_REG, labelsize=7.8)
    ax_dreg.grid(True, color=COLOR_GRID, lw=0.6, zorder=0)
    ax_dreg.spines["top"].set_visible(False)

    ax_dreg_r.set_ylim(0, 6.0)
    ax_dreg_r.set_yticks([0, 1, 2, 4, 6])
    ax_dreg_r.set_ylabel("SNR", color=COLOR_RELIABLE, fontsize=8.0, fontweight="bold")
    ax_dreg_r.tick_params(axis="y", colors=COLOR_NOISE, labelsize=7.5)
    ax_dreg_r.spines["top"].set_visible(False)
    ax_dreg_r.axhline(1.0, color=COLOR_NOISE, lw=0.8, ls=":", alpha=0.75, zorder=1)
    ax_dreg_r.axhline(2.0, color=COLOR_RELIABLE, lw=1.0, ls="--", alpha=0.85, zorder=1)
    ax_dreg_r.text(reg_x_log[0] - 0.18, 2.12, "SNR 2.0", fontsize=6.6, color=COLOR_RELIABLE, va="bottom", ha="left")
    ax_dreg_r.text(reg_x_log[0] - 0.18, 1.08, "SNR 1.0", fontsize=6.4, color=COLOR_NOISE, va="bottom", ha="left")

    ax_dreg.text(0.01, 0.90, "Reg  (log2[t+2] axis)", transform=ax_dreg.transAxes,
                 fontsize=7.9, color=COLOR_REG, fontweight="bold", va="top")

    dreg_line, = ax_dreg.plot([], [], color=COLOR_REG, lw=2.4, zorder=4)
    dreg_cursor, = ax_dreg.plot([], [], marker="o", markersize=8.5, color=COLOR_REG, markeredgecolor="white", markeredgewidth=1.2, zorder=6)
    dreg_pts = ax_dreg.scatter([], [], s=34, zorder=5)
    dreg_snr_bars = ax_dreg_r.bar(reg_x_log, np.zeros(n_reg), width=0.14, color=COLOR_RELIABLE, alpha=0.28, zorder=2)
    dreg_badges: List = []

    # ------------------------------------------------------------------
    # Panel 3B (Bottom sub-axis): Bud Cumulative Displacement & Step-SNR
    # ------------------------------------------------------------------
    # Shade missing S2 and S9 gaps clearly
    for ms in BUD_STAGES_MISSING:
        ax_dbud.axvspan(ms - 0.36, ms + 0.36, color="#f1f3f5", alpha=0.95, zorder=0)
        ax_dbud.axvline(ms, color="#adb5bd", lw=1.0, ls="--", zorder=1)
        ax_dbud.text(ms, 0.95, f"missing\nS{ms}", transform=ax_dbud.get_xaxis_transform(),
                     fontsize=6.5, color=COLOR_MUTED, ha="center", va="top", style="italic")

    ax_dbud.set_title("Bud  (discrete ordinal stage — S2 & S9 absent)", loc="left", pad=4,
                      fontsize=8.2, color=COLOR_BUD, fontweight="bold")

    ax_dbud.fill_between(bud_x_ord, 0, bud_band, color="#dee2e6", alpha=0.65, zorder=1)
    ax_dbud.plot(bud_x_ord, bud_band, color=COLOR_NOISE, lw=0.9, ls=":", zorder=1)
    ax_dbud.plot(bud_x_ord, bud_disp, color=COLOR_BUD, alpha=0.18, lw=1.4, ls="--", zorder=2)

    all_bud_ticks = list(range(1, 11))
    ax_dbud.set_xticks(all_bud_ticks)
    bud_xtick_labels = [f"[S{s}]" if s in BUD_STAGES_MISSING else f"S{s}" for s in all_bud_ticks]
    ax_dbud.set_xticklabels(bud_xtick_labels, fontsize=8.0)
    for tick_lbl, s in zip(ax_dbud.get_xticklabels(), all_bud_ticks):
        if s in BUD_STAGES_MISSING:
            tick_lbl.set_color("#adb5bd")
            tick_lbl.set_style("italic")

    ax_dbud.set_xlim(0.45, 10.55)
    ax_dbud.set_ylim(0, max(bud_disp.max(), bud_band.max()) * 1.28)
    ax_dbud.set_ylabel("Bud disp.", color=COLOR_BUD, fontsize=8.8, fontweight="bold")
    ax_dbud.set_xlabel("Bud Ordinal Stage (not hours — S2 & S9 absent)", fontsize=8.4, color=COLOR_MUTED)
    ax_dbud.tick_params(axis="y", colors=COLOR_BUD, labelsize=7.8)
    ax_dbud.grid(True, axis="y", color=COLOR_GRID, lw=0.6, zorder=0)
    ax_dbud.spines["top"].set_visible(False)

    ax_dbud_r.set_ylim(0, 4.4)
    ax_dbud_r.set_yticks([0, 1, 2, 3, 4])
    ax_dbud_r.set_ylabel("SNR", color=COLOR_RELIABLE, fontsize=8.0, fontweight="bold")
    ax_dbud_r.tick_params(axis="y", colors=COLOR_NOISE, labelsize=7.5)
    ax_dbud_r.spines["top"].set_visible(False)
    ax_dbud_r.axhline(1.0, color=COLOR_NOISE, lw=0.8, ls=":", alpha=0.75, zorder=1)
    ax_dbud_r.axhline(2.0, color=COLOR_RELIABLE, lw=1.0, ls="--", alpha=0.85, zorder=1)

    dbud_line, = ax_dbud.plot([], [], color=COLOR_BUD, lw=2.4, zorder=4)
    dbud_cursor, = ax_dbud.plot([], [], marker="o", markersize=8.5, color=COLOR_BUD, markeredgecolor="white", markeredgewidth=1.2, zorder=6)
    dbud_pts = ax_dbud.scatter([], [], s=34, zorder=5)
    dbud_snr_bars = ax_dbud_r.bar(bud_x_ord, np.zeros(n_bud), width=0.28, color=COLOR_RELIABLE, alpha=0.28, zorder=2)
    dbud_badges: List = []

    # ------------------------------------------------------------------
    # Panel 4: Live Verified Single-Marker & Unannotated TRG Sparklines
    # ------------------------------------------------------------------
    ax_spk.set_title("4. Key Verified Markers & Unannotated TRG", loc="left", pad=15, fontsize=10.8)
    n_trk = len(spark_tracks)
    pitch = 1.28
    h_trk = 0.88

    y_tick_locs = []
    y_tick_names = []
    spk_reg_lines = []
    spk_bud_lines = []
    spk_reg_dots = []
    spk_bud_dots = []

    for idx, trk in enumerate(spark_tracks):
        base_y = (n_trk - 1 - idx) * pitch
        y_tick_locs.append(base_y + h_trk * 0.5)
        y_tick_names.append(trk["label"])

        bg = "#f2eef8" if trk["is_trg"] else ("#fff5f5" if trk["is_leak"] else "#f8f9fa")
        ax_spk.axhspan(base_y - 0.08, base_y + h_trk + 0.08, color=bg, alpha=0.85, zorder=0)
        ax_spk.axhline(base_y, color="#e9ecef", lw=0.6, zorder=1)

        # Faint full-length guides
        ax_spk.plot(reg_u_x, base_y + trk["rm"] * h_trk, color=COLOR_REG, alpha=0.18, lw=1.0, zorder=2)
        ax_spk.plot(bud_u_x, base_y + trk["bm"] * h_trk, color=COLOR_BUD, alpha=0.18, lw=1.0, zorder=2)

        # Subtle rep spread ribbons (only where spread exists)
        if not trk["is_trg"]:
            ax_spk.fill_between(reg_u_x, base_y + trk["rl"] * h_trk, base_y + trk["rh"] * h_trk,
                                color=COLOR_REG, alpha=0.07, zorder=1)
            ax_spk.fill_between(bud_u_x, base_y + trk["bl"] * h_trk, base_y + trk["bh"] * h_trk,
                                color=COLOR_BUD, alpha=0.07, zorder=1)

        lr, = ax_spk.plot([], [], color=COLOR_REG, lw=1.8, zorder=4)
        lb, = ax_spk.plot([], [], color=COLOR_BUD, lw=1.8, zorder=4)
        dr, = ax_spk.plot([], [], marker="o", markersize=4.6, color=COLOR_REG, markeredgecolor="white", markeredgewidth=0.5, zorder=5)
        db, = ax_spk.plot([], [], marker="o", markersize=4.6, color=COLOR_BUD, markeredgecolor="white", markeredgewidth=0.5, zorder=5)
        spk_reg_lines.append(lr)
        spk_bud_lines.append(lb)
        spk_reg_dots.append(dr)
        spk_bud_dots.append(db)

    ax_spk.set_yticks(y_tick_locs)
    ax_spk.set_yticklabels(y_tick_names, fontsize=8.1)
    for tick_lbl, trk in zip(ax_spk.get_yticklabels(), spark_tracks):
        if trk["is_leak"]:
            tick_lbl.set_color(COLOR_LEAK)
            tick_lbl.set_fontweight("bold")
        elif trk["is_trg"]:
            tick_lbl.set_color(COLOR_TRG)
            tick_lbl.set_fontweight("bold")

    ax_spk.set_xlim(-0.02, 1.03)
    ax_spk.set_ylim(-0.22, (n_trk - 1) * pitch + h_trk + 0.22)
    ax_spk.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_spk.set_xticklabels(["0%\n(0h / S1)", "25%", "50%", "75%", "100%\n(48h / S10)"], fontsize=7.8)
    ax_spk.set_xlabel("Independent Arm Progress  (joint 0–1 min-max log2[TPM+1] per marker)", fontsize=8.2, color=COLOR_MUTED)
    ax_spk.spines["top"].set_visible(False)
    ax_spk.spines["right"].set_visible(False)

    spk_playhead = ax_spk.axvline(0.0, color=COLOR_RELIABLE, lw=1.4, ls="--", alpha=0.85, zorder=6)
    ax_spk.legend(
        handles=[
            Line2D([0], [0], color=COLOR_REG, lw=2.0, label="Reg"),
            Line2D([0], [0], color=COLOR_BUD, lw=2.0, label="Bud"),
            Line2D([0], [0], color=COLOR_RELIABLE, lw=1.3, ls="--", label="Playhead"),
        ],
        loc="lower right", ncol=3, fontsize=7.0, bbox_to_anchor=(1.0, 1.005),
        framealpha=0.96, borderpad=0.26, columnspacing=0.9,
    )

    # ------------------------------------------------------------------
    # Frame update function
    # ------------------------------------------------------------------
    n_motion = 60
    n_hold = 12
    total_frames = n_motion + n_hold

    def update(frame: int):
        u = min(frame / (n_motion - 1), 1.0)
        pos_reg = u * (n_reg - 1)
        pos_bud = u * (n_bud - 1)
        idx_reg_done = int(np.floor(pos_reg + 1e-9))
        idx_bud_done = int(np.floor(pos_bud + 1e-9))

        cur_reg_hr = reg_hours_arr[min(int(round(pos_reg)), n_reg - 1)]
        cur_bud_st = bud_stages_arr[min(int(round(pos_bud)), n_bud - 1)]
        status_text.set_text(f"Reg: {cur_reg_hr}h   |   Bud: S{cur_bud_st}   |   {int(round(u * 100))}%")

        # --- Clear dynamic artists in PCA & displacement badges ---
        for art in pca_dynamic_artists:
            art.remove()
        pca_dynamic_artists.clear()
        for art in dreg_badges:
            art.remove()
        dreg_badges.clear()
        for art in dbud_badges:
            art.remove()
        dbud_badges.clear()

        # --- Panel 1: PCA ---
        def _draw_arm_pca(xs_c, ys_c, rel_arr, pos, arm_tag, color, stage_nums):
            lo = int(np.floor(pos))
            frac = pos - lo
            # Completed segments
            for i in range(1, min(lo + 1, len(xs_c))):
                x0, y0 = xs_c[i - 1], ys_c[i - 1]
                x1, y1 = xs_c[i], ys_c[i]
                if rel_arr[i]:
                    arr = FancyArrowPatch(
                        (x0, y0), (x1, y1),
                        arrowstyle="-|>,head_length=6.8,head_width=4.0",
                        color=color, lw=2.8, shrinkA=3, shrinkB=5, zorder=4,
                    )
                    ax_pca.add_patch(arr)
                    pca_dynamic_artists.append(arr)
                else:
                    ln, = ax_pca.plot([x0, x1], [y0, y1], color=color, lw=1.35, ls="--", alpha=0.82, zorder=3)
                    pca_dynamic_artists.append(ln)
            # Active partial segment
            if lo < len(xs_c) - 1 and frac > 0.01:
                x0, y0 = xs_c[lo], ys_c[lo]
                xp = (1 - frac) * x0 + frac * xs_c[lo + 1]
                yp = (1 - frac) * y0 + frac * ys_c[lo + 1]
                is_r = bool(rel_arr[lo + 1])
                ln, = ax_pca.plot(
                    [x0, xp], [y0, yp],
                    color=color, lw=2.8 if is_r else 1.35,
                    ls="-" if is_r else "--", alpha=0.95, zorder=4,
                )
                pca_dynamic_artists.append(ln)

            # Trail of last ~0.85 segment
            t_start = max(0.0, pos - 0.85)
            tx, ty = [], []
            for s in np.linspace(t_start, pos, 14):
                tx.append(interp_series(xs_c, s))
                ty.append(interp_series(ys_c, s))
            return tx, ty

        rtx, rty = _draw_arm_pca(rx_c, ry_c, reg_rel, pos_reg, "Reg", COLOR_REG, reg_hours_arr)
        btx, bty = _draw_arm_pca(bx_c, by_c, bud_rel, pos_bud, "Bud", COLOR_BUD, bud_stages_arr)
        pca_reg_trail.set_data(rtx, rty)
        pca_bud_trail.set_data(btx, bty)

        # Revealed centroid & replicate dots
        pca_reg_pts.set_offsets(np.column_stack([rx_c[: idx_reg_done + 1], ry_c[: idx_reg_done + 1]]))
        pca_bud_pts.set_offsets(np.column_stack([bx_c[: idx_bud_done + 1], by_c[: idx_bud_done + 1]]))
        pca_reg_reps1.set_offsets(np.column_stack([reg_pca_r1["PC1"].values[: idx_reg_done + 1], reg_pca_r1["PC2"].values[: idx_reg_done + 1]]))
        pca_reg_reps2.set_offsets(np.column_stack([reg_pca_r2["PC1"].values[: idx_reg_done + 1], reg_pca_r2["PC2"].values[: idx_reg_done + 1]]))
        pca_bud_reps1.set_offsets(np.column_stack([bud_pca_r1["PC1"].values[: idx_bud_done + 1], bud_pca_r1["PC2"].values[: idx_bud_done + 1]]))
        pca_bud_reps2.set_offsets(np.column_stack([bud_pca_r2["PC1"].values[: idx_bud_done + 1], bud_pca_r2["PC2"].values[: idx_bud_done + 1]]))

        pca_reg_cursor.set_data([interp_series(rx_c, pos_reg)], [interp_series(ry_c, pos_reg)])
        pca_bud_cursor.set_data([interp_series(bx_c, pos_bud)], [interp_series(by_c, pos_bud)])

        # Centroid labels with leader lines
        for i in range(idx_reg_done + 1):
            st = int(reg_hours_arr[i])
            dx, dy, ha, va = PCA_LABEL_OFFSETS[("Reg", st)]
            txt = f"{st}h"
            is_bold = bool(reg_rel[i])
            ann = ax_pca.annotate(
                txt, xy=(rx_c[i], ry_c[i]), xytext=(rx_c[i] + dx, ry_c[i] + dy),
                fontsize=7.6 if not is_bold else 8.1,
                fontweight="bold" if is_bold else "normal",
                color=COLOR_REG, ha=ha, va=va,
                arrowprops=dict(arrowstyle="-", color=COLOR_REG, lw=0.55, alpha=0.55),
                zorder=6,
            )
            pca_dynamic_artists.append(ann)

        for i in range(idx_bud_done + 1):
            st = int(bud_stages_arr[i])
            dx, dy, ha, va = PCA_LABEL_OFFSETS[("Bud", st)]
            txt = f"S{st}"
            is_bold = bool(bud_rel[i])
            ann = ax_pca.annotate(
                txt, xy=(bx_c[i], by_c[i]), xytext=(bx_c[i] + dx, by_c[i] + dy),
                fontsize=7.6 if not is_bold else 8.1,
                fontweight="bold" if is_bold else "normal",
                color=COLOR_BUD, ha=ha, va=va,
                arrowprops=dict(arrowstyle="-", color=COLOR_BUD, lw=0.55, alpha=0.55),
                zorder=6,
            )
            pca_dynamic_artists.append(ann)

        # --- Panel 2: Horizontal Pathway Bars ---
        r_vals = np.array([interp_series(reg_mean_pw[i], pos_reg) for i in range(len(pathways))])
        b_vals = np.array([interp_series(bud_mean_pw[i], pos_bud) for i in range(len(pathways))])
        r1_vals = np.array([interp_series(reg_rep1_pw[i], pos_reg) for i in range(len(pathways))])
        r2_vals = np.array([interp_series(reg_rep2_pw[i], pos_reg) for i in range(len(pathways))])
        b1_vals = np.array([interp_series(bud_rep1_pw[i], pos_bud) for i in range(len(pathways))])
        b2_vals = np.array([interp_series(bud_rep2_pw[i], pos_bud) for i in range(len(pathways))])

        for br, val in zip(bars_reg, r_vals):
            br.set_width(val)
        for bb, val in zip(bars_bud, b_vals):
            bb.set_width(val)

        sc_bar_r1.set_offsets(np.column_stack([r1_vals, y_pos + bar_h / 2]))
        sc_bar_r2.set_offsets(np.column_stack([r2_vals, y_pos + bar_h / 2]))
        sc_bar_b1.set_offsets(np.column_stack([b1_vals, y_pos - bar_h / 2]))
        sc_bar_b2.set_offsets(np.column_stack([b2_vals, y_pos - bar_h / 2]))

        # --- Panel 3A: Reg Displacement & Step-SNR ---
        px_r, py_r = partial_polyline(reg_x_log, reg_disp, pos_reg)
        dreg_line.set_data(px_r, py_r)
        dreg_cursor.set_data([px_r[-1]], [py_r[-1]])

        r_colors = [COLOR_RELIABLE if reg_rel[i] else COLOR_REG for i in range(idx_reg_done + 1)]
        r_sizes = [66 if reg_rel[i] else 30 for i in range(idx_reg_done + 1)]
        dreg_pts.set_offsets(np.column_stack([reg_x_log[: idx_reg_done + 1], reg_disp[: idx_reg_done + 1]]))
        dreg_pts.set_facecolors(r_colors)
        dreg_pts.set_edgecolors(["white"] * (idx_reg_done + 1))
        dreg_pts.set_sizes(r_sizes)

        for i, rect in enumerate(dreg_snr_bars):
            if i == 0 or i > idx_reg_done:
                rect.set_height(0.0)
            else:
                rect.set_height(reg_snr[i])
                rect.set_facecolor(COLOR_RELIABLE if reg_rel[i] else "#adb5bd")
                rect.set_alpha(0.45 if reg_rel[i] else 0.25)

        for i in range(1, idx_reg_done + 1):
            st = int(reg_hours_arr[i])
            snr_val = reg_snr[i]
            if reg_rel[i]:
                y_off = 0.08
                badge = ax_dreg.annotate(
                    f"{st}h: {snr_val:.1f}x",
                    xy=(reg_x_log[i], reg_disp[i]),
                    xytext=(reg_x_log[i] - (0.30 if st == 48 else 0.0), reg_disp[i] + y_off + (0.10 if st == 12 else 0.0)),
                    fontsize=7.3, fontweight="bold", color="#9c4200",
                    ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.20", facecolor="#fff4e6", edgecolor=COLOR_RELIABLE, lw=0.9),
                    arrowprops=dict(arrowstyle="-", color=COLOR_RELIABLE, lw=0.7),
                    zorder=7,
                )
                dreg_badges.append(badge)
            else:
                # Subtle small label for non-reliable steps
                y_off = 0.08 if st == 2 else 0.06
                badge = ax_dreg.text(
                    reg_x_log[i], reg_disp[i] + y_off, f"{snr_val:.1f}x",
                    fontsize=6.5, color=COLOR_MUTED, ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.78),
                    zorder=6,
                )
                dreg_badges.append(badge)

        # --- Panel 3B: Bud Displacement & Step-SNR ---
        px_b, py_b = partial_polyline(bud_x_ord, bud_disp, pos_bud)
        dbud_line.set_data(px_b, py_b)
        dbud_cursor.set_data([px_b[-1]], [py_b[-1]])

        b_colors = [COLOR_RELIABLE if bud_rel[i] else COLOR_BUD for i in range(idx_bud_done + 1)]
        b_sizes = [66 if bud_rel[i] else 30 for i in range(idx_bud_done + 1)]
        dbud_pts.set_offsets(np.column_stack([bud_x_ord[: idx_bud_done + 1], bud_disp[: idx_bud_done + 1]]))
        dbud_pts.set_facecolors(b_colors)
        dbud_pts.set_edgecolors(["white"] * (idx_bud_done + 1))
        dbud_pts.set_sizes(b_sizes)

        for i, rect in enumerate(dbud_snr_bars):
            if i == 0 or i > idx_bud_done:
                rect.set_height(0.0)
            else:
                rect.set_height(bud_snr[i])
                rect.set_facecolor(COLOR_RELIABLE if bud_rel[i] else "#adb5bd")
                rect.set_alpha(0.45 if bud_rel[i] else 0.25)

        for i in range(1, idx_bud_done + 1):
            st = int(bud_stages_arr[i])
            snr_val = bud_snr[i]
            if bud_rel[i]:
                badge = ax_dbud.annotate(
                    f"S{st}: {snr_val:.1f}x",
                    xy=(bud_x_ord[i], bud_disp[i]),
                    xytext=(bud_x_ord[i] - 0.55, bud_disp[i] + 0.16),
                    fontsize=7.3, fontweight="bold", color="#9c4200",
                    ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.20", facecolor="#fff4e6", edgecolor=COLOR_RELIABLE, lw=0.9),
                    arrowprops=dict(arrowstyle="-", color=COLOR_RELIABLE, lw=0.7),
                    zorder=7,
                )
                dbud_badges.append(badge)
            else:
                # Offset slightly to avoid crossing SNR=2 line or point markers
                y_pad = 0.14 if st in (3, 4) else (0.10 if st == 10 else 0.09)
                badge = ax_dbud.text(
                    bud_x_ord[i], bud_disp[i] + y_pad, f"{snr_val:.1f}x",
                    fontsize=6.5, color=COLOR_MUTED, ha="center", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.82),
                    zorder=6,
                )
                dbud_badges.append(badge)

        # --- Panel 4: Sparklines ---
        spk_playhead.set_xdata([u, u])
        for idx, trk in enumerate(spark_tracks):
            base_y = (n_trk - 1 - idx) * pitch
            rx_p, ry_p = partial_polyline(reg_u_x, base_y + trk["rm"] * h_trk, pos_reg)
            bx_p, by_p = partial_polyline(bud_u_x, base_y + trk["bm"] * h_trk, pos_bud)
            spk_reg_lines[idx].set_data(rx_p, ry_p)
            spk_bud_lines[idx].set_data(bx_p, by_p)
            spk_reg_dots[idx].set_data([rx_p[-1]], [ry_p[-1]])
            spk_bud_dots[idx].set_data([bx_p[-1]], [by_p[-1]])

        return []

    gif_path = FIG_DIR / "sim1_dual_clock_gsva_simulation.gif"
    png_path = FIG_DIR / "sim1_final_frame.png"

    if export:
        anim = FuncAnimation(fig, update, frames=total_frames, interval=1000 / 12, blit=False)
        anim.save(str(gif_path), writer=PillowWriter(fps=12), dpi=110)
        update(total_frames - 1)
        fig.savefig(str(png_path), dpi=150, facecolor="#ffffff")

    if show:
        _attach_interactive_controls(fig, update, total_frames, fps=12)
        if _display:
            plt.show()
    else:
        plt.close(fig)

    return gif_path, png_path, total_frames


# ---------------------------------------------------------------------------
# SIM 2: Multi-Pathway Wave Simulation (5x3 Grid)
# ---------------------------------------------------------------------------
def build_sim2(
    data: Dict[str, object],
    show: bool = False,
    export: bool = True,
    _display: bool = True,
) -> Tuple[Path, Path, int]:
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.lines import Line2D

    meta = data["meta"]
    pathways: List[str] = data["pathways"]
    reg_df: pd.DataFrame = data["reg_df"]
    bud_df: pd.DataFrame = data["bud_df"]
    dyn_reg: pd.DataFrame = data["dyn_reg"]
    dyn_bud: pd.DataFrame = data["dyn_bud"]
    cross_dist: pd.DataFrame = data["cross_dist"]
    leak_pct_map: Dict[str, float] = data["leak_pct_map"]
    trg_reg: pd.DataFrame = data["trg_reg"]
    trg_bud: pd.DataFrame = data["trg_bud"]
    trg_pc1_var = float(meta["trg_pca_var_exp"][0])

    reg_hours = dyn_reg["stage_num"].values
    bud_stages = dyn_bud["stage_num"].values
    n_reg = len(reg_hours)
    n_bud = len(bud_stages)

    # Bottom x-axis: log2(h+2) normalized [0, 1]
    reg_x_raw = np.log2(reg_hours.astype(float) + 2.0)
    reg_u_x = (reg_x_raw - reg_x_raw[0]) / (reg_x_raw[-1] - reg_x_raw[0])
    # Top x-axis: ordinal Bud stages spaced equally [0, 1]
    bud_u_x = np.linspace(0.0, 1.0, n_bud)

    # Nearest unbiased Bud stage lookup
    nearest_map = {}
    for _, row in cross_dist[cross_dist["is_nearest_unbiased"]].iterrows():
        nearest_map[int(row["reg_hour"])] = (int(row["bud_stage"]), float(row["unbiased_dot_dist"]))
    pair_dist_map = {
        (int(r["reg_hour"]), int(r["bud_stage"])): float(r["unbiased_dot_dist"])
        for _, r in cross_dist.iterrows()
    }

    fig, axes = plt.subplots(5, 3, figsize=(16.0, 10.8), facecolor="#ffffff")
    fig.subplots_adjust(
        left=0.055, right=0.975, top=0.865,
        bottom=0.112 if show else 0.06,
        wspace=0.22, hspace=0.60 if show else 0.58,
    )

    fig.text(
        0.055, 0.962,
        "Hydra GSVA v3 — Multi-Pathway Wave Simulation (13 Pathways + Unnamed TRG PC1)",
        fontsize=15.8, fontweight="bold", color=COLOR_TEXT, va="top",
    )
    fig.text(
        0.055, 0.925,
        "Bottom axis: Reg hours (log2[t+2])   |   Top axis: Bud ordinal stages (S2, S9 absent — independent clocks)   |   ○ rep1 / □ rep2",
        fontsize=9.8, color=COLOR_MUTED, va="top",
    )

    flat_axes = axes.ravel()
    panels = []

    for idx in range(14):
        ax = flat_axes[idx]
        is_trg = (idx == 13)
        if not is_trg:
            pw = pathways[idx]
            pct = leak_pct_map[pw]
            title_str = f"{pw} ({pct:.1f}% leak)" if pct > 0 else pw
            t_color = COLOR_LEAK if pct > 0 else COLOR_TEXT

            r1, r2, rm = [], [], []
            for st in reg_hours:
                vals = reg_df[reg_df["stage_num"] == st].sort_values("rep")[pw].values
                r1.append(vals[0]); r2.append(vals[1]); rm.append(vals.mean())
            b1, b2, bm = [], [], []
            for st in bud_stages:
                vals = bud_df[bud_df["stage_num"] == st].sort_values("rep")[pw].values
                b1.append(vals[0]); b2.append(vals[1]); bm.append(vals.mean())
            r1, r2, rm = np.array(r1), np.array(r2), np.array(rm)
            b1, b2, bm = np.array(b1), np.array(b2), np.array(bm)
            ax.axhline(0, color="#dee2e6", lw=0.7, ls=":", zorder=0)
            vmin = float(min(r1.min(), r2.min(), b1.min(), b2.min()))
            vmax = float(max(r1.max(), r2.max(), b1.max(), b2.max()))
            pad = max(0.08, (vmax - vmin) * 0.16)
            ax.set_ylim(vmin - pad, vmax + pad)
            ylabel_s = "GSVA"
        else:
            title_str = f"Unnamed_TRG_PC1 ({trg_pc1_var:.1f}% var)"
            t_color = COLOR_TRG
            ax.set_facecolor("#f4f2f8")
            rm = trg_reg["PC1"].values.astype(float)
            bm = trg_bud["PC1"].values.astype(float)
            r1 = r2 = b1 = b2 = None
            vmin = float(min(rm.min(), bm.min()))
            vmax = float(max(rm.max(), bm.max()))
            pad = (vmax - vmin) * 0.16
            ax.set_ylim(vmin - pad, vmax + pad)
            ylabel_s = "PC1"

        ax.set_title(title_str, fontsize=9.4, fontweight="bold", color=t_color, pad=15)
        ax.set_ylabel(ylabel_s, fontsize=7.6, color=COLOR_MUTED)
        ax.set_xlim(-0.04, 1.04)
        ax.set_xticks(reg_u_x)
        ax.set_xticklabels([f"{int(h)}" for h in reg_hours], fontsize=6.9, color=COLOR_REG)
        ax.tick_params(axis="y", labelsize=7.0)
        ax.grid(True, axis="y", color=COLOR_GRID, lw=0.55, zorder=0)
        ax.spines["right"].set_visible(False)

        ax_top = ax.twiny()
        ax_top.set_xlim(-0.04, 1.04)
        ax_top.set_xticks(bud_u_x)
        ax_top.set_xticklabels([f"S{int(s)}" for s in bud_stages], fontsize=6.7, color=COLOR_BUD)
        ax_top.tick_params(axis="x", pad=1, length=2.5, color=COLOR_BUD)
        ax_top.spines["top"].set_color("#b8d8de")
        ax_top.spines["right"].set_visible(False)
        ax_top.spines["left"].set_visible(False)
        ax_top.spines["bottom"].set_visible(False)

        # Faint guides
        ax.plot(reg_u_x, rm, color=COLOR_REG, alpha=0.18, lw=1.0, zorder=1)
        ax.plot(bud_u_x, bm, color=COLOR_BUD, alpha=0.18, lw=1.0, zorder=1)

        lr, = ax.plot([], [], color=COLOR_REG, lw=2.0, zorder=4)
        lb, = ax.plot([], [], color=COLOR_BUD, lw=2.0, zorder=4)
        dr, = ax.plot([], [], marker="o", markersize=4.8, color=COLOR_REG, markeredgecolor="white", markeredgewidth=0.5, zorder=6)
        db, = ax.plot([], [], marker="o", markersize=4.8, color=COLOR_BUD, markeredgecolor="white", markeredgewidth=0.5, zorder=6)
        ph = ax.axvline(0.0, color=COLOR_RELIABLE, lw=0.95, ls="--", alpha=0.55, zorder=3)

        if not is_trg:
            sr1 = ax.scatter([], [], s=16, marker="o", facecolor="white", edgecolor=COLOR_REG, linewidths=0.85, zorder=5)
            sr2 = ax.scatter([], [], s=16, marker="s", facecolor="white", edgecolor=COLOR_REG, linewidths=0.85, zorder=5)
            sb1 = ax.scatter([], [], s=16, marker="o", facecolor="white", edgecolor=COLOR_BUD, linewidths=0.85, zorder=5)
            sb2 = ax.scatter([], [], s=16, marker="s", facecolor="white", edgecolor=COLOR_BUD, linewidths=0.85, zorder=5)
        else:
            sr1 = sr2 = sb1 = sb2 = None

        panels.append({
            "is_trg": is_trg, "rm": rm, "bm": bm, "r1": r1, "r2": r2, "b1": b1, "b2": b2,
            "lr": lr, "lb": lb, "dr": dr, "db": db, "ph": ph,
            "sr1": sr1, "sr2": sr2, "sb1": sb1, "sb2": sb2,
        })

    # Slot 15: Live Readout & Legend Card (exact coordinate placement — zero overlap)
    ax_info = flat_axes[14]
    ax_info.set_axis_off()
    ax_info.set_xlim(-0.04, 1.04)
    ax_info.set_ylim(-0.14, 1.14)
    from matplotlib.patches import FancyBboxPatch
    card = FancyBboxPatch(
        (0.02, -0.06), 0.96, 1.12,
        boxstyle="round,pad=0.04,rounding_size=0.04",
        facecolor=COLOR_CARD, edgecolor="#ced4da", lw=1.1,
    )
    ax_info.add_patch(card)

    ax_info.text(0.06, 0.98, "LIVE DUAL-CLOCK READOUT", fontsize=8.0, fontweight="bold", color=COLOR_MUTED, va="top")
    readout_txt = ax_info.text(0.06, 0.80, "", fontsize=7.9, color=COLOR_TEXT, va="top", linespacing=1.28)
    ax_info.plot([0.06, 0.94], [0.27, 0.27], color="#dee2e6", lw=0.9)
    # Explicit manual legend row inside card (guaranteed spacing)
    ax_info.plot([0.07, 0.14], [0.14, 0.14], color=COLOR_REG, lw=2.3)
    ax_info.text(0.16, 0.14, "Reg mean (h)", fontsize=7.1, color=COLOR_TEXT, va="center")
    ax_info.plot([0.52, 0.59], [0.14, 0.14], color=COLOR_BUD, lw=2.3)
    ax_info.text(0.61, 0.14, "Bud mean (stage)", fontsize=7.1, color=COLOR_TEXT, va="center")
    ax_info.scatter([0.105], [0.00], s=18, marker="o", facecolor="white", edgecolor=COLOR_NOISE, linewidths=0.9)
    ax_info.text(0.16, 0.00, "rep1", fontsize=7.0, color=COLOR_MUTED, va="center")
    ax_info.scatter([0.555], [0.00], s=18, marker="s", facecolor="white", edgecolor=COLOR_NOISE, linewidths=0.9)
    ax_info.text(0.61, 0.00, "rep2", fontsize=7.0, color=COLOR_MUTED, va="center")

    n_motion = 50
    n_hold = 10
    total_frames = n_motion + n_hold

    def update(frame: int):
        u = min(frame / (n_motion - 1), 1.0)
        pos_r = u * (n_reg - 1)
        pos_b = u * (n_bud - 1)
        ir = int(np.floor(pos_r + 1e-9))
        ib = int(np.floor(pos_b + 1e-9))

        cur_hr = int(reg_hours[min(int(round(pos_r)), n_reg - 1)])
        cur_st = int(bud_stages[min(int(round(pos_b)), n_bud - 1)])
        near_st, near_d = nearest_map[cur_hr]
        cur_d = pair_dist_map[(cur_hr, cur_st)]

        readout_txt.set_text(
            f"Reg hour: {cur_hr}h   |   Bud stage: S{cur_st}   ({int(round(u * 100))}%)\n"
            f"Nearest Bud to {cur_hr}h: S{near_st}  (d = {near_d:.2f})\n"
            f"Unbiased dist ({cur_hr}h vs S{cur_st}): {cur_d:.2f}"
        )

        for p in panels:
            rx_p, ry_p = partial_polyline(reg_u_x, p["rm"], pos_r)
            bx_p, by_p = partial_polyline(bud_u_x, p["bm"], pos_b)
            p["lr"].set_data(rx_p, ry_p)
            p["lb"].set_data(bx_p, by_p)
            p["dr"].set_data([rx_p[-1]], [ry_p[-1]])
            p["db"].set_data([bx_p[-1]], [by_p[-1]])
            p["ph"].set_xdata([u, u])
            if not p["is_trg"]:
                p["sr1"].set_offsets(np.column_stack([reg_u_x[: ir + 1], p["r1"][: ir + 1]]))
                p["sr2"].set_offsets(np.column_stack([reg_u_x[: ir + 1], p["r2"][: ir + 1]]))
                p["sb1"].set_offsets(np.column_stack([bud_u_x[: ib + 1], p["b1"][: ib + 1]]))
                p["sb2"].set_offsets(np.column_stack([bud_u_x[: ib + 1], p["b2"][: ib + 1]]))
        return []

    gif_path = FIG_DIR / "sim2_pathway_wave_simulation.gif"
    png_path = FIG_DIR / "sim2_final_frame.png"

    if export:
        anim = FuncAnimation(fig, update, frames=total_frames, interval=1000 / 12, blit=False)
        anim.save(str(gif_path), writer=PillowWriter(fps=12), dpi=110)
        update(total_frames - 1)
        fig.savefig(str(png_path), dpi=150, facecolor="#ffffff")

    if show:
        _attach_interactive_controls(fig, update, total_frames, fps=12)
        if _display:
            plt.show()
    else:
        plt.close(fig)

    return gif_path, png_path, total_frames


# ---------------------------------------------------------------------------
# FIG 3: Static QC, Sensitivity & Adult Reference Companion Figure
# ---------------------------------------------------------------------------
def build_qc_sensitivity_fig(data: Dict[str, object]) -> Path:
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    meta = data["meta"]
    pathways: List[str] = data["pathways"]
    qc: pd.DataFrame = data["qc"]
    sens: pd.DataFrame = data["sens"].set_index("pathway").loc[pathways].reset_index()
    adult: pd.DataFrame = data["adult"]
    dyn_reg: pd.DataFrame = data["dyn_reg"]
    dyn_bud: pd.DataFrame = data["dyn_bud"]

    fig = plt.figure(figsize=(17.8, 6.6), facecolor="#ffffff")
    gs = fig.add_gridspec(
        1, 3,
        left=0.048, right=0.955, top=0.80, bottom=0.145,
        wspace=0.52,
        width_ratios=[1.16, 1.44, 0.98],
    )

    ax_qc = fig.add_subplot(gs[0, 0])
    ax_sens = fig.add_subplot(gs[0, 1])
    ax_adult = fig.add_subplot(gs[0, 2])

    fig.text(
        0.052, 0.945,
        "Hydra GSVA v3 — Technical QC, Sensitivity Audit & Adult Reference Panel",
        fontsize=15.5, fontweight="bold", color=COLOR_TEXT, va="top",
    )
    fig.text(
        0.052, 0.896,
        "Diagnostics accompanying dual-clock GSVA simulations (all read directly from Data/RNA-seq/gsva_v3/)",
        fontsize=9.8, color=COLOR_MUTED, va="top",
    )

    # ------------------------------------------------------------------
    # Panel A: Depth & Zero-Count QC (Reg 0-48h vs Bud S1-S10)
    # ------------------------------------------------------------------
    reg_conds = list(dyn_reg["condition"])
    bud_conds = list(dyn_bud["condition"])
    reg_lbls = [f"{int(h)}h" for h in dyn_reg["stage_num"]]
    bud_lbls = [f"S{int(s)}" for s in dyn_bud["stage_num"]]

    x_reg = np.arange(len(reg_conds), dtype=float)
    x_bud = np.arange(len(bud_conds), dtype=float) + len(reg_conds) + 0.8

    qc_sub = qc[qc["arm"].isin(["Reg", "Bud"])].copy()
    r_zero_m, r_mb_m = [], []
    for c in reg_conds:
        s = qc_sub[qc_sub["condition"] == c]
        r_zero_m.append(s["exact_zeros"].mean())
        r_mb_m.append(s["fastq_mb_total"].mean())
    b_zero_m, b_mb_m = [], []
    for c in bud_conds:
        s = qc_sub[qc_sub["condition"] == c]
        b_zero_m.append(s["exact_zeros"].mean())
        b_mb_m.append(s["fastq_mb_total"].mean())

    ax_qc_r = ax_qc.twinx()

    # Depth bars behind zero lines
    ax_qc_r.bar(x_reg, r_mb_m, width=0.58, color=COLOR_REG_SOFT, alpha=0.55, zorder=1, label="FASTQ MB (bars)")
    ax_qc_r.bar(x_bud, b_mb_m, width=0.58, color=COLOR_BUD_SOFT, alpha=0.60, zorder=1)
    # Individual rep depth dots
    for i, c in enumerate(reg_conds):
        vals = qc_sub[qc_sub["condition"] == c]["fastq_mb_total"].values
        ax_qc_r.scatter([x_reg[i]] * len(vals), vals, s=14, marker="D", color=COLOR_REG, alpha=0.42, zorder=2)
    for i, c in enumerate(bud_conds):
        vals = qc_sub[qc_sub["condition"] == c]["fastq_mb_total"].values
        ax_qc_r.scatter([x_bud[i]] * len(vals), vals, s=14, marker="D", color=COLOR_BUD, alpha=0.42, zorder=2)

    # Exact zero lines + rep dots on primary axis
    ax_qc.plot(x_reg, r_zero_m, color=COLOR_REG, lw=2.2, marker="o", markersize=5.8, zorder=4)
    ax_qc.plot(x_bud, b_zero_m, color=COLOR_BUD, lw=2.2, marker="o", markersize=5.8, zorder=4)
    for i, c in enumerate(reg_conds):
        vals = qc_sub[qc_sub["condition"] == c]["exact_zeros"].values
        ax_qc.scatter([x_reg[i]] * len(vals), vals, s=18, color=COLOR_REG, alpha=0.55, edgecolors="white", linewidths=0.4, zorder=5)
    for i, c in enumerate(bud_conds):
        vals = qc_sub[qc_sub["condition"] == c]["exact_zeros"].values
        ax_qc.scatter([x_bud[i]] * len(vals), vals, s=18, color=COLOR_BUD, alpha=0.55, edgecolors="white", linewidths=0.4, zorder=5)

    # Divider between Reg and Bud
    div_x = len(reg_conds) - 0.1
    ax_qc.axvline(div_x, color="#adb5bd", lw=1.1, ls="--", zorder=3)
    ax_qc.text(x_reg.mean(), 0.96, "Reg (0–48h)", transform=ax_qc.get_xaxis_transform(),
               ha="center", va="top", fontsize=8.4, fontweight="bold", color=COLOR_REG)
    ax_qc.text(x_bud.mean(), 0.96, "Bud (S1–S10; no S2, S9)", transform=ax_qc.get_xaxis_transform(),
               ha="center", va="top", fontsize=8.4, fontweight="bold", color=COLOR_BUD)

    ax_qc.set_xticks(np.concatenate([x_reg, x_bud]))
    ax_qc.set_xticklabels(reg_lbls + bud_lbls, fontsize=7.6, rotation=30, ha="right")
    ax_qc.set_ylim(0, 1540)
    ax_qc_r.set_ylim(0, 2250)
    ax_qc.set_ylabel("Exact zero-TPM genes (lines)", fontsize=9.0, fontweight="bold", color=COLOR_TEXT)
    ax_qc_r.set_ylabel("FASTQ total MB (bars / ◇ reps)", fontsize=8.4, color=COLOR_MUTED, labelpad=4)
    ax_qc.tick_params(axis="y", labelsize=8.0)
    ax_qc_r.tick_params(axis="y", labelsize=7.8, colors=COLOR_MUTED)
    ax_qc.grid(True, axis="y", color=COLOR_GRID, lw=0.65, zorder=0)
    ax_qc.spines["top"].set_visible(False)
    ax_qc_r.spines["top"].set_visible(False)
    ax_qc.set_title("A. Depth & Zero-Count QC", loc="left", pad=12, fontsize=11.0, fontweight="bold")

    # Spearman stats annotation box
    rho_rd = meta["reg_depth_zeros_rho"]
    p_rd = meta["reg_depth_zeros_p"]
    rho_cd = meta["reg_cum_disp_vs_zeros_rho"]
    p_cd = meta["reg_cum_disp_vs_zeros_p"]
    rho_bd = meta["bud_depth_zeros_rho"]
    p_bd = meta["bud_depth_zeros_p"]
    ax_qc.text(
        0.985, 0.895,
        f"Reg depth vs zeros: ρ = {rho_rd:.2f}, p = {p_rd:.3f}\n"
        f"Reg cum_disp vs zeros: ρ = {rho_cd:.2f}, p = {p_cd:.3f}\n"
        f"Bud depth vs zeros: ρ = {rho_bd:+.2f}, p = {p_bd:.2f}",
        transform=ax_qc.transAxes, ha="right", va="top", fontsize=7.0,
        color=COLOR_TEXT, linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8f0", edgecolor="#f0cfa0", lw=0.85, alpha=0.96),
        zorder=8,
    )

    ax_qc.legend(
        handles=[
            Line2D([0], [0], color=COLOR_REG, lw=2.0, marker="o", markersize=4.5, label="Reg zeros"),
            Line2D([0], [0], color=COLOR_BUD, lw=2.0, marker="o", markersize=4.5, label="Bud zeros"),
            Patch(facecolor=COLOR_REG_SOFT, edgecolor="none", label="Reg MB"),
            Patch(facecolor=COLOR_BUD_SOFT, edgecolor="none", label="Bud MB"),
        ],
        loc="lower left", bbox_to_anchor=(0.015, 0.015), ncol=2, fontsize=6.9,
        framealpha=0.94, borderpad=0.28, columnspacing=0.8,
    )

    # ------------------------------------------------------------------
    # Panel B: Sensitivity Check Matrix (all 13 pathways)
    # ------------------------------------------------------------------
    col_labels = [
        "Arm-Sep\nReg (r)",
        "Arm-Sep\nBud (r)",
        "Leak-Mask\nReg (r)",
        "Leak-Mask\nBud (r)",
        "% Leak\nFlagged",
        "Reg ρ vs\nZeros",
    ]
    mat = np.column_stack([
        sens["corr_pooled_vs_arm_reg"].values,
        sens["corr_pooled_vs_arm_bud"].values,
        sens["corr_pooled_vs_leak_masked_reg"].values,
        sens["corr_pooled_vs_leak_masked_bud"].values,
        sens["pct_leak_flagged"].values,
        sens["reg_spearman_vs_exact_zeros"].values,
    ])
    p_zeros = sens["reg_spearman_vs_exact_zeros_p"].values

    n_rows, n_cols = mat.shape
    cmap_r = plt.get_cmap("RdYlGn")
    norm_r = Normalize(vmin=0.50, vmax=1.00)
    cmap_leak = plt.get_cmap("Oranges")
    norm_leak = Normalize(vmin=0.0, vmax=2.6)
    cmap_rho = plt.get_cmap("RdBu_r")
    norm_rho = Normalize(vmin=-1.0, vmax=1.0)

    # Draw per-cell colored rectangles for independent column scales
    for r in range(n_rows):
        for c in range(n_cols):
            val = mat[r, c]
            if c < 4:
                fc = cmap_r(norm_r(val))
                txt = f"{val:.3f}" if c >= 2 else f"{val:.2f}"
                tc = "#111111" if val > 0.62 else "#111111"
            elif c == 4:
                fc = cmap_leak(norm_leak(val))
                txt = f"{val:.1f}%" if val > 0 else "0%"
                tc = "#ffffff" if val > 1.9 else COLOR_TEXT
            else:
                fc = cmap_rho(norm_rho(val))
                star = "*" if p_zeros[r] < 0.05 else ""
                txt = f"{val:+.2f}{star}"
                tc = "#ffffff" if abs(val) > 0.72 else COLOR_TEXT

            rect = plt.Rectangle((c - 0.5, r - 0.5), 1.0, 1.0, facecolor=fc, edgecolor="#ffffff", lw=1.2)
            ax_sens.add_patch(rect)
            fw = "bold" if (c < 2 and val < 0.80) or (c == 4 and val > 0) or (c == 5 and p_zeros[r] < 0.05) else "normal"
            ax_sens.text(c, r, txt, ha="center", va="center", fontsize=7.6, color=tc, fontweight=fw)

    ax_sens.set_xlim(-0.5, n_cols - 0.5)
    ax_sens.set_ylim(n_rows - 0.5, -0.5)
    ax_sens.set_xticks(range(n_cols))
    ax_sens.set_xticklabels(col_labels, fontsize=7.8, fontweight="bold")
    ax_sens.set_yticks(range(n_rows))
    ax_sens.set_yticklabels(pathways, fontsize=8.3)
    ax_sens.tick_params(length=0)
    for spine in ax_sens.spines.values():
        spine.set_visible(False)

    # Subtle divider between correlation, leak %, and zero-corr groups
    ax_sens.axvline(3.5, color=COLOR_TEXT, lw=1.2, alpha=0.55)
    ax_sens.axvline(4.5, color=COLOR_TEXT, lw=1.2, alpha=0.55)
    ax_sens.set_title("B. Sensitivity Check Matrix (All 13 Pathways)", loc="left", pad=12, fontsize=11.0, fontweight="bold")
    ax_sens.text(
        0.50, -0.115,
        "Pearson r (pooled vs arm-separate / leak-masked)  |  * p < 0.05 on Reg Spearman ρ vs exact zeros",
        transform=ax_sens.transAxes, ha="center", va="top", fontsize=7.4, color=COLOR_MUTED, style="italic",
    )

    # ------------------------------------------------------------------
    # Panel C: Separate Unsubtracted Adult Reference Panel
    # ------------------------------------------------------------------
    adult_mean = adult.groupby("tissue")[pathways].mean().loc[ADULT_TISSUES].T  # rows=pathways, cols=tissues
    adata = adult_mean.values
    vabs = float(max(abs(adata.min()), abs(adata.max())))
    im = ax_adult.imshow(adata, cmap="RdBu_r", vmin=-vabs, vmax=vabs, aspect="auto")

    for r in range(len(pathways)):
        for c in range(len(ADULT_TISSUES)):
            val = adata[r, c]
            tc = "#ffffff" if abs(val) > vabs * 0.62 else COLOR_TEXT
            ax_adult.text(c, r, f"{val:+.2f}", ha="center", va="center", fontsize=7.1, color=tc)

    ax_adult.set_xticks(range(len(ADULT_TISSUES)))
    ax_adult.set_xticklabels(
        ["Hypo-\nstome", "Body\nColumn", "Budding\nZone", "Tenta-\ncles", "Foot"],
        fontsize=7.9,
    )
    ax_adult.set_yticks(range(len(pathways)))
    ax_adult.set_yticklabels(pathways, fontsize=8.0)
    ax_adult.tick_params(length=0)
    for spine in ax_adult.spines.values():
        spine.set_color("#dee2e6")

    cbar = fig.colorbar(im, ax=ax_adult, fraction=0.048, pad=0.03)
    cbar.ax.tick_params(labelsize=7.5)
    cbar.set_label("Raw pooled GSVA (n=2)", fontsize=7.8, color=COLOR_MUTED)

    ax_adult.set_title(
        "C. Adult Body Map (Unsubtracted — Cross-Batch\nR2/R1 Split & Tissue Mix; Qualitative Only)",
        loc="left", pad=8, fontsize=9.2, fontweight="bold", color=COLOR_TEXT,
    )
    ax_adult.text(
        0.50, -0.115,
        "Mean of rep1 & rep2; NOT subtracted from Bud/Reg",
        transform=ax_adult.transAxes, ha="center", va="top", fontsize=7.4, color=COLOR_MUTED, style="italic",
    )

    out_path = FIG_DIR / "fig_qc_and_sensitivity.png"
    fig.savefig(str(out_path), dpi=150, facecolor="#ffffff")
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(description="Generate GSVA v3 animated simulations and QC figure.")
    parser.add_argument(
        "--show", action="store_true",
        help="Open interactive Matplotlib windows starting PAUSED at Frame 0 (skips re-export if files exist).",
    )
    parser.add_argument(
        "--sim", choices=["1", "2", "both"], default="both",
        help="Which simulation(s) to run/open (default: both).",
    )
    parser.add_argument(
        "--export", action="store_true",
        help="Force re-exporting GIF/PNG files even when --show is passed.",
    )
    args = parser.parse_args()

    if not args.show:
        matplotlib.use("Agg")

    import matplotlib.pyplot as plt
    apply_clean_style(plt)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    data = load_all_data()

    print(f"Loaded gsva_v3 data from: {BASE_DIR}")
    print(f"Output directory: {FIG_DIR}")

    run_sim1 = args.sim in ("1", "both")
    run_sim2 = args.sim in ("2", "both")

    s1_gif = FIG_DIR / "sim1_dual_clock_gsva_simulation.gif"
    s1_png = FIG_DIR / "sim1_final_frame.png"
    s2_gif = FIG_DIR / "sim2_pathway_wave_simulation.gif"
    s2_png = FIG_DIR / "sim2_final_frame.png"
    qc_png = FIG_DIR / "fig_qc_and_sensitivity.png"

    export_s1 = (not args.show) or args.export or (not (s1_gif.exists() and s1_png.exists()))
    export_s2 = (not args.show) or args.export or (not (s2_gif.exists() and s2_png.exists()))
    export_qc = (not args.show) or args.export or (not qc_png.exists())

    written = []
    if run_sim1:
        if args.show:
            print("[1/3] Opening Simulation 1 PAUSED at Frame 0 (Space/Play to start, Left/Right to step, R to reset)")
        s1_gif, s1_png, s1_frames = build_sim1(data, show=args.show, export=export_s1)
        if export_s1:
            print(f"[1/3] Saved {s1_gif.name} ({s1_frames} frames @ 12 fps) and {s1_png.name}")
            written.extend([s1_gif, s1_png])
        else:
            print(f"[1/3] Reused existing {s1_gif.name} and {s1_png.name}")

    if run_sim2:
        if args.show:
            print("[2/3] Opening Simulation 2 PAUSED at Frame 0 (Space/Play to start, Left/Right to step, R to reset)")
        s2_gif, s2_png, s2_frames = build_sim2(data, show=args.show, export=export_s2)
        if export_s2:
            print(f"[2/3] Saved {s2_gif.name} ({s2_frames} frames @ 12 fps) and {s2_png.name}")
            written.extend([s2_gif, s2_png])
        else:
            print(f"[2/3] Reused existing {s2_gif.name} and {s2_png.name}")

    if export_qc:
        qc_png = build_qc_sensitivity_fig(data)
        print(f"[3/3] Saved {qc_png.name}")
        written.append(qc_png)
    else:
        print(f"[3/3] Reused existing {qc_png.name}")

    for p in written:
        size_kb = p.stat().st_size / 1024.0
        print(f"  - {p.name}: {size_kb:,.1f} KB")


if __name__ == "__main__":
    main()
