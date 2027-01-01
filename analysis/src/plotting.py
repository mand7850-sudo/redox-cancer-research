"""Publication-quality PNG and SVG figures for Project MARNOX."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

from .config import (
    ALL_GENES,
    CLEARANCE_GENES,
    CLINICAL_BENCHMARK_CODES,
    IMMUNE_ALL_GENES,
    IRON_ALL_GENES,
    REGULATION_GENES,
    SOD_CONTEXT_GENES,
    UPTAKE_GENES,
)

# Clean publication styling
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "savefig.dpi": 300,
        "svg.fonttype": "none",
    }
)


def _save_dual(fig: plt.Figure, out_stem: Path) -> Tuple[Path, Path]:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_stem.with_suffix(".png")
    svg_path = out_stem.with_suffix(".svg")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_path, svg_path


def plot_redox_ranking(summary: pd.DataFrame, out_stem: Path) -> Tuple[Path, Path]:
    """Figure 1: Ranked exploratory redox-expression index with IQR & 10th-90th dispersion + CAT deficit panel."""
    df = summary.sort_values("rank_redox", ascending=True).reset_index(drop=True)
    y = np.arange(len(df))[::-1]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.2, 8.6), sharey=True,
        gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.08},
    )

    # Panel A: Exploratory Redox-Expression Index (v1.0.1 alias: redox window score)
    ax1.axvline(0.0, color="#888888", linestyle="--", linewidth=0.9, zorder=1)
    med_cut = float(df["redox_median"].median())
    ax1.axvline(med_cut, color="#2b6cb0", linestyle=":", linewidth=1.0, zorder=1, label=f"Cohort median ({med_cut:+.2f})")

    for yi, row in zip(y, df.itertuples()):
        is_bm = row.is_clinical_benchmark
        is_ur = row.in_upper_right_quadrant
        color = "#c53030" if is_bm else ("#1a5f7a" if is_ur else "#4a5568")

        # 10th-90th percentile whisker
        ax1.plot([row.redox_q10, row.redox_q90], [yi, yi], color=color, alpha=0.35, linewidth=1.5, zorder=2)
        # IQR thick bar
        ax1.plot([row.redox_q25, row.redox_q75], [yi, yi], color=color, alpha=0.85, linewidth=4.2, solid_capstyle="round", zorder=3)
        # Median dot
        ax1.scatter(
            row.redox_median, yi,
            s=46 if is_bm else 36,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            marker="D" if is_bm else "o",
            zorder=4,
        )

    labels = [
        f"#{r.rank_redox:2d}  {r.tumor_code} (n={r.n_tumor}/{r.n_normal})" + (" *" if r.is_clinical_benchmark else "")
        for r in df.itertuples()
    ]
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.8)
    for tick_label, row in zip(ax1.get_yticklabels(), df.itertuples()):
        if row.is_clinical_benchmark:
            tick_label.set_color("#9b2c2c")
            tick_label.set_fontweight("bold")
        elif row.in_upper_right_quadrant:
            tick_label.set_color("#1a4f66")
            tick_label.set_fontweight("bold")

    ax1.set_xlabel("Exploratory Redox-Expression Index (standardized; higher = lower clearance & higher iron shift)")
    ax1.set_title("A. Exploratory Redox-Expression Index (Median, IQR & P10–P90)")
    ax1.grid(axis="x", color="#e2e8f0", linewidth=0.6, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    legend_handles = [
        plt.Line2D([0], [0], marker="o", color="#1a5f7a", lw=3, markersize=6, label="Upper-right quadrant (High Redox Index & High TLR2)"),
        plt.Line2D([0], [0], marker="D", color="#c53030", lw=3, markersize=6, label="Clinical ascorbate benchmark (*)"),
        plt.Line2D([0], [0], marker="o", color="#4a5568", lw=3, markersize=6, label="Other TCGA cohort"),
        plt.Line2D([0], [0], color="#4a5568", alpha=0.4, lw=1.5, label="P10–P90 dispersion (thick bar = IQR)"),
    ]
    ax1.legend(handles=legend_handles, loc="lower right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#cbd5e0")

    # Panel B: Catalase (CAT) Deficit (median +/- IQR/2 shown as Q25-Q75)
    ax2.axvline(0.0, color="#888888", linestyle="--", linewidth=0.9, zorder=1)
    for yi, row in zip(y, df.itertuples()):
        is_bm = row.is_clinical_benchmark
        color = "#c53030" if is_bm else ("#2b6cb0" if row.cat_deficit_median > 0 else "#718096")
        lo = row.cat_deficit_median - 0.5 * row.cat_deficit_iqr
        hi = row.cat_deficit_median + 0.5 * row.cat_deficit_iqr
        ax2.plot([lo, hi], [yi, yi], color=color, alpha=0.7, linewidth=3.2, solid_capstyle="round", zorder=2)
        ax2.scatter(row.cat_deficit_median, yi, s=34, color=color, edgecolor="white", linewidth=0.7, zorder=3)

    ax2.set_xlabel("CAT Deficit: -(Tumor - Normal) [log2 TPM]")
    ax2.set_title("B. Catalase (CAT) Deficit & IQR")
    ax2.grid(axis="x", color="#e2e8f0", linewidth=0.6, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle(
        "Exploratory Redox-Expression Index Across 27 TCGA Tumor Types (Harmonized TCGA + GTEx)",
        fontsize=12.5, fontweight="bold", y=0.995,
    )
    fig.text(
        0.5, 0.005,
        "Descriptive bulk mRNA characterization only (UCSC Xena Toil RSEM TPM). Expression != enzyme activity; does not demonstrate selectivity or efficacy.",
        ha="center", fontsize=8.0, color="#4a5568", style="italic",
    )
    return _save_dual(fig, out_stem)


def plot_gene_heatmap(de_df: pd.DataFrame, summary: pd.DataFrame, out_stem: Path) -> Tuple[Path, Path]:
    """Figure 2: Tumor-vs-matched-normal differential expression heatmap (27 cohorts x 32 genes)."""
    cohort_order = summary.sort_values("rank_redox")["tumor_code"].tolist()
    pivot = de_df.pivot(index="tumor_code", columns="gene", values="delta_median")
    pivot = pivot.loc[cohort_order, ALL_GENES]

    fig, ax = plt.subplots(figsize=(14.5, 8.8))
    vmax = 3.0
    im = ax.imshow(
        pivot.to_numpy(dtype=float),
        aspect="auto",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
        interpolation="nearest",
    )

    # Y-axis labels
    y_labels = [
        f"{c}*" if c in CLINICAL_BENCHMARK_CODES else c
        for c in cohort_order
    ]
    ax.set_yticks(np.arange(len(cohort_order)))
    ax.set_yticklabels(y_labels, fontsize=8.8)
    for tick, code in zip(ax.get_yticklabels(), cohort_order):
        if code in CLINICAL_BENCHMARK_CODES:
            tick.set_color("#9b2c2c")
            tick.set_fontweight("bold")

    # X-axis labels
    ax.set_xticks(np.arange(len(ALL_GENES)))
    ax.set_xticklabels(ALL_GENES, rotation=55, ha="right", fontsize=8.6)

    # Module separators and top annotations
    module_specs = [
        ("Peroxide Clearance (14)", len(CLEARANCE_GENES)),
        ("SOD", len(SOD_CONTEXT_GENES)),
        ("Reg", len(REGULATION_GENES)),
        ("Uptake", len(UPTAKE_GENES)),
        ("Iron (5)", len(IRON_ALL_GENES)),
        ("Immune / PSK (6)", len(IMMUNE_ALL_GENES)),
    ]
    pos = 0
    for idx, (label, width) in enumerate(module_specs):
        center = pos + (width - 1) / 2.0
        ax.text(
            center, -1.05, label,
            ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#1a202c",
        )
        if idx > 0:
            ax.axvline(pos - 0.5, color="#1a202c", linewidth=1.3)
        pos += width

    cbar = fig.colorbar(im, ax=ax, fraction=0.022, pad=0.02)
    cbar.set_label("Tumor - Matched Normal Median [log2(TPM + 0.001)] (clipped at +/-3)", fontsize=9)

    ax.set_ylabel("TCGA Tumor Type (ordered by Exploratory Redox-Expression Index rank; * = clinical benchmark)")
    ax.set_title(
        "Tumor vs. Matched Normal Differential Expression Across the 32-Gene Redox, Iron & Immune Panel",
        pad=26, fontsize=12, fontweight="bold",
    )
    fig.text(
        0.5, 0.005,
        "Blue = lower in tumor than matched normal (increases index for clearance genes & SLC40A1); Red = higher in tumor (increases index for TFRC, STEAP3, TLR2).",
        ha="center", fontsize=8.2, color="#4a5568", style="italic",
    )
    return _save_dual(fig, out_stem)


def plot_redox_vs_tlr2(summary: pd.DataFrame, out_stem: Path) -> Tuple[Path, Path]:
    """Figure 3: Two-axis scatter of Exploratory Redox-Expression Index vs. Tumor TLR2 Expression."""
    df = summary.copy()
    x_cut = float(df["redox_median"].median())
    y_cut = float(df["tlr2_median"].median())

    fig, ax = plt.subplots(figsize=(10.5, 7.6))

    x_min, x_max = df["redox_median"].min() - 0.28, df["redox_median"].max() + 0.28
    y_min, y_max = df["tlr2_median"].min() - 0.45, df["tlr2_median"].max() + 0.55

    # Shade upper-right quadrant (candidate target intersection)
    rect = mpatches.Rectangle(
        (x_cut, y_cut), x_max - x_cut, y_max - y_cut,
        facecolor="#ebf8ff", edgecolor="none", alpha=0.85, zorder=0,
    )
    ax.add_patch(rect)
    ax.text(
        x_max - 0.05, y_max - 0.12,
        "Candidate Overlap Quadrant\n(Above Median on Both Axes)",
        ha="right", va="top", fontsize=8.5, fontweight="bold", color="#2b6cb0",
    )

    ax.axvline(x_cut, color="#2b6cb0", linestyle="--", linewidth=1.0, alpha=0.8, zorder=1)
    ax.axhline(y_cut, color="#2b6cb0", linestyle="--", linewidth=1.0, alpha=0.8, zorder=1)

    # 95% bootstrap CI crossbars (subtle)
    ax.errorbar(
        df["redox_median"], df["tlr2_median"],
        xerr=[df["redox_median"] - df["redox_ci95_lo"], df["redox_ci95_hi"] - df["redox_median"]],
        yerr=[df["tlr2_median"] - df["tlr2_ci95_lo"], df["tlr2_ci95_hi"] - df["tlr2_median"]],
        fmt="none", ecolor="#a0aec0", elinewidth=0.9, alpha=0.75, zorder=2,
    )

    # Pareto frontier dashed connector
    pareto = df[df["is_pareto_optimal"]].sort_values("redox_median")
    if len(pareto) >= 2:
        ax.plot(
            pareto["redox_median"], pareto["tlr2_median"],
            color="#2c5282", linestyle=":", linewidth=1.2, alpha=0.8, zorder=2,
            label="Pareto-optimal frontier",
        )

    # Point sizes scaled by sqrt(n_tumor)
    sizes = 35.0 + 3.8 * np.sqrt(df["n_tumor"].to_numpy(dtype=float))
    sc = ax.scatter(
        df["redox_median"], df["tlr2_median"],
        c=df["effector_context_median"],
        cmap="viridis",
        vmin=-1.2, vmax=1.0,
        s=sizes,
        edgecolor="#1a202c",
        linewidth=0.7,
        zorder=4,
    )

    # Highlight clinical benchmarks with red outer ring
    bm = df[df["is_clinical_benchmark"]]
    bm_sizes = 35.0 + 3.8 * np.sqrt(bm["n_tumor"].to_numpy(dtype=float)) + 55.0
    ax.scatter(
        bm["redox_median"], bm["tlr2_median"],
        s=bm_sizes, facecolors="none", edgecolors="#c53030", linewidth=2.0,
        zorder=5, label="Clinical ascorbate benchmark (GBM, LUAD, LUSC, PAAD)",
    )

    # Deterministic manual offset map for clean non-overlapping labels
    offsets: Dict[str, Tuple[float, float]] = {
        "CESC": (8, 5),
        "HNSC": (8, 6),
        "KIRC": (-32, 9),
        "LUSC": (8, -10),
        "BRCA": (8, -4),
        "KICH": (8, -4),
        "LAML": (10, -4),
        "LUAD": (-34, 6),
        "GBM": (-30, 6),
        "PAAD": (8, 5),
        "PCPG": (-34, 6),
        "ACC": (8, -4),
        "BLCA": (8, 4),
        "UCS": (-34, 6),
        "UCEC": (8, -4),
        "SKCM": (-34, -8),
        "OV": (8, -6),
        "ESCA": (-34, 4),
        "THCA": (8, 4),
        "KIRP": (-34, 4),
        "COAD": (8, -8),
        "PRAD": (8, 5),
        "READ": (-34, -8),
        "STAD": (-34, -8),
        "TGCT": (-34, -8),
        "LGG": (-28, 6),
        "LIHC": (8, 5),
    }

    for row in df.itertuples():
        dx, dy = offsets.get(row.tumor_code, (7, 4))
        fw = "bold" if (row.in_top_tertile_both or row.is_clinical_benchmark) else "normal"
        col = "#9b2c2c" if row.is_clinical_benchmark else ("#1a365d" if row.in_upper_right_quadrant else "#2d3748")
        ax.annotate(
            row.tumor_code,
            xy=(row.redox_median, row.tlr2_median),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.6,
            fontweight=fw,
            color=col,
            zorder=6,
        )

    cbar = fig.colorbar(sc, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("CD8/NK Effector Context Score (mean z of CD8A, GZMB, NKG7, PRF1)", fontsize=9)

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_xlabel("Exploratory Redox-Expression Index (median; 95% bootstrap CI bars)")
    ax.set_ylabel("Tumor TLR2 Expression [median log2(TPM + 0.001); 95% bootstrap CI bars]")
    ax.set_title(
        "Exploratory Redox-Expression Index vs. Tumor TLR2 Expression Across 27 TCGA Cancer Types",
        fontsize=12, fontweight="bold",
    )
    ax.grid(True, color="#e2e8f0", linewidth=0.6, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", fontsize=8.3, frameon=True, facecolor="white", edgecolor="#cbd5e0")

    fig.text(
        0.5, 0.005,
        "Point size proportional to sqrt(n_tumor). Descriptive mRNA characterization only; does not establish clinical selectivity or combination efficacy.",
        ha="center", fontsize=8.0, color="#4a5568", style="italic",
    )
    return _save_dual(fig, out_stem)
