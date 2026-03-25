import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_activity(path: str, primary: str) -> tuple[pd.DataFrame, list[str]]:
    """Load multi-target activity CSV; validate columns; return (df, off_targets)."""
    df = pd.read_csv(path)

    if "compound_name" not in df.columns:
        print("ERROR: CSV missing required column: compound_name")
        sys.exit(1)

    if primary not in df.columns:
        print(f"ERROR: Primary target '{primary}' not found. Available columns: {list(df.columns)}")
        sys.exit(1)

    target_cols = [c for c in df.columns if c != "compound_name"]
    for col in target_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    off_targets = [c for c in target_cols if c != primary]
    print(f"Loaded {len(df)} compounds, {len(target_cols)} targets.")
    print(f"Primary target: {primary}")
    print(f"Off-targets: {off_targets}")
    return df, off_targets


# ---------------------------------------------------------------------------
# 2. Selectivity computation
# ---------------------------------------------------------------------------

def compute_selectivity(
    df: pd.DataFrame,
    primary: str,
    off_targets: list[str],
) -> pd.DataFrame:
    """
    Compute per-compound SI, mean_SI, and WoS.

    SI(compound, off_target) = pIC50_primary - pIC50_off_target
    mean_SI = mean(SI across all off-targets)
    WoS     = min(SI across all off-targets)  [worst-case selectivity]

    skipna=True in mean/min: compounds with one missing off-target SI are still
    scored from the remaining targets. A warning is printed per missing value.
    """
    result = df[["compound_name", primary] + off_targets].copy()

    for ot in off_targets:
        missing = result[ot].isna()
        if missing.any():
            for name in result.loc[missing, "compound_name"]:
                print(f"  [WARN] {name}: missing pIC50 for {ot} — SI_{ot} set to NaN")
        result[f"SI_{ot}"] = result[primary] - result[ot]

    si_cols = [f"SI_{ot}" for ot in off_targets]
    result["mean_SI"] = result[si_cols].mean(axis=1, skipna=True)
    result["wos"] = result[si_cols].min(axis=1, skipna=True)

    result = result.sort_values("wos", ascending=False).reset_index(drop=True)
    return result


# ---------------------------------------------------------------------------
# 3. Radar chart
# ---------------------------------------------------------------------------

def plot_radar(
    df: pd.DataFrame,
    targets: list[str],
    output_path: str,
) -> None:
    """
    Polar radar: one polygon per compound, axes = all targets.
    Values normalized per-axis to [0, 1] using each target's max across compounds.
    """
    if df.empty:
        print("  [SKIP] Radar: no data.")
        return

    N = len(targets)
    angles = [n / float(N) * 2 * np.pi for n in range(N)]
    angles += angles[:1]  # close polygon

    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    # Per-axis normalization
    max_val = {}
    for t in targets:
        m = df[t].max()
        max_val[t] = m if (pd.notna(m) and m > 0) else 1.0

    colors = ["#2196F3", "#4CAF50", "#F44336", "#FF9800", "#9C27B0"]

    for i, (_, row) in enumerate(df.iterrows()):
        values = [row[t] / max_val[t] for t in targets]
        values += values[:1]
        color = colors[i % len(colors)]
        ax.plot(angles, values, color=color, linewidth=1.8, label=row["compound_name"])
        ax.fill(angles, values, color=color, alpha=0.10)

    # Reference circle at 1.0
    ax.plot(angles, [1.0] * (N + 1), color="#2c3e50", linestyle="--",
            linewidth=1.0, label="Max (1.0)")

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(targets, fontsize=10, fontweight="bold")
    ax.set_ylim(0, 1.15)
    ax.set_yticklabels([])

    ax.set_title(
        "Multi-Target Activity Radar\n(each axis normalized to per-target max)",
        fontsize=12, fontweight="bold", pad=20,
    )
    ax.legend(loc="upper right", bbox_to_anchor=(1.35, 1.15), fontsize=9)

    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 4. Heatmap
# ---------------------------------------------------------------------------

def plot_heatmap(
    df: pd.DataFrame,
    primary: str,
    off_targets: list[str],
    output_path: str,
) -> None:
    """
    Seaborn heatmap: rows = compounds, cols = targets.
    Column order: primary first, then off-targets sorted by ascending mean SI
    (weakest selectivity gap leftmost, strongest gap rightmost).
    Colormap: RdYlGn — seaborn autoscale used (no explicit vmin/vmax center)
    since KRAS_G12C values dominate and explicit centering would flatten the
    off-target gradient.
    """
    if df.empty:
        print("  [SKIP] Heatmap: no data.")
        return

    # Sort off-targets by ascending mean SI
    ot_mean_si = {ot: df[f"SI_{ot}"].mean() for ot in off_targets}
    sorted_off_targets = sorted(off_targets, key=lambda x: ot_mean_si[x])
    col_order = [primary] + sorted_off_targets

    matrix = df.set_index("compound_name")[col_order]

    fig, ax = plt.subplots(
        figsize=(max(6, len(col_order) * 2), max(4, len(df) * 1.5))
    )
    sns.heatmap(
        matrix,
        ax=ax,
        cmap="RdYlGn",
        annot=True,
        fmt=".2f",
        linewidths=0.6,
        linecolor="#dee2e6",
        cbar_kws={"label": "pIC50"},
    )
    ax.set_title(
        f"Multi-Target pIC50 Heatmap\n(primary: {primary})",
        fontsize=12, fontweight="bold",
    )
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=10)
    plt.setp(ax.get_yticklabels(), rotation=0, fontsize=10)

    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 5. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Selectivity Profiling — Multi-Target Activity Analysis",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input",         required=True,
                        help="Path to multi-target activity CSV")
    parser.add_argument("--primary",       required=True,
                        help="Primary target column name")
    parser.add_argument("--wos-threshold", type=float, default=2.0,
                        help="Min WoS (log units) to flag compound as selective")
    parser.add_argument("--output-dir",    default="output",
                        help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path    = os.path.join(args.output_dir, "selectivity_results.csv")
    radar_path  = os.path.join(args.output_dir, "selectivity_radar.png")
    heatmap_path = os.path.join(args.output_dir, "selectivity_heatmap.png")

    print("[NOTE] Radar normalization: per-axis — each axis scaled to its own max "
          "across compounds. A weakly active compound can appear artificially potent "
          "on axes where all compounds are weak.")
    print("[NOTE] mean_SI and WoS use skipna=True — compounds with partial NaN data "
          "are still scored from available targets.\n")

    # --- Load ---
    df, off_targets = load_activity(args.input, args.primary)

    # --- Selectivity ---
    sel_df = compute_selectivity(df, args.primary, off_targets)

    # --- Print summary ---
    print("\nSelectivity Summary:")
    header = f"{'compound_name':>20}  {'mean_SI':>8}  {'wos':>6}  {'selective?':>10}"
    print(header)
    print("-" * len(header))
    for _, row in sel_df.iterrows():
        flag = "SELECTIVE" if row["wos"] > args.wos_threshold else "NOT SELECTIVE"
        print(
            f"{row['compound_name']:>20}  "
            f"{row['mean_SI']:>8.3f}  "
            f"{row['wos']:>6.3f}  "
            f"{flag:>10}"
        )

    # --- Save CSV ---
    sel_df.to_csv(csv_path, index=False)
    print(f"\nSaved: {csv_path}")

    # --- Plots ---
    print("\nGenerating plots...")
    all_targets = [args.primary] + off_targets
    plot_radar(df, all_targets, radar_path)
    plot_heatmap(sel_df, args.primary, off_targets, heatmap_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
