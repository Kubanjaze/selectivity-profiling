# Phase 14 — Selectivity Profiling

**Version:** 1.1 (as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib

---

## 1. Project Overview

### Goal

Given activity data for the same compounds measured across multiple targets,
compute selectivity indices, rank compounds by selectivity, and visualize
multi-target profiles on a radar chart.

```bash
python main.py --input data/multi_target_activity.csv --primary KRAS_G12C
```

Outputs:
- `output/selectivity_results.csv` — per-compound selectivity scores per target pair
- `output/selectivity_radar.png` — radar chart: one polygon per compound, axes = targets
- `output/selectivity_heatmap.png` — heatmap: compounds × targets, colored by pIC50

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Selectivity index | `SI = pIC50_primary - pIC50_off_target` (higher = more selective) |
| Multi-target activity matrix | Rows = compounds, cols = targets, values = pIC50 |
| Selectivity radar | Polar plot — each axis is one target, normalized to max activity |
| Window of selectivity | Compounds with SI > threshold across ALL off-targets |
| Heatmap with diverging colormap | Center at primary target pIC50; red = less active, green = more |

### Domain Context

Selectivity is critical in drug discovery — a compound must be potent against
its primary target but inactive (or less active) against related proteins to
avoid off-target toxicity or side effects.

For KRAS G12C inhibitors, key selectivity concerns are:
- **KRAS wild-type (WT):** don't want to kill cells with normal KRAS
- **HRAS / NRAS:** related GTPases; cross-reactivity is a liability
- **Off-target kinases:** non-specific kinase inhibition causes toxicity

This phase introduces a **synthetic multi-target dataset** since real multi-target
data for these exact compounds requires licensed databases. The seed CSV will
contain realistic but illustrative pIC50 values across 4 targets.

---

## 2. Architecture

```
selectivity-profiling/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── multi_target_activity.csv
└── output/
    ├── selectivity_results.csv
    ├── selectivity_radar.png
    └── selectivity_heatmap.png
```

---

## 3. Input Format

New seed CSV — `data/multi_target_activity.csv`:

```csv
compound_name,KRAS_G12C,KRAS_WT,HRAS,off_target_kinase
sotorasib,9.74,6.50,5.80,5.20
adagrasib,9.20,6.20,5.50,5.10
divarasib,11.54,7.10,6.20,5.40
olomorasib,9.21,5.90,5.20,4.80
```

- Rows = compounds, cols = target names (all numeric pIC50)
- `--primary` flag specifies which column is the primary target
- All other columns are off-targets

---

## 4. Selectivity Definitions

### Selectivity Index (per target pair)
```
SI(compound, off_target) = pIC50_primary - pIC50_off_target
```
Higher SI = more selective against that off-target.

### Mean Selectivity Score
```
mean_SI = mean(SI across all off-targets)
```

### Window of Selectivity (WoS)
```
WoS = min(SI across all off-targets)
```
The minimum SI — "worst-case selectivity." A compound is selective if WoS > threshold (default: 2.0 log units).

---

## 5. Module Specification

### `load_activity(path, primary)` → tuple[pd.DataFrame, list[str]]
- Read CSV with `compound_name` + target columns
- Validate `primary` column exists
- Coerce all target columns to numeric
- Return `(df, off_target_cols)`

### `compute_selectivity(df, primary, off_targets)` → pd.DataFrame
- For each compound × off-target: compute SI
- Add `mean_SI` and `wos` (min SI) columns
- Sort by `wos` descending (most selective first)

### `plot_radar(df, targets, output_path)`
- Polar radar: axes = all target columns (primary + off-targets)
- Values = pIC50 normalized to [0, 1] per axis (max across compounds)
- One polygon per compound
- Same pattern as Phase 10 radar (matplotlib polar axes, `theta_offset=π/2`, `theta_direction=-1`)
- Save at 150 dpi

### `plot_heatmap(df, primary, off_targets, output_path)`
- Seaborn heatmap: rows = compounds, cols = targets
- `cmap="RdYlGn"`, annotate with pIC50 values
- Column order: primary first, then off-targets sorted by mean SI (most selective off-target last)
- Save at 150 dpi

### `main()`
- `--input` (required)
- `--primary` (required): primary target column name
- `--wos-threshold` (default: 2.0): minimum WoS to flag as selective
- `--output-dir` (default: output)
- Print: per-compound selectivity summary to stdout

---

## 6. Verification Checklist

```bash
python main.py --input data/multi_target_activity.csv --primary KRAS_G12C

# Expected:
# - divarasib: highest mean_SI and WoS (most selective due to high primary potency)
# - selectivity_results.csv: compound_name + SI per off-target + mean_SI + wos
# - selectivity_radar.png: 4 polygons saved
# - selectivity_heatmap.png: heatmap saved
# - All 4 compounds have WoS > 2.0 (by design of seed data)
```

---

## 7. Risks / Assumptions / Next Step

**Risks:**
- Seed data is synthetic — clearly document in README that real selectivity profiling requires experimental multi-target data
- Radar chart normalization: normalizing per-axis may make a weakly active compound look artificially potent if it's the only one measured on that target

**Assumptions:**
- All pIC50 values are on the same scale and from comparable assays (stated assumption for seed data)
- Higher pIC50 = more active (standard convention)
- Missing pIC50 values (NaN) excluded from SI computation; print warning per compound

**Next step:** Phase 15 — Matched Molecular Series (MMS) Analysis. Extend Phase 08 MMP concepts to series of 3+ compounds sharing a common transformation pattern.

---

## 8. Actual Results (as-built)

### Run command
```bash
PYTHONUTF8=1 python main.py --input data/multi_target_activity.csv --primary KRAS_G12C
```

### Results table

| Compound | WoS | mean_SI | Selective (>2.0)? |
|---|---|---|---|
| divarasib | 4.440 | 5.307 | Yes |
| olomorasib | 3.310 | 3.910 | Yes |
| sotorasib | 3.240 | 3.907 | Yes |
| adagrasib | 3.000 | 3.600 | Yes |

### Key insights
- All 4 compounds are selective (WoS > 2.0) by design of the seed data
- divarasib's high primary potency (pIC50 = 11.54) drives its dominant WoS advantage (+1.13 over next best)
- `off_target_kinase` always contributes the highest SI across all compounds, confirming it as the most-avoided target in the dataset
- olomorasib edged above sotorasib in WoS (3.31 vs 3.24) due to lower off-target activity despite similar primary potency (9.21 vs 9.74)

### Deviations from plan
- `vmin`/`vmax` not set explicitly on heatmap — seaborn autoscale used instead of "center at primary target pIC50." Explicit centering would flatten the off-target gradient due to the dominant KRAS_G12C range.
- `RDLogger.DisableLog` omitted — no RDKit dependency in this phase.
- olomorasib mean_SI = 3.910, not 3.577 as estimated in architect plan (architect used stale pre-computation; actual min SI for olomorasib = KRAS_WT SI = 3.31, mean from three targets = (3.31 + 4.01 + 4.41)/3 = 3.910).
