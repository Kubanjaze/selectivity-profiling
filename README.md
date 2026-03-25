# selectivity-profiling

**Phase 14 — Selectivity Profiling**
Track 1 — Cheminformatics Core

Given activity data for the same compounds measured across multiple targets,
computes selectivity indices, ranks compounds by worst-case selectivity, and
visualizes multi-target profiles on a radar chart and heatmap.

> **Data is synthetic.** The `multi_target_activity.csv` file contains realistic
> but illustrative pIC50 values. Real selectivity profiling requires experimental
> multi-target data from licensed databases (e.g., ChEMBL, Eurofins panel).

## Selectivity definitions

| Metric | Formula | Interpretation |
|---|---|---|
| SI(compound, off_target) | `pIC50_primary - pIC50_off_target` | Higher = more selective |
| mean_SI | mean(SI across all off-targets) | Average selectivity across all off-targets |
| WoS (Window of Selectivity) | min(SI across all off-targets) | Worst-case selectivity gap |

A compound is **selective** if `WoS > threshold` (default 2.0 log units).

## Quickstart

```bash
python -m venv .venv
.venv\Scripts\pip install -r requirements.txt

PYTHONUTF8=1 .venv\Scripts\python main.py \
  --input data/multi_target_activity.csv \
  --primary KRAS_G12C
```

On Windows PowerShell:

```powershell
$env:PYTHONUTF8=1
.venv\Scripts\python main.py --input data/multi_target_activity.csv --primary KRAS_G12C
```

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | Path to multi-target activity CSV |
| `--primary` | required | Primary target column name |
| `--wos-threshold` | 2.0 | Min WoS (log units) to flag as selective |
| `--output-dir` | output | Output directory |

## Input format

```csv
compound_name,KRAS_G12C,KRAS_WT,HRAS,off_target_kinase
sotorasib,9.74,6.50,5.80,5.20
...
```

One column named `compound_name` (required), remaining columns are target names with numeric pIC50 values. `--primary` selects which column is the primary target; all others are off-targets.

## Outputs

| File | Description |
|---|---|
| `output/selectivity_results.csv` | Per-compound SI per off-target, mean_SI, WoS — sorted by WoS descending |
| `output/selectivity_radar.png` | Polar radar: one polygon per compound, axes = all targets (per-axis normalized) |
| `output/selectivity_heatmap.png` | Heatmap: compounds × targets, RdYlGn colormap, annotated pIC50 values |

## Notes

- **Radar normalization:** Each radar axis is normalized to the per-target maximum
  across all compounds. A weakly active compound can appear artificially potent on
  axes where all compounds are weak. This is documented in the printed output.
- **NaN handling:** Missing pIC50 values are excluded per-compound per-target with a
  warning. `mean_SI` and `WoS` use `skipna=True` — partial data is still scored.
- **Heatmap column order:** Primary target first, then off-targets sorted by ascending
  mean SI (weakest selectivity gap leftmost, strongest gap rightmost).
- **Radar readability:** The polygon-fill approach works well for ≤8 compounds.
  For larger datasets, consider filtering to the top-N compounds by WoS first.
- RDKit is **not** a dependency — this phase operates on the pIC50 matrix directly.
