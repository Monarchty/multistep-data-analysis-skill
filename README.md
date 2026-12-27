# Multistep Data Analysis Skill

A self-contained, provenance-tracking Skill for **multistep scientific data
analysis**: it takes raw tables and/or a SQLite database plus a task description,
and produces a verifiable result — correct numbers, the rules that produced
them, and the evidence to recompute them.

Built for the "科研多步骤数据分析 Skill" challenge on the Agentic Science
Playground (challenge `agent-6aefb2fd`).

## What problem it solves

A report can have the right figure style and the wrong numbers: a column name
mismatched during import, rows silently dropped during cleaning, a wrong test
chosen for the data, or numbers hand-typed into the report. Any one step's
error propagates to the end. This Skill makes the whole chain — import, clean,
analyze, visualize, report — run in one environment with every step recorded,
so the final numbers trace back to the computation and the data rows.

## What's inside

| path | purpose |
|---|---|
| `SKILL.md` | the Skill entry point (YAML frontmatter + operating procedure) |
| `scripts/analyze.py` | the deterministic pipeline (single file, no external services) |
| `references/case-fields.md` | field dictionaries for UCI Concrete, Iris, Wine (mapping aids) |
| `references/methods.md` | statistical method-selection and assumption rules |
| `references/failures.md` | failure-mode reference |
| `examples/example.md` | minimal call example (marked as an example) |
| `evaluation/` | reproducible self-benchmark: baseline agent vs this pipeline, measured quality checks, datasets included |
| `SUBMISSION.md` | challenge submission description |

## How to run

```bash
python scripts/analyze.py \
  --case /input/case.json --task /input/task.md \
  --input /input --work /app/work --output /app/output \
  [--group GROUP_COLUMN] [--target TARGET_COLUMN]
```

Dependencies: Python 3.9+, `numpy`, `pandas`, `scipy`, `matplotlib`
(see `scripts/requirements.txt`). No network or external services are required.

## What the pipeline does

1. **Import & field alignment** — discovers CSV/TSV/Excel/JSON tables and SQLite
   databases, loads with encoding/separator detection, records a SHA-256 of each
   raw file, and emits a field dictionary (inferred role, dtype, unit hints).
2. **Cleaning** — records an explicit change ledger: missing-value imputation
   (median/mode, per column), exact-duplicate removal (count kept), and
   outlier flagging (1.5×IQR bounds; outliers are flagged, never silently dropped).
3. **Statistics** — descriptive statistics with 95% CI / skewness / kurtosis;
   group comparison with assumption checks (Shapiro-Wilk normality, Levene
   homoscedasticity) that drive the test choice (Welch t / Mann-Whitney U /
   one-way ANOVA / Kruskal-Wallis), plus post-hoc tests (Tukey HSD, or pairwise
   Mann-Whitney U with Bonferroni); Pearson/Spearman correlation; and OLS
   regression with standard errors, t statistics, and p-values.
4. **Visualization** — histogram, grouped box plot, correlation heatmap.
5. **Report & result.json** — `report.md` and `result.json` generated from the
   same numbers, with `case_id`, `status`, `input`, `cleaning`, `analysis`,
   `visualizations`, `provenance`, `anomalies`, `uncertainty`, and
   `change_log`. `output_contract` field names are auto-extracted from
   `case.json` and emitted as placeholders for the agent to fill.

## Behavior on failure

Empty tables, missing columns, type mismatches, division by zero, encoding
errors, database connection failures, and permission errors are detected and
recorded; the script writes a `partial`/`failed` `result.json` instead of
crashing or inventing data. See `references/failures.md`.
