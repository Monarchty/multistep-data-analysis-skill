---
name: multistep-data-analysis
description: >-
  Deterministic, provenance-tracking workflow for multistep scientific data
  analysis. Covers data import and field alignment, cleaning (missing values,
  duplicates, outliers) with an explicit change ledger, statistical analysis
  with assumption checks (normality, homoscedasticity, method selection),
  visualization with chart-type selection, and report/result.json generation
  where every reported number traces back to a computation and a data slice.
  Use whenever a case provides tabular data (CSV/TSV/Excel/JSON) or SQLite
  databases and asks for cleaning, descriptive statistics, group comparison,
  correlation, regression, plotting, or a reproducible report. Produces
  /app/output/result.json carrying case_id and all output_contract fields, plus
  report.md, cleaned tables, figures, and a provenance log.
---

# Multistep Data Analysis Skill

You are executing a multistep scientific data-analysis task. Your job is to take
raw input — tables and/or a SQLite database plus a task description — and turn it
into a **verifiable** result: correct numbers, the rules that produced them, and
the evidence to recompute them. Never hand back only a conclusion or a picture.

The pipeline has five stages; each stage consumes the previous stage's output:

```
1. import & field alignment
2. cleaning (missing / duplicate / outlier)  -> change ledger
3. statistical analysis (assumption-checked) -> methods + numbers
4. visualization (chart chosen for the data)  -> figures
5. report + result.json (numbers back-filled from one source)
```

A bundled script `scripts/analyze.py` implements the pipeline deterministically.
Run it first. Then read its output, verify it against the task, and complete any
case-specific requirements the script did not cover. Your added value is the
**interpretation, verification, and contract compliance** on top of the script.

---

## 1. Read the case first (never skip)

1. Read `/input/case.json` and `/input/task.md` completely.
2. Extract, in your own words, exactly what is asked:
   - which data files or tables to use (paths, table names, sheet names);
   - the target/response variable and the group/factor variable, if any;
   - every requested deliverable (tables, statistics, figures, report);
   - the **output_contract**: the exact field names the case requires in
     `result.json`. Look for keys such as `output_contract`, `output`,
     `result_schema`, `expected_output`, `fields`, or a `contract` object.
     Record the field names verbatim.
3. Locate the actual data on disk. Trust only files you can read. If a path in
   `case.json` does not exist, search `/input/` for CSV/TSV/Excel/JSON tables and
   `.db/.sqlite/.sqlite3` databases; record which file you actually used.
4. If the case gives a field dictionary or a data dictionary, read it; compare
   its field names and semantics with the actual column names. `references/
   case-fields.md` contains field dictionaries for three common datasets (UCI
   Concrete, Iris, Wine) — use them as a mapping aid, **never as a substitute
   for the actual columns**. Actual column names in the file always win.

## 2. Run the deterministic pipeline

Locate the script **relative to this SKILL.md file** (the skill is installed at
the skill root; on this platform typically `/skills/weekly-skill/`). Run it with
an absolute path from any working directory:

```bash
python3 /skills/weekly-skill/scripts/analyze.py \
  --case /input/case.json \
  --task /input/task.md \
  --input /input \
  --work /app/work \
  --output /app/output
```

If `python3` is not found, try `python`. Optional overrides when the case is
explicit about them:

```bash
python3 /skills/weekly-skill/scripts/analyze.py --case /input/case.json --input /input \
  --work /app/work --output /app/output \
  --group CLASS_COLUMN --target TARGET_COLUMN
```

The script:

- discovers tables and SQLite databases under `/input/`;
- loads each with encoding/separator detection and records a SHA-256 of the raw file;
- reads a data dictionary / rules spec if the case provides one (inline or as
  `rules.json`/`dictionary.json`), and honors `primary_keys` (key-based
  duplicate removal), `bounds` (physical-limit violation flagging),
  `missing_codes` and `iqr_k`;
- emits a **field dictionary** (per column: inferred role, dtype, missing and
  unique counts, and a clearly-labelled unit hint);
- cleans with an explicit, recorded ledger (imputation rule, dropped duplicate
  count, key-duplicate count, outlier bounds, bounds violations — never silent);
- runs descriptive statistics (with 95% CI, skewness, kurtosis),
  assumption-checked group comparisons with post-hoc tests, a correlation
  matrix, and (when a numeric target exists) a full OLS regression with standard
  errors, t statistics and p-values;
- auto-extracts the case's `output_contract` field names and fills every name it
  can match to a computed artifact (paths, statistics, rules), leaving the rest
  as explicit `null` placeholders for you;
- writes figures, `cleaned_*.csv`, and `report.md` into `/app/output`, and
  `result.json` to `/app/output/result.json`.

The script **degrades gracefully when scipy or matplotlib is missing**: figures
are skipped and p-values fall back to labelled normal approximations or
seed-0 permutation tests, with a note in `uncertainty`. Only missing
`numpy`/`pandas` is a hard failure.

The script **flags but does not drop outliers** by default (IQR 1.5×, plus
physical-bound violations when a dictionary gives `bounds`), **drops exact
duplicate rows (keeping the first) and records the count**, **drops rows with a
duplicate primary key (keeping the first) when a dictionary names `primary_keys`
and records the count**, and **imputes missing values (median for numeric, mode
for categorical) while recording each imputation**. If the case dictates a
different cleaning policy, honor the case and record the divergence in
`result.json`'s `change_log`.

## 3. Verify the output against the task (do not trust blindly)

For each deliverable the case asks for:

- Confirm the requested columns/tables were actually analyzed. If the case asks
  for a column the script did not treat as you expect, re-run with `--group` /
  `--target`, or compute it yourself and record the method.
- Spot-check one or two numbers by recomputing them from the cleaned data (for
  example, a group mean or a correlation). If a number does not match, find out
  why before finishing.
- If the case asks for a specific analysis the script does not perform (a named
  statistical test, a specific SQL query, a transformation, a unit conversion),
  do it explicitly with Python or SQLite, and append the result with its method
  and source to `result.json`. Do not leave the requested item unanswered.

SQLite-specific guidance: if a case asks a query such as a join, a filter, or an
aggregation, run it with `sqlite3` and record the exact SQL, the row count, and
the result. A connection failure must be reported, not papered over.

## 4. Compose `result.json` with the output_contract

The script already reads `case.json`, extracts the `output_contract` field names
(under keys such as `output_contract`, `output`, `result_schema`,
`expected_output`, `fields`, or `contract`, including a JSON-schema
`properties`/`required` form), and writes them into `result.json` under
`output_contract.values` **and** as top-level keys. It auto-fills every name it
can match to a computed artifact (cleaned-table path, report path, rules,
descriptive statistics, group tests, correlation, regression, missing/duplicate
summaries, figure paths) and leaves `null` for the rest. Your job is to verify
the auto-filled values against the analysis and replace each remaining `null`
with a value computed from the analysis.

`result.json` MUST contain, at minimum:

- `case_id` — from `case.json` (`case_id`, `id`, or `caseId`);
- **every field named by the case's `output_contract`**, with a value computed
  from the analysis (never invented);
- `status` (`success` | `partial` | `failed`) and `status_note`;
- `input` (file paths, SHA-256, row/column counts, dtypes);
- `sources` (every read input file as `{path, sha256, role}`);
- `cleaning` (per-table ledger: rows in/out, missing, duplicates, outlier bounds,
  bounds violations, rules);
- `analysis` (descriptive statistics, group tests with assumptions and method,
  correlations, regression);
- `visualizations` (figure paths + captions);
- `provenance` (script, library versions, step log, start/end timestamps);
- `anomalies`, `uncertainty` (list of strings), `change_log`,
  `change_records` (platform-style `{field, action, count, rule, reason}`).

Start from the script's `result.json`, which already carries the contract field
names (both under `output_contract.values` and as top-level keys) with values
auto-filled where matched and `null` elsewhere. Verify the filled values and fill
each remaining placeholder with the computed value. If you cannot compute a
required field honestly, do **not** fill it with a guess: set `status:
"partial"`, leave the value as `null`, and add an entry to `uncertainty`
explaining exactly what is missing and why.

## 5. Honesty, uncertainty, and change records

- A result must state its source: raw file hash, the rule applied, the test used,
  the p-value, the figure path. No number appears without a computation behind it.
- Missing values, outliers, failed queries, unexplained results, and anything
  you had to decide by hand go into `anomalies` / `uncertainty` / `change_log`.
- If software is missing or a stage fails, write a partial `result.json`
  describing the limit, and keep working to improve it incrementally. Never
  fabricate software state, dataset content, or benchmark scores.
- If `analyze.py` itself cannot run (import error, interpreter missing), do not
  give up: compute the requested statistics directly with whatever Python is
  available (pandas/numpy one-liners), write `/app/output/result.json` by hand
  with `case_id`, every `output_contract` field, `status: "partial"`, and the
  method you used — an honest partial result beats no result.

## 6. Finish checklist (run before writing the final result.json)

- [ ] `case_id` is set correctly.
- [ ] Every `output_contract` field is present and computed.
- [ ] Every reported number can be recomputed from `/app/work` artifacts.
- [ ] `report.md` numbers, `result.json` numbers, and figures come from the same
      cleaned data (no hand-typed drift).
- [ ] All anomalies/limits are recorded, not silently dropped.

## References

- `scripts/analyze.py` — the executable pipeline.
- `references/case-fields.md` — field dictionaries for UCI Concrete, Iris, Wine.
- `references/methods.md` — statistical method-selection and assumption rules.
- `references/failures.md` — failure-mode reference (empty table, missing
  column, type mismatch, division by zero, encoding, DB errors).
- `examples/example.md` — a minimal, clearly-marked example invocation.
- `evaluation/` — reproducible self-benchmark (baseline agent vs this pipeline,
  measured checks, results, and the datasets used).
