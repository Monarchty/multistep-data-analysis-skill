# Minimal call example

> This is an **example** (示意输出), not a formal-case result. Inputs and numbers
> are illustrative.

## Input

`/input/case.json`:

```json
{
  "case_id": "example-iris-01",
  "data": "iris.csv",
  "analysis_hints": {"group_column": "species"},
  "output_contract": ["species_summary", "best_separating_feature"]
}
```

`/input/iris.csv` contains columns `species, sepal_length, sepal_width,
petal_length, petal_width`.

## Invocation

```bash
python scripts/analyze.py \
  --case /input/case.json --task /input/task.md --input /input \
  --work /app/work --output /app/output --group species
```

## Output (abridged, marked as example)

`/app/output/result.json` (excerpt):

```json
{
  "case_id": "example-iris-01",
  "status": "success",
  "analysis": {
    "per_table": [{
      "table": "iris.csv",
      "group_column": "species",
      "group_tests": [{
        "column": "petal_length",
        "method": "kruskal_wallis",
        "statistic": 129.53,
        "p": 7.4e-29,
        "significant(alpha=0.05)": true
      }]
    }]
  },
  "species_summary": "setosa/versicolor/virginica",
  "best_separating_feature": "petal_length"
}
```

`/app/output/report.md` is generated from the same `result.json` numbers, and
`/app/work/cleaned_iris.csv` plus the provenance log allow every number to be
recomputed.
