# Failure-mode reference

When something goes wrong, identify it, record it, and produce a partial result.
Never let the pipeline crash silently and never invent data to fill a gap.

| condition | detection | required response |
|---|---|---|
| empty table (0 rows) | row count == 0 after load | record `anomaly` "empty table"; skip analysis, status `partial` |
| file not found | load raises FileNotFoundError | search `/input/`; if still missing, record `file_not_found` with the attempted path |
| missing column | task/contract names a column absent from the data | record `missing_column: <name>`; do not guess its values |
| type mismatch | object column that is mostly numeric, or parse failures | coerce with `errors="coerce"` and record unparseable count; or report if < 95% parse |
| division by zero / constant column | std == 0, or IQR == 0 | record "constant (zero variance)"; skip the test/outlier bound rather than divide |
| encoding error | CSV read fails | retry with utf-8-sig -> utf-8 -> gb18030 -> latin-1; record which worked |
| database connection failure | sqlite connect raises | record `db_error: <message>`; status `partial` |
| permission denied | open/read raises PermissionError | record the path and continue with the other inputs |
| unsupported file format | extension not CSV/TSV/Excel/JSON/SQLite | record `unsupported_format` and skip |
| insufficient sample | n < 3 for a test, or n < p+1 for regression | record the reason; skip that test with an explanatory note |
| missing software | numpy/pandas/scipy/matplotlib import fails | write `result.json` with status `failed` and the exact missing package |

General rule: a partial result must identify its limits. The `status` field is
`success` only when the requested analysis ran to completion; `partial` when
some part is missing or limited; `failed` when nothing usable was produced.
