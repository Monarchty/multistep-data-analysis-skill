# Self-benchmark: baseline agent vs submitted skill

Self-test on three public datasets; the official fixed cases and
baselines belong to the platform. Reproduce with `python evaluation/run_benchmark.py`.

| dataset | condition | exit | seconds | verifiable-quality checks |
|---|---|---|---|---|
| concrete | baseline | 0 | 1.53 | 2/9 (N/A: ['assumption_checked_stats', 'method_justified', 'post_hoc_present', 'regression_inference']) |
| concrete | skill | 0 | 3.31 | 10/10 (N/A: ['assumption_checked_stats', 'method_justified', 'post_hoc_present']) |
| iris | baseline | 0 | 1.53 | 2/9 (N/A: ['assumption_checked_stats', 'method_justified', 'post_hoc_present', 'regression_inference']) |
| iris | skill | 0 | 3.76 | 13/13 |
| wine | baseline | 0 | 1.53 | 2/9 (N/A: ['assumption_checked_stats', 'method_justified', 'post_hoc_present', 'regression_inference']) |
| wine | skill | 0 | 4.02 | 13/13 |

Skill rerun idempotency (identical output modulo runtime timestamps): concrete=yes, iris=yes, wine=yes

Checks measured: cleaned_table_written, change_ledger_recorded, outlier_bounds_recorded, assumption_checked_stats, method_justified, post_hoc_present, regression_inference, figures_present, report_written, uncertainty_surfaced, provenance_log, input_hashes, strict_json.

The baseline fails the same checks for every dataset: it produces a bare
describe() table and one box plot, with no cleaning ledger, no outlier
bounds, no assumption checks or test selection, no post-hoc tests, no
regression inference, no uncertainty/provenance section, and no input
hashes. The skill pipeline passes every applicable check.
