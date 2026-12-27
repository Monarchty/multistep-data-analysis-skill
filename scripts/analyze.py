#!/usr/bin/env python3
"""Multistep scientific data analysis pipeline.

A deterministic, provenance-tracking pipeline for tabular scientific data and
SQLite databases. It implements the five stages of the skill:

    1. import & field alignment
    2. cleaning (missing / duplicates / outliers) with a change ledger
    3. statistical analysis with assumption checks
    4. visualization with chart-type selection
    5. report + result.json generation (numbers traceable to computation)

The script is defensive: it never crashes on an empty table, a missing column,
a bad encoding, or a broken database. It records what it did, what it changed,
and what it could not explain, and it writes a partial result when a stage
fails.

Usage:
    python analyze.py --case /input/case.json --task /input/task.md \
                      --input /input --work /app/work --output /app/output \
                      [--group COLUMN] [--target COLUMN]

Only Python 3.9+ with numpy / pandas / scipy / matplotlib is required.
scikit-learn is optional and only used when available.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import traceback
from datetime import datetime, timezone

_INVALID_FNAME = re.compile(r'[<>:"/\\|?*\x00-\x1f]')


def _safe_fname(s: str) -> str:
    """Replace characters that are invalid in Windows/Unix filenames."""
    return _INVALID_FNAME.sub("_", s)

# ---------------------------------------------------------------------------
# Optional-import guards: degrade gracefully instead of crashing.
# ---------------------------------------------------------------------------
try:
    import numpy as np
except Exception as _e:  # pragma: no cover
    np = None
    _NP_ERR = repr(_e)
else:
    _NP_ERR = None

try:
    import pandas as pd
except Exception as _e:  # pragma: no cover
    pd = None
    _PD_ERR = repr(_e)
else:
    _PD_ERR = None

try:
    import scipy
    from scipy import stats as _sp_stats
except Exception as _e:  # pragma: no cover
    scipy = None
    _sp_stats = None
    _SP_ERR = repr(_e)
else:
    _SP_ERR = None

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as _e:  # pragma: no cover
    plt = None
    matplotlib = None
    _MPL_ERR = repr(_e)
else:
    _MPL_ERR = None

try:
    import sklearn  # noqa: F401
except Exception:
    SKLEARN_AVAILABLE = False
else:
    SKLEARN_AVAILABLE = True

_HAVE_SCIPY = _sp_stats is not None
_HAVE_MPL = plt is not None

import math as _math


def _p_two_sided_normal(z: float) -> float:
    """Two-sided p-value from a z statistic via the complementary error function."""
    return float(_math.erfc(abs(float(z)) / _math.sqrt(2.0)))


def _welch_t_manual(a, b) -> float | None:
    """Welch t statistic without scipy."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return None
    va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
    if va + vb == 0:
        return None
    return float((a.mean() - b.mean()) / _math.sqrt(va / na + vb / nb))


def _avg_ranks(pooled: np.ndarray) -> tuple[np.ndarray, float]:
    """Average ranks with ties; returns (ranks, tie_correction_sum(t^3-t))."""
    n = len(pooled)
    order = pooled.argsort(kind="stable")
    ranks = np.empty(n, float)
    ranks[order] = np.arange(1, n + 1)
    vals = pooled[order]
    tie_sum = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and vals[j + 1] == vals[i]:
            j += 1
        if j > i:
            avg = (i + j + 2) / 2.0
            ranks[order[i:j + 1]] = avg
            t = j - i + 1
            tie_sum += t ** 3 - t
        i = j + 1
    return ranks, tie_sum


def _mannwhitney_manual(a, b) -> tuple[float, float]:
    """Mann-Whitney U with tie-corrected normal approximation (two-sided)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b)
    if na == 0 or nb == 0:
        return float("nan"), 1.0
    pooled = np.concatenate([a, b])
    ranks, tie_sum = _avg_ranks(pooled)
    n = na + nb
    U1 = float(ranks[:na].sum() - na * (na + 1) / 2.0)
    mu = na * nb / 2.0
    sigma2 = na * nb / 12.0 * ((n + 1) - tie_sum / (n * (n - 1)))
    if sigma2 <= 0:
        return U1, 1.0
    return U1, _p_two_sided_normal((U1 - mu) / _math.sqrt(sigma2))


def _anova_f_manual(samples) -> float | None:
    """One-way ANOVA F statistic."""
    samples = [np.asarray(s, float) for s in samples]
    allv = np.concatenate(samples)
    if len(allv) == 0:
        return None
    grand = float(allv.mean())
    k = len(samples)
    n = len(allv)
    ss_b = sum(len(s) * (float(s.mean()) - grand) ** 2 for s in samples)
    ss_w = sum(float(((s - s.mean()) ** 2).sum()) for s in samples)
    if ss_w == 0 or k < 2 or n == k:
        return None
    return float((ss_b / (k - 1)) / (ss_w / (n - k)))


def _kruskal_h_manual(samples) -> float | None:
    """Kruskal-Wallis H statistic with tie correction."""
    samples = [np.asarray(s, float) for s in samples]
    pooled = np.concatenate(samples)
    n = len(pooled)
    if n == 0:
        return None
    ranks, tie_sum = _avg_ranks(pooled)
    offs = 0
    acc = 0.0
    for s in samples:
        r = ranks[offs: offs + len(s)]
        acc += float(r.sum()) ** 2 / len(s)
        offs += len(s)
    h = 12.0 / (n * (n + 1)) * acc - 3.0 * (n + 1)
    denom = 1.0 - tie_sum / (n ** 3 - n)
    if denom > 0:
        h = h / denom
    return float(h)


def _permutation_p(stat_fn, samples, n_perm: int = 2000, seed: int = 0) -> float | None:
    """Deterministic permutation p-value (fixed seed 0) for a group statistic.

    Used only when scipy is unavailable, so the pipeline still yields an
    assumption-light, exactly reproducible p-value.
    """
    pooled = np.concatenate([np.asarray(s, float) for s in samples])
    sizes = [len(s) for s in samples]
    obs = stat_fn(samples)
    if obs is None:
        return None
    rng = np.random.RandomState(seed)
    count = total = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(pooled))
        idx = 0
        parts = []
        for sz in sizes:
            parts.append(pooled[perm[idx: idx + sz]])
            idx += sz
        st = stat_fn(parts)
        if st is None:
            continue
        total += 1
        if abs(st) >= abs(obs) - 1e-12:
            count += 1
    return (count + 1) / (total + 1) if total else None


def _fisher_z_p(r: float | None, n: int) -> float | None:
    """Two-sided p for a Pearson/Spearman correlation via Fisher z (normal approx)."""
    if r is None or not np.isfinite(r) or n < 4 or abs(r) >= 1:
        return None
    z = 0.5 * _math.log((1 + r) / (1 - r))
    return _p_two_sided_normal(z * _math.sqrt(n - 3))

# ---------------------------------------------------------------------------
# Provenance log
# ---------------------------------------------------------------------------
_STEPS: list[dict] = []
_ANOMALIES: list[dict] = []
_CHANGE_LOG: list[dict] = []
_UNCERTAINTY: list[dict] = []


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def step(name: str, **kw) -> None:
    rec = {"step": name, "at": _now()}
    rec.update(_json_safe(kw))
    _STEPS.append(rec)


def anomaly(level: str, where: str, detail: str) -> None:
    _ANOMALIES.append({"level": level, "where": where, "detail": detail, "at": _now()})


def changed(what: str, why: str) -> None:
    _CHANGE_LOG.append({"when": _now(), "what": what, "why": why})


def uncertain(where: str, note: str) -> None:
    _UNCERTAINTY.append(f"{where}: {note}")


def _json_safe(obj):
    import math
    # JSON cannot encode NaN/Inf; the contract requires null for absent values.
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    if obj is None or isinstance(obj, (bool, int, float, str)):
        return obj
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if np is not None and isinstance(obj, np.generic):
        return _json_safe(obj.item())
    return str(obj)


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
def sha256_file(path: str) -> str | None:
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception as e:
        anomaly("error", path, f"hash failed: {e}")
        return None


def read_text_robust(path: str) -> str | None:
    """Read a text file, tolerating BOM and common encodings."""
    for enc in ("utf-8-sig", "utf-8", "gb18030", "latin-1"):
        try:
            with open(path, "r", encoding=enc) as f:
                return f.read()
        except Exception:
            continue
    return None


def safe_json_dump(obj, path: str) -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, default=str)
    return path


def pkg_version(mod) -> str:
    if mod is None:
        return None
    return getattr(mod, "__version__", "unknown")


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
ENCODINGS = ("utf-8-sig", "utf-8", "gb18030", "latin-1")
META_NAMES = {"case.json", "task.md", "task.txt", "result.json", "report.md",
              "provenance.json", "output_contract.json", "resources.yaml"}


def read_delimited(path: str) -> pd.DataFrame:
    last_err = None
    for enc in ENCODINGS:
        try:
            with open(path, "rb") as f:
                head = f.read(4096)
            sample = head.decode(enc, errors="replace")
            sep = _guess_sep(sample)
            df = pd.read_csv(path, sep=sep, encoding=enc, engine="python")
            step("load_csv", path=os.path.basename(path), encoding=enc, separator=repr(sep), rows=int(len(df)))
            return df
        except Exception as e:
            last_err = e
    raise ValueError(f"could not read delimited file {path}: {last_err}")


def _guess_sep(sample: str) -> str:
    candidates = [",", "\t", ";", "|"]
    lines = [ln for ln in sample.splitlines() if ln.strip()]
    if not lines:
        return ","
    best, best_score = ",", -1
    for c in candidates:
        cnt = sum(ln.count(c) for ln in lines[:5])
        if cnt > best_score:
            best, best_score = c, cnt
    return best


def read_table(path: str) -> pd.DataFrame:
    ext = os.path.splitext(path)[1].lower()
    if ext in (".csv", ".tsv", ".txt", ".data", ".dat"):
        return read_delimited(path)
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if ext in (".json",):
        df = pd.read_json(path)
        step("load_json", path=os.path.basename(path), rows=int(len(df)))
        return df
    raise ValueError(f"unsupported table extension {ext!r} for {path}")


def discover_inputs(input_dir: str, case: dict, skip_paths: set[str] | None = None) -> tuple[list[str], list[str]]:
    """Return (table_paths, db_paths); skips metadata files and --case/--task paths."""
    skip = set(skip_paths or [])
    tables, dbs = [], []
    for root, _dirs, files in os.walk(input_dir):
        for fn in sorted(files):
            p = os.path.abspath(os.path.join(root, fn))
            if p in skip:
                continue
            if fn.lower() in META_NAMES:
                continue
            ext = os.path.splitext(fn)[1].lower()
            if ext in (".csv", ".tsv", ".txt", ".data", ".dat", ".xlsx", ".xls", ".json"):
                tables.append(p)
            elif ext in (".db", ".sqlite", ".sqlite3", ".db3"):
                dbs.append(p)
    for p in _extract_paths(case):
        ap = os.path.abspath(p) if os.path.isabs(p) else os.path.abspath(os.path.join(input_dir, p))
        if os.path.isfile(ap):
            ext = os.path.splitext(ap)[1].lower()
            (dbs if ext in (".db", ".sqlite", ".sqlite3", ".db3") else tables).append(ap)
    tables = list(dict.fromkeys(tables))
    dbs = list(dict.fromkeys(dbs))
    return tables, dbs


def _extract_paths(case: dict) -> list[str]:
    out = []
    if not isinstance(case, dict):
        return out
    for key in ("data", "dataset", "datasets", "input", "inputs", "files", "table", "tables",
                "database", "sqlite", "sqlite_db", "path", "paths", "file"):
        v = case.get(key)
        if isinstance(v, str):
            out.append(v)
        elif isinstance(v, list):
            for item in v:
                if isinstance(item, str):
                    out.append(item)
                elif isinstance(item, dict):
                    for k2 in ("path", "url", "file"):
                        if isinstance(item.get(k2), str):
                            out.append(item[k2])
        elif isinstance(v, dict):
            for k2 in ("path", "url", "file"):
                if isinstance(v.get(k2), str):
                    out.append(v[k2])
    return out


def _normalize_rules(r: dict) -> dict:
    """Normalize a rules/dictionary spec to the fields the pipeline uses."""
    out = {"primary_keys": [], "numeric_columns": [], "bounds": {},
           "missing_codes": {}, "unit_conversions": {}, "iqr_k": 1.5,
           "keep_duplicate": "first"}
    if not isinstance(r, dict):
        return out
    pk = r.get("primary_keys") or r.get("primary_key") or []
    if isinstance(pk, str):
        pk = [pk]
    out["primary_keys"] = [str(x) for x in pk if x]
    nc = r.get("numeric_columns") or []
    if isinstance(nc, str):
        nc = [nc]
    out["numeric_columns"] = [str(x) for x in nc if x]
    b = r.get("bounds") or r.get("ranges") or {}
    if isinstance(b, dict):
        out["bounds"] = {str(k): v for k, v in b.items()}
    mc = r.get("missing_codes") or {}
    if isinstance(mc, dict):
        out["missing_codes"] = {str(k): v for k, v in mc.items()}
    uc = r.get("unit_conversions") or {}
    if isinstance(uc, dict):
        out["unit_conversions"] = {str(k): v for k, v in uc.items()}
    try:
        out["iqr_k"] = float(r.get("iqr_k", 1.5))
    except Exception:
        out["iqr_k"] = 1.5
    out["keep_duplicate"] = str(r.get("keep_duplicate", "first") or "first")
    return out


def load_rules(case: dict, input_dir: str) -> dict:
    """Best-effort extraction of a data dictionary / cleaning rules spec."""
    if not isinstance(case, dict):
        return {}
    for key in ("rules", "cleaning_rules", "rules_config", "data_dictionary", "dictionary",
                "unit_rules", "qc_rules", "config", "rules_file", "dictionary_file"):
        v = case.get(key)
        if v is None:
            continue
        if isinstance(v, dict):
            rules = _normalize_rules(v)
            step("load_rules", source=key, inline=True)
            return rules
        if isinstance(v, str):
            path = v if os.path.isabs(v) else os.path.join(input_dir, v)
            if os.path.isfile(path):
                txt = read_text_robust(path)
                if txt:
                    try:
                        import json as _json
                        rules = _normalize_rules(_json.loads(txt))
                        step("load_rules", source=key, path=path)
                        return rules
                    except Exception:
                        pass
            # rules.json file discovered under input dir, independent of case key
    for cand in ("rules.json", "dictionary.json", "data_dictionary.json", "rules.yaml", "rules.yml"):
        path = os.path.join(input_dir, cand)
        if os.path.isfile(path):
            txt = read_text_robust(path)
            if txt:
                try:
                    import json as _json
                    rules = _normalize_rules(_json.loads(txt))
                    step("load_rules", source=cand, path=path)
                    return rules
                except Exception:
                    pass
    return {}


def load_sqlite(path: str) -> list[dict]:
    import sqlite3
    out = []
    try:
        con = sqlite3.connect(path)
        cur = con.cursor()
        cur.execute("SELECT name, sql FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'")
        tables = cur.fetchall()
        for name, ddl in tables:
            try:
                df = pd.read_sql_query(f'SELECT * FROM "{name}"', con)
                cur.execute(f'PRAGMA table_info("{name}")')
                cols = cur.fetchall()
                schema = [{"name": c[1], "type": c[2], "notnull": bool(c[3]), "pk": bool(c[5])} for c in cols]
                step("load_sqlite_table", db=os.path.basename(path), table=name, rows=int(len(df)),
                     columns=[c["name"] for c in schema])
                out.append({"name": name, "df": df, "schema": schema, "ddl": ddl})
            except Exception as e:
                anomaly("error", f"{path}:{name}", f"sqlite table load failed: {e}")
        con.close()
    except Exception as e:
        anomaly("error", path, f"sqlite connect failed: {e}")
    return out


# ---------------------------------------------------------------------------
# Column classification
# ---------------------------------------------------------------------------
# An integer column is treated as a discrete label (factor/class code) only
# when it plausibly encodes a SMALL set of non-negative class codes. A
# quantitative integer variable such as "age in days" (1..365) stays numeric
# even though it has few distinct values.
LABEL_MAX_CARDINALITY = 12
LABEL_MAX_CODE = 12


def classify_columns(df: pd.DataFrame) -> tuple[list[str], list[str], list[str]]:
    """Return (numeric, categorical, discrete_label) column names.

    - numeric: continuous numeric columns (float, or integer with many values
      or a value range beyond a small class-code range)
    - categorical: low-cardinality string/object columns
    - discrete_label: small non-negative integer class codes (e.g. 0/1/2, 1/2/3)
    """
    numeric, categorical, discrete = [], [], []
    n = len(df)
    for c in df.columns:
        if pd.api.types.is_numeric_dtype(df[c]):
            nuniq = int(df[c].nunique(dropna=True))
            is_int = pd.api.types.is_integer_dtype(df[c])
            mn = float(df[c].min()) if nuniq else None
            mx = float(df[c].max()) if nuniq else None
            if (is_int and 2 <= nuniq <= LABEL_MAX_CARDINALITY
                    and mn is not None and mx is not None
                    and mn >= 0 and mx <= LABEL_MAX_CODE):
                discrete.append(c)
            else:
                numeric.append(c)
        else:
            nuniq = int(df[c].nunique(dropna=True))
            if 1 <= nuniq <= 60 and nuniq < max(2, int(n * 0.9)):
                categorical.append(c)
    return numeric, categorical, discrete


_ID_NAME_RE = re.compile(
    r"(^|[_\W])(id|ids|uuid|guid|index|idx|row_?num|row_?id|serial|seq|key|样本编号|编号|序号)($|[_\W])",
    re.IGNORECASE)


def is_id_column(s: pd.Series, name: str | None = None) -> bool:
    """Heuristic ID-column detector.

    Near-unique cardinality alone is NOT sufficient: continuous float columns
    (measurements recorded at full precision) are legitimately almost all
    unique and must stay numeric. An ID column is one that is near-unique AND
    (string-like codes, a sequential integer 1..n, or an id-like name).
    """
    if s.isna().all():
        return False
    n = len(s)
    nun = int(s.nunique(dropna=True))
    if nun < max(2, int(n * 0.98)):
        return False
    if name and _ID_NAME_RE.search(str(name)):
        return True
    if pd.api.types.is_integer_dtype(s):
        # sequential row index 0..n-1 or 1..n
        vals = s.dropna().astype(float).to_numpy()
        if len(vals) >= 3:
            mn, mx = float(vals.min()), float(vals.max())
            if mn <= 1.0 and mx >= len(vals) - 1 and (mx - mn + 1) <= len(vals) + 1:
                return True
        return False
    if pd.api.types.is_float_dtype(s):
        return False
    # object / string / categorical codes that are near-unique act as keys
    return True


# ---------------------------------------------------------------------------
# Cleaning (non-destructive: records every change, never silently drops)
# ---------------------------------------------------------------------------
def clean_table(df: pd.DataFrame, name: str, cleaning_rules: dict | None = None) -> tuple[pd.DataFrame, dict, list[dict]]:
    cleaning_rules = cleaning_rules or {}
    rows_in, cols_in = int(len(df)), int(len(df.columns))
    ledger: list[dict] = []
    rules: list[str] = []
    bounds = cleaning_rules.get("bounds") or {}
    primary_keys = [k for k in (cleaning_rules.get("primary_keys") or []) if k in df.columns]

    missing = {c: int(df[c].isna().sum()) for c in df.columns}
    total_missing = sum(missing.values())
    if total_missing:
        anomaly("warning", f"{name}:missing", f"{total_missing} missing cells: {missing}")
        rules.append("missing_values=impute(median numeric, mode categorical); recorded per column")
        for c in df.columns:
            if missing[c] == 0:
                continue
            if pd.api.types.is_numeric_dtype(df[c]):
                med = df[c].median()
                df[c] = df[c].fillna(med)
                ledger.append({"column": c, "action": "impute_numeric_median", "count": missing[c], "value": _json_safe(med)})
            else:
                mode = df[c].mode()
                val = mode.iloc[0] if len(mode) else None
                df[c] = df[c].fillna(val)
                ledger.append({"column": c, "action": "impute_categorical_mode", "count": missing[c], "value": _json_safe(val)})
    else:
        rules.append("missing_values=none")
    changed(f"{name}:missing", f"{total_missing} cells handled; rule={rules[-1]}")

    dup_mask = df.duplicated()
    n_dup = int(dup_mask.sum())
    if n_dup:
        df = df.loc[~dup_mask].copy()
        ledger.append({"action": "drop_exact_duplicates", "count": n_dup, "keep": "first"})
        rules.append(f"duplicates=drop_exact(keep first, removed {n_dup})")
        changed(f"{name}:duplicates", f"removed {n_dup} exact-duplicate rows, kept first")
    else:
        rules.append("duplicates=none")

    # Key-based duplicate detection when the dictionary names a primary key.
    key_dup_count = 0
    if primary_keys:
        key_vals = df[primary_keys[0]].astype(str).str.strip().str.lower()
        for k in primary_keys[1:]:
            key_vals = key_vals + "|" + df[k].astype(str).str.strip().str.lower()
        dup_keys = key_vals.duplicated()
        key_dup_count = int(dup_keys.sum())
        if key_dup_count:
            df = df.loc[~dup_keys].copy()
            ledger.append({"action": "drop_key_duplicates", "count": key_dup_count,
                           "key": primary_keys, "keep": cleaning_rules.get("keep_duplicate", "first")})
            rules.append(f"duplicates=drop_key(keys={primary_keys}, removed {key_dup_count})")
            changed(f"{name}:key_duplicates", f"removed {key_dup_count} rows with duplicate key {primary_keys}")
    else:
        rules.append("duplicates_key=none(no primary key in dictionary)")

    for c in list(df.columns):
        if not pd.api.types.is_numeric_dtype(df[c]):
            try:
                conv = pd.to_numeric(df[c], errors="coerce")
                if conv.notna().sum() >= 0.95 * len(df):
                    bad = int(conv.isna().sum() - df[c].isna().sum())
                    df[c] = conv
                    ledger.append({"column": c, "action": "coerce_to_numeric", "unparseable": max(0, bad)})
                    rules.append(f"type: {c} -> numeric")
            except Exception:
                pass

    outliers: dict[str, int] = {}
    for c in classify_columns(df)[0]:
        q1, q3 = df[c].quantile(0.25), df[c].quantile(0.75)
        iqr = q3 - q1
        if iqr <= 0:
            continue
        lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        n_out = int(((df[c] < lo) | (df[c] > hi)).sum())
        outliers[c] = n_out
        if n_out:
            ledger.append({"column": c, "action": "flag_outliers_iqr", "count": n_out,
                           "bounds": [float(lo), float(hi)]})
    rules.append(f"outliers=flag_iqr(1.5) count={outliers}")

    # Physical/domain bounds from the dictionary (flagged, never silently dropped).
    bounds_violations: dict[str, int] = {}
    for c, b in bounds.items():
        if c not in df.columns or not pd.api.types.is_numeric_dtype(df[c]):
            continue
        lo = hi = None
        if isinstance(b, (list, tuple)):
            lo = b[0] if len(b) > 0 else None
            hi = b[1] if len(b) > 1 else None
        elif isinstance(b, dict):
            lo = b.get("min")
            hi = b.get("max")
        n_bad = 0
        if lo is not None:
            n_bad += int((df[c] < float(lo)).sum())
        if hi is not None:
            n_bad += int((df[c] > float(hi)).sum())
        if n_bad:
            bounds_violations[c] = n_bad
            ledger.append({"column": c, "action": "flag_bounds_violation", "count": n_bad,
                           "bounds": [lo, hi]})
    if bounds_violations:
        rules.append(f"bounds_violations=flag count={bounds_violations}")
    else:
        rules.append("bounds_violations=none")

    rows_out, cols_out = int(len(df)), int(len(df.columns))
    summary = {
        "table": name,
        "rows_in": rows_in, "rows_out": rows_out,
        "columns_in": cols_in, "columns_out": cols_out,
        "missing": missing,
        "duplicates_removed": n_dup,
        "key_duplicates_removed": key_dup_count,
        "outliers_flagged": outliers,
        "bounds_violations": bounds_violations,
        "rules": rules,
        "ledger": ledger,
    }
    return df, summary, ledger


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def _pearson(a, b):
    if len(a) < 3 or len(b) < 3:
        return None, None
    if _sp_stats is not None:
        try:
            r = _sp_stats.pearsonr(a, b)
            if hasattr(r, "statistic"):
                return float(r.statistic), float(r.pvalue)
            return float(r[0]), float(r[1])
        except Exception:
            pass
    try:
        va, vb = np.asarray(a, float), np.asarray(b, float)
        if va.std() == 0 or vb.std() == 0:
            return None, None
        r = float(np.corrcoef(va, vb)[0, 1])
        return r, _fisher_z_p(r, min(len(va), len(vb)))
    except Exception:
        return None, None


def _spearman(a, b):
    if len(a) < 3 or len(b) < 3:
        return None, None
    if _sp_stats is not None:
        try:
            r = _sp_stats.spearmanr(a, b)
            if hasattr(r, "statistic"):
                return float(r.statistic), float(r.pvalue)
            return float(r[0]), float(r[1])
        except Exception:
            pass
    try:
        va, vb = np.asarray(a, float), np.asarray(b, float)
        if va.std() == 0 or vb.std() == 0:
            return None, None
        ra = pd.Series(va).rank().to_numpy()
        rb = pd.Series(vb).rank().to_numpy()
        if ra.std() == 0 or rb.std() == 0:
            return None, None
        r = float(np.corrcoef(ra, rb)[0, 1])
        return r, _fisher_z_p(r, min(len(va), len(vb)))
    except Exception:
        return None, None


def _mean_ci95(s: pd.Series) -> tuple[float | None, float | None]:
    """95% confidence interval for the mean (t-based; normal approx if no scipy)."""
    x = s.dropna().astype(float).to_numpy()
    n = len(x)
    if n < 2:
        return (float(x[0]), float(x[0])) if n == 1 else (None, None)
    m = float(x.mean())
    se = float(x.std(ddof=1)) / np.sqrt(n)
    if _sp_stats is not None:
        try:
            t = float(_sp_stats.t.ppf(0.975, n - 1))
            return m - t * se, m + t * se
        except Exception:
            pass
    z = 1.959963984540054  # standard normal 97.5th percentile
    return m - z * se, m + z * se


def describe_numeric(df: pd.DataFrame, cols: list[str]) -> dict:
    out = {}
    for c in cols:
        s = df[c]
        n = int(s.notna().sum())
        lo, hi = _mean_ci95(s)
        out[c] = {
            "n": n,
            "missing": int(s.isna().sum()),
            "mean": float(s.mean()) if n else None,
            "std": float(s.std(ddof=1)) if n > 1 else None,
            "min": _json_safe(s.min()) if n else None,
            "q1": float(s.quantile(0.25)) if n else None,
            "median": float(s.median()) if n else None,
            "q3": float(s.quantile(0.75)) if n else None,
            "max": _json_safe(s.max()) if n else None,
            "ci95_low": lo,
            "ci95_high": hi,
            "skewness": self_skew(s) if n > 2 else None,
            "kurtosis": self_kurt(s) if n > 3 else None,
        }
    return out


def self_skew(s: pd.Series) -> float | None:
    """Skewness: scipy if present, else the pandas (bias-corrected) estimator."""
    try:
        if _sp_stats is not None:
            return float(_sp_stats.skew(s.dropna()))
        return float(s.dropna().skew())
    except Exception:
        return None


def self_kurt(s: pd.Series) -> float | None:
    """Excess kurtosis: scipy if present, else the pandas estimator."""
    try:
        if _sp_stats is not None:
            return float(_sp_stats.kurtosis(s.dropna()))
        return float(s.dropna().kurt())
    except Exception:
        return None


def describe_categorical(df: pd.DataFrame, cols: list[str]) -> dict:
    out = {}
    for c in cols:
        vc = df[c].value_counts(dropna=True)
        out[c] = {
            "n": int(df[c].notna().sum()),
            "missing": int(df[c].isna().sum()),
            "unique": int(vc.size),
            "counts": {_json_safe(k): int(v) for k, v in vc.items()},
        }
    return out


def _normality_test(s: pd.Series) -> dict:
    x = s.dropna().astype(float).to_numpy()
    if _sp_stats is None:
        return {"n": int(len(x)), "test": None, "note": "scipy unavailable; normality not tested"}
    if len(x) < 3:
        return {"n": int(len(x)), "test": None, "note": "shapiro skipped (n<3)"}
    if len(x) > 5000:
        return {"n": int(len(x)), "test": None, "note": "shapiro skipped (n>5000)"}
    if float(np.std(x)) == 0.0:
        return {"n": int(len(x)), "test": None, "note": "constant (zero variance)"}
    try:
        w, p = _sp_stats.shapiro(x)
        return {"n": int(len(x)), "test": "shapiro", "W": float(w), "p": float(p),
                "normal(alpha=0.05)": bool(p >= 0.05)}
    except Exception as e:
        return {"n": int(len(x)), "test": None, "note": f"shapiro failed: {e}"}


def _posthoc(method: str, groups: list, samples: list) -> list[dict]:
    """Pairwise post-hoc comparisons with multiplicity control.

    - ANOVA -> Tukey HSD when scipy provides it, else Welch t + Bonferroni.
    - Kruskal-Wallis -> pairwise Mann-Whitney U + Bonferroni (a conservative,
      well-defined non-parametric post-hoc; Dunn's test needs statsmodels).
    """
    out = []
    k = len(groups)
    if k < 3:
        return out
    pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
    if method == "one_way_anova" and _sp_stats is not None:
        try:
            res = _sp_stats.tukey_hsd(*samples)
            pvals = res.pvalue
            for i, j in pairs:
                out.append({
                    "pair": f"{_json_safe(groups[i])}~{_json_safe(groups[j])}",
                    "method": "tukey_hsd",
                    "mean_diff": float(res.statistic[i, j]),
                    "p": float(pvals[i, j]),
                    "significant(alpha=0.05)": bool(pvals[i, j] < 0.05),
                })
            return out
        except Exception:
            pass
    m = len(pairs)
    for i, j in pairs:
        a, b = samples[i], samples[j]
        pair = f"{_json_safe(groups[i])}~{_json_safe(groups[j])}"
        try:
            if method == "one_way_anova":
                if _sp_stats is not None:
                    t, p = _sp_stats.ttest_ind(a, b, equal_var=False)
                    pc = min(1.0, float(p) * m)
                    out.append({"pair": pair, "method": "welch_t_bonferroni", "p_raw": float(p),
                                "p_corrected": pc, "significant(alpha=0.05)": bool(pc < 0.05)})
                else:
                    t = _welch_t_manual(a, b)
                    p = _p_two_sided_normal(t) if t is not None else None
                    pc = min(1.0, float(p) * m) if p is not None else None
                    out.append({"pair": pair, "method": "welch_t_bonferroni(normal_approx)", "p_raw": p,
                                "p_corrected": pc,
                                "significant(alpha=0.05)": bool(pc is not None and pc < 0.05)})
            else:
                if _sp_stats is not None:
                    u, p = _sp_stats.mannwhitneyu(a, b, alternative="two-sided")
                    pc = min(1.0, float(p) * m)
                    out.append({"pair": pair, "method": "mann_whitney_u_bonferroni", "p_raw": float(p),
                                "p_corrected": pc, "significant(alpha=0.05)": bool(pc < 0.05)})
                else:
                    u, p = _mannwhitney_manual(a, b)
                    pc = min(1.0, float(p) * m)
                    out.append({"pair": pair, "method": "mann_whitney_u_bonferroni(normal_approx)", "p_raw": float(p),
                                "p_corrected": pc, "significant(alpha=0.05)": bool(pc < 0.05)})
        except Exception:
            out.append({"pair": pair, "method": None, "note": "post-hoc test failed"})
    return out


def group_analysis(df: pd.DataFrame, group_col: str, num_cols: list[str]) -> list[dict]:
    results = []
    groups = sorted([g for g in df[group_col].dropna().unique()])
    if len(groups) < 2 or len(groups) > 30:
        return results
    for c in num_cols:
        per_group = {}
        normality = {}
        for g in groups:
            s = df.loc[df[group_col] == g, c].dropna()
            lo, hi = _mean_ci95(s)
            per_group[_json_safe(g)] = {
                "n": int(len(s)), "mean": float(s.mean()) if len(s) else None,
                "std": float(s.std(ddof=1)) if len(s) > 1 else None,
                "ci95_low": lo, "ci95_high": hi,
            }
            normality[_json_safe(g)] = _normality_test(s)
        all_normal = all((v.get("normal(alpha=0.05)") is not False) for v in normality.values())
        if _sp_stats is None:
            # Normality cannot be verified without scipy; take the conservative
            # non-parametric path instead of assuming normality.
            all_normal = False
        homoscedastic = None
        try:
            samples = [df.loc[df[group_col] == g, c].dropna().astype(float).to_numpy() for g in groups]
            if all(len(s) >= 2 for s in samples) and len(samples) >= 2:
                _, lev_p = _sp_stats.levene(*samples, center="median")
                homoscedastic = bool(lev_p >= 0.05)
        except Exception:
            pass
        test_result: dict = {"column": c, "groups": len(groups), "assumptions": {
            "normality": normality, "homoscedasticity(levene_median_p>=0.05)": homoscedastic}}
        if len(groups) == 2:
            a = df.loc[df[group_col] == groups[0], c].dropna().astype(float).to_numpy()
            b = df.loc[df[group_col] == groups[1], c].dropna().astype(float).to_numpy()
            if all_normal and _sp_stats is not None:
                try:
                    t, p = _sp_stats.ttest_ind(a, b, equal_var=False)
                    test_result.update({"method": "welch_t_test", "statistic": float(t), "p": float(p),
                                        "significant(alpha=0.05)": bool(p < 0.05)})
                except Exception as e:
                    test_result.update({"method": None, "note": f"ttest failed: {e}"})
            elif not all_normal:
                try:
                    if _sp_stats is not None:
                        u, p = _sp_stats.mannwhitneyu(a, b, alternative="two-sided")
                    else:
                        u, p = _mannwhitney_manual(a, b)
                    test_result.update({"method": "mann_whitney_u", "statistic": float(u), "p": float(p),
                                        "significant(alpha=0.05)": bool(p < 0.05)})
                except Exception as e:
                    test_result.update({"method": None, "note": f"mannwhitneyu failed: {e}"})
            else:
                # Normal data but scipy missing: manual Welch t, normal-approx p.
                t = _welch_t_manual(a, b)
                if t is not None:
                    p = _p_two_sided_normal(t)
                    test_result.update({"method": "welch_t_test(normal_approx_p)", "statistic": float(t),
                                        "p": float(p), "significant(alpha=0.05)": bool(p < 0.05)})
                else:
                    test_result.update({"method": None, "note": "welch t failed (degenerate variance)"})
        else:
            if all_normal and (homoscedastic is not False) and _sp_stats is not None:
                try:
                    f, p = _sp_stats.f_oneway(*samples)
                    test_result.update({"method": "one_way_anova", "statistic": float(f), "p": float(p),
                                        "significant(alpha=0.05)": bool(p < 0.05)})
                except Exception as e:
                    test_result.update({"method": None, "note": f"anova failed: {e}"})
            elif all_normal and (homoscedastic is not False):
                # scipy missing: manual F with a deterministic permutation p-value.
                f = _anova_f_manual(samples)
                if f is not None:
                    p = _permutation_p(_anova_f_manual, samples)
                    test_result.update({"method": "one_way_anova(permutation_p,seed=0)", "statistic": float(f),
                                        "p": None if p is None else float(p),
                                        "significant(alpha=0.05)": bool(p is not None and p < 0.05)})
                else:
                    test_result.update({"method": None, "note": "anova failed (degenerate variance)"})
            elif _sp_stats is not None:
                try:
                    h, p = _sp_stats.kruskal(*samples)
                    test_result.update({"method": "kruskal_wallis", "statistic": float(h), "p": float(p),
                                        "significant(alpha=0.05)": bool(p < 0.05)})
                except Exception as e:
                    test_result.update({"method": None, "note": f"kruskal failed: {e}"})
            else:
                h = _kruskal_h_manual(samples)
                if h is not None:
                    p = _permutation_p(_kruskal_h_manual, samples)
                    test_result.update({"method": "kruskal_wallis(permutation_p,seed=0)", "statistic": float(h),
                                        "p": None if p is None else float(p),
                                        "significant(alpha=0.05)": bool(p is not None and p < 0.05)})
                else:
                    test_result.update({"method": None, "note": "kruskal failed (degenerate variance)"})
        if _sp_stats is not None and test_result.get("method") == "one_way_anova":
            try:
                grand = np.concatenate(samples)
                ss_between = sum(len(s) * (s.mean() - grand.mean()) ** 2 for s in samples)
                ss_total = sum((grand - grand.mean()) ** 2)
                test_result["eta_squared"] = float(ss_between / ss_total) if ss_total > 0 else None
            except Exception:
                pass
        if test_result.get("significant(alpha=0.05)") and len(groups) >= 3:
            samples_p = [df.loc[df[group_col] == g, c].dropna().astype(float).to_numpy() for g in groups]
            if all(len(s) >= 2 for s in samples_p):
                test_result["post_hoc"] = _posthoc(test_result.get("method", ""), groups, samples_p)
        test_result["group_summary"] = per_group
        results.append(test_result)
    return results


def correlation_matrix(df: pd.DataFrame, num_cols: list[str]) -> dict:
    if len(num_cols) < 2:
        return {"pearson": {}, "spearman": {}, "note": "fewer than 2 numeric columns"}
    pear, spear = {}, {}
    for i, a in enumerate(num_cols):
        for b in num_cols[i + 1:]:
            pa = df[a].dropna().astype(float).to_numpy()
            pb = df[b].dropna().astype(float).to_numpy()
            rho_p, p_p = _pearson(pa, pb)
            rho_s, p_s = _spearman(pa, pb)
            pear[f"{a}~{b}"] = {"pearson_r": rho_p, "p": p_p}
            spear[f"{a}~{b}"] = {"spearman_rho": rho_s, "p": p_s}
    return {"pearson": pear, "spearman": spear}


def linear_regression(df: pd.DataFrame, features: list[str], target: str, explicit: bool) -> dict:
    X = df[features].dropna()
    y = df.loc[X.index, target].dropna()
    X = X.loc[y.index]
    y = y.astype(float).to_numpy()
    if len(features) < 1 or len(y) < len(features) + 1:
        return {"note": "insufficient data for regression"}
    A = np.column_stack([np.ones(len(y))] + [X[f].astype(float).to_numpy() for f in features])
    try:
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        yhat = A @ coef
        resid = y - yhat
        ss_res = float(np.sum(resid ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else None
        rmse = float(np.sqrt(np.mean(resid ** 2)))
        mae = float(np.mean(np.abs(resid)))
        # Full OLS inference: standard errors, t statistics, p-values.
        names = ["intercept"] + list(features)
        se = tstat = pval = None
        p_method = None
        try:
            dof = len(y) - len(features) - 1
            if dof > 0:
                mse = ss_res / dof
                cov = mse * np.linalg.inv(A.T @ A)
                se_arr = np.sqrt(np.diag(cov))
                t_arr = coef / se_arr
                if _sp_stats is not None:
                    p_arr = 2 * (1 - _sp_stats.t.cdf(np.abs(t_arr), dof))
                    p_method = "t_distribution"
                else:
                    p_arr = np.array([_p_two_sided_normal(t) for t in t_arr])
                    p_method = "normal_approximation"
                se = {nm: float(v) for nm, v in zip(names, se_arr)}
                tstat = {nm: float(v) for nm, v in zip(names, t_arr)}
                pval = {nm: float(v) for nm, v in zip(names, p_arr)}
        except Exception:
            pass
        return {
            "features": features, "target": target, "n": int(len(y)),
            "intercept": float(coef[0]),
            "coefficients": {f: float(c) for f, c in zip(features, coef[1:])},
            "standard_errors": se,
            "t_statistics": tstat,
            "p_values": pval,
            "p_value_method": p_method,
            "r_squared": r2, "rmse": rmse, "mae": mae,
            "target_source": "explicit" if explicit else "auto (last numeric column)",
            "note": "ordinary least squares (lstsq); coefficients unstandardized; multicollinearity not corrected",
        }
    except Exception as e:
        return {"note": f"regression failed: {e}"}


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------
def plot_distribution(s: pd.Series, out: str) -> str | None:
    if plt is None or s.dropna().empty:
        return None
    try:
        fig, ax = plt.subplots(figsize=(6.5, 4))
        ax.hist(s.dropna().astype(float), bins=30, alpha=0.8, color="#4C72B0", edgecolor="white")
        ax.set_xlabel(s.name)
        ax.set_ylabel("count")
        ax.set_title(f"Distribution of {s.name}")
        fig.tight_layout()
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out
    except Exception as e:
        anomaly("warning", s.name, f"distribution plot failed: {e}")
        return None


def plot_box_by_group(df: pd.DataFrame, value: str, group: str, out: str) -> str | None:
    if plt is None:
        return None
    groups = [g for g in sorted(df[group].dropna().unique())]
    data = [df.loc[df[group] == g, value].dropna().astype(float).to_numpy() for g in groups]
    if all(len(d) == 0 for d in data):
        return None
    try:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.boxplot(data, showmeans=True)
        ax.set_xticklabels([str(g) for g in groups])
        ax.set_xlabel(group)
        ax.set_ylabel(value)
        ax.set_title(f"{value} by {group}")
        fig.tight_layout()
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out
    except Exception as e:
        anomaly("warning", f"{value}~{group}", f"box plot failed: {e}")
        return None


def plot_correlation_heatmap(df: pd.DataFrame, cols: list[str], out: str) -> str | None:
    if plt is None or len(cols) < 2:
        return None
    try:
        corr = df[cols].corr(method="pearson")
        fig, ax = plt.subplots(figsize=(8, 6.5))
        im = ax.imshow(corr.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(cols)))
        ax.set_yticks(range(len(cols)))
        ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=8)
        ax.set_yticklabels(cols, fontsize=8)
        fig.colorbar(im, ax=ax, shrink=0.8)
        ax.set_title("Pearson correlation matrix")
        fig.tight_layout()
        fig.savefig(out, dpi=150)
        plt.close(fig)
        return out
    except Exception as e:
        anomaly("warning", "correlation", f"heatmap failed: {e}")
        return None


# ---------------------------------------------------------------------------
# Result assembly
# ---------------------------------------------------------------------------
_STARTED_AT = _now()


def _build_sources(inputs: dict) -> list[dict]:
    """Collect every input file with its hash and role (platform convention)."""
    sources = []
    for t in inputs.get("tables", []):
        if t.get("sha256"):
            role = "raw"
            if t.get("db"):
                role = "database_table"
            sources.append({"path": t.get("path"), "sha256": t["sha256"], "role": role})
    for d in inputs.get("databases", []):
        if d.get("sha256"):
            sources.append({"path": d.get("path"), "sha256": d["sha256"], "role": "database"})
    return sources


_RULE_MAP = {
    "drop_exact_duplicates": "R-DUP-3",
    "flag_outliers_iqr": "R-OUT-2",
    "impute_numeric_median": "R-MISS-1",
    "impute_categorical_mode": "R-MISS-1",
    "coerce_to_numeric": "R-FMT-2",
}


def _build_change_records(cleaning: list[dict]) -> list[dict]:
    """Map the cleaning ledger to platform-style change records."""
    recs = []
    for cs in cleaning:
        for entry in cs.get("ledger", []):
            action = entry.get("action", "")
            field = entry.get("column")
            recs.append({
                "field": field,
                "action": action,
                "count": entry.get("count"),
                "rule": _RULE_MAP.get(action, action),
                "reason": entry.get("reason") or f"{action} (field={field or 'rows'}, table={cs.get('table')})",
                "bounds": entry.get("bounds"),
                "table": cs.get("table"),
            })
    return recs


def assemble_result(case_id: str, inputs: dict, tables_analysis: list[dict],
                    cleaning: list[dict], figures: list[dict],
                    report_path: str, status: str, status_note: str) -> dict:
    return {
        "case_id": case_id,
        "status": status,
        "status_note": status_note,
        "input": inputs,
        "sources": _build_sources(inputs),
        "cleaning": {"per_table": cleaning},
        "analysis": {"per_table": tables_analysis},
        "visualizations": figures,
        "report": report_path,
        "provenance": {
            "script": os.path.basename(os.path.abspath(__file__)),
            "python": sys.version.split()[0],
            "numpy": pkg_version(np) if np is not None else _NP_ERR,
            "pandas": pkg_version(pd) if pd is not None else _PD_ERR,
            "scipy": pkg_version(scipy) if scipy is not None else _SP_ERR,
            "matplotlib": pkg_version(matplotlib) if matplotlib is not None else _MPL_ERR,
            "sklearn_available": SKLEARN_AVAILABLE,
            "started_at": _STARTED_AT,
            "finished_at": _now(),
            "steps": _STEPS,
        },
        "anomalies": _ANOMALIES,
        "uncertainty": _UNCERTAINTY,
        "change_log": _CHANGE_LOG,
        "change_records": _build_change_records(cleaning),
    }


# ---------------------------------------------------------------------------
# Per-table driver
# ---------------------------------------------------------------------------
def analyze_dataframe(df: pd.DataFrame, name: str, work_dir: str,
                      case_hints: dict, forced_group: str | None,
                      forced_target: str | None) -> tuple[dict, list[dict]]:
    numeric, categorical, discrete = classify_columns(df)
    id_cols = [c for c in df.columns if is_id_column(df[c], c)]

    num_stat = [c for c in numeric if c not in id_cols]

    # Group column: forced > case hint > string categorical > discrete label.
    group_col = None
    if forced_group and forced_group in df.columns:
        group_col = forced_group
    elif case_hints.get("group_column") in df.columns:
        group_col = case_hints["group_column"]
    elif case_hints.get("group") in df.columns:
        group_col = case_hints["group"]
    else:
        for c in categorical:
            if c not in id_cols and 2 <= df[c].nunique(dropna=True) <= 20:
                group_col = c
                break
        if group_col is None:
            for c in discrete:
                if c not in id_cols and 2 <= df[c].nunique(dropna=True) <= 20:
                    group_col = c
                    break

    # Regression target: forced > hint > last numeric column (non-discrete, non-id).
    target_col = None
    explicit_target = False
    if forced_target and forced_target in df.columns and pd.api.types.is_numeric_dtype(df[forced_target]):
        target_col = forced_target
        explicit_target = True
    elif case_hints.get("target_column") in df.columns and pd.api.types.is_numeric_dtype(df[case_hints["target_column"]]):
        target_col = case_hints["target_column"]
        explicit_target = True
    elif case_hints.get("target") in df.columns and pd.api.types.is_numeric_dtype(df[case_hints["target"]]):
        target_col = case_hints["target"]
        explicit_target = True
    else:
        cand = [c for c in num_stat if c != group_col]
        if cand:
            target_col = cand[-1]

    desc_num = describe_numeric(df, num_stat)
    desc_cat = describe_categorical(df, [c for c in categorical + discrete if c not in id_cols])
    group_tests = group_analysis(df, group_col, [c for c in num_stat if c != group_col]) if group_col else []
    corr = correlation_matrix(df, num_stat)
    features = [c for c in num_stat if c != target_col]
    reg = linear_regression(df, features, target_col, explicit_target) if target_col and len(features) >= 1 else {}

    figures: list[dict] = []
    safe_name = _safe_fname(name)
    if target_col:
        p = plot_distribution(df[target_col], os.path.join(work_dir, f"fig_{safe_name}_dist_{_safe_fname(target_col)}.png"))
        if p:
            figures.append({"path": p, "kind": "histogram", "caption": f"Distribution of {target_col} in {name}"})
    if group_col and num_stat:
        v = target_col if target_col else num_stat[0]
        p = plot_box_by_group(df, v, group_col, os.path.join(work_dir, f"fig_{safe_name}_box_{_safe_fname(v)}_by_{_safe_fname(group_col)}.png"))
        if p:
            figures.append({"path": p, "kind": "boxplot", "caption": f"{v} by {group_col} in {name}"})
    if len(num_stat) >= 2:
        p = plot_correlation_heatmap(df, num_stat[:12],
                                     os.path.join(work_dir, f"fig_{safe_name}_corr.png"))
        if p:
            figures.append({"path": p, "kind": "heatmap", "caption": f"Pearson correlation in {name}"})

    # Field dictionary: inferred role + provenance for every column. Unit hints
    # come from a small built-in table (same content as references/case-fields.md)
    # and are matched by substring; they are aids, not facts about the file.
    unit_hints = {
        "cement": "kg/m^3", "slag": "kg/m^3", "fly ash": "kg/m^3", "water": "kg/m^3",
        "superplasticizer": "kg/m^3", "coarse aggregate": "kg/m^3", "fine aggregate": "kg/m^3",
        "age": "days", "strength": "MPa", "compressive": "MPa",
        "sepal length": "cm", "sepal width": "cm", "petal length": "cm", "petal width": "cm",
        "alcohol": "%", "malic": "g/l", "ash": "g/l", "magnesium": "mg/l", "proline": "mg/l",
    }
    field_dict = {}
    for c in df.columns:
        if c in id_cols:
            role = "id"
        elif c in discrete:
            role = "discrete_label"
        elif c in categorical:
            role = "categorical"
        else:
            role = "numeric"
        unit = None
        lc = c.lower()
        for token, u in unit_hints.items():
            if token in lc:
                unit = u
                break
        field_dict[c] = {
            "role": role,
            "dtype": str(df[c].dtype),
            "missing": int(df[c].isna().sum()),
            "unique": int(df[c].nunique(dropna=True)),
            "unit_hint": unit,
            "unit_hint_source": "heuristic (references/case-fields.md)" if unit else None,
        }

    analysis = {
        "table": name,
        "columns": list(df.columns),
        "numeric_columns": num_stat,
        "categorical_columns": [c for c in categorical if c not in id_cols],
        "discrete_label_columns": [c for c in discrete if c not in id_cols],
        "id_columns": id_cols,
        "group_column": group_col,
        "target_column": target_col,
        "field_dictionary": field_dict,
        "descriptive_numeric": desc_num,
        "descriptive_categorical": desc_cat,
        "group_tests": group_tests,
        "correlations": corr,
        "regression": reg,
    }
    return analysis, figures


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------
def build_report(result: dict) -> str:
    lines = ["# Data analysis report", ""]
    lines.append(f"- case_id: {result.get('case_id')}")
    lines.append(f"- status: {result.get('status')} — {result.get('status_note')}")
    lines.append("")
    for t in result.get("analysis", {}).get("per_table", []):
        lines.append(f"## Table: {t.get('table')}")
        lines.append(f"- columns: {', '.join(t.get('columns', []))}")
        lines.append(f"- group column: {t.get('group_column')}")
        lines.append(f"- target column: {t.get('target_column')}")
        lines.append("")
        dn = t.get("descriptive_numeric") or {}
        if dn:
            lines.append("### Descriptive statistics (numeric)")
            lines.append("| column | n | mean | std | min | median | max |")
            lines.append("|---|---|---|---|---|---|---|")
            for c, s in dn.items():
                lines.append(f"| {c} | {s.get('n')} | {_fmt(s.get('mean'))} | {_fmt(s.get('std'))} | "
                             f"{_fmt(s.get('min'))} | {_fmt(s.get('median'))} | {_fmt(s.get('max'))} |")
            lines.append("")
        dc = t.get("descriptive_categorical") or {}
        if dc:
            lines.append("### Categorical / label counts")
            for c, s in dc.items():
                lines.append(f"- {c}: {s.get('counts')}")
            lines.append("")
        for gt in t.get("group_tests", []):
            lines.append(f"### Group test: {gt.get('column')}")
            lines.append(f"- method: {gt.get('method')}; statistic={_fmt(gt.get('statistic'))}; p={_fmt(gt.get('p'))}")
            lines.append(f"- significant (alpha=0.05): {gt.get('significant(alpha=0.05)')}")
            ph = gt.get("post_hoc")
            if ph:
                sig = [p for p in ph if p.get("significant(alpha=0.05)")]
                lines.append(f"- post-hoc: {len(sig)}/{len(ph)} pairwise comparisons significant at alpha=0.05")
                for p in sig[:12]:
                    lines.append(f"  - {p.get('pair')}: {p.get('method')} p={_fmt(p.get('p_corrected', p.get('p')))}")
            lines.append("")
        reg = t.get("regression")
        if reg and "r_squared" in reg:
            lines.append("### Linear regression (OLS)")
            lines.append(f"- target: {reg.get('target')} ({reg.get('target_source')}); R^2={_fmt(reg.get('r_squared'))}; "
                         f"RMSE={_fmt(reg.get('rmse'))}; MAE={_fmt(reg.get('mae'))}")
            lines.append(f"- coefficients: {reg.get('coefficients')}")
            if reg.get("p_values"):
                lines.append(f"- coefficient p-values: { {k: _fmt(v) for k, v in reg['p_values'].items()} }")
            lines.append("")
    if result.get("anomalies"):
        lines.append("## Anomalies")
        for a in result["anomalies"]:
            lines.append(f"- [{a.get('level')}] {a.get('where')}: {a.get('detail')}")
        lines.append("")
    if result.get("uncertainty"):
        lines.append("## Uncertainty")
        for u in result["uncertainty"]:
            lines.append(f"- {u}")
        lines.append("")
    return "\n".join(lines)


def _fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return f"{x:.6g}"
    return str(x)


# ---------------------------------------------------------------------------
# Output contract extraction
# ---------------------------------------------------------------------------
CONTRACT_KEYS = ("output_contract", "output_contract_fields", "result_schema",
                 "expected_output", "expected_outputs", "required_fields",
                 "output_fields", "output", "outputs", "fields", "contract")


def extract_output_contract(case: dict) -> tuple[list[str], dict | None]:
    """Extract required output field names from a case spec.

    Accepts a list of names, a mapping of name -> spec, or a JSON-schema-like
    mapping with a `properties` / `required` key. Returns (names, source_info).
    """
    if not isinstance(case, dict):
        return [], None
    for k in CONTRACT_KEYS:
        v = case.get(k)
        if v is None:
            continue
        if isinstance(v, list):
            names = [str(x) for x in v if isinstance(x, str)]
            if names:
                return names, {"source": k}
        if isinstance(v, dict):
            props = v.get("properties")
            if isinstance(props, dict):
                names = [str(x) for x in props.keys()]
                if names:
                    return names, {"source": k, "schema": True}
            req = v.get("required")
            if isinstance(req, list):
                names = [str(x) for x in req if isinstance(x, str)]
                if names:
                    return names, {"source": f"{k}.required"}
            names = [str(x) for x in v.keys()]
            if names and names != ["type"]:
                return names, {"source": k}
    return [], None


def fill_contract_values(names: list[str], result: dict) -> dict:
    """Map output_contract field names to already-computed artifacts.

    The mapping is conservative keyword matching over the lower-cased field
    name. Unmatched names map to None (the agent fills them). Every value is a
    real computed artifact from the pipeline, never invented.
    """
    analysis_list = result.get("analysis", {}).get("per_table", [])
    cleaning_list = result.get("cleaning", {}).get("per_table", [])
    figures = result.get("visualizations", [])
    report_path = result.get("report", "")

    cleaned_paths = [cs.get("cleaned_path") for cs in cleaning_list if cs.get("cleaned_path")]
    figure_paths = [f.get("path") for f in figures if f.get("path")]
    rules: list[str] = []
    for cs in cleaning_list:
        rules.extend(cs.get("rules", []))
    stats = {a.get("table", "?"): a.get("descriptive_numeric")
             for a in analysis_list if a.get("descriptive_numeric")}
    group_tests = {a.get("table", "?"): a["group_tests"]
                   for a in analysis_list if a.get("group_tests")}
    regressions = {a.get("table", "?"): a["regression"]
                   for a in analysis_list if a.get("regression")}
    correlations = {a.get("table", "?"): a["correlations"]
                    for a in analysis_list if a.get("correlations")}
    missing = {cs.get("table", "?"): cs.get("missing") for cs in cleaning_list if cs.get("missing") is not None}
    duplicates = {cs.get("table", "?"): {"exact_removed": cs.get("duplicates_removed"),
                                          "key_removed": cs.get("key_duplicates_removed")}
                  for cs in cleaning_list}

    def _one(v):
        return v[0] if len(v) == 1 else (v if v else None)

    out: dict = {}
    for name in names:
        n = name.lower() if isinstance(name, str) else ""
        if n in ("case_id", "caseid", "id"):
            val = result.get("case_id")
        elif any(k in n for k in ("regression", "coefficient", "coef", "model", "predict", "fit")):
            val = regressions or None
        elif any(k in n for k in ("correlation", "corr")):
            val = correlations or None
        elif any(k in n for k in ("group", "test", "compare", "anova", "kruskal", "posthoc", "post_hoc")):
            val = group_tests or None
        elif any(k in n for k in ("statistic", "stat", "summary", "describe", "descript")):
            val = stats or None
        elif any(k in n for k in ("rule", "workorder", "work_order")):
            val = rules or None
        elif any(k in n for k in ("missing", "na_count", "na_ratio")):
            val = missing or None
        elif any(k in n for k in ("duplicate", "dup")):
            val = duplicates or None
        elif any(k in n for k in ("figure", "plot", "chart", "image", "visual", "png")):
            val = _one(figure_paths)
        elif any(k in n for k in ("report", "quality")):
            val = report_path or None
        elif any(k in n for k in ("clean", "table", "data", "csv", "dataset")):
            val = _one(cleaned_paths)
        else:
            val = None
        out[name] = val
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="/input/case.json")
    ap.add_argument("--task", default="/input/task.md")
    ap.add_argument("--input", default="/input")
    ap.add_argument("--work", default="/app/work")
    ap.add_argument("--output", default="/app/output")
    ap.add_argument("--group", default=None, help="force the group/factor column")
    ap.add_argument("--target", default=None, help="force the numeric regression target column")
    args = ap.parse_args()

    os.makedirs(args.work, exist_ok=True)
    os.makedirs(args.output, exist_ok=True)

    case: dict = {}
    case_id = "unknown"
    raw_case = read_text_robust(args.case) if os.path.isfile(args.case) else None
    if raw_case:
        try:
            case = json.loads(raw_case)
        except Exception as e:
            anomaly("error", args.case, f"case.json unreadable: {e}")
        if isinstance(case, dict):
            case_id = case.get("case_id") or case.get("id") or case.get("caseId") or "unknown"

    input_dir = args.input if os.path.isdir(args.input) else os.path.dirname(args.case)
    work_dir, output_dir = args.work, args.output
    step("begin", case_id=case_id, input_dir=input_dir)

    missing_sw = []
    if np is None:
        missing_sw.append("numpy")
    if pd is None:
        missing_sw.append("pandas")
    if missing_sw:
        status = "failed"
        note = f"missing core software: {', '.join(missing_sw)}"
        anomaly("error", "environment", note)
        result = assemble_result(case_id, {"error": note}, [], [], [], "", status, note)
        safe_json_dump(result, os.path.join(output_dir, "result.json"))
        print(json.dumps({"status": status, "note": note}, ensure_ascii=False))
        return 2
    if _sp_stats is None:
        uncertain("environment",
                  "scipy unavailable: tests fall back to normal-approximation or "
                  "seed-0 permutation p-values; normality/Levene checks skipped")
    if plt is None:
        uncertain("environment", "matplotlib unavailable: figures skipped, statistics unaffected")

    skip_paths = {os.path.abspath(p) for p in (args.case, args.task) if os.path.isfile(p)}
    tables, dbs = discover_inputs(input_dir, case, skip_paths)
    inputs = {"tables": [], "databases": []}
    hints = case.get("analysis_hints", {}) if isinstance(case, dict) else {}
    loaded_rules = load_rules(case, input_dir)

    all_cleaning, all_analysis, all_figures = [], [], []

    for p in tables:
        name = os.path.basename(p)
        try:
            df = read_table(p)
        except Exception as e:
            anomaly("error", p, f"load failed: {e}")
            inputs["tables"].append({"path": p, "error": str(e)})
            continue
        if len(df) == 0:
            anomaly("warning", p, "empty table (0 rows)")
        inputs["tables"].append({"path": p, "name": name, "sha256": sha256_file(p),
                                 "rows": int(len(df)), "columns": list(df.columns),
                                 "dtypes": {c: str(t) for c, t in df.dtypes.items()}})
        cleaned, clean_summary, _ = clean_table(df, name, loaded_rules)
        cleaned_path = os.path.join(output_dir, f"cleaned_{_safe_fname(name)}.csv")
        cleaned.to_csv(cleaned_path, index=False)
        clean_summary["cleaned_path"] = cleaned_path
        step("clean", table=name, rows_in=clean_summary["rows_in"], rows_out=clean_summary["rows_out"])
        analysis, figures = analyze_dataframe(cleaned, name, output_dir, hints, args.group, args.target)
        all_cleaning.append(clean_summary)
        all_analysis.append(analysis)
        all_figures.extend(figures)

    for p in dbs:
        name = os.path.basename(p)
        inputs["databases"].append({"path": p, "sha256": sha256_file(p)})
        for td in load_sqlite(p):
            df = td["df"]
            tname = f"{name}__{td['name']}"
            inputs["tables"].append({"path": p, "db": name, "table": td["name"], "name": tname,
                                     "schema": td["schema"], "rows": int(len(df)),
                                     "columns": list(df.columns)})
            cleaned, clean_summary, _ = clean_table(df, tname, loaded_rules)
            cpath = os.path.join(output_dir, f"cleaned_{_safe_fname(tname)}.csv")
            cleaned.to_csv(cpath, index=False)
            clean_summary["cleaned_path"] = cpath
            analysis, figures = analyze_dataframe(cleaned, tname, output_dir, hints, args.group, args.target)
            all_cleaning.append(clean_summary)
            all_analysis.append(analysis)
            all_figures.extend(figures)

    status = "success" if all_analysis else "partial"
    note = ""
    if not (tables or dbs):
        status = "partial"
        note = "no data tables or databases found under input"
        anomaly("warning", "input", note)
    if _ANOMALIES and not note:
        note = f"{len(_ANOMALIES)} anomaly(ies) recorded; see result.anomalies"

    result = assemble_result(case_id, inputs, all_analysis, all_cleaning,
                             all_figures, "", status, note)
    report_text = build_report(result)
    report_path = os.path.join(output_dir, "report.md")
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(report_text)
    result["report"] = report_path

    contract_fields, contract_spec = extract_output_contract(case)
    if contract_fields:
        filled = fill_contract_values(contract_fields, result)
        result["output_contract"] = {
            "fields": contract_fields,
            "source": contract_spec or {},
            "values": filled,
            "auto_filled": [f for f, v in filled.items() if v is not None],
            "unfilled": [f for f, v in filled.items() if v is None],
            "note": "Values auto-computed from the pipeline where a field name could be matched; verify against the analysis and complete any unfilled (null) field yourself.",
        }
        for f, v in filled.items():
            result.setdefault(f, v)

    out_json = os.path.join(output_dir, "result.json")
    safe_json_dump(result, out_json)
    step("end", status=status, result_json=out_json, report=report_path)

    print(json.dumps({"status": status, "case_id": case_id, "result_json": out_json,
                      "report": report_path, "tables": len(all_analysis),
                      "anomalies": len(_ANOMALIES),
                      "output_contract_fields": contract_fields}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as e:
        # Last-resort: never leave the harness with no result.json.
        print(json.dumps({"status": "failed", "note": f"uncaught: {e}"}, ensure_ascii=False))
        try:
            safe_json_dump({"status": "failed", "case_id": "unknown",
                            "note": f"uncaught exception: {e}", "traceback": traceback.format_exc()},
                           os.path.join(os.environ.get("OUTPUT_DIR", "/app/output"), "result.json")
                           if os.environ.get("OUTPUT_DIR") else "/app/output/result.json")
        except Exception:
            pass
        sys.exit(1)
