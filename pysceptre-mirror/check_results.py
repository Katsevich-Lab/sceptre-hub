#!/usr/bin/env python3
"""Replay sceptre's recorded reference cases against pysceptre and compare its results with R's.

Usage:
    python check_results.py [--module pysceptre] [--reference ../reference-results]
                            [--mirror mirror.json] [--signatures REPORT] [--group 1|2|all]
                            [--extdata DIR] [--tolerance 1e-8] [--label TEXT] [--json PATH]
                            [--cases NAME ...]

Each case of the reference results (../reference-results) is a chain of calls
to sceptre's exported functions. For each call, in order, the mirrored Python
function (mirror.json's python_name, from --module) is called with the
recorded arguments, and its result is compared with what R recorded:

- a value (a data frame, a vector) is compared with the recorded result;
- an analysis object is compared through the tables R recorded for the call
  (state_after: cell covariates, gRNA assignments, analysis results and,
  after an import, the imported matrices), each read from the Python object
  with the mirrored getter that sceptre's harness used (TABLE_GETTERS);
- if R raised an error, Python must raise too (messages are not compared).

A function is only called if its signature matches the mirror list, as
check_signatures.py reports it (--signatures takes its text or JSON report;
without it the check is run here). A case stops at its first call that does
not agree: the later calls are blocked by it.

Values are compared with reference.differences() at sceptre's tolerance, after
normalize_table() removes what is R bookkeeping. Values decided by random
draws are not compared (RANDOM_DRAWS). The R internal slots are not compared.

The report is printed; --json also writes it (format pysceptre-results-report/1,
see json_report()). Exit status is 1 if a call disagrees, 0 otherwise.
Needs numpy, pandas and scipy, as reference.py does.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib
import importlib.util
import io
import json
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "reference-results"))
import build_page_data  # noqa: E402
import check_signatures  # noqa: E402
import reference as ref  # noqa: E402

# sceptre's suite compares at this relative tolerance on macOS, where the
# reference results were recorded (reference-results/record/README.md).
TOLERANCE = 1e-8

AGREE, DIFFER, WAITING, NOT_REPLAYABLE, BLOCKED = (
    "agree", "differ", "waiting on signature", "not replayable", "blocked")

# --- what is compared ---------------------------------------------------------

# The getter sceptre's harness reads each recorded table with
# (consistency_observe() and consistency_observe_import() in
# reference-results/record/harness.R): the R function, its other arguments,
# and how its value becomes the recorded table.
TABLE_GETTERS = {
    "cell_covariates": ("get_cell_covariates", {}, "plain"),
    "grna_assignments": ("get_grna_assignments", {}, "assignments"),
    "calibration_result": ("get_result", {"analysis": "run_calibration_check"}, "plain"),
    "power_result": ("get_result", {"analysis": "run_power_check"}, "plain"),
    "discovery_result": ("get_result", {"analysis": "run_discovery_analysis"}, "plain"),
}
IMPORT_TABLE_GETTERS = {
    "response_matrix": ("get_response_matrix", {}, "matrix"),
    "grna_matrix": ("get_grna_matrix", {}, "matrix"),
    "cell_covariates": TABLE_GETTERS["cell_covariates"],
}
RESULT_TABLES = ("calibration_result", "power_result", "discovery_result")

# Random draws. R and Python use different random number generators, so what
# the draws decide cannot match exactly, and how close it must be (a Monte
# Carlo rule) is not settled. For each random number source a call recorded
# (rng.sources), what its draws decide in that call's tables:
# - the resampling samplers (permutations and conditional resampling) decide
#   the null statistics (z_null_*), the skew-normal fit to them (xi, omega,
#   alpha), the stage at which resampling stopped, the p-value, and the
#   significance call made from the p-values. The result rows are ordered by
#   p-value, so rows are compared in the order of response_id, grna_id and
#   grna_target instead. Under the bonferroni gRNA integration strategy the
#   counts and fold change of each target come from its gRNA with the smallest
#   p-value, so they are excluded too (not in the calibration check, which
#   does not combine gRNAs);
# - the calibration pair samplers decide which pairs are tested, so every
#   value of the calibration result (only its columns and their types are
#   compared);
# - mixture assignment's random starting values decide the assignments.
# A source not listed here excludes every table of its call.
RANDOM_DRAW_NOTE = "not compared: random draws (Monte Carlo rule not settled)"
RESAMPLED_COLUMNS = ("p_value", "significant", "stage", "xi", "omega", "alpha", "z_null_*")
BONFERRONI_SELECTED = ("n_nonzero_trt", "n_nonzero_cntrl", "log_2_fold_change")
RANDOM_DRAWS = {
    "fisher_yates_sampler": {"columns": RESAMPLED_COLUMNS},
    "hybrid_fisher_iwor_sampler": {"columns": RESAMPLED_COLUMNS},
    "crt_index_sampler_fast": {"columns": RESAMPLED_COLUMNS},
    "sample_undercover_pairs_v2": {"tables": ("calibration_result",)},
    "sample_combinations_v2": {"tables": ("calibration_result",)},
    "get_random_starting_guesses": {"tables": ("grna_assignments",)},
}
ROW_KEYS = ("response_id", "grna_id", "grna_target")
ALL = "all"


class NotReplayable(Exception):
    """A call whose arguments cannot be given to Python."""


class Waiting(Exception):
    """A call that needs a function whose signature does not match yet."""

    def __init__(self, r_name):
        super().__init__(r_name)
        self.r_name = r_name


# --- normalization ------------------------------------------------------------

def normalize_table(value):
    """A typed JSON value with R's bookkeeping removed, for comparison.

    Only tables change: their class becomes data.frame (data.table and tibble
    are R's choice of container, not a result), and R's default row names
    (1 to n, written either way) become one form, which a Python DataFrame
    with a default index also encodes to. Column names, their order, column
    types and values, and character row names (cell barcodes) are kept.
    """
    if not (isinstance(value, dict) and value.get("type") == "table"):
        return value
    out = dict(value, **{"class": ["data.frame"]})
    rows = value["row_names"]
    values = rows.get("values", [])
    if rows.get("type") == "integer":
        compact = len(values) == 2 and values[0] is None and isinstance(values[1], int) and values[1] <= 0
        if compact or values == list(range(1, len(values) + 1)):
            out["row_names"] = {"type": "integer", "values": [None, values[1] if compact else -len(values)]}
    return out


def _matches(name, patterns):
    return any(name == p or (p.endswith("*") and name.startswith(p[:-1])) for p in patterns)


def draw_exclusions(call, table, strategy):
    """What random draws decide in `table` after `call`: ALL, a set of column patterns, or None."""
    sources = call.get("rng", {}).get("sources") or {}
    columns = set()
    for source in sources:
        rule = RANDOM_DRAWS.get(source)
        if rule is None or table in rule.get("tables", ()):
            return ALL
        if table in RESULT_TABLES:
            columns.update(rule.get("columns", ()))
    if columns and strategy == "bonferroni" and table != "calibration_result":
        columns.update(BONFERRONI_SELECTED)
    return columns or None


def _sorted_rows(table):
    keys = [k for k in ROW_KEYS if k in table["columns"] and "values" in table["columns"][k]]
    if not keys:
        return table
    columns = [table["columns"][k]["values"] for k in keys]
    order = sorted(range(len(columns[0])), key=lambda r: tuple(("" if c[r] is None else str(c[r])) for c in columns))
    out = dict(table, columns={}, row_names={"type": "integer", "values": [None, -len(order)]})
    for name, col in table["columns"].items():
        out["columns"][name] = dict(col, values=[col["values"][r] for r in order]) if "values" in col else col
    return out


def without_draws(table, excluded):
    """`table` without the values random draws decide; returns (table, excluded column names)."""
    if not (isinstance(table, dict) and table.get("type") == "table"):
        return table, []
    if excluded == ALL:
        kept = {"type": "table", "names": table["names"],
                "columns": {n: {"type": c.get("type")} for n, c in table["columns"].items()}}
        return kept, ["all values"]
    gone = [n for n in table["names"] if _matches(n, excluded)]
    out = dict(table, columns={n: ({"type": c.get("type")} if n in gone else c) for n, c in table["columns"].items()})
    return _sorted_rows(out), gone


# --- reading the Python results as R's harness does ---------------------------

def plain_table(value):
    return ref.encode(value)


def matrix_table(m):
    """consistency_matrix_table(): stored entries as (row, col, value), 1-based, by column then row."""
    if isinstance(m, pd.DataFrame):
        m = m.to_numpy()
    m = sp.csc_matrix(m) if not sp.issparse(m) else m.tocsc(copy=True)
    m.sum_duplicates()
    coo = m.tocoo()
    order = np.lexsort((coo.row, coo.col))
    return ref.encode(pd.DataFrame({
        "row": (coo.row[order] + 1).astype(np.int32),
        "col": (coo.col[order] + 1).astype(np.int32),
        "value": np.asarray(coo.data[order], dtype=np.float64),
    }))


def assignment_table(m):
    """consistency_assignment_table(): one row per (gRNA, cell) assigned, by gRNA then cell."""
    if isinstance(m, pd.DataFrame):
        ids, m = list(m.index), sp.coo_matrix(m.to_numpy())
    else:
        ids = getattr(m, "rownames", None)
        if ids is None:
            raise TypeError("get_grna_assignments returned a matrix without gRNA ids "
                            "(a DataFrame index or a `rownames` attribute)")
        m = sp.coo_matrix(m) if not sp.issparse(m) else m.tocoo()
    order = np.lexsort((m.col, m.row))
    return ref.encode(pd.DataFrame({
        "grna_id": pd.array([str(ids[i]) for i in m.row[order]], dtype=pd.StringDtype()),
        "cell": (m.col[order] + 1).astype(np.int32),
    }))


READERS = {"plain": plain_table, "matrix": matrix_table, "assignments": assignment_table}


# --- the first difference, as path and values ---------------------------------

_STEP = re.compile(r"\$([^$\[]+)|\[\[(\d+)\]\]")


def _at(tree, steps):
    for key, k in _STEP.findall(steps):
        try:
            tree = tree[key] if key else tree[int(k) - 1]
        except (KeyError, IndexError, TypeError):
            return None
    return tree


def _short(value, limit=90):
    if isinstance(value, dict) and value.get("type") and "values" in value:
        value = value["values"]
    if isinstance(value, list) and len(value) > 6:
        text = json.dumps(value[:6])[:-1] + f", ... ({len(value)} values)]"
    elif isinstance(value, dict):
        text = "{" + ", ".join(list(value)[:8]) + (", ..." if len(value) > 8 else "") + "}"
    else:
        text = json.dumps(value)
    return text if len(text) <= limit else text[:limit - 3] + "..."


def _close(a, e, tolerance):
    try:
        a, e = float(a), float(e)
    except (TypeError, ValueError):
        return a == e
    if np.isnan(e) or np.isnan(a):
        return np.isnan(e) and np.isnan(a)
    return abs(a - e) <= (1e-12 if e == 0 and tolerance > 0 else tolerance * abs(e))


def first_difference(message, actual, expected, tolerance):
    """{path, message, actual, expected} for the first of reference.differences()'s messages."""
    path = message.split(": ", 1)[0]
    steps = path[min((path.find(c) for c in "$[" if c in path), default=len(path)):]
    a, e = _at(actual, steps), _at(expected, steps)
    if path.endswith("$values") and isinstance(a, list) and isinstance(e, list) and len(a) == len(e):
        for k, (x, y) in enumerate(zip(a, e)):
            if not _close(x, y, tolerance):
                path, a, e = f"{path}[[{k + 1}]]", x, y
                break
    text = message.split(": ", 1)[-1]
    if text.startswith("1 value(s) differ"):
        text = "1 value differs"
    return {"path": path, "message": text, "actual": _short(a), "expected": _short(e)}


# --- arguments ----------------------------------------------------------------

class Translator:
    """Turns a recorded call's R arguments into Python keyword arguments, through mirror.json."""

    def __init__(self, mirror, extdata=None, extdata_digests=None):
        self.functions = {fn["r_name"]: fn for fn in mirror["functions"]}
        execution = {name for name, p in mirror["counterpart_parameters"].items() if p.get("execution_only")}
        # R arguments that only say how a call runs (parallel, n_processors):
        # their Python counterpart is marked execution_only in mirror.json.
        self.dropped = {a["name"] for fn in mirror["functions"] for a in fn["r_arguments"]
                        if a["status"] == "counterpart" and a.get("python_name") in execution}
        self.extdata = Path(extdata) if extdata else None
        self.digests = extdata_digests or {}

    def kwargs(self, r_name, args, resolve):
        """(Python keyword arguments, R arguments dropped, the object passed in or None)."""
        fn = self.functions[r_name]
        by_name = {a["name"]: a for a in fn["r_arguments"]}
        dots = "..." in by_name
        out, dropped, obj = {}, [], None
        for name, value in args.items():
            arg = by_name.get(name)
            if arg is None or arg["name"] == "...":
                if not dots:
                    raise NotReplayable(f"argument {name} is not in the mirror list")
                python = name
            elif name in self.dropped:
                dropped.append(name)
                continue
            elif arg["status"] == "never":
                raise NotReplayable(f"argument {name} is not ported")
            else:
                python = arg["python_name"]
            out[python] = resolve(value)
            if isinstance(value, dict) and value.get("type") == "sceptre_object":
                obj = out[python]
        return out, dropped, obj

    def path(self, text):
        if "<tempdir>" in text:
            raise NotReplayable(f"a path into R's temporary directory ({text})")
        if not text.startswith("inst/extdata/"):
            return text
        rel = text[len("inst/extdata/"):]
        if self.extdata is None:
            raise NotReplayable(f"reads {text} from the sceptre repository; pass --extdata")
        file = self.extdata / rel
        for name, digest in self.digests.items():
            if name == rel or name.startswith(rel.rstrip("/") + "/"):
                found = self.extdata / name
                if not found.exists() or hashlib.md5(found.read_bytes()).hexdigest() != digest[0]:
                    raise NotReplayable(f"{found} is missing or differs from the recorded input")
        return str(file)

    def python(self, x):
        """A decoded value as Python passes it: a length-one vector is a scalar, a longer one a list."""
        if isinstance(x, ref.Formula):
            return str(x)
        if isinstance(x, ref.Annotated):
            raise NotReplayable("a value with dimnames or attributes, which has no Python form here")
        if isinstance(x, ref.RList):
            return [self.python(e) for e in x]
        if isinstance(x, pd.DataFrame):
            out = x.copy()
            out.attrs = {}
            return out
        if isinstance(x, (pd.Series, pd.Categorical)) or sp.issparse(x):
            return x
        if isinstance(x, (np.ndarray, pd.api.extensions.ExtensionArray)) and np.ndim(x) == 1:
            items = [None if (e is pd.NA or e is None) else (e.item() if isinstance(e, np.generic) else e)
                     for e in (x.tolist() if isinstance(x, np.ndarray) else x.to_numpy(dtype=object).tolist())]
            items = [self.path(e) if isinstance(e, str) else e for e in items]
            return items[0] if len(items) == 1 else items
        if isinstance(x, dict):
            return {k: self.python(v) for k, v in x.items()}
        if isinstance(x, list):
            return [self.python(e) for e in x]
        return x

    def resolver(self, case, objects):
        def resolve(value):
            if isinstance(value, dict) and value.get("type") == "input":
                return resolve(case["inputs"][value["name"]])
            if isinstance(value, dict) and value.get("type") == "sceptre_object":
                if value.get("modified"):
                    raise NotReplayable(f"the case changed the object by hand ({value['modified']})")
                if value.get("source") == "saved_object":
                    raise NotReplayable("starts from an object saved by sceptre 0.99.0, an R file")
                if value.get("from_call") not in objects:
                    raise NotReplayable(f"call {value.get('from_call')} left no object")
                return objects[value["from_call"]]
            return self.python(ref.decode(value))
        return resolve


# --- replaying ----------------------------------------------------------------

def resolve_function(module, dotted):
    return check_signatures.resolve(module, dotted)


@contextlib.contextmanager
def quiet():
    """Silence a call's printing and warnings (warnings are not compared)."""
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        warnings.simplefilter("ignore")
        yield


def _strategy(case, index):
    """The gRNA integration strategy in force at call `index`."""
    strategy = "union"
    for call in case["calls"]:
        if call["index"] >= index:
            break
        if call["function"] == "set_analysis_parameters" and call["error"] is None:
            value = call["args"].get("grna_integration_strategy")
            strategy = value["values"][0] if value else "union"
    return strategy


def _tables_to_read(call):
    """[(part, table name, expected typed JSON, getter spec or None)] for an object-returning call."""
    record = call.get("state_after") or {}
    items = [("tables", n, e, TABLE_GETTERS.get(n)) for n, e in record.get("tables", {}).items()]
    seen = set(record.get("tables", {}))
    for n, e in record.get("import", {}).get("tables", {}).items():
        if n not in seen:
            items.append(("import", n, e, IMPORT_TABLE_GETTERS.get(n)))
    return items


def getters_of(call):
    if not (isinstance(call["result"], dict) and call["result"].get("type") == "sceptre_object"):
        return []
    found = {spec[0] for _, _, _, spec in _tables_to_read(call) if spec}
    found |= {IMPORT_TABLE_GETTERS[m][0] for m in ("response_matrix", "grna_matrix")
              if m in (call.get("state_after") or {}).get("import", {})}
    return sorted(found)


class Runner:
    def __init__(self, module, mirror, gate, translator, tolerance):
        self.module, self.gate, self.tr, self.tolerance = module, gate, translator, tolerance
        self.functions = {fn["r_name"]: fn for fn in mirror["functions"]}

    def _function(self, r_name):
        if self.gate.get(r_name) != "matching":
            raise Waiting(r_name)
        return resolve_function(self.module, self.functions[r_name]["python_name"])

    def run_case(self, case):
        objects, stop, records = {}, None, []
        for call in case["calls"]:
            rec = {"index": call["index"], "function": call["function"], "getters": getters_of(call)}
            if stop:
                rec.update(status=BLOCKED, blocked_by=stop)
            else:
                try:
                    rec.update(self.run_call(case, call, objects))
                except Waiting as w:
                    rec.update(status=WAITING, blocked_by={"function": w.r_name, "call": call["index"],
                                                           "status": WAITING})
                except NotReplayable as e:
                    rec.update(status=NOT_REPLAYABLE, reason=str(e))
                if rec["status"] != AGREE:
                    stop = rec.get("blocked_by") or {"function": call["function"], "call": call["index"],
                                                     "status": rec["status"]}
            records.append(rec)
        return records

    def run_call(self, case, call, objects):
        r_name = call["function"]
        func = self._function(r_name)
        kwargs, dropped, obj_in = self.tr.kwargs(r_name, call["args"], self.tr.resolver(case, objects))
        returns_object = isinstance(call["result"], dict) and call["result"].get("type") == "sceptre_object"
        if returns_object and call["error"] is None:
            for getter in getters_of(call):
                self._function(getter)
        out = {"dropped": dropped} if dropped else {}
        raised = None
        try:
            with quiet():
                value = func(**kwargs)
        except Exception as e:  # noqa: BLE001 - any exception is the call raising
            raised = f"{type(e).__name__}: {e}"
        if call["error"] is not None:
            if raised:
                return dict(out, status=AGREE, note="raised, as R did")
            return dict(out, status=DIFFER, difference={
                "path": "error", "message": "R raised an error; Python returned without raising",
                "actual": "no error", "expected": _short(call["error"])})
        if raised:
            return dict(out, status=DIFFER, difference={
                "path": "error", "message": "Python raised; R did not", "actual": _short(raised, 200),
                "expected": "no error"})
        if not returns_object:
            return dict(out, **self.compare("result", value, call["result"], None))
        obj = obj_in if value is None else value
        if obj is None:
            return dict(out, status=DIFFER, difference={
                "path": "result", "message": "returned None and received no object",
                "actual": "None", "expected": "an analysis object"})
        objects[call["index"]] = obj
        return dict(out, **self.compare_state(case, call, obj))

    def compare(self, path, value, expected, excluded, getter=None):
        try:
            actual = value if getter else ref.encode(value)
        except (TypeError, ValueError) as e:
            return {"status": DIFFER, "difference": {"path": path, "message": f"cannot be read as an R value: {e}",
                                                      "actual": type(value).__name__, "expected": _short(expected)}}
        a, e = normalize_table(actual), normalize_table(expected)
        gone = []
        if excluded:
            a, _ = without_draws(a, excluded)
            e, gone = without_draws(e, excluded)
        diffs = ref.differences(a, e, self.tolerance, path=path)
        result = {"status": AGREE if not diffs else DIFFER}
        if diffs:
            result["difference"] = dict(first_difference(diffs[0], a, e, self.tolerance), **(
                {"getter": getter} if getter else {}))
        if gone:
            result["not_compared"] = [{"table": path, "columns": gone, "reason": RANDOM_DRAW_NOTE}]
        return result

    def _read(self, obj, spec, cache):
        r_name, extra, reader = spec
        key = (r_name, tuple(sorted(extra.items())))
        if key not in cache:
            args = {"sceptre_object": {"type": "obj"}, **{k: {"type": "raw", "v": v} for k, v in extra.items()}}
            kwargs, _, _ = self.tr.kwargs(r_name, args, lambda v: obj if v["type"] == "obj" else v["v"])
            try:
                with quiet():
                    cache[key] = ("ok", resolve_function(self.module, self.functions[r_name]["python_name"])(**kwargs))
            except Exception as e:  # noqa: BLE001
                cache[key] = ("raised", f"{type(e).__name__}: {e}")
        return cache[key]

    def compare_state(self, case, call, obj):
        strategy = _strategy(case, call["index"])
        compared, not_compared, cache = [], [], {}
        record = call.get("state_after") or {}
        for part, name, expected, spec in _tables_to_read(call):
            path = name if part == "tables" else f"import${name}"
            if spec is None:
                not_compared.append({"table": path, "reason": "no getter is known for it"})
                continue
            got, value = self._read(obj, spec, cache)
            if got == "raised":
                return {"status": DIFFER, "difference": {"path": path, "message": f"{spec[0]} raised",
                                                         "actual": _short(value, 200), "expected": "a table",
                                                         "getter": spec[0]}}
            excluded = draw_exclusions(call, name, strategy)
            try:
                actual = READERS[spec[2]](value)
            except (TypeError, ValueError) as e:
                return {"status": DIFFER, "difference": {"path": path, "message": str(e), "actual":
                                                         type(value).__name__, "expected": "a table",
                                                         "getter": spec[0]}}
            result = self.compare(path, actual, expected, excluded, getter=spec[0])
            not_compared += result.get("not_compared", [])
            if result["status"] != AGREE:
                return dict(result, compared=compared, not_compared=not_compared)
            compared.append(path)
        for matrix in ("response_matrix", "grna_matrix"):
            info = record.get("import", {}).get(matrix)
            if info is None:
                continue
            spec = IMPORT_TABLE_GETTERS[matrix]
            got, value = self._read(obj, spec, cache)
            path = f"import${matrix}$dim"
            actual = ref.encode(np.asarray(getattr(value, "shape", ()), dtype=np.int64)) if got == "ok" else None
            diffs = ref.differences(actual, info["dim"], 0, path=path)
            if diffs:
                return {"status": DIFFER, "compared": compared, "not_compared": not_compared,
                        "difference": dict(first_difference(diffs[0], actual, info["dim"], 0), getter=spec[0])}
            compared.append(path)
        out = {"status": AGREE, "compared": compared}
        if not_compared:
            out["not_compared"] = not_compared
        return out


# --- per function -------------------------------------------------------------

def case_outcome(r_name, records):
    """How a case that calls `r_name` (directly or as a getter) counts for it."""
    involved = [r for r in records if r["function"] == r_name or r_name in r["getters"]]
    if not involved:
        return {"status": "not compared", "reason": "no recorded result in it is read through this function"}
    last = involved[-1]["index"]
    notes = [n for r in involved for n in r.get("not_compared", [])
             if n.get("reason") == RANDOM_DRAW_NOTE and r.get("status") == AGREE]
    for r in records:
        if r["index"] > last:
            break
        if r["status"] == AGREE:
            continue
        diff = r.get("difference", {})
        if r["status"] == DIFFER and (r["function"] == r_name or diff.get("getter") == r_name):
            return {"status": DIFFER, "call": r["index"], "function": r["function"], "difference": diff}
        by = r.get("blocked_by") or {"function": r["function"], "call": r["index"], "status": r["status"]}
        out = {"status": BLOCKED, "blocked_by": by}
        if r.get("reason"):
            out["reason"] = r["reason"]
        return out
    out = {"status": AGREE}
    if notes:
        out["not_compared"] = notes
    return out


def aggregate(mirror, gate, coverage, results):
    """Per mirrored function (by R name): its signature, status, summary and the cases."""
    functions = {}
    for fn in mirror["functions"]:
        r_name = fn["r_name"]
        cases = coverage[r_name]["cases"]
        entry = {"python_name": fn["python_name"], "signature": gate.get(r_name, "not checked"),
                 "n_cases": len(cases)}
        if not cases:
            entry.update(status="no cases", summary="0 cases")
        elif entry["signature"] != "matching":
            entry.update(status="waiting", summary=WAITING)
        else:
            outcomes = [dict(case_outcome(r_name, results[c]), case=c) for c in cases if c in results]
            n = {s: sum(o["status"] == s for o in outcomes) for s in (AGREE, DIFFER, BLOCKED, "not compared")}
            compared = n[AGREE] + n[DIFFER]
            status = "differ" if n[DIFFER] else "agree" if compared else "blocked" if n[BLOCKED] else "not compared"
            summary = f"{n[AGREE]} of {compared} agree" if compared else "0 compared"
            if n[BLOCKED]:
                summary += f", {n[BLOCKED]} blocked"
            draws = {}
            for x in (x for o in outcomes for x in o.get("not_compared", [])):
                draws.setdefault(x["table"], [])
                draws[x["table"]] += [c for c in x["columns"] if c not in draws[x["table"]]]
            entry.update(status=status, summary=summary, compared=compared, agree=n[AGREE], differ=n[DIFFER],
                         blocked=n[BLOCKED], not_compared_cases=n["not compared"],
                         cases=[o for o in outcomes if o["status"] != AGREE],
                         random_draws={"note": RANDOM_DRAW_NOTE, "tables": draws,
                                       "cases": [o["case"] for o in outcomes if o.get("not_compared")]}
                         if draws else None)
        functions[r_name] = entry
    return functions


# --- the signature gate -------------------------------------------------------

def gate_from_report(path, mirror):
    """{R name: signature status} from check_signatures.py's text or JSON report."""
    text = Path(path).read_text()
    if Path(path).suffix == ".json":
        return {fn["r_name"]: fn["status"] for fn in json.loads(text)["functions"]}
    _, results, _ = build_page_data.parse_report(text)
    by_python = {fn["python_name"]: fn["r_name"] for fn in mirror["functions"]}
    return {by_python[name]: ("matching" if "matching" in r["status"] else ", ".join(r["status"]))
            for name, r in results.items() if name in by_python}


def gate_from_check(module, mirror, group):
    """{R name: signature status}, checking the signatures here with check_signatures.py."""
    gate = {}
    for fn in mirror["functions"]:
        if not check_signatures.function_in_group(fn, group) or fn["status"] not in ("port", "counterpart"):
            gate[fn["r_name"]] = "not checked"
            continue
        status = check_signatures.check_function(module, fn, group)["status"]
        gate[fn["r_name"]] = "matching" if status == "present" else status
    return gate


def module_source(name):
    """Where module `name` comes from: location, and its git branch, commit and changes if it is a checkout."""
    try:
        spec = importlib.util.find_spec(name)
    except ValueError:  # a module made in memory
        return None
    if spec is None or not spec.origin:
        return None
    folder = Path(spec.origin).parent

    def git(*args):
        out = subprocess.run(["git", "-C", str(folder), *args], capture_output=True, text=True)
        return out.stdout.strip() if out.returncode == 0 else None

    commit = git("rev-parse", "--short", "HEAD")
    return {"location": str(folder), "commit": commit,
            "branch": git("rev-parse", "--abbrev-ref", "HEAD") if commit else None,
            "uncommitted_changes": bool(git("status", "--porcelain", "--untracked-files=no")) if commit else None}


# --- reports ------------------------------------------------------------------

def json_report(args, module, manifest, gate_source, case_results, functions, files):
    """The report as a JSON-ready dict.

    `cases` has one entry per replayed case with `calls`: each call's `index`,
    `function`, `getters` (the getters its tables are read with), `status`
    (agree, differ, waiting on signature, not replayable or blocked) and, as
    they apply, `difference` ({path, message, actual, expected, getter}),
    `blocked_by` ({function, call, status}), `reason`, `dropped` (R arguments
    that only say how a call runs), `compared` and `not_compared`.
    `functions` has one entry per mirrored function, by R name: `signature`,
    `status` (waiting, agree, differ, blocked, not compared or no cases),
    `summary`, `n_cases` and, for a function whose signature matches,
    `compared`, `agree`, `differ`, `blocked`, the `cases` that do not agree,
    and `random_draws`.
    """
    calls = [c for r in case_results.values() for c in r]
    with_results = [f for f in functions.values() if f.get("compared")]
    return {
        "format": "pysceptre-results-report/1",
        "module": {"name": args.module, "version": getattr(module, "__version__", None), "label": args.label,
                   **{k: v for k, v in (module_source(args.module) or {}).items() if k != "location"}},
        "reference": {"format": manifest.get("format"), "sceptre_version": manifest.get("sceptre_version"),
                      "sceptre_commit": manifest.get("sceptre_commit")},
        "signatures": gate_source,
        "tolerance": args.tolerance,
        "random_draws": {"note": RANDOM_DRAW_NOTE, "sources": {k: {kk: list(vv) for kk, vv in v.items()}
                                                              for k, v in RANDOM_DRAWS.items()},
                         "bonferroni_selected": list(BONFERRONI_SELECTED)},
        "summary": {
            "cases": len(case_results),
            "cases_replayed": sum(any(c["status"] not in (WAITING, BLOCKED) for c in r)
                                  for r in case_results.values()),
            "calls": {s: sum(c["status"] == s for c in calls) for s in (AGREE, DIFFER, WAITING, NOT_REPLAYABLE,
                                                                       BLOCKED)},
            "functions_compared": len(with_results),
            "functions_agree_on_every_case": sum(f["differ"] == 0 for f in with_results),
        },
        "cases": [{"case": name, "file": files.get(name), "calls": recs} for name, recs in case_results.items()],
        "functions": functions,
    }


def text_report(report):
    m, s = report["module"], report["summary"]
    where = f", {m['branch']} @ {m['commit']}" if m.get("commit") else ""
    out = ["pysceptre results check",
           f"reference: sceptre {report['reference']['sceptre_version']} cases "
           f"(commit {str(report['reference']['sceptre_commit'])[:9]}), tolerance {report['tolerance']:g}",
           f"module: {m['name']} {m.get('version') or ''}{where}" + (f" ({m['label']})" if m.get("label") else ""),
           f"signatures: {report['signatures']}", ""]
    calls = s["calls"]
    out.append(f"summary: {s['cases']} cases, {s['cases_replayed']} replayed; calls: "
               + ", ".join(f"{v} {k}" for k, v in calls.items())
               + f"; {s['functions_agree_on_every_case']} of {s['functions_compared']} functions compared "
               "agree on every compared case")
    out += ["", "FUNCTIONS"]
    for r_name, f in report["functions"].items():
        if f["status"] == "no cases":
            continue
        out.append(f"  {r_name}: {f['n_cases']} case{'' if f['n_cases'] == 1 else 's'}, {f['summary']}")
        for o in f.get("cases", []):
            if o["status"] == DIFFER:
                d = o["difference"]
                out.append(f"      differ  : {o['case']} (call {o['call']}, {o['function']}): {d['path']}: "
                           f"{d['message']}; actual {d['actual']}, expected {d['expected']}")
            elif o["status"] == BLOCKED:
                b = o["blocked_by"]
                out.append(f"      blocked : {o['case']} by {b['function']} (call {b['call']}, {b['status']})"
                           + (f": {o['reason']}" if o.get("reason") else ""))
        if f.get("random_draws"):
            tables = f["random_draws"]["tables"]
            out.append(f"      {f['random_draws']['note']}: "
                       + "; ".join(f"{t}: {', '.join(c)}" for t, c in tables.items()))
    unreplayable = [(c["case"], x) for c in report["cases"] for x in c["calls"] if x["status"] == NOT_REPLAYABLE]
    out += ["", f"NOT REPLAYABLE ({len(unreplayable)})"]
    out += [f"  {case} call {x['index']} ({x['function']}): {x['reason']}" for case, x in unreplayable]
    return "\n".join(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--module", default="pysceptre")
    parser.add_argument("--reference", default=str(HERE.parent / "reference-results"),
                        help="folder of the reference results (default: ../reference-results)")
    parser.add_argument("--mirror", default=str(HERE / "mirror.json"))
    parser.add_argument("--signatures", metavar="REPORT", default=None,
                        help="check_signatures.py's report (text or .json); without it the check is run here")
    parser.add_argument("--group", choices=["1", "2", "all"], default="1",
                        help="group for the signature check run here (default 1)")
    parser.add_argument("--extdata", metavar="DIR", default=None,
                        help="sceptre's inst/extdata folder, for the cases that import files")
    parser.add_argument("--tolerance", type=float, default=TOLERANCE)
    parser.add_argument("--label", default=None, help="text describing the checked pysceptre")
    parser.add_argument("--cases", nargs="+", metavar="NAME", help="replay only these cases")
    parser.add_argument("--json", default=None, metavar="PATH", help="also write the report as JSON to PATH")
    args = parser.parse_args(argv)

    mirror = json.loads(Path(args.mirror).read_text())
    module = importlib.import_module(args.module)
    if args.signatures:
        gate, gate_source = gate_from_report(args.signatures, mirror), f"report {Path(args.signatures).name}"
    else:
        gate, gate_source = gate_from_check(module, mirror, args.group), \
            f"checked here with check_signatures.py, group {args.group}"
    manifest = ref.read_manifest(args.reference)
    coverage = build_page_data.coverage(mirror, args.reference)
    translator = Translator(mirror, args.extdata, manifest.get("inputs", {}).get("extdata"))
    runner = Runner(module, mirror, gate, translator, args.tolerance)

    entries = [e for e in manifest["cases"] if e["case"] in coverage["files"]]
    if args.cases:
        entries = [e for e in entries if e["case"] in args.cases]
    results = {}
    for entry in entries:
        results[entry["case"]] = runner.run_case(ref.read_case(ref.case_file(args.reference, entry)))
    if args.cases:
        coverage["functions"] = {k: dict(v, cases=[c for c in v["cases"] if c in results])
                                 for k, v in coverage["functions"].items()}
    functions = aggregate(mirror, gate, coverage["functions"], results)
    report = json_report(args, module, manifest, gate_source, results, functions, coverage["files"])
    print(text_report(report))
    if args.json:
        Path(args.json).write_text(json.dumps(report, indent=1) + "\n")
    return 1 if report["summary"]["calls"][DIFFER] else 0


if __name__ == "__main__":
    sys.exit(main())
