"""Read sceptre's reference results in Python and compare values with them.

The files in this folder hold typed JSON values (see README.md). This module
turns them into numpy, pandas and scipy objects and back, and compares two
typed JSON trees with the rule sceptre's R side uses, except that a missing
number may be NaN or NA (see differences()).

    import reference as ref
    case = ref.read_case("workflow/workflow_low_nt_perm.json")
    table = ref.decode(case["observation"]["value"]["tables"]["discovery_result"])
    ref.differences(ref.encode(my_value), expected_json, tolerance=1e-8)

decode() gives:

- `double`: a float64 array. R's NA is a NaN carrying R's NA bits (`NA`,
  test with is_na()); "NaN", "Inf" and "-Inf" are the float values.
- `integer`, `logical`, `character`: an int32, bool or str array; with NA
  (null), a pandas nullable array (`Int32`, `boolean`, `string`) holding pd.NA.
- names: a pandas Series indexed by the names. dim: an array of that shape
  (R stores it column-major). dimnames and other attributes, which numpy has
  no place for: an Annotated holding the value and those fields as typed JSON.
- `factor`: a pandas Categorical.
- `table`: a DataFrame in R's column order. Character row names become the
  index; integer row names r become the labels r - 1 (R's default 1..n is a
  RangeIndex). A class other than data.frame is kept in df.attrs["r_class"].
- `matrix`: a scipy.sparse matrix: CSC for dgCMatrix and dense matrices, CSR
  for dgRMatrix, COO for dgTMatrix (stored entries kept as written, so
  duplicates sum). The instance carries `rownames`, `colnames` and `r_class`.
- `formula`: a Formula, which is a str.
- `input`, `sceptre_object`: a Reference, the JSON object unchanged.
- `list`: an RList, a list with `names`.
- JSON objects and arrays: dicts and lists of decoded values.

encode() is the inverse, and also takes plain Python results: numbers, bools
and strings become length-one vectors, a default RangeIndex means no names or
R's default row names, a CSC/CSR/COO matrix without `r_class` becomes a
dgCMatrix/dgRMatrix/dgTMatrix, and pandas missing values (pd.NA, None) become
NA. A plain NaN is R's NaN, not NA; pass nan_as_na=True to write every NaN as
NA.

Standard library, numpy, pandas and scipy only.
"""

import gzip
import json
import numbers
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

# R's NA_real_: a NaN whose low word is 1954.
_NA_BITS = np.uint64(0x7FF00000000007A2)
NA = np.array([_NA_BITS], dtype=np.uint64).view(np.float64)[0]

_VECTOR_TYPES = ("double", "integer", "logical", "character")
_EXTRA_FIELDS = ("names", "dim", "dimnames", "attributes")


class Formula(str):
    """An R formula, as its text."""


class Reference(dict):
    """An `input` or `sceptre_object` reference, the JSON object unchanged."""


class RList(list):
    """An R list whose names are duplicated, empty or include `type`."""

    def __init__(self, values, names):
        super().__init__(values)
        self.names = list(names)


class Annotated:
    """An R vector with fields numpy has no place for.

    `value` is the decoded vector (names and dim applied); `fields` holds the
    rest (`dimnames`, `attributes`) as typed JSON.
    """

    def __init__(self, value, fields):
        self.value = value
        self.fields = dict(fields)

    def __repr__(self):
        return f"Annotated({self.value!r}, fields={sorted(self.fields)})"


# --- files --------------------------------------------------------------------

def read_case(path):
    """Read a case file, .json or .json.gz."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def read_manifest(folder):
    """Read manifest.json in the reference-results folder."""
    with open(Path(folder) / "manifest.json", encoding="utf-8") as f:
        return json.load(f)


def case_file(folder, entry):
    """The file of a manifest entry: its `file`, else <group>/<case>.json or .json.gz."""
    folder = Path(folder)
    if entry.get("file"):
        return folder / entry["file"]
    for suffix in (".json", ".json.gz"):
        path = folder / entry["group"] / (entry["case"] + suffix)
        if path.exists():
            return path
    raise FileNotFoundError(f"no file for case {entry['case']}")


def state_after(case, index):
    """The analysis object's state after call `index` (from 1), as typed JSON.

    Applies each call's `state_after` changes along the `changes_from` chain.
    Returns {part: {name: value}} for the parts recorded (`tables`,
    `internal`, `import`), or None if the call has no `state_after`.
    """
    calls = {c["index"]: c for c in case["calls"]}
    record = calls[index].get("state_after")
    if record is None:
        return None
    previous = record.get("changes_from")
    state = state_after(case, previous) if previous is not None else {}
    state = {part: dict(values) for part, values in (state or {}).items()}
    for removed in record.get("removed", []):
        part, name = removed.split(".", 1)
        state.get(part, {}).pop(name, None)
    for part, values in record.items():
        if part not in ("changes_from", "removed"):
            state.setdefault(part, {}).update(values)
    return state


# --- decoding -----------------------------------------------------------------

def is_na(x):
    """Elementwise: is this R's NA (a NaN with R's NA bits, or a pandas missing value)?"""
    arr = np.asarray(x)
    if arr.dtype == np.float64:
        return np.isnan(arr) & ((arr.view(np.uint64) & np.uint64(0xFFFFFFFF)) == np.uint64(1954))
    return np.asarray(pd.isna(x))


def _double(values):
    out = np.empty(len(values), dtype=np.float64)
    for k, e in enumerate(values):
        out[k] = NA if e == "NA" or e is None else float(e)
    return out


def _atomic(t, values):
    """A typed vector's values as a 1-D numpy array, or a pandas nullable array with NA."""
    if t == "double":
        return _double(values)
    has_na = any(e is None for e in values)
    if t == "integer":
        return pd.array(values, dtype="Int32") if has_na else np.array(values, dtype=np.int32)
    if t == "logical":
        return pd.array(values, dtype="boolean") if has_na else np.array(values, dtype=bool)
    return pd.array(values, dtype=pd.StringDtype()) if has_na else np.array(values, dtype=str)


def _vector(v):
    t, values = v["type"], v["values"]
    base = _atomic(t, values)
    if "dim" in v:
        shape = tuple(v["dim"])
        if isinstance(base, np.ndarray):
            value = base.reshape(shape, order="F")
        else:
            mask = np.asarray(base.isna()).reshape(shape, order="F")
            fill = {"integer": 0, "logical": False, "character": ""}[t]
            data = np.asarray(base.to_numpy(dtype=object, na_value=fill).tolist(),
                              dtype={"integer": np.int32, "logical": bool, "character": str}[t])
            value = np.ma.masked_array(data.reshape(shape, order="F"), mask=mask)
    elif "names" in v:
        value = pd.Series(base, index=pd.Index(v["names"], dtype=object), copy=False)
    else:
        value = base
    fields = {k: v[k] for k in ("dimnames", "attributes") if k in v}
    return Annotated(value, fields) if fields else value


def _column(v):
    """A table column: like a vector, but character columns are always pandas strings."""
    if v["type"] == "character" and not any(k in v for k in _EXTRA_FIELDS):
        return pd.array(v["values"], dtype=pd.StringDtype())
    return decode(v)


def _row_index(row_names):
    t, values = row_names["type"], row_names["values"]
    if t == "integer" and len(values) == 2 and values[0] is None and values[1] is not None and values[1] < 0:
        return pd.RangeIndex(-values[1]), True
    if t == "integer":
        if values == list(range(1, len(values) + 1)):
            return pd.RangeIndex(len(values)), False
        return pd.Index(np.array(values, dtype=np.int64) - 1), False
    return pd.Index(values, dtype=object), False


def _table(v):
    columns = {name: _column(v["columns"][name]) for name in v["names"]}
    index, compact = _row_index(v["row_names"])
    df = pd.DataFrame(columns, index=index) if columns else pd.DataFrame(index=index)
    if v["class"] != ["data.frame"]:
        df.attrs["r_class"] = v["class"]
    if compact:
        df.attrs["r_compact_row_names"] = True
    return df


def _matrix(v):
    x = decode(v["x"])
    if not isinstance(x, np.ndarray):
        raise ValueError("a matrix with integer or logical NA entries cannot be held by scipy.sparse")
    shape = tuple(v["dim"])
    coo = sp.coo_matrix((x, (np.asarray(v["i"], dtype=np.int64), np.asarray(v["j"], dtype=np.int64))),
                        shape=shape)
    kind = v["class"][0] if v["class"] else ""
    if kind.endswith("TMatrix"):
        m = coo
    elif kind.endswith("RMatrix"):
        m = coo.tocsr()
    else:
        m = coo.tocsc()
    m.rownames, m.colnames, m.r_class = v["rownames"], v["colnames"], list(v["class"])
    return m


def decode(value):
    """A typed JSON value (or a tree of them) as Python objects; see the module docstring."""
    if isinstance(value, list):
        return [decode(x) for x in value]
    if not isinstance(value, dict):
        return value
    t = value.get("type")
    if not isinstance(t, str):
        return {k: decode(x) for k, x in value.items()}
    if t in _VECTOR_TYPES:
        return _vector(value)
    if t == "factor":
        return pd.Categorical(value["values"], categories=pd.Index(value["levels"], dtype=object))
    if t == "table":
        return _table(value)
    if t == "matrix":
        return _matrix(value)
    if t == "formula":
        return Formula(value["value"])
    if t in ("input", "sceptre_object"):
        return Reference(value)
    if t == "list":
        return RList([decode(x) for x in value["values"]], value["names"])
    raise ValueError(f"unknown value type {t!r}")


# --- encoding -----------------------------------------------------------------

def _double_json(arr, mask, nan_as_na):
    arr = np.asarray(arr, dtype=np.float64)
    na = is_na(arr) | mask
    out = []
    for e, missing in zip(arr.tolist(), na.tolist()):
        if missing or (nan_as_na and e != e):
            out.append("NA")
        elif e != e:
            out.append("NaN")
        elif e in (float("inf"), float("-inf")):
            out.append("Inf" if e > 0 else "-Inf")
        elif e.is_integer() and abs(e) < 1e15:
            out.append(int(e))  # as R writes it
        else:
            out.append(e)
    return out


def _missing(e):
    return e is None or e is pd.NA or (isinstance(e, float) and e != e)


def _infer_object(items):
    present = [e for e in items if not _missing(e)]
    if not present:
        return "logical"
    if all(isinstance(e, str) for e in present):
        return "character"
    if all(isinstance(e, (bool, np.bool_)) for e in present):
        return "logical"
    if all(isinstance(e, numbers.Integral) and not isinstance(e, (bool, np.bool_)) for e in present):
        return "integer"
    if all(isinstance(e, numbers.Real) and not isinstance(e, (bool, np.bool_)) for e in present):
        return "double"
    raise TypeError("an object array mixing types cannot be encoded as an R vector")


def _typed(x, nan_as_na=False):
    """(type, values) of a 1-D numpy array, masked array or pandas array."""
    if isinstance(x, pd.api.extensions.ExtensionArray):
        mask = np.asarray(pd.isna(x), dtype=bool)
        dtype = x.dtype
        if pd.api.types.is_bool_dtype(dtype):
            t = "logical"
        elif pd.api.types.is_integer_dtype(dtype):
            t = "integer"
        elif pd.api.types.is_float_dtype(dtype):
            t = "double"
        elif pd.api.types.is_string_dtype(dtype):
            t = "character"
        else:
            raise TypeError(f"cannot encode a pandas array of dtype {dtype}")
        if t == "double":
            data = x.to_numpy(dtype=np.float64, na_value=np.nan)
            return t, _double_json(data, mask, nan_as_na)
        items = x.to_numpy(dtype=object, na_value=None).tolist()
    else:
        mask = np.ma.getmaskarray(x) if np.ma.isMaskedArray(x) else np.zeros(len(x), dtype=bool)
        arr = np.ma.getdata(x)
        kind = arr.dtype.kind
        if kind == "f":
            return "double", _double_json(arr, mask, nan_as_na)
        items = arr.tolist()
        if kind == "b":
            t = "logical"
        elif kind in "iu":
            t = "integer"
        elif kind in "US":
            t = "character"
        elif kind == "O":
            t = _infer_object([e for e, m in zip(items, mask.tolist()) if not m])
            if t == "double":
                floats = np.array([np.nan if _missing(e) else float(e) for e in items], dtype=np.float64)
                return t, _double_json(floats, mask | np.array([e is None or e is pd.NA for e in items], dtype=bool),
                                       nan_as_na)
        else:
            raise TypeError(f"cannot encode a numpy array of dtype {arr.dtype}")
    convert = {"logical": bool, "integer": int, "character": str}[t]
    values = [None if (m or _missing(e)) else convert(e) for e, m in zip(items, mask.tolist())]
    return t, values


def _default_range(index):
    return isinstance(index, pd.RangeIndex) and index.start == 0 and index.step == 1


def _labels(index):
    return [None if _missing(e) else str(e) for e in index.tolist()]


def _factor(cat, names=None):
    cat = pd.Categorical(cat)
    labels = [str(c) for c in cat.categories.tolist()]
    out = {"type": "factor", "levels": labels,
           "values": [None if code < 0 else labels[code] for code in cat.codes.tolist()]}
    if names is not None:
        out["names"] = names
    return out


def _vector_json(values, nan_as_na, names=None, dim=None):
    t, vals = _typed(values, nan_as_na)
    out = {"type": t, "values": vals}
    if names is not None:
        out["names"] = names
    if dim is not None:
        out["dim"] = [int(d) for d in dim]
    return out


def _series(s, nan_as_na):
    names = None if _default_range(s.index) else _labels(s.index)
    if isinstance(s.dtype, pd.CategoricalDtype):
        return _factor(s.array, names)
    values = s.to_numpy() if isinstance(s.dtype, np.dtype) else s.array
    return _vector_json(values, nan_as_na, names=names)


def _row_names(df):
    index = df.index
    if df.attrs.get("r_compact_row_names"):
        return {"type": "integer", "values": [None, -len(index)]}
    if isinstance(index, pd.RangeIndex) or pd.api.types.is_integer_dtype(index.dtype):
        return {"type": "integer", "values": [int(e) + 1 for e in index.tolist()]}
    return {"type": "character", "values": _labels(index)}


def _table_json(df, nan_as_na):
    columns = {}
    for name in df.columns:
        col = df[name]
        if isinstance(col, pd.DataFrame):
            raise ValueError(f"duplicate column name {name!r}")
        columns[str(name)] = _series(col.reset_index(drop=True), nan_as_na)
    return {"type": "table", "class": df.attrs.get("r_class", ["data.frame"]),
            "names": [str(n) for n in df.columns], "row_names": _row_names(df), "columns": columns}


def _matrix_json(m):
    fmt = m.format
    if fmt not in ("csc", "csr", "coo"):
        m, fmt = m.tocsc(), "csc"
    data_kind = m.dtype.kind
    cls = getattr(m, "r_class", None)
    if not cls:
        prefix = "l" if data_kind == "b" else "d"
        cls = [prefix + {"csc": "gCMatrix", "csr": "gRMatrix", "coo": "gTMatrix"}[fmt]]
    coo = m if fmt == "coo" else m.tocoo()
    x = np.asarray(coo.data)
    if cls[0] != "matrix":
        x = x.astype(bool) if cls[0].startswith("l") else x.astype(np.float64)
    return {"type": "matrix", "class": list(cls), "dim": [int(d) for d in m.shape],
            "rownames": getattr(m, "rownames", None), "colnames": getattr(m, "colnames", None),
            "i": [int(e) for e in coo.row.tolist()], "j": [int(e) for e in coo.col.tolist()],
            "x": _vector_json(x, False)}


_KEY_ORDER = ("type", "levels", "values", "names", "dim", "dimnames", "attributes")


def encode(value, nan_as_na=False):
    """A Python value as typed JSON, the inverse of decode(); see the module docstring."""
    if value is None:
        return None
    if isinstance(value, Reference):
        return dict(value)
    if isinstance(value, Formula):
        return {"type": "formula", "value": str(value)}
    if isinstance(value, RList):
        return {"type": "list", "names": list(value.names), "values": [encode(x, nan_as_na) for x in value]}
    if isinstance(value, Annotated):
        out = {**encode(value.value, nan_as_na), **value.fields}
        return {k: out[k] for k in sorted(out, key=lambda k: _KEY_ORDER.index(k) if k in _KEY_ORDER else 99)}
    if isinstance(value, pd.DataFrame):
        return _table_json(value, nan_as_na)
    if isinstance(value, pd.Series):
        return _series(value, nan_as_na)
    if isinstance(value, pd.Categorical):
        return _factor(value)
    if isinstance(value, pd.Index):
        return encode(pd.Series(value, copy=False), nan_as_na)
    if isinstance(value, pd.api.extensions.ExtensionArray):
        return _vector_json(value, nan_as_na)
    if sp.issparse(value):
        return _matrix_json(value)
    if isinstance(value, np.ndarray):
        if value.ndim == 0:
            return encode(value.item(), nan_as_na)
        if value.ndim == 1:
            return _vector_json(value, nan_as_na)
        flat = value.ravel(order="F") if not np.ma.isMaskedArray(value) else np.ma.ravel(value, order="F")
        return _vector_json(flat, nan_as_na, dim=value.shape)
    if value is pd.NA:
        return {"type": "logical", "values": [None]}
    if isinstance(value, (bool, np.bool_, numbers.Real, str)):
        return _vector_json(np.array([value], dtype=object if isinstance(value, str) else None), nan_as_na)
    if isinstance(value, dict):
        return {str(k): encode(x, nan_as_na) for k, x in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(x, nan_as_na) for x in value]
    raise TypeError(f"cannot encode a {type(value).__name__}")


# --- comparing ----------------------------------------------------------------

def _is_double(x):
    return isinstance(x, dict) and x.get("type") == "double"


def _names(x):
    return list(x.keys()) if isinstance(x, dict) else None


def _identical(a, b):
    if isinstance(a, (dict, list)) or isinstance(b, (dict, list)):
        return False
    if isinstance(a, bool) or isinstance(b, bool):
        return type(a) is type(b) and a == b
    if isinstance(a, numbers.Number) and isinstance(b, numbers.Number):
        return a == b
    return type(a) is type(b) and a == b


def _special(e, nan_is_na):
    if nan_is_na and (e is None or e in ("NA", "NaN")):
        return "missing"
    if isinstance(e, str):
        return e
    if e is None:
        return "null"
    return "finite"


def _double_differences(actual, expected, tolerance, path, nan_is_na):
    actual = actual if isinstance(actual, list) else ([] if actual is None else [actual])
    expected = expected if isinstance(expected, list) else ([] if expected is None else [expected])
    if len(actual) != len(expected):
        return [f"{path}: length differs"]
    if [_special(e, nan_is_na) for e in actual] != [_special(e, nan_is_na) for e in expected]:
        return [f"{path}: NA/NaN/Inf pattern differs"]
    finite = [_special(e, nan_is_na) == "finite" for e in expected]
    a = np.array([float(e) for e, f in zip(actual, finite) if f], dtype=np.float64)
    e = np.array([float(x) for x, f in zip(expected, finite) if f], dtype=np.float64)
    gap = np.abs(a - e)
    allowed = np.where((e == 0) & (tolerance > 0), 1e-12, tolerance * np.abs(e))
    bad = gap > allowed
    if not bad.any():
        return []
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(bad, gap / allowed, -np.inf)
    worst = int(np.argmax(ratio))
    return [f"{path}: {int(bad.sum())} value(s) differ (worst: actual {a[worst]:.17g}, expected {e[worst]:.17g})"]


def differences(actual, expected, tolerance, path="case", nan_is_na=True):
    """Differences between two typed JSON trees, as readable paths (empty if they agree).

    A `double` vector agrees when its missing and Inf positions match and every
    finite element has |actual - expected| <= tolerance * |expected| (an
    expected exact 0 allows |actual| <= 1e-12, unless tolerance is 0).
    Everything else (types, names and their order, dims, lengths, strings,
    other numbers) must be identical. This is reference_differences() in
    sceptre's tools/consistency/export.R, with one exception: in a `double`
    vector, NA and NaN are both a missing number and match each other, because
    Python marks a missing number with NaN where R uses NA. Missing values of
    other types (null) must still be missing on both sides. nan_is_na=False
    keeps them apart, as the R side does.
    """
    if _is_double(expected) and _is_double(actual):
        keys = list(actual) + [k for k in expected if k not in actual]
        out = []
        for k in keys:
            if k != "values":
                out += differences(actual.get(k), expected.get(k), tolerance, f"{path}${k}", nan_is_na)
        return out + _double_differences(actual.get("values"), expected.get("values"), tolerance,
                                         f"{path}$values", nan_is_na)
    if isinstance(expected, (dict, list)) and isinstance(actual, (dict, list)):
        if _names(actual) != _names(expected):
            return [f"{path}: names differ"]
        if len(actual) != len(expected):
            return [f"{path}: length differs"]
        out = []
        if isinstance(expected, dict):
            for k in expected:
                out += differences(actual[k], expected[k], tolerance, f"{path}${k}", nan_is_na)
        else:
            for k, (a, e) in enumerate(zip(actual, expected), start=1):
                out += differences(a, e, tolerance, f"{path}[[{k}]]", nan_is_na)
        return out
    return [] if _identical(actual, expected) else [f"{path}: value differs"]
