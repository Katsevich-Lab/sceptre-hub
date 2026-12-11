"""Tests of reference.py: run with python -m pytest reference-results/test_reference.py"""

import gzip
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reference as ref  # noqa: E402

CASE_FILES = sorted(
    ref.case_file(HERE, entry) for entry in ref.read_manifest(HERE)["cases"]
)


def values_of(case):
    """Every typed value tree of a case, by name."""
    parts = {"observation": case["observation"], "internal": case["internal"], "inputs": case["inputs"]}
    for call in case["calls"]:
        parts[f"calls[{call['index']}].args"] = call["args"]
        parts[f"calls[{call['index']}].result"] = call["result"]
        state = call.get("state_after")
        if state is not None:
            parts[f"calls[{call['index']}].state_after"] = {
                k: v for k, v in state.items() if k not in ("changes_from", "removed")}
    return parts


def test_case_files_exist():
    assert CASE_FILES, "no case files next to test_reference.py"
    assert len(set(CASE_FILES)) == len(CASE_FILES), "duplicate case paths"
    for path in CASE_FILES:
        assert path.is_file()


@pytest.mark.parametrize("path", CASE_FILES, ids=lambda p: p.name)
def test_decode_encode_reproduces_the_file(path):
    case = ref.read_case(path)
    for name, value in values_of(case).items():
        again = ref.encode(ref.decode(value))
        assert ref.differences(again, value, 0, name) == []
        assert json.dumps(again) == json.dumps(value), name


def test_read_case_gz(tmp_path):
    source = next(p for p in CASE_FILES if p.suffix == ".json")
    target = tmp_path / (source.name + ".gz")
    with open(source, "rb") as f, gzip.open(target, "wb") as g:
        shutil.copyfileobj(f, g)
    assert ref.read_case(target) == ref.read_case(source)


@pytest.mark.parametrize("path", [p for p in CASE_FILES if p.parent.name == "workflow"], ids=lambda p: p.name)
def test_state_after_ends_at_the_observed_tables(path):
    case = ref.read_case(path)
    last = [c["index"] for c in case["calls"] if "state_after" in c][-1]
    state = ref.state_after(case, last)
    tables = case["observation"]["value"]["tables"]
    for name, expected in tables.items():
        assert ref.differences(state["tables"][name], expected, 0, name) == []


def test_decode_types():
    case = ref.read_case(HERE / "workflow" / "workflow_low_nt_perm.json")
    tables = ref.decode(case["observation"]["value"]["tables"])
    discovery = tables["discovery_result"]
    assert isinstance(discovery, pd.DataFrame)
    assert list(discovery.columns) == case["observation"]["value"]["tables"]["discovery_result"]["names"]
    covariates = tables["cell_covariates"]
    assert covariates.index[0] == "cell_1"
    matrix = ref.decode(case["inputs"]["import_data.response_matrix"])
    assert sp.issparse(matrix) and matrix.rownames is not None


# --- the tolerance rule -------------------------------------------------------

def dbl(*values):
    return {"type": "double", "values": list(values)}


def test_relative_tolerance():
    assert ref.differences(dbl(1 + 1e-9), dbl(1), 1e-8) == []
    assert ref.differences(dbl(1 + 1e-7), dbl(1), 1e-8) != []
    assert ref.differences(dbl(1e-25 * (1 + 1e-9)), dbl(1e-25), 1e-8) == []
    assert ref.differences(dbl(1e-14), dbl(1e-25), 1e-8) != []


def test_expected_zero():
    assert ref.differences(dbl(1e-13), dbl(0), 1e-8) == []
    assert ref.differences(dbl(1e-11), dbl(0), 1e-8) != []
    assert ref.differences(dbl(1e-13), dbl(0), 0) != []
    assert ref.differences(dbl(0), dbl(0), 0) == []


def test_missing_value_patterns():
    assert ref.differences(dbl("NA", 1), dbl("NA", 1 + 1e-10), 1e-8) == []
    # a missing number may be NaN in Python and NA in R; nan_is_na=False is R's rule
    assert ref.differences(dbl("NaN", 1), dbl("NA", 1), 1e-8) == []
    assert ref.differences({"x": [dbl("NaN")]}, {"x": [dbl("NA")]}, 1e-8) == []
    assert ref.differences(dbl("NaN", 1), dbl("NA", 1), 1e-8, nan_is_na=False) == ["case$values: NA/NaN/Inf pattern differs"]
    assert ref.differences(dbl("NaN", 1), dbl(0, 1), 1e-8) == ["case$values: NA/NaN/Inf pattern differs"]
    assert ref.differences(dbl("NaN"), dbl("Inf"), 1e-8) == ["case$values: NA/NaN/Inf pattern differs"]
    assert ref.differences({"type": "integer", "values": [None]}, {"type": "integer", "values": [0]}, 0) \
        == ["case$values[[1]]: value differs"]
    assert ref.differences(dbl(1, 2), dbl("Inf", 2), 1e-8) == ["case$values: NA/NaN/Inf pattern differs"]
    assert ref.differences(dbl(1, 2), dbl(1, 2, 3), 1e-8) == ["case$values: length differs"]


def test_message_names_the_worst_value():
    out = ref.differences({"p": dbl(1.1, 2, 3.5)}, {"p": dbl(1, 2, 3)}, 1e-8, "case$x")
    assert out == ["case$x$p$values: 2 value(s) differ (worst: actual 3.5, expected 3)"]


def test_everything_else_identical():
    integer = {"type": "integer", "values": [1, 2]}
    assert ref.differences(integer, dbl(1, 2), 1e-8) == ["case$type: value differs"]
    assert ref.differences({"type": "logical", "values": [True]}, {"type": "logical", "values": [1]}, 1) \
        == ["case$values[[1]]: value differs"]
    assert ref.differences({"b": 1, "a": 2}, {"a": 2, "b": 1}, 1) == ["case: names differ"]
    assert ref.differences([1, 2], [1], 1) == ["case: length differs"]
    assert ref.differences({}, [], 1) == ["case: names differ"]
    named = {"type": "double", "values": [1], "names": ["a"]}
    assert ref.differences({**named, "names": ["b"]}, named, 1) == ["case$names[[1]]: value differs"]


# --- encoding Python results --------------------------------------------------

def test_encode_python_table():
    df = pd.DataFrame({"g": ["a", None], "n": np.array([1, 2], dtype=np.int64),
                       "p": [0.5, np.nan], "q": pd.array([0.5, None], dtype="Float64"),
                       "ok": [True, False], "f": pd.Categorical(["x", "y"])})
    out = ref.encode(df)
    assert out["class"] == ["data.frame"]
    assert out["row_names"] == {"type": "integer", "values": [1, 2]}
    cols = out["columns"]
    assert cols["g"] == {"type": "character", "values": ["a", None]}
    assert cols["n"] == {"type": "integer", "values": [1, 2]}
    assert cols["p"] == {"type": "double", "values": [0.5, "NaN"]}
    assert cols["q"] == {"type": "double", "values": [0.5, "NA"]}
    assert cols["ok"] == {"type": "logical", "values": [True, False]}
    assert cols["f"] == {"type": "factor", "levels": ["x", "y"], "values": ["x", "y"]}
    assert ref.encode(df, nan_as_na=True)["columns"]["p"]["values"] == [0.5, "NA"]
    assert ref.encode(df.iloc[[1]])["row_names"]["values"] == [2]


def test_encode_scalars_and_sparse():
    assert ref.encode(3) == {"type": "integer", "values": [3]}
    assert ref.encode(0.25) == {"type": "double", "values": [0.25]}
    assert ref.encode(True) == {"type": "logical", "values": [True]}
    assert ref.encode("x") == {"type": "character", "values": ["x"]}
    assert ref.encode(pd.Series([1.0, 2.0], index=["a", "b"]))["names"] == ["a", "b"]
    m = ref.encode(sp.csr_matrix(np.array([[0, 2], [3, 0]])))
    assert m["class"] == ["dgRMatrix"] and m["i"] == [0, 1] and m["j"] == [1, 0]
    assert m["x"] == {"type": "double", "values": [2, 3]}
    assert ref.encode(np.array([[1, 2], [3, 4]], dtype=np.int32)) == \
        {"type": "integer", "values": [1, 3, 2, 4], "dim": [2, 2]}


def test_na_is_r_na():
    x = ref.decode(dbl("NA", "NaN", 1))
    assert ref.is_na(x).tolist() == [True, False, False]
    assert np.isnan(x[:2]).all()
