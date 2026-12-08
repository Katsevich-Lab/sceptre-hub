"""Tests of check_results.py: run with python -m pytest pysceptre-mirror/test_check_results.py

The module under test is a stand-in for pysceptre, made here from mirror.json
with exactly the mirrored signatures. Its functions serve what R recorded for
the call being replayed (an "oracle"), so every compared call agrees; each
test changes one thing and checks what the runner reports. The cases are
copies of three real case files.
"""

import inspect
import json
import shutil
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent / "reference-results"
sys.path.insert(0, str(HERE))
import check_results as cr  # noqa: E402
import check_signatures  # noqa: E402

ref = cr.ref
MIRROR = json.loads((HERE / "mirror.json").read_text())
CASES = {
    "workflow_low_complement_perm": "workflow/workflow_low_complement_perm.json",
    "edge_no_passing_pairs": "edge/edge_no_passing_pairs.json",
    "pairs_cis_unsorted_positions": "pairs/pairs_cis_unsorted_positions.json",
}
MODULE = "fake_pysceptre"


# --- the stand-in -------------------------------------------------------------

def plain(df):
    df = df.copy()
    df.attrs = {}
    return df


class SceptreObject:
    def __init__(self, state):
        self.state = state

    def __repr__(self):
        return "SceptreObject"

    def plot(self, *args, **kwargs):
        return None


class Oracle:
    """Serves, for each call, what R recorded for that call of the current case."""

    def __init__(self):
        self.case, self.served = None, 0
        self.in_place = False
        self.no_raise = set()      # (case, index): do not raise where R did
        self.edits = {}            # (case, index): function(state) changing what is served
        self.received = []

    def start(self, case):
        self.case, self.served = case, 0

    def next_call(self, function):
        call = next(c for c in self.case["calls"] if c["index"] > self.served and c["function"] == function)
        self.served = call["index"]
        return call

    def serve(self, function, arguments):
        call = self.next_call(function)
        key = (self.case["case"], call["index"])
        self.received.append((key, function, dict(arguments)))
        if call["error"] is not None and key not in self.no_raise:
            raise RuntimeError(call["error"])
        result = call["result"]
        if not (isinstance(result, dict) and result.get("type") == "sceptre_object"):
            value = ref.decode(result)
            return plain(value) if isinstance(value, pd.DataFrame) else value
        state = ref.state_after(self.case, call["index"])
        if key in self.edits:
            state = self.edits[key](json.loads(json.dumps(state)))
        passed = arguments.get("sceptre_object")
        if self.in_place and passed is not None:
            passed.state = state
            return None
        return SceptreObject(state)


ORACLE = Oracle()


def table(obj, name):
    return plain(ref.decode(obj.state["tables"][name]))


def matrix(obj, name):
    t = ref.decode(obj.state["import"]["tables"][name])
    dim = obj.state["import"][name]["dim"]["values"]
    return sp.csc_matrix((t["value"].to_numpy(), (t["row"].to_numpy() - 1, t["col"].to_numpy() - 1)), shape=dim)


def assignments(obj):
    t = ref.decode(obj.state["tables"]["grna_assignments"])
    ids = list(dict.fromkeys(t["grna_id"].tolist()))
    rows = np.array([ids.index(g) for g in t["grna_id"]])
    m = sp.csr_matrix((np.ones(len(t), dtype=bool), (rows, t["cell"].to_numpy() - 1)),
                      shape=(len(ids), int(t["cell"].max())))
    m.rownames = ids
    return m


GETTERS = {
    "get_cell_covariates": lambda a: table(a["sceptre_object"], "cell_covariates"),
    "get_result": lambda a: table(a["sceptre_object"], {
        "run_calibration_check": "calibration_result", "run_power_check": "power_result",
        "run_discovery_analysis": "discovery_result"}[a["analysis"]]),
    "get_grna_assignments": lambda a: assignments(a["sceptre_object"]),
    "get_response_matrix": lambda a: matrix(a["sceptre_object"], "response_matrix"),
    "get_grna_matrix": lambda a: matrix(a["sceptre_object"], "grna_matrix"),
}


def default_of(rule):
    kind = rule["rule"]
    if kind == "required":
        return inspect.Parameter.empty
    if kind == "equals":
        return rule["value"]
    if kind == "sequence":
        return tuple(rule["value"])
    return None


def signature(fn):
    params, var = [], []
    for p in fn["python_parameters"]:
        if p["group"] != 1:
            continue
        if p.get("kind") == "var_keyword":
            var.append(inspect.Parameter("kwargs", inspect.Parameter.VAR_KEYWORD))
        else:
            params.append(inspect.Parameter(p["name"], inspect.Parameter.POSITIONAL_OR_KEYWORD,
                                            default=default_of(p["default"])))
    return inspect.Signature(params + var)


def make_function(r_name, sig):
    def function(*args, **kwargs):
        arguments = sig.bind(*args, **kwargs).arguments
        if r_name in GETTERS:
            return GETTERS[r_name](arguments)
        return ORACLE.serve(r_name, arguments)
    function.__signature__ = sig
    function.__name__ = r_name
    return function


def make_module(mismatched=()):
    module = types.ModuleType(MODULE)
    module.__version__ = "0.0.test"
    module.SceptreObject = SceptreObject
    for fn in MIRROR["functions"]:
        if fn["status"] != "port" or "." in fn["python_name"]:
            continue
        sig = signature(fn)
        if fn["r_name"] in mismatched:
            sig = sig.replace(parameters=list(sig.parameters.values())[:-1])
        setattr(module, fn["python_name"], make_function(fn["r_name"], sig))
    return module


# --- fixtures -----------------------------------------------------------------

@pytest.fixture
def setup(tmp_path, monkeypatch):
    """A reference folder of three cases and a stand-in module; returns run(edit_case=None, **options)."""
    manifest = ref.read_manifest(REFERENCE)
    manifest["cases"] = [e for e in manifest["cases"] if e["case"] in CASES]
    for name, file in CASES.items():
        (tmp_path / file).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REFERENCE / file, tmp_path / file)
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    original = cr.Runner.run_case

    def run_case(self, case):
        ORACLE.start(case)
        return original(self, case)

    monkeypatch.setattr(cr.Runner, "run_case", run_case)
    ORACLE.__init__()

    def run(mismatched=(), edit_case=None, extra=()):
        if edit_case:
            name, change = edit_case
            path = tmp_path / CASES[name]
            case = json.loads(path.read_text())
            change(case)
            path.write_text(json.dumps(case))
        monkeypatch.setitem(sys.modules, MODULE, make_module(mismatched))
        out = tmp_path / "results.json"
        status = cr.main(["--module", MODULE, "--reference", str(tmp_path), "--json", str(out), *extra])
        report = json.loads(out.read_text())
        return status, report

    return run


def calls(report, case):
    return {c["index"]: c for c in next(c for c in report["cases"] if c["case"] == case)["calls"]}


# --- tests --------------------------------------------------------------------

def test_oracle_agrees_everywhere(setup):
    status, report = setup()
    assert status == 0
    assert report["format"] == "pysceptre-results-report/1"
    assert report["module"]["version"] == "0.0.test"
    assert report["reference"]["sceptre_version"] == "0.99.1"
    s = report["summary"]
    assert s["cases"] == 3 and s["cases_replayed"] == 3
    assert s["calls"]["differ"] == 0 and s["calls"]["blocked"] == 0
    f = report["functions"]
    assert f["run_qc"]["summary"] == "2 of 2 agree"
    assert f["get_cell_covariates"]["status"] == "agree"
    assert f["construct_cis_pairs"]["summary"] == "1 of 1 agree"
    assert f["plot_run_qc"]["status"] == "no cases"
    assert s["functions_compared"] == s["functions_agree_on_every_case"] > 0
    # parallel and n_processors only say how a call runs: dropped, not passed
    workflow = calls(report, "workflow_low_complement_perm")
    assert workflow[5]["dropped"] == ["parallel", "n_processors"]
    received = [args for (case, i), fn, args in ORACLE.received if fn == "run_calibration_check"]
    assert received and "parallel" not in received[0] and received[0]["n_calibration_pairs"] == 4
    # tables are read through the getters the R harness used
    assert workflow[1]["getters"] == ["get_cell_covariates", "get_grna_matrix", "get_response_matrix"]
    assert "import$response_matrix" in workflow[1]["compared"]


def test_in_place_convention(setup):
    ORACLE.in_place = True
    status, report = setup()
    assert status == 0 and report["summary"]["calls"]["differ"] == 0


def test_one_value_off(setup):
    def edit(state):
        col = state["tables"]["power_result"]["columns"]["fold_change"]
        col["values"][0] = col["values"][0] * 1.01
        return state
    ORACLE.edits[("workflow_low_complement_perm", 6)] = edit
    status, report = setup()
    assert status == 1
    workflow = calls(report, "workflow_low_complement_perm")
    assert workflow[6]["status"] == "differ"
    d = workflow[6]["difference"]
    assert d["path"] == "power_result$columns$fold_change$values[[1]]"
    assert d["getter"] == "get_result" and d["actual"] != d["expected"]
    assert workflow[7]["status"] == "blocked"
    assert workflow[7]["blocked_by"] == {"function": "run_power_check", "call": 6, "status": "differ"}
    f = report["functions"]
    assert f["run_power_check"]["status"] == "differ" and f["run_power_check"]["summary"] == "0 of 1 agree"
    # run_discovery_analysis: one case agrees, its call in the workflow is blocked, not counted against it
    assert f["run_discovery_analysis"]["summary"] == "1 of 1 agree, 1 blocked"
    blocked = f["run_discovery_analysis"]["cases"]
    assert [(o["case"], o["blocked_by"]["function"]) for o in blocked if o["status"] == "blocked"] == \
        [("workflow_low_complement_perm", "run_power_check")]
    # a difference in a table read through a getter counts against the getter too
    assert f["get_result"]["differ"] == 1


def test_mismatched_signature_waits_and_blocks(setup):
    status, report = setup(mismatched=["run_qc"])
    f = report["functions"]
    assert f["run_qc"]["status"] == "waiting" and f["run_qc"]["summary"] == "waiting on signature"
    workflow = calls(report, "workflow_low_complement_perm")
    assert workflow[4]["status"] == "waiting on signature"
    assert workflow[5]["blocked_by"]["function"] == "run_qc"
    assert f["run_calibration_check"]["summary"] == "0 compared, 1 blocked"
    assert f["assign_grnas"]["summary"] == "2 of 2 agree"
    assert ORACLE.received and all(fn != "run_qc" for _, fn, _ in ORACLE.received)


def test_mismatched_getter_waits(setup):
    status, report = setup(mismatched=["get_result"])
    workflow = calls(report, "workflow_low_complement_perm")
    assert workflow[5]["status"] == "waiting on signature"
    assert workflow[5]["blocked_by"]["function"] == "get_result"
    assert report["functions"]["run_calibration_check"]["cases"][0]["blocked_by"]["function"] == "get_result"


def test_signatures_from_a_report(setup, tmp_path):
    sys.modules[MODULE] = make_module(["construct_cis_pairs"])
    report_path = tmp_path / "signatures.json"
    check_signatures.main(["--module", MODULE, "--json", str(report_path)])
    status, report = setup(mismatched=["construct_cis_pairs"], extra=["--signatures", str(report_path)])
    assert report["signatures"] == "report signatures.json"
    assert report["functions"]["construct_cis_pairs"]["status"] == "waiting"
    assert report["functions"]["import_data"]["status"] == "agree"


def test_expected_error(setup):
    status, report = setup()
    edge = calls(report, "edge_no_passing_pairs")
    assert edge[5]["status"] == "agree" and edge[5]["note"] == "raised, as R did"


def test_missing_error(setup):
    ORACLE.no_raise.add(("edge_no_passing_pairs", 5))
    status, report = setup()
    edge = calls(report, "edge_no_passing_pairs")
    assert edge[5]["status"] == "differ"
    assert edge[5]["difference"]["message"] == "R raised an error; Python returned without raising"


def test_unexpected_error(setup):
    def edit(state):
        raise ValueError("boom")
    ORACLE.edits[("workflow_low_complement_perm", 3)] = edit
    status, report = setup()
    d = calls(report, "workflow_low_complement_perm")[3]["difference"]
    assert d["message"] == "Python raised; R did not" and "ValueError: boom" in d["actual"]


def test_random_draws_not_compared(setup):
    def edit(state):
        t = state["tables"]["discovery_result"]
        order = list(range(len(t["columns"]["response_id"]["values"])))[::-1]
        for col in t["columns"].values():
            col["values"] = [col["values"][r] for r in order]
        t["columns"]["p_value"]["values"] = [0.5] * len(order)
        return state
    ORACLE.edits[("workflow_low_complement_perm", 7)] = edit
    status, report = setup()
    assert status == 0
    workflow = calls(report, "workflow_low_complement_perm")
    assert workflow[7]["status"] == "agree"
    notes = {n["table"]: n for n in workflow[7]["not_compared"]}
    assert "p_value" in notes["discovery_result"]["columns"]
    assert notes["discovery_result"]["reason"] == "not compared: random draws (Monte Carlo rule not settled)"
    draws = report["functions"]["run_discovery_analysis"]["random_draws"]
    assert "p_value" in draws["tables"]["discovery_result"]
    # a deterministic column still counts
    def edit_fc(state):
        state = edit(state)
        col = state["tables"]["discovery_result"]["columns"]["log_2_fold_change"]
        col["values"][0] = col["values"][0] + 1
        return state
    ORACLE.edits[("workflow_low_complement_perm", 7)] = edit_fc
    status, report = setup()
    assert calls(report, "workflow_low_complement_perm")[7]["status"] == "differ"


def test_calibration_pairs_are_drawn(setup):
    def edit(state):
        col = state["tables"]["calibration_result"]["columns"]["response_id"]
        col["values"] = ["other"] * len(col["values"])
        return state
    ORACLE.edits[("workflow_low_complement_perm", 5)] = edit
    status, report = setup()
    call = calls(report, "workflow_low_complement_perm")[5]
    assert call["status"] == "agree"
    assert {"table": "calibration_result", "columns": ["all values"],
            "reason": cr.RANDOM_DRAW_NOTE} in call["not_compared"]


def test_not_replayable_argument(setup):
    def edit(case):
        case["calls"][0]["args"]["use_ondisc"] = {"type": "logical", "values": [False]}
        case["calls"][0]["defaults_used"].remove("use_ondisc")
    status, report = setup(edit_case=("edge_no_passing_pairs", edit))
    edge = calls(report, "edge_no_passing_pairs")
    assert edge[1]["status"] == "not replayable" and edge[1]["reason"] == "argument use_ondisc is not ported"
    assert edge[2]["blocked_by"] == {"function": "import_data", "call": 1, "status": "not replayable"}
    outcome = next(o for o in report["functions"]["import_data"]["cases"] if o["case"] == "edge_no_passing_pairs")
    assert outcome["status"] == "blocked" and outcome["reason"] == "argument use_ondisc is not ported"


def test_files_from_the_sceptre_repository_need_extdata():
    tr = cr.Translator(MIRROR)
    with pytest.raises(cr.NotReplayable, match="pass --extdata"):
        tr.python(np.array(["inst/extdata/parse_example/gene_mat.mtx"]))
    with pytest.raises(cr.NotReplayable, match="temporary directory"):
        tr.python(np.array(["<tempdir>/x"]))
    resolve = tr.resolver({"inputs": {}}, {})
    with pytest.raises(cr.NotReplayable, match="by hand"):
        resolve({"type": "sceptre_object", "from_call": 1, "modified": "cleared"})
    with pytest.raises(cr.NotReplayable, match="saved by sceptre"):
        resolve({"type": "sceptre_object", "source": "saved_object"})


def test_python_values():
    tr = cr.Translator(MIRROR)
    assert tr.python(ref.decode({"type": "character", "values": ["low"]})) == "low"
    assert tr.python(ref.decode({"type": "integer", "values": [2, 17]})) == [2, 17]
    assert tr.python(ref.decode({"type": "double", "values": [0, 1]})) == [0.0, 1.0]
    assert tr.python(ref.decode({"type": "formula", "value": "~batch + z"})) == "~batch + z"
    assert type(tr.python(ref.decode({"type": "formula", "value": "~z"}))) is str


def test_normalize_table_keeps_results():
    df = pd.DataFrame({"a": [1, 2]})
    r = ref.encode(df)
    dt = dict(r, **{"class": ["data.table", "data.frame"], "row_names": {"type": "integer", "values": [None, -2]}})
    assert ref.differences(cr.normalize_table(r), cr.normalize_table(dt), 1e-8) == []
    renamed = ref.encode(df.rename(columns={"a": "b"}))
    assert ref.differences(cr.normalize_table(renamed), cr.normalize_table(dt), 1e-8) != []
    named = ref.encode(pd.DataFrame({"a": [1, 2]}, index=["c1", "c2"]))
    assert ref.differences(cr.normalize_table(named), cr.normalize_table(dt), 1e-8) != []


def test_exclusion_lists():
    call = {"rng": {"sources": {"hybrid_fisher_iwor_sampler": 1}}}
    assert "p_value" in cr.draw_exclusions(call, "discovery_result", "union")
    assert cr.draw_exclusions(call, "cell_covariates", "union") is None
    assert "n_nonzero_trt" in cr.draw_exclusions(call, "power_result", "bonferroni")
    assert "n_nonzero_trt" not in cr.draw_exclusions(call, "power_result", "union")
    assert cr.draw_exclusions({"rng": {"sources": {"new_sampler": 1}}}, "cell_covariates", "union") == cr.ALL
    assert cr.draw_exclusions({"rng": {"sources": {}}}, "discovery_result", "union") is None
