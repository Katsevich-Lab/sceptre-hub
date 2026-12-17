"""Builds conformance/: analysis folders that conform to SPEC.md and analysis
folders that each break one of its rules, with the rules a validator must report
for each (conformance/cases.json). It builds from the committed analyses in
example/, which are fixed: nothing here regenerates them. Each case names the
data file its analysis is checked against, in the data file format's
conformance set. Run from the folder that holds format/, after the data file
format's own conformance set has been built:

    python verify/make_conformance.py

Every invalid folder is a copy of a valid one with one thing changed.
"""

import json
import shutil
import sys
from pathlib import Path

import anndata as ad
import h5py
import mudata as md
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy import sparse

sys.path.insert(0, "format")
import sceptre_analysis as sf

ROOT = Path("conformance")
shutil.rmtree(ROOT, ignore_errors=True)
VALID, INVALID = ROOT / "valid", ROOT / "invalid"
cases = []


def case(kind, path, expect, what, screen=None):
    """`expect` is the rules a validator must report; an analysis conforms when there
    are none. `screen` is the data file the analysis is checked against."""
    entry = {"name": str(Path(path).relative_to(ROOT)), "kind": kind, "path": str(path), "expect": sorted(expect), "conforms": not expect, "what": what}
    if screen is not None:
        entry["screen"] = str(screen)
    cases.append(entry)


# the data files the analyses are checked against
DATA = Path("../perturb-seq-data-format/conformance/valid")
high_r, high_py = DATA / "highmoi_written_by_r.h5mu", DATA / "highmoi_written_by_python.h5mu"
VALID.mkdir(parents=True)

# ---------------------------------------------------------------- valid analyses

for name in ("left_sided", "bonferroni", "singleton", "stopped_after_qc", "with_resamples", "mixture_assignment"):
    shutil.copytree(f"example/highmoi/analyses/{name}", VALID / "analyses" / f"{name}_written_by_r")
    case("analysis", VALID / "analyses" / f"{name}_written_by_r", [], f"The `{name}` example analysis, written by R", high_r)

# the same analysis written again by Python, stage by stage, with the plain reader and writer
saved = sf.read_analysis("example/highmoi/analyses/left_sided")
left_py = VALID / "analyses" / "left_sided_written_by_python"
sf.init_analysis(left_py, saved["dataset_id"], saved["response_modality"])
for stage, record in saved["stages"].items():
    tables = {name: table for name, table in saved["tables"].items() if name.startswith(stage + "/")}
    sf.write_stage(left_py, stage, record, tables)
case("analysis", left_py, [], "The `left_sided` analysis, written by Python", high_r)
case("analysis", left_py, [], "The same, checked against the Python-written data file", high_py)
cases[-1]["name"] += " (Python data file)"

# Keep illustrative phases only in direct copies of the example analyses.
# The dedicated covariate cases supply their own tables for their paired screens.
def copy_for_case(source, target):
    shutil.copytree(source, target, ignore=shutil.ignore_patterns("cell_covariates.parquet"))


parts = VALID / "analyses" / "tables_in_parts"
copy_for_case("example/highmoi/analyses/left_sided", parts)
table = pq.read_table(parts / "set_analysis_parameters/discovery_pairs.parquet")
(parts / "set_analysis_parameters/discovery_pairs.parquet").unlink()
(parts / "set_analysis_parameters/discovery_pairs.parquet").mkdir()
size = -(-table.num_rows // 3)
for i in range(3):
    part = table.slice(i * size, size)
    part = part.append_column("score", pa.array(np.linspace(0, 1, part.num_rows)))
    pq.write_table(part, parts / "set_analysis_parameters/discovery_pairs.parquet" / f"part-{i:05d}.parquet")
(parts / "notes.txt").write_text("A file the format does not define.\n")

for wide in ("indices", "indptr"):
    folder = VALID / "analyses" / f"assignment_wide_{wide}"
    copy_for_case(left_py, folder)
    with h5py.File(folder / "assign_grnas/assignments.h5ad", "r+") as f:
        path = "X/" + wide
        values = f[path][:].astype("int64")
        del f[path]
        f.create_dataset(path, data=values)
    case("analysis", folder, [], "Independent signed 64-bit " + wide, high_r)

# the fit cache filled by two jobs: two part files, one response in both
two_parts = VALID / "analyses" / "fits_from_two_jobs"
copy_for_case("example/highmoi/analyses/left_sided", two_parts)
cache = two_parts / "cache/response_fits.parquet"
fits_table = pq.read_table(cache)
cache.unlink()
cache.mkdir()
pq.write_table(fits_table.slice(0, 60), cache / "part-job1.parquet")
pq.write_table(fits_table.slice(59), cache / "part-job2.parquet")
case("analysis", two_parts, [], "Two jobs saved equivalent fits for one shared response", high_r)

# a testing stage rerun: its folder is gone, and the fit cache rightly remains
cleared = VALID / "analyses" / "testing_stage_cleared_fits_kept"
copy_for_case("example/highmoi/analyses/left_sided", cleared)
sf.clear_stage(cleared, "run_calibration_check")
case("analysis", cleared, [], "The calibration stage was cleared for a rerun; the fit cache remains", high_r)

case("analysis", parts, [], "A table as a folder of parts, with dictionary-encoded identifiers, an unknown column, and an unknown file beside it", high_r)

# ---------------------------------------------------------------- invalid analyses


def broken_analysis(name, expect, what, change, source="example/highmoi/analyses/left_sided", reader_refuses=False):
    path = INVALID / "analyses" / name
    copy_for_case(source, path)
    change(path)
    case("analysis", path, expect, what, high_r)
    if reader_refuses:
        cases[-1]["reader_refuses"] = True   # a reader must stop, not only the validator


def edit_json(path, change):
    value = json.loads(path.read_text())
    change(value)
    path.write_text(json.dumps(value, indent=2) + "\n")


def rewrite(path, change):
    """Replace a table with `change(table)`, sorted as it was unless `change` says otherwise."""
    pq.write_table(change(pq.read_table(path)), path)


broken_analysis("no_analysis_json", ["A1.1"], "`analysis.json` is missing", lambda p: (p / "analysis.json").unlink())
# Required header fields are checked even before the first stage runs.
for field in ("analysis_format", "software", "software_version", "dataset_id"):
    folder = INVALID / "analyses" / f"no_{field}"
    folder.mkdir()
    header = folder / "analysis.json"
    shutil.copyfile("example/highmoi/analyses/left_sided/analysis.json", header)
    edit_json(header, lambda v: v.pop(field))
    case("analysis", folder, ["A1.1"], f"The new analysis lacks `{field}`", high_r)
    cases[-1]["reader_refuses"] = True

empty_id = INVALID / "analyses" / "empty_dataset_id"
empty_id.mkdir()
shutil.copyfile("example/highmoi/analyses/left_sided/analysis.json", empty_id / "analysis.json")
edit_json(empty_id / "analysis.json", lambda v: v.__setitem__("dataset_id", ""))
case("analysis", empty_id, ["A1.1"], "The dataset ID is empty", high_r)
cases[-1]["reader_refuses"] = True

broken_analysis("no_response_modality", ["A1.1"], "`analysis.json` does not name a response modality",
                lambda p: edit_json(p / "analysis.json", lambda v: v.pop("response_modality")))
broken_analysis("response_modality_grna", ["A1.1"], "`analysis.json` names `grna` as the response modality",
                lambda p: edit_json(p / "analysis.json", lambda v: v.__setitem__("response_modality", "grna")))
broken_analysis("response_modality_not_in_file", ["A1.2"], "The response modality is `protein`, which the data file does not have",
                lambda p: edit_json(p / "analysis.json", lambda v: v.__setitem__("response_modality", "protein")), reader_refuses=True)
# covariates an analysis brings itself (A14.6 to A14.8): here the count summaries of a
# data file that does not store them, and a label that some method computed
BARE = DATA / "highmoi_without_count_summaries.h5mu"


def with_covariates(folder, change=None):
    """The left_sided analysis with its own covariate table: the four count
    summaries its formula names, taken from the data file that has them, and a label."""
    copy_for_case("example/highmoi/analyses/left_sided", folder)
    with h5py.File(high_py) as f:
        cells = [v.decode() for v in f["mod/rna/obs/_index"][()]]
        table = {"cell_id": cells}
        for modality in ("rna", "grna"):
            for name in ("n_nonzero", "n_umis"):
                table[f"{modality}_{name}"] = f[f"mod/{modality}/obs/{name}"][()].astype(float)
    table["cell_cycle"] = [("G1", "S", "G2M")[i % 3] for i in range(len(cells))]
    table = pa.table(table)
    table = table.take(pa.array(sorted(range(len(cells)), key=lambda i: cells[i].encode())))
    if change is not None:
        table = change(table)
    pq.write_table(table, folder / "set_analysis_parameters/cell_covariates.parquet")


brought = VALID / "analyses" / "covariates_brought_by_the_analysis"
with_covariates(brought)
case("analysis", brought, [], "The data file stores no count summaries; the analysis brings them, and a synthetic cell-cycle phase label, in its own covariate table", BARE)

named_twice = INVALID / "analyses" / "covariate_the_data_file_already_has"
with_covariates(named_twice)
case("analysis", named_twice, ["A14.7"], "The analysis brings covariates under names the data file already provides", high_r)

unknown = INVALID / "analyses" / "formula_names_an_unknown_covariate"
copy_for_case("example/highmoi/analyses/left_sided", unknown)
case("analysis", unknown, ["A14.8"], "The formula names count summaries that neither the data file nor the analysis provides", BARE)

wrong_type = INVALID / "analyses" / "covariate_of_the_wrong_type"
with_covariates(wrong_type, lambda t: t.append_column("flag", pa.array([True] * t.num_rows)))
case("analysis", wrong_type, ["A14.6"], "A covariate the analysis brings is a boolean, not a number or text", BARE)

too_few = INVALID / "analyses" / "covariates_for_some_cells_only"
with_covariates(too_few, lambda t: t.slice(0, t.num_rows - 10))
case("analysis", too_few, ["A14.6"], "The analysis's covariate table lacks some cells of the data file", BARE)

broken_analysis("analysis_format_from_the_future", ["A1.1"], "The analysis's format version is 9.0",
                lambda p: edit_json(p / "analysis.json", lambda v: v.__setitem__("analysis_format", "9.0")), reader_refuses=True)
broken_analysis("another_dataset", ["A1.2"], "The dataset identifier is that of another data file",
                lambda p: edit_json(p / "analysis.json", lambda v: v.__setitem__("dataset_id", "0" * 32)), reader_refuses=True)
broken_analysis("record_of_another_stage", ["A2.1"], "The QC folder contains the assignment record",
                lambda p: shutil.copyfile(p / "assign_grnas/record.json", p / "run_qc/record.json"), reader_refuses=True)
broken_analysis("side_up", ["A2.1"], "The parameters record has `side` set to `up`",
                lambda p: edit_json(p / "set_analysis_parameters/record.json", lambda v: v["settings"].__setitem__("side", "up")))
broken_analysis("moi_medium", ["A2.1"], "The parameters record has `moi` set to `medium`",
                lambda p: edit_json(p / "set_analysis_parameters/record.json", lambda v: v["settings"].__setitem__("moi", "medium")))
broken_analysis("no_resampling_budget", ["A2.1"], "The parameters record has no `B1`",
                lambda p: edit_json(p / "set_analysis_parameters/record.json", lambda v: v["settings"].pop("B1")))
broken_analysis("approximation_unknown", ["A2.1"], "The parameters record has `resampling_approximation` set to a value sceptre does not have",
                lambda p: edit_json(p / "set_analysis_parameters/record.json", lambda v: v["settings"].__setitem__("resampling_approximation", "normal")))
broken_analysis("assignment_method_unknown", ["A2.1"], "The assignment record names a method sceptre does not have",
                lambda p: edit_json(p / "assign_grnas/record.json", lambda v: v["settings"].__setitem__("method", "nearest")))
broken_analysis("no_pairwise_qc_thresholds", ["A2.1"], "The QC record lacks the two thresholds of pairwise QC",
                lambda p: edit_json(p / "run_qc/record.json", lambda v: [v["settings"].pop(k) for k in ("n_nonzero_trt_thresh", "n_nonzero_cntrl_thresh")]))
broken_analysis("pair_qc_without_counts", ["A7.1"], "A pair-QC table lacks `n_nonzero_trt` (A10.2)",
                lambda p: rewrite(p / "run_qc/discovery_pair_qc.parquet", lambda t: t.drop_columns(["n_nonzero_trt"])))
broken_analysis("pair_qc_verdict_against_the_counts", ["A10.4"], "Pairs are marked as passing pairwise QC although a count is below its threshold",
                lambda p: edit_json(p / "run_qc/record.json", lambda v: v["settings"].__setitem__("n_nonzero_trt_thresh", 50)))
broken_analysis("results_without_counts", ["A7.1"], "The discovery results lack `n_nonzero_cntrl` (A12.1)",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", lambda t: t.drop_columns(["n_nonzero_cntrl"])))
def remove_assignment(folder):
    (folder / "cache/response_fits.parquet").unlink()
    shutil.rmtree(folder / "assign_grnas")


broken_analysis("stage_without_its_predecessor", ["A2.2"], "The assignment folder is missing while later stages remain",
                remove_assignment, reader_refuses=True)


def power_without_results(folder):
    # Keep the stage directory in Git with a real optional output.
    (folder / "run_power_check/results.parquet").unlink()
    shutil.copyfile("example/highmoi/analyses/with_resamples/run_power_check/resamples.parquet",
                    folder / "run_power_check/resamples.parquet")


broken_analysis("listed_file_missing", ["A5.1"], "Power has resamples but no required results",
                power_without_results, reader_refuses=True)
broken_analysis("table_truncated", ["A9.1"], "`cells.parquet` has fewer rows than its stage wrote",
                lambda p: rewrite(p / "run_qc/cells.parquet", lambda t: t.slice(0, 450)))


broken_analysis("stale_results", ["A2.1"], "The discovery record is gone and its results table remains",
                lambda p: (p / "run_discovery_analysis/record.json").unlink(), reader_refuses=True)
broken_analysis("column_missing", ["A7.1"], "`cells.parquet` has no `in_use` column",
                lambda p: rewrite(p / "run_qc/cells.parquet", lambda t: t.select(["cell_id"])))
broken_analysis("column_of_the_wrong_type", ["A7.1"], "`pass_qc` is stored as integers",
                lambda p: rewrite(p / "run_qc/discovery_pair_qc.parquet", lambda t: t.set_column(t.column_names.index("pass_qc"), "pass_qc", t["pass_qc"].cast(pa.int32()))))
broken_analysis("rows_not_sorted", ["A7.2"], "The discovery pairs are in reverse order",
                lambda p: rewrite(p / "set_analysis_parameters/discovery_pairs.parquet", lambda t: t.take(list(range(t.num_rows - 1, -1, -1)))))
broken_analysis("duplicate_row", ["A7.4", "A5.2"], "Two discovery pairs share a key",
                lambda p: rewrite(p / "set_analysis_parameters/discovery_pairs.parquet", lambda t: t.take([0] + list(range(t.num_rows - 1)))))


broken_analysis("missing_pair_part", ["A5.2"], "One discovery result is missing",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", lambda t: t.slice(1)), reader_refuses=True)
broken_analysis("incomplete_resamples", ["A5.2"], "A present optional resamples table lost a pair",
                lambda p: rewrite(p / "run_discovery_analysis/resamples.parquet", lambda t: t.slice(1)),
                source="example/highmoi/analyses/with_resamples", reader_refuses=True)
broken_analysis("unknown_control_group", ["A11.1"], "An unknown guide is used as a negative control",
                lambda p: rewrite(p / "run_calibration_check/results.parquet", lambda t: t.set_column(
                    t.column_names.index("grna_target"), "grna_target", pa.array(["missing&" + x for x in t["grna_target"].to_pylist()]))))


def corrupt_calls(folder, kind):
    path = folder / "assign_grnas/assignments.h5ad"
    with h5py.File(path, "r+") as f:
        if kind == "axis":
            ids = f["obs/_index"]
            ids[0], ids[1] = ids[1], ids[0]
        elif kind == "scalar":
            del f["X"].attrs["encoding-type"]
            f["X"].attrs.create("encoding-type", ["csc_matrix"], dtype=h5py.string_dtype("utf-8"))
        elif kind == "flag":
            del f["obs/assignment_flagged"]
        elif kind == "unit":
            f["X/data"][0] = 2


for kind in ("axis", "flag", "unit", "scalar"):
    rule = "A8.2" if kind == "flag" else "A8.1"
    broken_analysis("assignment_" + kind, [rule], "Invalid assignment " + kind,
                    lambda p: corrupt_calls(p, kind), reader_refuses=(kind in ("axis", "flag")))


def with_grna_id(t):
    return t.append_column("grna_id", pa.array([f"{g}_grna" for g in t["grna_target"].to_pylist()], type=pa.string()))


broken_analysis("grna_column_under_the_union_strategy", ["A10.3"], "A pair-QC table has a `grna_id` column in an analysis that pools gRNAs by target",
                lambda p: rewrite(p / "run_qc/discovery_pair_qc.parquet", with_grna_id))
broken_analysis("grna_column_in_bonferroni_discovery", ["A12.6"], "The discovery results of a bonferroni analysis have a `grna_id` column",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", with_grna_id), source="example/highmoi/analyses/bonferroni")
broken_analysis("significant_stored", ["A12.3"], "The discovery results store a `significant` column",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", lambda t: t.append_column("significant", pa.array([False] * t.num_rows))))
broken_analysis("no_log_2_fold_change", ["A7.1"], "The discovery results have no `log_2_fold_change` (A12.1)",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", lambda t: t.drop_columns(["log_2_fold_change"])))
broken_analysis("effect_sizes_disagree", ["A12.2"], "A `log_2_fold_change` is not the base-2 logarithm of the row's `fold_change`",
                lambda p: rewrite(p / "run_discovery_analysis/results.parquet", lambda t: t.set_column(
                    t.schema.get_field_index("log_2_fold_change"), "log_2_fold_change", pa.array([None if v is None else v + 1.0 for v in t["log_2_fold_change"].to_pylist()], type=pa.float64()))))
def conflicting_fit(folder):
    path = folder / "cache/response_fits.parquet/part-job2.parquet"
    rewrite(path, lambda t: t.set_column(t.column_names.index("theta"), "theta",
                                       pa.array([12345.0] + t["theta"].to_pylist()[1:])))


broken_analysis("conflicting_fits", ["A13.4"], "Two parts give a response different fits",
                conflicting_fit, source=two_parts, reader_refuses=True)
broken_analysis("extra_file_in_fit_cache", ["A13.1"], "A partitioned cache contains a non-Parquet file",
                lambda p: (p / "cache/response_fits.parquet/notes.txt").write_text("notes"), source=two_parts)
broken_analysis("missing_discovery_threshold", ["A2.1"], "Discovery lacks a significance threshold",
                lambda p: edit_json(p / "run_discovery_analysis/record.json", lambda v: v.pop("significance_threshold")), reader_refuses=True)
broken_analysis("fits_before_qc", ["A13.3"], "An analysis that stopped after assignment holds a fit cache",
                lambda p: [shutil.rmtree(p / s) for s in ("run_qc", "run_calibration_check", "run_power_check", "run_discovery_analysis")])
broken_analysis("fit_with_too_few_coefficients", ["A13.2"], "A saved fit has fewer coefficients than the design has terms",
                lambda p: rewrite(p / "cache/response_fits.parquet", lambda t: t.set_column(
                    t.column_names.index("coefficients"), "coefficients",
                    pa.array([c[:-1] for c in t["coefficients"].to_pylist()], type=pa.list_(pa.float64())))))
broken_analysis("formula_with_an_interaction", ["A14.1"], "The formula has an interaction, outside the additive subset",
                lambda p: edit_json(p / "set_analysis_parameters/record.json", lambda v: v["settings"].__setitem__("formula", "~log(rna_n_umis) * batch")))

(ROOT / "cases.json").write_text(json.dumps(cases, indent=2) + "\n")
conforming = sum(1 for c in cases if c["conforms"])
print(f"{len(cases)} cases: {conforming} conform, {len(cases) - conforming} do not; "
      f"rules covered: {len({r for c in cases for r in c['expect']})}")
