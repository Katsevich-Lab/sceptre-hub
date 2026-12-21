"""Two writers, one file. Two implementations each wrote the same random content
(verify/random_inputs.py, verify/two_writers.R). This compares the two sets of
files array by array and table by table, checks both with the validator, and
reads the first one's files back to compare them with the source, not with a
rewrite.

    python verify/two_writers.py            # the R library against the Python one
    python verify/two_writers.py A B        # any two implementations

An implementation is tested by having it read verify/out/random/seed-*/input.json
and write `screen-<name>.h5mu` and `analysis-<name>/` beside it; nothing here
imports the implementation. See verify/README.md.
"""
import json
import sys
from pathlib import Path

import h5py
import mudata as md
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, "verify")
sys.path.insert(0, "../perturb-seq-data-format/verify")
sys.path.insert(0, "format")
import sceptre_analysis as sf
from common import OUT, Results

FORMULA = "~log(rna_n_umis) + batch"
QC_COLUMNS = ["grna_target", "response_id", "n_nonzero_trt", "n_nonzero_cntrl", "pass_qc"]
SETTINGS = {"moi": "high", "formula": FORMULA, "side": "both", "resampling_mechanism": "permutations", "resampling_approximation": "skew_normal",
            "control_group": "complement", "grna_integration_strategy": "union", "B1": 499, "B2": 4999, "B3": 0,
            "multiple_testing_method": "BH", "multiple_testing_alpha": 0.1, "seed": 37}


def write_all(inputs, folder, language):
    """Write the dataset and the analysis of `inputs` with the Python library."""
    import anndata as ad
    from scipy import sparse

    def counts(triplets, n_features):
        r, c, v = (np.array(x) for x in zip(*triplets))
        return sparse.csc_matrix((v, (r, c)), shape=(len(inputs["cells"]), n_features))

    cells = inputs["cells"]
    grna_var = pd.DataFrame({
        "grna_target": inputs["grna_target"], "target_chr": inputs["target_chr"],
        "target_start": pd.array(inputs["target_start"], dtype="Int32"), "target_end": pd.array(inputs["target_end"], dtype="Int32"),
    }, index=inputs["grnas"])
    mdata = md.MuData({
        "rna": ad.AnnData(X=counts(inputs["rna"], len(inputs["genes"])), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=inputs["genes"])),
        "grna": ad.AnnData(X=counts(inputs["grna"], len(inputs["grnas"])), obs=pd.DataFrame(index=cells), var=grna_var),
    })
    mdata.obs["batch"] = pd.Categorical(inputs["batch"]["values"], categories=inputs["batch"]["levels"])
    mdata.obs["quality"] = [np.nan if v is None else v for v in inputs["quality"]]
    mdata.uns.update({"dataset_id": inputs["id"], "genome_build": inputs["genome_build"]})
    screen = folder / f"screen-{language}.h5mu"
    sf.write_screen(mdata, screen)

    analysis = folder / f"analysis-{language}"
    back = md.read_h5mu(screen)
    sf.init_analysis(analysis, str(back.uns["dataset_id"]), "rna")
    pairs = pd.DataFrame(inputs["pairs"], columns=["grna_target", "response_id"]).astype(object)
    none = pairs.iloc[:0]
    results = pd.DataFrame(inputs["results"]).astype({"n_nonzero_trt": "int32", "n_nonzero_cntrl": "int32"})
    sf.write_stage(analysis, "set_analysis_parameters", {"settings": SETTINGS},
                   {"set_analysis_parameters/discovery_pairs": pairs, "set_analysis_parameters/positive_control_pairs": none})
    sf.write_stage(analysis, "assign_grnas", {"settings": {"method": "thresholding", "hyperparameters": {"threshold": 5}}},
                   {"assign_grnas/assignments": sf.calls_from_pairs(cells, inputs["grnas"], pd.DataFrame(inputs["assignments"], columns=["grna_id", "cell_id"]))})
    sf.write_stage(analysis, "run_qc", {"settings": {"response_n_umis_range": [0.01, 0.99], "response_n_nonzero_range": [0.01, 0.99],
                                                 "p_mito_threshold": 0.2, "n_nonzero_trt_thresh": 7, "n_nonzero_cntrl_thresh": 7, "B3": 0},
                                        "cells_removed": inputs["cells_removed"]},
                   {"run_qc/cells": pd.DataFrame({"cell_id": np.array(cells, dtype=object), "in_use": inputs["in_use"]}),
                    "run_qc/discovery_pair_qc": results[QC_COLUMNS],
                    "run_qc/positive_control_pair_qc": results[QC_COLUMNS].iloc[:0]})
    # There are no positive-control pairs. A saved power stage still has a typed results table.
    results = results.astype({"p_value": float, "fold_change": float, "se_fold_change": float, "log_2_fold_change": float})
    sf.write_stage(analysis, "run_power_check", tables={"run_power_check/results": results.iloc[:0]})
    called = [r["p_value"] for r in inputs["results"] if r["p_value"] is not None and r["p_value"] < 0.2]
    sf.write_stage(analysis, "run_discovery_analysis", {"significance_threshold": max(called) if called else None},
                   {"run_discovery_analysis/results": results})
    sf.write_fits(analysis, pd.DataFrame(inputs["fits"]))


def column_values(node):
    """A column of a cell or feature table, decoded: its encoding and its values."""
    encoding = node.attrs.get("encoding-type")
    if encoding == "categorical":
        levels = [v.decode() if isinstance(v, bytes) else v for v in node["categories"][()]]
        return encoding, levels, [None if c < 0 else levels[c] for c in node["codes"][()]]
    values = node[()]
    if values.dtype.kind in "OS":
        return encoding, None, [v.decode() if isinstance(v, bytes) else v for v in values]
    return f"{encoding}:{values.dtype}", None, [None if isinstance(v, float) and np.isnan(v) else v for v in values.tolist()]


def same_tables(a, b):
    names = sorted(k for k in a if k != "__categories")
    if names != sorted(k for k in b if k != "__categories"):
        return f"columns differ: {names} / {sorted(b)}"
    order = lambda g: [v.decode() if isinstance(v, bytes) else v for v in g.attrs["column-order"]]
    if order(a) != order(b):
        return f"column order differs: {order(a)} / {order(b)}"
    for name in names:
        if column_values(a[name]) != column_values(b[name]):
            return f"`{name}` differs: {column_values(a[name])[0]} / {column_values(b[name])[0]}"
    return True


if __name__ == "__main__":
    results = Results("two-writers")
    A, B = (sys.argv[1:3] if len(sys.argv) >= 3 else ["r", "python"])
    for folder in sorted((OUT / "random").glob("seed-*")):
        seed = folder.name
        inputs = json.loads((folder / "input.json").read_text())
        r_file, py_file = folder / f"screen-{A}.h5mu", folder / f"screen-{B}.h5mu"
        with h5py.File(r_file) as a, h5py.File(py_file) as b:
            for modality in ("rna", "grna"):
                arrays = all(a[f"mod/{modality}/X/{k}"].dtype == b[f"mod/{modality}/X/{k}"].dtype and np.array_equal(a[f"mod/{modality}/X/{k}"][()], b[f"mod/{modality}/X/{k}"][()])
                             for k in ("data", "indices", "indptr"))
                results.add(f"{seed}: {modality} count arrays identical in {A}'s file and {B}'s", bool(arrays))
                for table in ("obs", "var"):
                    verdict = same_tables(a[f"mod/{modality}/{table}"], b[f"mod/{modality}/{table}"])
                    results.add(f"{seed}: {modality} {table} table has the same columns, encodings and values", verdict is True, "" if verdict is True else verdict)
            verdict = same_tables(a["obs"], b["obs"])
            results.add(f"{seed}: shared cell table has the same columns, encodings and values", verdict is True, "" if verdict is True else verdict)
            stamp = lambda f: {k: (f["uns"][k].asstr()[()], str(f["uns"][k].dtype)) for k in f["uns"]}
            results.add(f"{seed}: file metadata identical", stamp(a) == stamp(b), f"{stamp(a)} / {stamp(b)}")
        for language, file in ((A, r_file), (B, py_file)):
            problems = sf.validate_screen(file)
            results.add(f"{seed}: Python validator passes the file {language} wrote", len(problems) == 0, problems.to_string() if len(problems) else "")
            problems = sf.validate_analysis(folder / f"analysis-{language}", file)
            results.add(f"{seed}: Python validator passes the analysis {language} wrote", len(problems) == 0, problems.to_string() if len(problems) else "")

        # the analysis folders, table by table
        r_folder, py_folder = folder / f"analysis-{A}", folder / f"analysis-{B}"
        r_tables = sorted(str(p.relative_to(r_folder)) for p in r_folder.rglob("*.parquet") if "cache" not in p.parts)
        py_tables = sorted(str(p.relative_to(py_folder)) for p in py_folder.rglob("*.parquet") if "cache" not in p.parts)
        results.add(f"{seed}: the two analyses have the same tables", r_tables == py_tables, f"{r_tables} / {py_tables}")
        for name in r_tables:
            x, y = pq.read_table(r_folder / name), pq.read_table(py_folder / name)
            same = x.column_names == y.column_names and [str(t) for t in x.schema.types] == [str(t) for t in y.schema.types] and x.to_pylist() == y.to_pylist()
            results.add(f"{seed}: {name} has the same columns, types and rows", bool(same), f"{x.schema} / {y.schema}" if not same else "")
        for label, rhs in (("reference", "~log(rna_n_umis + 1) + batch"), ("full", "~0 + batch + log(rna_n_umis + 1)")):
            frame = sf.model_columns(py_file, "rna", rhs, None)
            matrix = sf.design_matrix(rhs, frame)
            expected = json.loads((folder / f"design-{label}.json").read_text())
            results.add(f"{seed}: formula {rhs} gives identical columns and equal values in R and Python",
                        list(matrix) == expected["columns"] and np.allclose(matrix, expected["values"], atol=1e-14, rtol=1e-14))
        fits = lambda f: [(r.response_id, [float(v) for v in r.coefficients], float(r.theta)) for r in sf.read_fits(f).itertuples()]
        results.add(f"{seed}: fit cache has the same rows, to the last bit", fits(r_folder) == fits(py_folder))
        for stage in sf.STAGES:
            if (r_folder / stage / "record.json").exists():
                x, y = json.loads((r_folder / stage / "record.json").read_text()), json.loads((py_folder / stage / "record.json").read_text())
                results.add(f"{seed}: {stage} records agree", x == y, f"{x} / {y}" if x != y else "")

        # the first implementation's file read back and compared with the source
        back = md.read_h5mu(r_file)
        for modality, key in (("rna", "rna"), ("grna", "grna")):
            coo = back[modality].X.tocoo()
            read = sorted([int(r), int(c), int(v)] for r, c, v in zip(coo.row, coo.col, coo.data))
            results.add(f"{seed}: {modality} counts read from {A}'s file equal the source", read == sorted(inputs[key]))
        results.add(f"{seed}: identifiers read from {A}'s file equal the source",
                    [list(back["rna"].obs_names), list(back["rna"].var_names), list(back["grna"].var_names)] == [inputs["cells"], inputs["genes"], inputs["grnas"]])
        batch = back.obs["batch"]
        results.add(f"{seed}: factor levels and values read from {A}'s file equal the source",
                    list(batch.cat.categories) == inputs["batch"]["levels"] and list(batch) == inputs["batch"]["values"])
        quality = [None if np.isnan(v) else float(v) for v in back.obs["quality"]]
        results.add(f"{seed}: doubles with missing values read from {A}'s file equal the source", quality == inputs["quality"])
        starts = [None if pd.isna(v) else int(v) for v in back["grna"].var["target_start"]]
        results.add(f"{seed}: gRNA table read from {A}'s file equals the source",
                    list(back["grna"].var["grna_target"]) == inputs["grna_target"] and starts == inputs["target_start"]
                    and [None if v is None or pd.isna(v) else v for v in back["grna"].var["target_chr"]] == inputs["target_chr"])
        saved = sf.read_analysis(r_folder, r_file)
        results.add(f"{seed}: {A}'s zero-row power stage is present without a record",
                    "run_power_check" in saved["stages"] and saved["tables"]["run_power_check/results"].empty
                    and not (r_folder / "run_power_check/record.json").exists())
        got = saved["tables"]["run_discovery_analysis/results"]
        want = pd.DataFrame(inputs["results"]).sort_values(["grna_target", "response_id"], key=lambda s: s.map(lambda v: v.encode())).reset_index(drop=True)
        equal = all(
            [None if pd.isna(v) else v for v in got[c]] == [None if v is None or (isinstance(v, float) and np.isnan(v)) else v for v in want[c]]
            for c in ("grna_target", "response_id", "pass_qc", "p_value", "fold_change", "se_fold_change", "log_2_fold_change"))
        results.add(f"{seed}: results read from {A}'s analysis equal the source, to the last bit", bool(equal))
        calls = saved["tables"]["assign_grnas/assignments"]
        row, col = calls.X.nonzero()
        results.add(f"{seed}: assignments read from {A}'s analysis equal the source",
                    sorted(map(list, zip(calls.var_names[col], calls.obs_names[row]))) == sorted(inputs["assignments"]))
    empty = sf.read_calls("verify/out/empty-r.h5ad")
    results.add("R's empty singleton assignment matrix keeps its labels and Boolean flag",
                list(empty.obs_names) == ["cell"] and list(empty.var_names) == ["guide"]
                and empty.X.nnz == 0 and empty.obs["assignment_flagged"].tolist() == [True])
    results.save()
