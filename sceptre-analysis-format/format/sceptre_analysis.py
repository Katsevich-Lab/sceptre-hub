"""The sceptre analysis format (draft, format 0.1): Python validator, and
temporary writers and readers.

SPEC.md states the rules and RATIONALE.md the reasons. Section numbers below
(A1, A10, ...) refer to both. The tables of an analysis, the stages and the shape
of the JSON records are read from spec/ (tables.json and two JSON Schemas),
which the R code reads too.

This builds on the Perturb-seq data file format, whose code it imports: an
analysis names its data file, and checking an analysis fully needs that file.

    init_analysis(), write_stage(), read_analysis(), clear_stage()
    validate_analysis()   checks an analysis folder against SPEC.md

Nothing here uses pysceptre.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import uuid
from pathlib import Path

import numpy as np
import pandas as pd

# the data file format's code, which this builds on
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "perturb-seq-data-format" / "format"))
import perturb_seq_data
from perturb_seq_data import *  # noqa: E402,F401,F403
from perturb_seq_data import _Problems, _encoding, _index_of, _text  # noqa: E402

# The version of the analysis format, "MAJOR.MINOR" (A1.1). It is separate from
# the data file format's version.
FORMAT_VERSION = "0.1"
SPEC_DIR = Path(__file__).resolve().parent.parent / "spec"


def known_major(version) -> bool:
    parts = format_parts(version)
    return parts is not None and parts[0] == format_parts(FORMAT_VERSION)[0]


def check_format(version, what) -> None:
    if format_parts(version) is None:
        raise ValueError(f"{what} has no format version.")
    if not known_major(version):
        raise ValueError(f"{what} is in format {version}; this software knows format {FORMAT_VERSION} and its minor versions.")


TABLE_SPEC = json.loads((SPEC_DIR / "tables.json").read_text())


DEFAULT_RESPONSE_MODALITY = "rna"


def sha256_ids(ids) -> str:
    """Digest ordered cell IDs for the derived-value checks."""
    return hashlib.sha256("\n".join(map(str, ids)).encode()).hexdigest()


def calls_from_pairs(cells, guides, pairs, flagged=()):
    """Build a labelled CSC from named positives without dropping empty axes."""
    import anndata as ad
    from scipy import sparse

    cells, guides = pd.Index(cells), pd.Index(guides)
    rows = cells.get_indexer(pairs["cell_id"])
    cols = guides.get_indexer(pairs["grna_id"])
    if (rows < 0).any() or (cols < 0).any() or not pd.Index(flagged).isin(cells).all():
        raise ValueError("Unknown assignment identifier.")
    matrix = sparse.csc_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(cells), len(guides)))
    if matrix.nnz != len(rows):
        raise ValueError("Duplicate guide-cell pair.")
    return ad.AnnData(X=matrix, obs=pd.DataFrame({"assignment_flagged": cells.isin(flagged)}, index=cells),
                      var=pd.DataFrame(index=guides))


class AssignmentFlagError(ValueError):
    """The per-cell QC flag violates A8.2."""


def check_calls(calls):
    matrix = calls.X
    if getattr(matrix, "format", None) != "csc" or matrix.dtype != np.int8:
        raise ValueError("Assignments require a CSC matrix with signed one-byte values.")
    matrix.check_format(full_check=True)
    if not matrix.has_canonical_format or not np.all(matrix.data == 1):
        raise ValueError("Assignments require sorted unique cell positions and unit values.")
    if not calls.obs_names.is_unique or not calls.var_names.is_unique:
        raise ValueError("Assignment axes must have unique labels.")
    if "assignment_flagged" not in calls.obs:
        raise AssignmentFlagError("Missing obs/assignment_flagged.")
    flags = calls.obs["assignment_flagged"]
    if flags.dtype != np.bool_ or flags.isna().any():
        raise AssignmentFlagError("assignment_flagged must contain one Boolean per cell.")


def write_calls(path, calls):
    check_calls(calls)
    import anndata as ad

    with ad.settings.override(allow_write_nullable_strings=False):
        calls.write_h5ad(path, compression="gzip", compression_opts=1)


def read_calls(path):
    import anndata as ad
    import h5py

    # Check the stored integer widths before scipy chooses its in-memory widths.
    with h5py.File(path) as f:
        x = f["X"]
        if (f.attrs.get("encoding-type") != "anndata" or
                any(not isinstance(x.attrs.get(k), str) for k in ("encoding-type", "encoding-version")) or
                x.attrs["encoding-type"] != "csc_matrix" or x.attrs["encoding-version"] != "0.1.0"):
            raise ValueError("Invalid assignment matrix encoding.")
        for group in ("obs", "var"):
            axis = f[group][f[group].attrs["_index"]]
            if not isinstance(axis, h5py.Dataset) or axis.ndim != 1 or h5py.check_string_dtype(axis.dtype) is None:
                raise ValueError(f"Invalid assignment {group} axis.")
        if "obs/assignment_flagged" not in f:
            raise AssignmentFlagError("Missing obs/assignment_flagged.")
        for name in ("indices", "indptr"):
            if x[name].dtype.kind != "i" or x[name].dtype.itemsize not in (4, 8):
                raise ValueError(f"Invalid signed integer storage for {name}.")
        if x["indptr"][-1] != x["data"].size or x["indices"].size != x["data"].size:
            raise ValueError("Assignment pointer and array lengths disagree.")
    calls = ad.read_h5ad(path)
    check_calls(calls)
    return calls


def response_modality_of(modalities, requested=None, what="The data file") -> str:
    """The modality an analysis tests, among those of a data file: the one asked
    for, or the only one besides ``grna`` (A1.8)."""
    modalities = list(modalities)
    if GRNA not in modalities:
        raise ValueError(f"{what} has no modality named '{GRNA}'.")
    candidates = [m for m in modalities if m != GRNA]
    if requested is None:
        if len(candidates) == 1:
            return candidates[0]
        raise ValueError(f"{what} has the modalities {', '.join(candidates)} besides '{GRNA}'; say which one is the response.")
    if requested not in candidates:
        raise ValueError(f"{what} has no modality named '{requested}'.")
    return requested


def response_of(mdata) -> str:
    """The modality an analysis of this MuData tests: `uns["response_modality"]`
    if the caller set it, else the only modality besides ``grna``."""
    return response_modality_of(mdata.mod, mdata.uns.get("response_modality"))


STAGES = tuple(TABLE_SPEC["stages"])


# calibration, power and discovery do not depend on one another (A4)
STAGE_RANK = dict(TABLE_SPEC["stage_rank"])




ROW_GROUP_ROWS = int(TABLE_SPEC["max_rows_per_row_group"])


def _atomically(path, write) -> None:
    """Each file is written under a temporary name and renamed into place (A6)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    write(temporary)
    os.replace(temporary, path)


def _record_text(value, path) -> str:
    text = json.dumps(value, indent=2) + "\n"
    _check_record(path, text)
    return text


def _write_record(value, path) -> None:
    text = _record_text(value, path)
    _atomically(path, lambda t: t.write_text(text))


def _read_json(path):
    return json.loads(Path(path).read_text())


def _byte_order(table: pd.DataFrame, key) -> list[int]:
    """Row order by the key columns, each compared as UTF-8 bytes, missing last.
    The sort is stable, and done by numpy on byte strings, not row by row."""
    columns = []
    for name in reversed(list(key)):   # lexsort takes the most significant key last
        values = table[name]
        missing = values.isna().to_numpy()
        encoded = np.array([b"" if m else str(v).encode() for v, m in zip(values, missing)], dtype="S")
        columns += [encoded, missing]
    if not columns or len(table) == 0:
        return list(range(len(table)))
    return np.lexsort(columns).tolist()


# ---------------------------------------------------------------- tables (A7)


def row_group_limit(name=None) -> tuple[int, str]:
    """The most rows a row group of the table may have, and the rule that says so:
    a million for every table (A7.3), fewer for the tables with a list per row (A12.7)."""
    definition = TABLE_DEFINITIONS.get(name, {})
    return int(definition.get("max_rows_per_row_group", ROW_GROUP_ROWS)), definition.get("row_group_rule", "A7.3")


def write_table(table: pd.DataFrame, path, key, metadata=None, table_name=None) -> int:
    """Rows sorted by the key in byte order, in row groups no larger than the table
    `table_name` allows. `metadata` is text by key, stored in the file's own key-value metadata."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    table = table.reset_index(drop=True).copy()
    for name in table.columns:
        column = table[name]
        if isinstance(column.dtype, pd.CategoricalDtype) or pd.api.types.is_string_dtype(column.dtype):
            table[name] = column.astype(object).where(column.notna(), None)
        elif pd.api.types.is_bool_dtype(column.dtype):
            table[name] = column.astype("boolean")
        elif pd.api.types.is_integer_dtype(column.dtype):
            table[name] = column.astype("Int32" if column.isna().any() else "int32")
    table = table.iloc[_byte_order(table, key)].reset_index(drop=True)
    arrays, fields = [], []
    for name in table.columns:
        column = table[name]
        if column.dtype == object and len(column) and isinstance(column.iloc[0], (list, np.ndarray)):
            array = pa.array([None if v is None else list(map(float, v)) for v in column], type=pa.list_(pa.float64()))
        elif column.dtype == object:
            array = pa.array(column.tolist(), type=pa.string())
        else:
            array = pa.Array.from_pandas(column)
        arrays.append(array)
        fields.append(pa.field(str(name), array.type))
    out = pa.Table.from_arrays(arrays, schema=pa.schema(fields, metadata=metadata))
    _atomically(path, lambda t: pq.write_table(out, t, row_group_size=row_group_limit(table_name)[0]))
    return len(table)


def _table_files(path) -> list[Path]:
    if isinstance(path, (list, tuple)):
        return [Path(f) for f in path]
    path = Path(path)
    return sorted(path.glob("*.parquet")) if path.is_dir() else [path]


def table_rows(path) -> int:
    import pyarrow.parquet as pq

    return sum(pq.ParquetFile(f).metadata.num_rows for f in _table_files(path))


def read_table(path, columns=None) -> pd.DataFrame:
    """One .parquet file or a folder of part files; only the known columns where
    `columns` is given; identifiers as text whether stored plain or as a dictionary."""
    import pyarrow.parquet as pq

    parts = []
    for file in _table_files(path):
        part = pq.read_table(file)
        if columns is not None:
            part = part.select([c for c in columns if c in part.column_names])
        parts.append(part.to_pandas())
    table = pd.concat(parts, ignore_index=True) if len(parts) > 1 else parts[0]
    for name in table.columns:
        column = table[name]
        if isinstance(column.dtype, pd.CategoricalDtype) or pd.api.types.is_string_dtype(column.dtype):
            table[name] = column.astype(object).where(column.notna(), None)
    return table


def read_table_from_arrow(part) -> pd.DataFrame:
    """One Parquet part as `read_table` returns it: identifiers as plain text."""
    table = part.to_pandas()
    for name in table.columns:
        column = table[name]
        if isinstance(column.dtype, pd.CategoricalDtype) or pd.api.types.is_string_dtype(column.dtype):
            table[name] = column.astype(object).where(column.notna(), None)
    return table


def unit_key(table) -> list[str]:
    return [c for c in ("grna_target", "grna_id", "response_id") if c in table.columns]


# Every table of an analysis, from spec/tables.json: the stage that writes it,
# its key, and the columns a reader takes (None: all of them).
TABLE_DEFINITIONS = {t["name"]: t for t in TABLE_SPEC["tables"]}


COVARIATES = "set_analysis_parameters/cell_covariates"
TABLES = {
    name: (t["stage"], list(t["key"]), [c["name"] for c in t["columns"]] if t["extra_columns"] == "ignored" else None)
    for name, t in TABLE_DEFINITIONS.items()
}


def _table_key(name, table):
    """A key column that is not required is part of the key when it is present."""
    return [k for k in TABLES[name][1] if k in table.columns]


# ---------------------------------------------------------------- the analysis folder


def init_analysis(directory, dataset_id: str, response_modality: str, *,
                  software="sceptre_analysis.py", software_version="prototype") -> Path:
    """Create analysis.json once (A1). Packages supply their own name and version."""
    directory = Path(directory)
    if directory.exists() and any(directory.iterdir()):
        raise ValueError(f"{directory} is not empty.")
    _write_record(
        {"analysis_format": FORMAT_VERSION, "software": software,
         "software_version": software_version,
         "response_modality": response_modality, "dataset_id": dataset_id},
        directory / "analysis.json",
    )
    return directory


def analysis_response_modality(directory) -> str:
    """The modality an analysis folder names as its response."""
    name = _read_json(Path(directory) / "analysis.json").get("response_modality")
    if name is None:
        raise ValueError(f"{directory} does not say which modality is its response.")
    return name


def _stage_file(directory, stage) -> Path:
    return Path(directory) / stage / "record.json"


def table_path(directory, name) -> Path:
    return Path(directory) / f"{name}.parquet"


def stages_run(directory) -> list[str]:
    """List saved stage directories. Their contents are checked separately."""
    return [s for s in STAGES if (Path(directory) / s).is_dir()]


def _missing_stages(stage, present):
    return [s for s in STAGES if STAGE_RANK[s] < STAGE_RANK[stage] and s not in present]


def _stage_record_problems(directory, stage):
    path = _stage_file(directory, stage)
    if stage == "run_power_check":
        return ["Power has no record."] if path.exists() else []
    if not path.is_file():
        return ["Required record is missing."]
    return _record_problems(path, path.read_text())


def write_stage(directory, stage, record: dict | None = None, tables=None) -> None:
    """Save one stage. Supply only tables for power and a record for every other stage."""
    directory = Path(directory)
    if not (directory / "analysis.json").exists():
        raise ValueError(f"{directory} is not an analysis folder.")
    missing = _missing_stages(stage, stages_run(directory))
    if missing:
        raise ValueError(f"Stage '{stage}' needs the stage(s) {', '.join(missing)} first.")
    if (directory / stage).exists():
        raise ValueError(f"Stage '{stage}' already exists; clear it first.")
    if stage == "run_power_check" and record is not None:
        raise ValueError("Power has no record.")
    if stage != "run_power_check" and record is None:
        raise ValueError(f"Stage '{stage}' requires a record.")
    # Validate before touching an existing cache or creating the stage folder.
    if record is not None:
        path = _stage_file(directory, stage)
        text = _record_text(record, path)
    if STAGE_RANK[stage] <= STAGE_RANK["run_qc"]:
        _remove_output(table_path(directory, FITS))
    tables = dict(tables or {})
    if stage == "assign_grnas":
        calls = tables.pop("assign_grnas/assignments")
        _atomically(directory / stage / "assignments.h5ad", lambda tmp: write_calls(tmp, calls))
    for name, definition in TABLE_DEFINITIONS.items():
        if definition["stage"] == stage and definition["required"] and name not in tables:
            raise ValueError(f"Missing required stage output {name}.")
    for name, table in tables.items():
        if name not in TABLES or TABLES[name][0] != stage:
            raise ValueError(f"Stage '{stage}' does not write the table {name}.")
        write_table(table, table_path(directory, name), _table_key(name, table), table_name=name)
    if record is not None:
        _atomically(path, lambda t: t.write_text(text))


def _remove_output(path):
    """Stop before changing inputs if an old output cannot be removed."""
    if path.is_symlink():
        raise ValueError(f"Refusing to clear a linked output: {path}")
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)
    if path.exists():
        raise OSError(f"Could not clear {path}.")


def clear_stage(directory, stage) -> None:
    """Discard dependent outputs first. Testing reruns keep the response fits."""
    rank = STAGE_RANK[stage]
    if rank <= STAGE_RANK["run_qc"]:
        _remove_output(table_path(directory, FITS))
    for later in reversed(STAGES):
        if later == stage or STAGE_RANK[later] > rank:
            _remove_output(Path(directory) / later)


# A13. One optional response table for the current analysis.
FITS = TABLE_SPEC["fits"]["table"]


def _can_use_fits(directory, stage):
    """With NT controls only calibration uses a response-only model."""
    if not set(STAGES[:3]) <= set(stages_run(directory)):
        raise ValueError("Response fits require the parameters, assignment and QC stages.")
    if stage is None:
        return True  # inspecting or copying the cache
    if stage not in STAGES[3:]:
        raise ValueError(f"Not a testing stage: {stage}")
    settings = _read_json(_stage_file(directory, "set_analysis_parameters"))["settings"]
    return stage == "run_calibration_check" or settings["control_group"] == "complement"


def write_fits(directory, table: pd.DataFrame, *, stage=None, partitioned=False) -> Path:
    """Save current response fits. Parallel workers use partitioned=True from the start.
    A serial append moves a single existing file into the new directory unchanged.
    """
    if not _can_use_fits(directory, stage):
        raise ValueError("Group-specific fits cannot be saved in the response cache.")
    path = table_path(directory, FITS)
    part = f"part-{uuid.uuid4().hex}.parquet"
    if partitioned:
        path.mkdir(parents=True, exist_ok=True)
    if path.is_file():
        # Only a serial writer can change the layout. Preserve the original on failure.
        staging = path.with_name(f".fits-{uuid.uuid4().hex}")
        staging.mkdir()
        try:
            write_table(table, staging / part, _table_key(FITS, table))
            path.rename(staging / "original.parquet")
            try:
                staging.rename(path)
            except OSError:
                (staging / "original.parquet").rename(path)
                raise
        finally:
            if staging.exists() and not (staging / "original.parquet").exists():
                shutil.rmtree(staging)
        return path / part
    target = path / part if path.is_dir() else path
    write_table(table, target, _table_key(FITS, table))
    return target


def _conflicting_fits(table):
    """Equivalent results from different workers may differ by rounding."""
    repeated = table[table.duplicated("response_id", keep=False)]
    for _, group in repeated.groupby("response_id"):
        first = group.iloc[0]
        for row in group.iloc[1:].itertuples():
            if (len(first.coefficients) != len(row.coefficients)
                    or not np.allclose(first.coefficients, row.coefficients, equal_nan=True, rtol=1e-8)
                    or not np.isclose(first.theta, row.theta, equal_nan=True, rtol=1e-8)):
                return True
    return False


def read_fits(directory, stage=None):
    """Read the cache, or return None if absent or inapplicable to the requested test."""
    path = table_path(directory, FITS)
    if not path.exists() or not _can_use_fits(directory, stage):
        return None
    if not _table_files(path):
        raise ValueError(f"{path} contains no Parquet files.")
    table = read_table(path, TABLES[FITS][2])
    if _conflicting_fits(table):
        raise ValueError("Conflicting fits for the same response.")
    return table.drop_duplicates(subset="response_id").reset_index(drop=True)


def merge_fits(directory) -> list:
    """Compact a partitioned cache while no workers are writing."""
    path = table_path(directory, FITS)
    if not path.is_dir():
        return []
    files = _table_files(path)
    if len(files) < 2:
        return []
    written = write_fits(directory, read_fits(directory), partitioned=True)
    for file in files:
        file.unlink()
    return [written]


def incomplete_pair_tables(contents, screen, strategy):
    """Check known pair keys across all Parquet parts."""
    def same_keys(expected, actual, columns):
        return set(expected[columns].itertuples(index=False, name=None)) == set(actual[columns].itertuples(index=False, name=None))

    for kind, stage in (("discovery", "run_discovery_analysis"), ("positive_control", "run_power_check")):
        pairs = contents.get(f"set_analysis_parameters/{kind}_pairs")
        if pairs is None or strategy is None:
            continue
        targets = ["grna_target", "response_id"]
        guide_map = pd.DataFrame({"grna_target": screen["targets"], "grna_id": screen["grnas"]})
        for name, by_guide in [(f"run_qc/{kind}_pair_qc", strategy != "union"),
                               (f"{stage}/results", strategy == "singleton")]:
            table = contents.get(name)
            columns = targets + (["grna_id"] if by_guide else [])
            if table is None or not set(columns) <= set(table):
                continue
            expected = pairs.merge(guide_map, on="grna_target") if by_guide else pairs
            if not same_keys(expected, table, columns):
                yield name
    for stage in ("run_calibration_check", "run_power_check", "run_discovery_analysis"):
        samples = contents.get(f"{stage}/resamples")
        results = contents.get(f"{stage}/results")
        if samples is not None and results is not None:
            key = unit_key(results)
            if set(key) <= set(samples) and not same_keys(results, samples, key):
                yield f"{stage}/resamples"


def read_analysis(directory, screen_file=None) -> dict:
    """Return analysis metadata, stages, tables and cached fits.
    The keys of stages are the saved stages. Values are their records, or None for power.
    """
    directory = Path(directory)
    analysis = _read_record(directory / "analysis.json")
    check_format(analysis["analysis_format"], directory)
    present = stages_run(directory)
    stages, tables = {}, {}
    for stage in present:
        missing = _missing_stages(stage, present)
        if missing:
            raise ValueError(f"Stage '{stage}' needs the stage(s) {', '.join(missing)} first.")
        faults = _stage_record_problems(directory, stage)
        if faults:
            raise ValueError(f"{stage}/record.json: {faults[0]}")
        stages[stage] = None if stage == "run_power_check" else _read_json(_stage_file(directory, stage))
        if stage == "assign_grnas":
            tables["assign_grnas/assignments"] = read_calls(directory / stage / "assignments.h5ad")
        for name, definition in TABLE_DEFINITIONS.items():
            if definition["stage"] != stage:
                continue
            path = table_path(directory, name)
            if path.exists() and _table_files(path):
                tables[name] = read_table(path, TABLES[name][2])
            elif definition["required"] or path.exists():
                raise ValueError(f"Missing required table {name}.parquet.")
    if screen_file is not None:
        screen = _screen_identity(screen_file, analysis["response_modality"])
        perturb_seq_data.check_format(screen["data_format"], "The data file")
        if "responses" not in screen or screen["id"] != analysis["dataset_id"]:
            raise ValueError("The selected screen does not match the analysis.")
        strategy = stages.get("set_analysis_parameters", {}).get("settings", {}).get("grna_integration_strategy")
        for name in incomplete_pair_tables(tables, screen, strategy):
            raise ValueError(f"Incomplete pair table {name}.")
        for name in ("run_qc/cells", COVARIATES):
            if name in tables and set(tables[name]["cell_id"]) != set(screen["cells"]):
                raise ValueError(f"Incomplete cell table {name}.")
        calls = tables.get("assign_grnas/assignments")
        if calls is not None and (list(calls.obs_names) != screen["cells"] or list(calls.var_names) != screen["grnas"]):
            raise ValueError("Assignment axes differ from the selected screen.")
    fits = read_fits(directory)
    if fits is not None:
        tables[FITS] = fits
    return {
        "analysis_format": analysis["analysis_format"],
        "software": analysis["software"],
        "software_version": analysis["software_version"],
        "response_modality": analysis.get("response_modality"),
        "dataset_id": analysis["dataset_id"],
        "stages": stages,
        "tables": tables,
    }


# ---------------------------------------------------------------- derivations

# Values a package holds that follow from the files; both languages derive them
# the same way.


def top_grna(counts, grna_ids) -> pd.DataFrame:
    """Each cell's gRNA with the most UMIs (the first on a tie) and its share of the
    cell's gRNA UMIs (D6)."""
    from scipy import sparse

    coo = sparse.coo_matrix(counts)
    order = np.lexsort((coo.col, -coo.data.astype(float), coo.row))
    rows, first = np.unique(coo.row[order], return_index=True)
    max_grna = np.full(counts.shape[0], None, dtype=object)
    max_grna[rows] = np.asarray(grna_ids, dtype=object)[coo.col[order][first]]
    fraction = np.full(counts.shape[0], np.nan)
    fraction[rows] = coo.data[order][first] / np.asarray(counts.sum(axis=1)).reshape(-1)[rows]
    return pd.DataFrame({"max_grna": max_grna, "max_grna_frac_umis": fraction})


def grna_groups(grna_table: pd.DataFrame, strategy: str) -> np.ndarray:
    """The gRNA group of each gRNA under an integration strategy."""
    if strategy == "union":
        return grna_table["grna_target"].to_numpy(dtype=object)
    targets = grna_table["grna_target"].to_numpy(dtype=object)
    return np.where(targets == "non-targeting", "non-targeting", grna_table["grna_id"].to_numpy(dtype=object))


def expand_pairs(pairs: pd.DataFrame, grna_table: pd.DataFrame) -> pd.DataFrame:
    """The pairs as a package tests them: one row per (gRNA group, response)."""
    groups = grna_table.loc[grna_table["grna_group"] != "non-targeting", ["grna_target", "grna_group"]].drop_duplicates()
    out = pairs.merge(groups, on="grna_target", how="inner", sort=False)
    return out[["grna_target", "response_id", "grna_group"]].reset_index(drop=True)


def cells_by_grna(assignments: pd.DataFrame, grna_ids, cells: pd.Index) -> dict:
    """Each gRNA's cells (positions among the data file's cells, ascending) (A8)."""
    position = cells.get_indexer(assignments["cell_id"])
    grouped = pd.Series(position).groupby(assignments["grna_id"].to_numpy(), sort=False)
    found = {k: np.sort(v.to_numpy(dtype=np.int64)) for k, v in grouped}
    return {g: found.get(g, np.empty(0, dtype=np.int64)) for g in grna_ids}


def group_cells(initial: dict, grna_table: pd.DataFrame):
    """Each targeting group's cells (gRNA by gRNA, each cell once) and each
    non-targeting gRNA's cells."""
    targeting = (grna_table["grna_group"] != "non-targeting").to_numpy()
    groups = {}
    for group in dict.fromkeys(grna_table.loc[targeting, "grna_group"]):
        ids = grna_table.loc[grna_table["grna_group"] == group, "grna_id"]
        groups[group] = pd.unique(np.concatenate([initial[i] for i in ids])).astype(np.int64)
    return groups, {i: initial[i] for i in grna_table.loc[~targeting, "grna_id"]}


def grnas_per_cell(initial: dict, n_cells: int) -> np.ndarray:
    return np.bincount(np.concatenate(list(initial.values())).astype(np.int64), minlength=n_cells)


def not_one_grna(initial: dict, n_cells: int) -> np.ndarray:
    """In low MOI, the cells that do not carry exactly one gRNA."""
    return np.flatnonzero(grnas_per_cell(initial, n_cells) != 1)


def qc_assignments(groups: dict, nt: dict, cells_in_use: np.ndarray, nt_cells_control: bool):
    """After QC: positions among the cells in use; with the NT cells as the control
    group, each non-targeting gRNA's cells as positions among all NT cells."""
    size = int(cells_in_use.max()) + 1 if cells_in_use.size else 0
    position = np.full(size, -1, dtype=np.int64)
    position[cells_in_use] = np.arange(cells_in_use.size)

    def among(cells):
        found = position[cells[cells < size]]
        return np.sort(found[found >= 0])

    groups = {k: among(v) for k, v in groups.items()}
    nt = {k: among(v) for k, v in nt.items()}
    all_nt = None
    if nt_cells_control:
        all_nt = pd.unique(np.concatenate(list(nt.values()))).astype(np.int64) if nt else np.empty(0, dtype=np.int64)
        stop = np.cumsum([len(v) for v in nt.values()])
        start = np.concatenate([[0], stop[:-1]])
        nt = {k: np.arange(a, b, dtype=np.int64) for k, a, b in zip(nt, start, stop, strict=True)}
    return groups, nt, all_nt


def n_pairs_passing(pair_qc: pd.DataFrame, strategy: str) -> int:
    """How many pairs pass pairwise QC, as sceptre counts them: under the bonferroni
    strategy a (target, response) pair passes if any of its gRNAs does."""
    passed = pair_qc["pass_qc"].astype(bool)
    if strategy != "bonferroni":
        return int(passed.sum())
    return int(passed.groupby([pair_qc["grna_target"], pair_qc["response_id"]]).any().sum())


def significance_threshold(result: pd.DataFrame):
    """The largest p-value called significant, or None: `significant` is then
    p_value <= threshold, which no part file needs the whole table for (A12)."""
    called = result["significant"].fillna(False).to_numpy(dtype=bool)
    return float(result.loc[called, "p_value"].max()) if called.any() else None


def add_significant(result: pd.DataFrame, threshold) -> pd.DataFrame:
    result = result.copy()
    missing = result["p_value"].isna()
    called = pd.array(np.zeros(len(result), dtype=bool) if threshold is None else (result["p_value"] <= threshold).to_numpy(), dtype="boolean")
    called[missing.to_numpy()] = pd.NA
    result["significant"] = called
    return result


def log_2_of(fold_change) -> np.ndarray:
    """sceptre's formula: log(x) / log(2), which is not always what log2(x) returns."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log(np.asarray(fold_change, dtype=float)) / np.log(2.0)


def add_log_2_fold_change(result: pd.DataFrame) -> pd.DataFrame:
    if "log_2_fold_change" in result or "fold_change" not in result:
        return result
    result = result.copy()
    after = max(list(result.columns).index(c) for c in ("fold_change", "se_fold_change") if c in result)
    result.insert(after + 1, "log_2_fold_change", log_2_of(result["fold_change"]))
    return result


def resample_columns(table: pd.DataFrame) -> list[str]:
    return [c for c in table.columns if re.fullmatch(r"z_null_[0-9]+", str(c))]


def resamples_table(result: pd.DataFrame):
    """Resampled statistics: packages hold them as columns z_null_1, z_null_2, ...
    padded with missing values; the file holds one list per pair (A12)."""
    columns = resample_columns(result)
    if not columns:
        return None
    values = result[columns].to_numpy(dtype=float)
    out = result[unit_key(result)].reset_index(drop=True).copy()
    out["z_null"] = [row[~np.isnan(row)].tolist() for row in values]
    return out


def add_resamples(result: pd.DataFrame, resamples) -> pd.DataFrame:
    if resamples is None:
        return result
    key = unit_key(result)
    lists = result[key].merge(resamples, on=key, how="left")["z_null"]
    width = max(len(z) for z in lists)
    values = np.full((len(result), width), np.nan)
    for i, z in enumerate(lists):
        values[i, : len(z)] = z
    wide = pd.DataFrame(values, columns=[f"z_null_{j + 1}" for j in range(width)], index=result.index)
    return pd.concat([result, wide], axis=1)


def design_matrix(formula, covariates):
    """Expand the additive A14 subset in formula order with R treatment coding."""
    if not formula_in_subset(formula):
        raise ValueError("Unsupported analysis formula.")
    terms = re.findall(r"log\([^()]+\)|[\w.]+", re.sub(r"\s+", "", formula.split("~", 1)[1]))
    intercept = True
    for term in terms:
        if term in ("0", "1"):
            intercept = term == "1"
    columns = {"(Intercept)": np.ones(len(covariates))} if intercept else {}
    full_factor = not intercept
    for term in dict.fromkeys(terms):
        if term in ("0", "1"):
            continue
        if term.startswith("log("):
            name = term[4:-1].split("+")[0]
            offset = int("+" in term)
            columns[f"log({name} + 1)" if offset else term] = np.log(covariates[name] + offset)
        elif isinstance(covariates[term].dtype, pd.CategoricalDtype):
            values = covariates[term]
            levels = values.cat.categories[0 if full_factor else 1:]
            for level in levels:
                columns[term + str(level)] = (values == level).astype(float).where(values.notna())
            full_factor = False
        else:
            columns[term] = covariates[term]
    return pd.DataFrame(columns, index=covariates.index)


def model_columns(screen_file, modality, formula, brought):
    """Read only the formula's columns and align analysis-local rows by cell ID."""
    import h5py
    from anndata.io import read_elem

    with h5py.File(screen_file) as f:
        cells = _index_of(f["mod/grna/obs"])
        frame = pd.DataFrame(index=cells)
        wanted = set(formula_covariates(formula))
        for prefix, table in [("", f["obs"])] + [(m + "_", f[f"mod/{m}/obs"]) for m in (GRNA, modality) if m in f["mod"]]:
            for key in table:
                name = prefix + key
                if name in wanted and key != table.attrs["_index"]:
                    frame[name] = read_elem(table[key])
        if brought is not None and "cell_id" in brought and not brought["cell_id"].duplicated().any():
            for name in wanted.intersection(brought).difference(frame.columns):
                values = brought.set_index("cell_id")[name].reindex(cells)
                if pd.api.types.is_string_dtype(values.dtype) and all(isinstance(v, str) for v in values.dropna()):
                    values = pd.Categorical(values, categories=sorted(set(values.dropna()), key=str.encode))
                frame[name] = values
        return frame


def formula_in_subset(text: str) -> bool:
    """Additive formulas only: each term a covariate name, log(x) or log(x + 1),
    with 0 or 1 for the intercept (A14)."""
    rhs = re.sub(r"\s", "", text.split("~", 1)[1])
    terms, depth, start = [], 0, 0
    for i, char in enumerate(rhs):
        depth += (char == "(") - (char == ")")
        if char == "+" and depth == 0:
            terms.append(rhs[start:i])
            start = i + 1
    terms.append(rhs[start:])
    name = "[A-Za-z][A-Za-z0-9_.]*"
    return all(re.fullmatch(rf"0|1|{name}|log\({name}\)|log\({name}\+1\)", t) for t in terms)


def formula_covariates(text: str) -> list[str]:
    """The covariates an additive formula names (A14.8)."""
    rhs = re.sub(r"\s", "", text.split("~", 1)[1])
    names = re.findall(r"[A-Za-z][A-Za-z0-9_.]*", re.sub(r"log\(", "(", rhs))
    return sorted(set(names))


# ---------------------------------------------------------------- comparing and describing


def rows_sorted(table: pd.DataFrame) -> pd.DataFrame:
    """A table with its columns and rows in a fixed order, for comparing."""
    columns = sorted(map(str, table.columns))
    plain = table.rename(columns=str)[columns].astype(object)
    plain = plain.where(plain.notna(), None)
    order = sorted(range(len(plain)), key=lambda i: tuple(repr(v) for v in plain.iloc[i]))
    return plain.iloc[order].reset_index(drop=True)


def same_table(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    """Whether two tables hold the same rows, in any order."""
    if len(a) != len(b) or sorted(map(str, a.columns)) != sorted(map(str, b.columns)):
        return False
    x, y = rows_sorted(a), rows_sorted(b)
    for column in x.columns:
        for u, v in zip(x[column], y[column], strict=True):
            if isinstance(u, (list, np.ndarray)) or isinstance(v, (list, np.ndarray)):
                if not np.array_equal(np.asarray(u, dtype=float), np.asarray(v, dtype=float)):
                    return False
            elif u != v and not (u is None and v is None):
                return False
    return True


def file_listing(directory) -> pd.DataFrame:
    directory = Path(directory)
    files = sorted(p for p in directory.rglob("*") if p.is_file())
    return pd.DataFrame({"file": [str(p.relative_to(directory)) for p in files], "kilobytes": [round(p.stat().st_size / 1024, 1) for p in files]})


def _screen_identity(file, response_modality) -> dict:
    """What validate_analysis() needs from a data file, read without building an object."""
    import h5py

    with h5py.File(file, "r") as f:
        out = {
            "modalities": list(f["mod"]),
            "data_format": _text(f[f"uns/{VERSION_ENTRY}"][()])[0] if f"uns/{VERSION_ENTRY}" in f else None,
            "id": _text(f[f"uns/{ID_ENTRY}"][()])[0] if f"uns/{ID_ENTRY}" in f else None,
            "cells": _index_of(f["mod/grna/obs"]),
            "grnas": _index_of(f["mod/grna/var"]),
        }
        target = f["mod/grna/var/grna_target"]
        if _encoding(target) == "categorical":
            categories = _text(target["categories"][()])
            out["targets"] = [categories[c] for c in target["codes"][()]]
        else:
            out["targets"] = _text(target[()])
        if response_modality in f["mod"]:
            out["responses"] = _index_of(f[f"mod/{response_modality}/var"])
        # the covariates the data file provides to a model, named as in A14.4
        def columns(table):
            return [k for k in f[table] if k != f[table].attrs.get("_index", "_index")]

        out["covariates"] = columns("obs") + [f"{m}_{c}" for m in ("grna", response_modality) if m in f["mod"] for c in columns(f"mod/{m}/obs")]
    return out


def _record_problems(path, text) -> list[str]:
    """Select the stage schema by folder, independently of the record contents."""
    if path.name == "analysis.json":
        return _schema_problems_text(text, "analysis.schema.json")
    return _schema_problems_text(text, "stage.schema.json", path.parent.name)


def _check_record(path, text):
    faults = _record_problems(path, text)
    if faults:
        raise ValueError(f"{path}: {faults[0]}")


def _read_record(path):
    text = path.read_text()
    _check_record(path, text)
    return json.loads(text)


def _schema_problems_text(text, schema, stage=None) -> list[str]:
    import jsonschema

    try:
        value = json.loads(text)
    except ValueError:
        return ["is not valid JSON."]
    definition = _read_json(SPEC_DIR / schema)
    if stage is not None:
        definition["$ref"] = f"#/definitions/{stage}"
    validator = jsonschema.Draft7Validator(definition)
    return sorted({("/" + "/".join(map(str, e.absolute_path))) + " " + e.message for e in validator.iter_errors(value)})


def _column_kind(type_) -> str:
    import pyarrow as pa

    if pa.types.is_dictionary(type_):
        type_ = type_.value_type
    if pa.types.is_string(type_) or pa.types.is_large_string(type_):
        return "string"
    if pa.types.is_boolean(type_):
        return "boolean"
    if pa.types.is_integer(type_):
        return "int32" if type_ == pa.int32() else "other"
    if pa.types.is_floating(type_):
        return "double"
    if (pa.types.is_list(type_) or pa.types.is_large_list(type_)) and pa.types.is_floating(type_.value_type):
        return "list<double>"
    return "other"


def validate_analysis(directory, screen_file=None) -> pd.DataFrame:
    import pyarrow.parquet as pq

    directory = Path(directory)
    log = _Problems()
    path = directory / "analysis.json"
    if not path.exists():
        log.add("A1.1", "analysis.json", "is missing.")
        return log.all()
    faults = _record_problems(path, path.read_text())
    for fault in faults:
        log.add("A1.1", "analysis.json", fault)
    analysis = None if faults else _read_json(path)
    if analysis is not None and not known_major(analysis["analysis_format"]):
        log.add("A1.1", "analysis.json", "is in a format this validator does not know.")

    # Check prerequisites and records independently of the required stage outputs.
    present = stages_run(directory)
    records = {}
    for stage in present:
        missing = _missing_stages(stage, present)
        if missing:
            log.add("A2.2", stage, f"The stage needs the stage(s) {', '.join(missing)} first.")
        faults = _stage_record_problems(directory, stage)
        for fault in faults:
            log.add("A2.1", f"{stage}/record.json", fault)
        if not faults and stage != "run_power_check":
            records[stage] = _read_json(_stage_file(directory, stage))

    tables = {}
    calls = None
    call_path = directory / "assign_grnas/assignments.h5ad"
    if "assign_grnas" in present:
        try:
            calls = read_calls(call_path)
        except AssignmentFlagError as error:
            log.add("A8.2", str(call_path.name), str(error))
        except Exception as error:
            log.add("A8.1", str(call_path.name), str(error))
    for name, definition in TABLE_DEFINITIONS.items():
        stage = definition["stage"]
        if name != FITS and stage not in present:
            continue
        path = table_path(directory, name)
        if path.exists() and _table_files(path):
            try:
                table_rows(path)
                tables[name] = path
            except Exception:
                log.add("A5.1", name, "cannot be read as Parquet.")
        elif definition["required"] or path.exists():
            log.add("A5.1", name, "required table is missing or has no parts.")

    cache = table_path(directory, FITS)
    if cache.exists():
        if not set(STAGES[:3]) <= set(present):
            log.add("A13.3", str(cache), "Response fits require the parameters, assignment and QC stages.")
        if cache.is_dir() and any(not f.is_file() or f.suffix != ".parquet" for f in cache.iterdir()):
            log.add("A13.1", str(cache), "The cache directory must contain only Parquet parts.")

    # each table against its definition
    strategy = records.get("set_analysis_parameters", {}).get("settings", {}).get("grna_integration_strategy")
    contents = {}
    for name, full in tables.items():
        definition, where = TABLE_DEFINITIONS[name], f"{name}.parquet"
        parts = []
        for file in _table_files(full):
            parquet = pq.ParquetFile(file)
            limit, rule = row_group_limit(name)
            if any(parquet.metadata.row_group(i).num_rows > limit for i in range(parquet.metadata.num_row_groups)):
                log.add(rule, where, f"has a row group of more than {limit} rows.")
            parts.append(parquet.read())
        ok = True
        for column in definition["columns"]:
            for part in parts:
                if column["name"] not in part.column_names:
                    if column["required"]:
                        log.add("A7.1", where, f"has no column `{column['name']}`.")
                        ok = False
                elif _column_kind(part.schema.field(column["name"]).type) != column["type"]:
                    log.add("A7.1", where, f"The column `{column['name']}` is not of type {column['type']}.")
                    ok = False
                elif not column.get("nullable") and column["type"] != "list<double>" and part[column["name"]].null_count:
                    log.add("A7.1", where, f"The column `{column['name']}` has missing values.")
                    ok = False
        # the verdict of pairwise QC follows from the two counts and the thresholds (A10.4)
        if definition.get("pass_qc_from_counts") and ok and "run_qc" in records:
            limits = records["run_qc"]["settings"]
            for part in parts:
                enough = (part["n_nonzero_trt"].to_numpy() >= limits["n_nonzero_trt_thresh"]) & (part["n_nonzero_cntrl"].to_numpy() >= limits["n_nonzero_cntrl_thresh"])
                if not np.array_equal(enough, part["pass_qc"].to_numpy(zero_copy_only=False)):
                    log.add(definition["pass_qc_from_counts"], where, "`pass_qc` does not follow from the two counts and the thresholds of the QC record.")
                    break
        # a stored logarithm agrees with the column it is the logarithm of (A12.2)
        agree = definition.get("log_2_of")
        if agree and ok and agree["of"] in parts[0].column_names:
            for part in parts:
                held, source = (part[agree[k]].to_numpy(zero_copy_only=False).astype(float) for k in ("column", "of"))
                both = ~np.isnan(held) & ~np.isnan(source)
                if not np.allclose(held[both], log_2_of(source[both]), rtol=agree["relative_tolerance"], atol=0):
                    log.add(agree["rule"], where, f"`{agree['column']}` is not the base-2 logarithm of `{agree['of']}`.")
                    break
        for column in definition.get("forbidden_columns", []):
            if column["name"] in parts[0].column_names:
                log.add(column["rule"], where, f"must not have the column `{column['name']}`.")
        # a column present under some gRNA integration strategies only (A10.3, A12.6)
        for column in definition["columns"]:
            if "present_under" not in column or strategy is None:
                continue
            expected = strategy in column["present_under"]
            if expected != (column["name"] in parts[0].column_names):
                verb = "needs" if expected else "must not have"
                log.add(column["rule"], where, f"{verb} the column `{column['name']}` under the strategy '{strategy}'.")
        if not ok:
            continue
        # within one file the key is sorted and unique; across the parts of the fit
        # cache it need not be unique
        across_parts = definition.get("unique_across_parts", True)
        frames = [read_table_from_arrow(part) for part in parts]
        for frame in frames:
            key = _table_key(name, frame)
            if len(frame) > 1 and _byte_order(frame, key) != list(range(len(frame))):
                log.add("A7.2", where, f"The rows are not sorted by {', '.join(key)}.")
            if not across_parts and frame.duplicated(subset=key).any():
                log.add("A7.4", where, f"Two rows of one file have the same {', '.join(key)}.")
        # the parts already read, put together: each table is read once
        whole = frames[0] if len(frames) == 1 else pd.concat(frames, ignore_index=True, join="inner")
        key = _table_key(name, whole)
        if across_parts and whole.duplicated(subset=key).any():
            log.add("A7.4", where, f"Two rows have the same {', '.join(key)}.")
        if name == FITS and _conflicting_fits(whole):
            log.add("A13.4", where, "Conflicting fits for the same response.")
        contents[name] = whole

    # covariates the analysis brings (A14.6): numbers or text, named like a data file's columns
    brought = contents.get(COVARIATES)
    if brought is not None:
        definition = TABLE_DEFINITIONS[COVARIATES]
        for name in [c for c in brought.columns if c != "cell_id"]:
            column = brought[name]
            is_text = column.map(lambda v: isinstance(v, str)).all()
            if not re.fullmatch(definition["covariate_name_pattern"], str(name)):
                log.add("A14.6", f"{COVARIATES}.parquet", f"`{name}` is not a valid covariate name.")
            elif not (pd.api.types.is_float_dtype(column.dtype) or is_text):
                log.add("A14.6", f"{COVARIATES}.parquet", f"The covariate `{name}` must be a double, or text with no missing values.")
    parameters = records.get("set_analysis_parameters")
    if parameters is not None:
        if not formula_in_subset(parameters["settings"]["formula"]):
            log.add("A14.1", "set_analysis_parameters/record.json", "The formula is outside the additive subset.")
        # A13.2. Check every fit against the current design.
        formula = parameters["settings"]["formula"]
        if screen_file and analysis and FITS in contents and formula_in_subset(formula):
            frame = model_columns(screen_file, analysis["response_modality"], formula, brought)
            if set(formula_covariates(formula)) <= set(frame):
                width = design_matrix(formula, frame).shape[1]
                if any(len(c) != width for c in contents[FITS]["coefficients"] if c is not None):
                    log.add("A13.2", FITS, "A fit does not have one coefficient per term of the design.")

    # against the data file
    if screen_file is not None and analysis is not None:
        screen = _screen_identity(screen_file, analysis["response_modality"])
        if not perturb_seq_data.known_major(screen["data_format"]):
            log.add("A1.2", "uns/data_format", "The data file has a missing or unsupported format version.")
        if "responses" not in screen:
            log.add("A1.2", "analysis.json", f"The data file has no modality named '{analysis['response_modality']}'.")
        else:
            if analysis["dataset_id"] != screen["id"]:
                log.add("A1.2", "analysis.json", "`dataset_id` is not that of the data file.")
            known = {"cell_id": set(screen["cells"]), "response_id": set(screen["responses"])}
            for name, table in contents.items():
                for column, values in known.items():
                    if column in table and not set(table[column]) <= values:
                        log.add("A7.5", f"{name}.parquet", f"`{column}` names something the data file does not have.")
            if calls is not None and (list(calls.obs_names) != screen["cells"] or list(calls.var_names) != screen["grnas"]):
                log.add("A8.1", "assign_grnas/assignments.h5ad", "Cell or guide IDs differ from the ordered screen axes.")
            for name in ("set_analysis_parameters/discovery_pairs", "set_analysis_parameters/positive_control_pairs"):
                if name in contents and not set(contents[name]["grna_target"]) <= set(screen["targets"]):
                    log.add("A7.5", f"{name}.parquet", "`grna_target` names something the data file does not have.")
            for name in incomplete_pair_tables(contents, screen, strategy):
                log.add("A5.2", name, "The table does not cover the expected pair IDs.")
            calibration = contents.get("run_calibration_check/results")
            if calibration is not None and strategy:
                units = calibration.get("grna_target" if strategy == "union" else "grna_id")
                controls = {g for g, t in zip(screen["grnas"], screen["targets"]) if t == "non-targeting"}
                if units is not None and (any("&" in g for g in controls) or
                                          any(not set(group.split("&")) <= controls for group in units.unique())):
                    log.add("A11.1", "run_calibration_check/results", "Ambiguous or unknown calibration guide.")
            # covariates: one row per cell, no name the data file already provides, and
            # every covariate of the formula found in one of the two places (A14.6 to A14.8)
            own = [] if brought is None else [c for c in brought.columns if c != "cell_id"]
            if brought is not None and set(brought["cell_id"]) != set(screen["cells"]):
                log.add("A14.6", f"{COVARIATES}.parquet", "does not have one row per cell of the data file.")
            for name in sorted(set(own) & set(screen["covariates"])):
                log.add("A14.7", f"{COVARIATES}.parquet", f"The covariate `{name}` is already provided by the data file.")
            if parameters is not None and formula_in_subset(parameters["settings"]["formula"]):
                for name in formula_covariates(parameters["settings"]["formula"]):
                    if name not in set(own) | set(screen["covariates"]):
                        log.add("A14.8", "set_analysis_parameters/record.json", f"The formula names `{name}`, which is neither a covariate of the data file nor one the analysis brings.")
            kept = contents.get("run_qc/cells")
            if kept is not None and set(kept["cell_id"]) != set(screen["cells"]):
                log.add("A9.1", "run_qc/cells.parquet", "does not have one row per cell of the data file.")
    return log.all()
