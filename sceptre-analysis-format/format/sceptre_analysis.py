"""The sceptre analysis format (draft, format 0.1): Python validator, and
temporary writers and readers.

SPEC.md states the rules and RATIONALE.md the reasons. Section numbers below
(A1, A10, ...) refer to both. The tables of an analysis, the stages and the shape
of the JSON records are read from spec/ (tables.json and three JSON Schemas),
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
from datetime import datetime, timezone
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
    """The fit-cache hash of an ordered list of in-use cell IDs (A13.1)."""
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


def screen_fingerprint(cells, responses, guides):
    """Hash three ordered axes. Prefix each axis with its decimal length and LF."""
    digest = hashlib.sha256()
    for axis in (cells, responses, guides):
        digest.update(f"{len(axis)}\n".encode("ascii"))
        for identifier in axis:
            digest.update(str(identifier).encode("utf-8"))
            digest.update(b"\n")
    return digest.hexdigest()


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


def _write_json(value, path) -> None:
    _atomically(path, lambda t: Path(t).write_text(json.dumps(value, indent=2) + "\n"))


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


def screen_link(mdata, file=None, directory=None) -> dict:
    """What an analysis records about its data file (A1)."""
    response = mdata[response_of(mdata)]
    link = {
        "id": str(mdata.uns[ID_ENTRY]),
        "ids_sha256": screen_fingerprint(response.obs_names, response.var_names, mdata[GRNA].var_names),
    }
    # for people: which dataset this is; not part of the identity a reader checks
    if mdata.uns.get("title"):
        link["title"] = str(mdata.uns["title"])
    # a hint only, and only when the data file is near the analysis (A1.4)
    if file is not None and nearby_path(file, directory) is not None:
        link["path"] = nearby_path(file, directory)
    return link


def nearby_path(file, directory):
    """The data file's path relative to an analysis folder, if the file is in the
    folder's parent or grandparent (the `analyses/<name>/` convention) or below one
    of them; otherwise None. A far-away file would give a long chain of `..` that
    names directories and helps nobody."""
    path = Path(os.path.relpath(Path(file).resolve(), Path(directory).resolve())).as_posix()
    return None if path.split("/").count("..") > 2 else path


# ---------------------------------------------------------------- the analysis folder


def init_analysis(directory, link: dict, response_modality: str) -> Path:
    """Start an analysis folder: which data file it analyses and which of its
    modalities is the response (A1)."""
    directory = Path(directory)
    if directory.exists() and any(directory.iterdir()):
        raise ValueError(f"{directory} is not empty.")
    _write_json(
        {"format": FORMAT_VERSION, "response_modality": response_modality, "screen": link},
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
    """An analysis folder has one folder per stage: the stage's record and its
    tables (A2). A table's name is its path without `.parquet`: "run_qc/cells"."""
    return Path(directory) / stage / "record.json"


def table_path(directory, name) -> Path:
    return Path(directory) / f"{name}.parquet"


def stages_run(directory) -> list[str]:
    return [s for s in STAGES if _stage_file(directory, s).exists()]


def write_stage(directory, stage, record: dict, tables=None, provenance=None) -> None:
    """Write one stage into its folder: its outputs first, then its completion record (A2, A5)."""
    directory = Path(directory)
    if not (directory / "analysis.json").exists():
        raise ValueError(f"{directory} is not an analysis folder.")
    missing = [s for s in STAGES if STAGE_RANK[s] < STAGE_RANK[stage] and s not in stages_run(directory)]
    if missing:
        raise ValueError(f"Stage '{stage}' needs the stage(s) {', '.join(missing)} first.")
    if _stage_file(directory, stage).exists():
        raise ValueError(f"Stage '{stage}' is already written; clear it first.")
    # a folder without a record is a stage that did not finish: nothing of it is kept (A4.1)
    shutil.rmtree(directory / stage, ignore_errors=True)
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
    provenance = dict(provenance or {"package": "sceptre_analysis.py", "version": "prototype", "language": "Python"})
    provenance.setdefault("written_at", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
    _write_json({"stage": stage, **record, "provenance": provenance}, _stage_file(directory, stage))


def clear_stage(directory, stage) -> None:
    """Remove a stage and every later stage: their folders, records first (A4).
    The fit cache goes too when the QC stage or an earlier one is cleared, and
    stays when only a testing stage is (A13)."""
    directory = Path(directory)
    cleared = [s for s in STAGES if s == stage or STAGE_RANK[s] > STAGE_RANK[stage]]
    for later in cleared:
        # the record goes first: a stage without a record has not run
        _stage_file(directory, later).unlink(missing_ok=True)
        shutil.rmtree(directory / later, ignore_errors=True)
    if TABLE_SPEC["fits"]["cleared_with"] in cleared:
        shutil.rmtree(directory / FITS, ignore_errors=True)


# The fit cache (A13): fits/response/, a folder of part files and nothing else,
# outside the stages. It is no stage's output and is listed in no record. Each
# writer adds a part of its own, and each part says how its fits were made, in the
# Parquet file's own key-value metadata. No file is shared between writers, so
# there is nothing to keep in step: a part made for other cells, another formula
# or another method is simply not used.
FITS = TABLE_SPEC["fits"]["folder"]


FIT_KEY = TABLE_SPEC["fits"]["identity_key"]


def formula_key(text) -> str:
    """A formula is the same formula however it is spaced (A13.5)."""
    return re.sub(r"\s", "", str(text))


def _identity_value(identity: dict, name):
    value = identity.get(name)
    return formula_key(value) if name == "formula" and value is not None else value


def same_identity(a: dict, b: dict) -> bool:
    """Identities are compared as parsed values, never as text."""
    return all(_identity_value(a, name) == _identity_value(b, name) for name in set(a) | set(b))


def _fit_identity_text(file):
    """The identity a part carries, as the text stored, or None."""
    import pyarrow.parquet as pq

    value = (pq.ParquetFile(file).metadata.metadata or {}).get(FIT_KEY.encode())
    return None if value is None else value.decode()


def fit_parts(directory) -> list:
    """Every part of the cache with the identity it carries: (file, identity). The
    identity is None where a part has none or it is not a JSON object; a reader
    ignores such a part (A13.5)."""
    out = []
    folder = Path(directory) / FITS
    for file in _table_files(folder) if folder.is_dir() else []:
        text = _fit_identity_text(file)
        try:
            identity = None if text is None else json.loads(text)
        except ValueError:
            identity = None
        out.append((file, identity if isinstance(identity, dict) else None))
    return out


def _qc_cell_hash(screen_cells, qc):
    in_use = set(qc.loc[qc["in_use"], "cell_id"])
    return sha256_ids(cell for cell in screen_cells if cell in in_use)


def _analysis_fit_fields(directory):
    """What the folder alone says of the identity its fits must have: everything
    but the cells in use, whose hash needs the data file's order of cells."""
    directory = Path(directory)
    if not {"set_analysis_parameters", "run_qc"} <= set(stages_run(directory)):
        return None
    settings = _read_json(_stage_file(directory, "set_analysis_parameters"))["settings"]
    return {
        "screen_id": _read_json(directory / "analysis.json")["screen"]["id"],
        "formula": settings["formula"],
        "control_group": settings["control_group"],
    }


def _matches(identity, fields) -> bool:
    return identity is not None and all(_identity_value(identity, k) == _identity_value(fields, k) for k in fields)


def write_fits(directory, table: pd.DataFrame, identity: dict) -> Path:
    """Add a part holding `table`, with the identity of its fits inside it."""
    directory = Path(directory)
    if not {"set_analysis_parameters", "run_qc"} <= set(stages_run(directory)):
        raise ValueError("Fits can be saved once the parameters and qc stages are written.")
    part = directory / FITS / f"part-{uuid.uuid4().hex[:12]}.parquet"
    write_table(table, part, _table_key(FITS, table), {FIT_KEY: json.dumps(identity, sort_keys=True)})
    return part


def merge_fits(directory) -> list:
    """Replace the parts that carry one identity by a single part holding their
    fits (A13.4). For a writer that knows no job is still adding to the cache.
    Returns the parts written."""
    by_identity = {}
    for file, identity in fit_parts(directory):
        if identity is not None:
            by_identity.setdefault(json.dumps(identity, sort_keys=True), []).append(file)
    written = []
    for text, files in by_identity.items():
        if len(files) > 1:
            table = read_table(files, TABLES[FITS][2]).drop_duplicates(subset="response_id").reset_index(drop=True)
            written.append(write_fits(directory, table, json.loads(text)))
            for file in files:
                file.unlink()
    return written


def read_fits(directory, identity=None):
    """The cached fits made as `identity` says, and that identity, or None if no
    part has it. Parts with another identity, or with none, are ignored. Two parts
    may hold the same response; a reader takes either.

    Without `identity`, the parts made for this analysis's own parameters are
    returned. If those were made for more than one set of cells (parts left by an
    earlier QC), the folder alone cannot say which set is current, and None is
    returned: give the identity."""
    parts = fit_parts(directory)
    if identity is None:
        fields = _analysis_fit_fields(directory)
        if fields is None:
            return None
        found = [i for _, i in parts if _matches(i, fields)]
        if not found or not all(same_identity(i, found[0]) for i in found):
            return None
        identity = found[0]
    files = [file for file, i in parts if i is not None and same_identity(i, identity)]
    if not files:
        return None
    table = read_table(files, TABLES[FITS][2]).drop_duplicates(subset="response_id").reset_index(drop=True)
    return {"identity": identity, "table": table}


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
    """An analysis folder: its link, the record of each stage that ran, their
    tables (named as in TABLES), and the fit cache if there is one."""
    directory = Path(directory)
    analysis = _read_json(directory / "analysis.json")
    check_format(analysis.get("format"), directory)
    if "ids_sha256" not in analysis.get("screen", {}):
        raise ValueError("The analysis is missing the required screen.ids_sha256 fingerprint.")
    stages = {s: _read_json(_stage_file(directory, s)) for s in stages_run(directory)}
    tables = {}
    for stage, record in stages.items():
        # The record must belong to this stage (A2.1).
        if record.get("stage") != stage:
            raise ValueError(f"{stage}/record.json says it is the record of the stage '{record.get('stage')}'.")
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
    fit_identity = None
    if screen_file is not None:
        screen = _screen_identity(screen_file, analysis["response_modality"])
        if "responses" not in screen or screen["id"] != analysis["screen"]["id"] or screen_fingerprint(
                screen["cells"], screen["responses"], screen["grnas"]) != analysis["screen"]["ids_sha256"]:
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
        if "run_qc/cells" in tables and (directory / FITS).is_dir():
            fit_identity = _analysis_fit_fields(directory)
            if fit_identity is not None:
                fit_identity["cells_in_use_sha256"] = _qc_cell_hash(screen["cells"], tables["run_qc/cells"])
    fits = read_fits(directory, fit_identity)
    if fits is not None:
        tables[FITS] = fits["table"]
    return {
        "format": analysis["format"],
        "response_modality": analysis.get("response_modality"),
        "screen": analysis["screen"],
        "stages": stages,
        "tables": tables,
        "fits_identity": None if fits is None else fits["identity"],
    }


def check_link(recorded: dict, mdata, what) -> None:
    """Refuse a data file other than the one the analysis was run on (A1)."""
    current = screen_link(mdata)
    for field in ("id", "ids_sha256"):
        if recorded.get(field) != current[field]:
            named = f", the dataset '{recorded['title']}'" if recorded.get("title") else ""
            raise ValueError(f"The analysis {what} was run on another data file{named} (its `{field}` differs).")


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
            "id": _text(f[f"uns/{ID_ENTRY}"][()])[0],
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


def _schema_problems(path, schema) -> list[str]:
    """Problems a JSON file has against a schema, as text; empty when it conforms."""
    return _schema_problems_text(Path(path).read_text(), schema)


def _schema_problems_text(text, schema) -> list[str]:
    import jsonschema

    try:
        value = json.loads(text)
    except ValueError:
        return ["is not valid JSON."]
    validator = jsonschema.Draft7Validator(json.loads((SPEC_DIR / schema).read_text()))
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
    faults = _schema_problems(path, "analysis.schema.json")
    for fault in faults:
        # the form of the hint has a rule of its own
        log.add("A1.4" if fault.startswith("/screen/path ") else "A1.1", "analysis.json", fault)
    analysis = None if faults else _read_json(path)
    if analysis is not None and not known_major(analysis["format"]):
        log.add("A1.1", "analysis.json", "is in a format this validator does not know.")

    # stage records: <stage>/record.json
    present = stages_run(directory)
    records, unchecked = {}, []   # unchecked: stages whose record cannot be trusted
    for stage in present:
        where = f"{stage}/record.json"
        faults = _schema_problems(_stage_file(directory, stage), "stage.schema.json")
        for fault in faults:
            log.add("A2.1", where, fault)
        if faults:
            unchecked.append(stage)
            continue
        record = _read_json(_stage_file(directory, stage))
        if record["stage"] != stage:
            log.add("A2.1", where, f"says it is the record of the stage '{record['stage']}'.")
            unchecked.append(stage)
            continue
        records[stage] = record
    for stage in present:
        missing = [s for s in STAGES if STAGE_RANK[s] < STAGE_RANK[stage] and s not in present]
        if missing:
            log.add("A2.2", f"{stage}/record.json", f"The stage needs the stage(s) {', '.join(missing)} first.")

    tables = {}
    calls = None
    call_path = directory / "assign_grnas/assignments.h5ad"
    if "assign_grnas" in records:
        try:
            calls = read_calls(call_path)
        except AssignmentFlagError as error:
            log.add("A8.2", str(call_path.name), str(error))
        except Exception as error:
            log.add("A8.1", str(call_path.name), str(error))
    elif call_path.exists() and "assign_grnas" not in unchecked:
        log.add("A4.1", str(call_path.name), "has no stage record.")
    for name, definition in TABLE_DEFINITIONS.items():
        stage = definition["stage"]
        if stage is None or stage in unchecked:
            continue
        path = table_path(directory, name)
        if stage not in records:
            if path.exists():
                log.add("A4.1", name, "has no stage record.")
        elif path.exists() and _table_files(path):
            try:
                table_rows(path)
                tables[name] = path
            except Exception:
                log.add("A5.1", name, "cannot be read as Parquet.")
        elif definition["required"] or path.exists():
            log.add("A5.1", name, "required table is missing or has no parts.")

    # the fit cache: part files only, each saying how its fits were made (A13)
    fit_identities = {}
    if (directory / FITS).is_dir():
        for entry in sorted((directory / FITS).iterdir()):
            if entry.is_dir() or entry.suffix != ".parquet":
                log.add("A13.1", f"{FITS}/{entry.name}", "is not a part file; the fit cache holds part files only.")
        for file in _table_files(directory / FITS):
            try:
                text = _fit_identity_text(file)
            except Exception:
                continue   # not a Parquet file: reported with the table below
            if text is None:
                log.add("A13.1", f"{FITS}/{file.name}", f"does not say how its fits were made: its metadata has no `{FIT_KEY}`.")
                continue
            faults = _schema_problems_text(text, TABLE_SPEC["fits"]["identity_schema"])
            for fault in faults:
                log.add("A13.1", f"{FITS}/{file.name}", f"`{FIT_KEY}` {fault}")
            if not faults:
                fit_identities[file] = json.loads(text)
        if _table_files(directory / FITS):
            tables[FITS] = directory / FITS
        if not {"set_analysis_parameters", "run_qc"} <= set(present):
            log.add("A13.3", FITS, "The fit cache needs the parameters and qc stages.")

    # each table against its definition
    strategy = records.get("set_analysis_parameters", {}).get("settings", {}).get("grna_integration_strategy")
    contents = {}
    for name, full in tables.items():
        definition, where = TABLE_DEFINITIONS[name], (name if name == FITS else f"{name}.parquet")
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
        # A part made for this analysis's parameters has one coefficient per term of its
        # design (A13.2). A part made otherwise is allowed and unused, and is not
        # reported: nothing depends on it, and clearing it is housekeeping (A13.3, A13.6).
        expected = {
            "formula": parameters["settings"]["formula"],
            "control_group": parameters["settings"]["control_group"],
        }
        if analysis is not None:
            expected["screen_id"] = analysis["screen"]["id"]
        width = None
        if screen_file and analysis and fit_identities and formula_in_subset(expected["formula"]):
            frame = model_columns(screen_file, analysis["response_modality"], expected["formula"], brought)
            qc = contents.get("run_qc/cells")
            if qc is not None and {"cell_id", "in_use"} <= set(qc) and pd.api.types.is_bool_dtype(qc["in_use"]):
                expected["cells_in_use_sha256"] = _qc_cell_hash(frame.index, qc)
            if set(formula_covariates(expected["formula"])) <= set(frame):
                width = design_matrix(expected["formula"], frame).shape[1]
        for file, identity in fit_identities.items():
            if width is not None and _matches(identity, expected) and "coefficients" in pq.ParquetFile(file).schema_arrow.names:
                if any(len(c) != width for c in pq.read_table(file, columns=["coefficients"])["coefficients"].to_pylist() if c is not None):
                    log.add("A13.2", FITS, "A fit does not have one coefficient per term of the design.")
                    break

    # against the data file
    if screen_file is not None and analysis is not None:
        screen = _screen_identity(screen_file, analysis["response_modality"])
        if "responses" not in screen:
            log.add("A1.2", "analysis.json", f"The data file has no modality named '{analysis['response_modality']}'.")
        else:
            current = {
                "id": screen["id"],
                "ids_sha256": screen_fingerprint(screen["cells"], screen["responses"], screen["grnas"]),
            }
            for field, value in current.items():
                if analysis["screen"].get(field) != value:
                    log.add("A1.2", "analysis.json", f"`screen.{field}` is not that of the data file.")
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
