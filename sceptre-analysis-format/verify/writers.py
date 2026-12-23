"""What a writer does beyond producing a conforming analysis, for the Python
writer in format/. verify/writers.R is the same for the R writer.

    python verify/writers.py
"""

import json
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, "format")
sys.path.insert(0, "../perturb-seq-data-format/verify")
import sceptre_analysis as sf
from common import Results

results = Results("writers")

# Continue an analysis across implementations, preserving the original creator.
with tempfile.TemporaryDirectory() as folder:
    retry = Path(folder) / "analysis"
    shutil.copytree("conformance/valid/analyses/left_sided_written_by_r", retry)
    # Python continues an analysis created by the R package (A1.10).
    header = retry / "analysis.json"
    original = header.read_bytes()
    saved = sf.read_analysis(retry)
    results.add("Python reads the R creator and version",
                (saved["software"], saved["software_version"]) == ("sceptre", "0.99.1"))
    # The worked example keeps the screen's four count summaries in H5MU.
    phases = saved["tables"][sf.COVARIATES]
    cells = saved["tables"]["assign_grnas/assignments"].obs_names
    results.add("R's example includes only the synthetic phase label for each screen cell",
                list(phases) == ["cell_id", "cell_cycle"] and len(phases) == len(cells)
                and phases.set_index("cell_id").loc[cells, "cell_cycle"].tolist() == [("G1", "S", "G2M")[i % 3] for i in range(len(cells))])
    sf.clear_stage(retry, "assign_grnas")
    record = saved["stages"]["assign_grnas"]
    sf.write_stage(retry, "assign_grnas", record, {"assign_grnas/assignments": saved["tables"]["assign_grnas/assignments"]})
    results.add("a rerun preserves analysis.json", header.read_bytes() == original)
    written = json.loads((retry / "assign_grnas/record.json").read_text())
    results.add("the assignment record holds only settings", set(written) == {"settings"})
    results.add("the analysis conforms after assignment", len(sf.validate_analysis(retry)) == 0)

    # QC requires all six counts, even when no cells failed a particular check.
    qc = saved["stages"]["run_qc"]
    qc_tables = {name: table for name, table in saved["tables"].items() if name.startswith("run_qc/")}
    sf.write_stage(retry, "run_qc", qc, qc_tables)
    expected = {"n_umis": 10, "n_responses": 7, "p_mito": 0, "zero_twoplus_grnas": 0, "user_specified": 0, "total": 17}
    results.add("QC preserves the six removal counts alongside settings",
                sf.read_analysis(retry)["stages"]["run_qc"] == {"settings": qc["settings"], "cells_removed": expected})
    settings_only = {"settings": qc["settings"]}
    (retry / "run_qc/record.json").write_text(json.dumps(settings_only))
    try:
        sf.read_analysis(retry)
        refused = False
    except ValueError as error:
        refused = "cells_removed" in str(error)
    results.add("a saved QC record without counts is invalid", refused and set(sf.validate_analysis(retry)["rule"]) == {"A2.1"})
    sf.clear_stage(retry, "run_qc")
    try:
        sf.write_stage(retry, "run_qc", settings_only, qc_tables)
        refused = False
    except ValueError as error:
        refused = "cells_removed" in str(error)
    results.add("the writer rejects missing counts before saving QC", refused and not (retry / "run_qc").exists())
    sf.write_stage(retry, "run_qc", qc, qc_tables)

    # A QC-only analysis is valid. A power folder without results is invalid.
    power = retry / "run_power_check"
    results.add("power can be absent after QC", "run_power_check" not in sf.read_analysis(retry)["stages"]
                and sf.validate_analysis(retry).empty)
    power.mkdir()
    try:
        sf.read_analysis(retry)
        refused = False
    except ValueError as error:
        refused = "run_power_check/results" in str(error)
    results.add("an empty power directory is invalid", refused and set(sf.validate_analysis(retry)["rule"]) == {"A5.1"})
    sf.clear_stage(retry, "run_power_check")

    # Power has only tables. Read the required results back from two parts.
    import pyarrow.parquet as pq
    output = saved["tables"]["run_power_check/results"]
    sf.write_stage(retry, "run_power_check", tables={"run_power_check/results": output})
    path = power / "results.parquet"
    table = pq.read_table(path)
    path.unlink()
    path.mkdir()
    pq.write_table(table.slice(0, 1), path / "a.parquet")
    pq.write_table(table.slice(1), path / "b.parquet")
    back = sf.read_analysis(retry)
    results.add("partitioned power results need no record", "run_power_check" in back["stages"]
                and not (power / "record.json").exists() and back["tables"]["run_power_check/results"].equals(output)
                and sf.validate_analysis(retry).empty)

# A new analysis already identifies its creator before the first stage (A1.10).
with tempfile.TemporaryDirectory() as folder:
    analysis = sf.init_analysis(folder, saved["dataset_id"], saved["response_modality"],
                                software="example", software_version="2.3")
    header = analysis / "analysis.json"
    original = header.read_bytes()
    info = json.loads(original)
    results.add("creation records the supplied software and version",
                (info["software"], info["software_version"]) == ("example", "2.3"))

    # The writer rejects settings from another stage.
    stage = "set_analysis_parameters"
    pairs = {name: table for name, table in saved["tables"].items() if name.startswith(stage + "/")}
    try:
        sf.write_stage(analysis, stage, saved["stages"]["assign_grnas"], pairs)
    except ValueError as error:
        results.add("a writer rejects settings from another stage", "record.json" in str(error))
    else:
        results.add("a writer rejects settings from another stage", False)
    # A saved analysis needs the actual seed, even when the user omitted it.
    settings = saved["stages"][stage]["settings"].copy()
    del settings["seed"]
    try:
        sf.write_stage(analysis, stage, {"settings": settings}, pairs)
    except ValueError as error:
        results.add("the parameters record requires a seed", "record.json" in str(error))
    else:
        results.add("the parameters record requires a seed", False)
    sf.clear_stage(analysis, stage)
    sf.write_stage(analysis, stage, saved["stages"][stage], pairs)
    results.add("the first stage preserves analysis.json", header.read_bytes() == original)

# Discovery has only its cutoff, including an explicit null when nothing passes.
for example in ("left_sided", "with_resamples"):
    folder = Path("example/highmoi/analyses") / example
    record = sf.read_analysis(folder)["stages"]["run_discovery_analysis"]
    results.add(f"{example}: discovery has only a cutoff", set(record) == {"significance_threshold"}
                and (record["significance_threshold"] is None) == (example == "with_resamples"))

# Preserve the first file when more fits arrive. Workers then add independent parts.
with tempfile.TemporaryDirectory() as folder:
    target = Path(folder) / "analysis"
    shutil.copytree("example/highmoi/analyses/left_sided", target)
    cache = sf.table_path(target, sf.FITS)
    fits = sf.read_fits(target)
    cache.unlink()
    sf.write_fits(target, fits.iloc[:25])
    results.add("the first write is one file", cache.is_file())
    original = cache.read_bytes()
    sf.write_fits(target, fits.iloc[25:50])
    sf.write_fits(target, fits.iloc[50:], partitioned=True)
    results.add("appending preserves the original file and all fits",
                len(list(cache.glob("*.parquet"))) == 3 and any(p.read_bytes() == original for p in cache.iterdir())
                and sf.same_table(sf.rows_sorted(sf.read_fits(target)), sf.rows_sorted(fits)))
    for stage in ("run_calibration_check", "run_power_check", "run_discovery_analysis"):
        sf.clear_stage(target, stage)
        results.add(f"clearing {stage} keeps complement fits", sf.read_fits(target, stage) is not None)
    sf.clear_stage(target, "run_qc")
    results.add("clearing QC removes all cache parts", not cache.exists())

low = Path("example/lowmoi/analyses/default")
results.add("only calibration can use NT response fits",
            sf.read_fits(low, "run_calibration_check") is not None and sf.read_fits(low, "run_power_check") is None
            and sf.read_fits(low, "run_discovery_analysis") is None)
for stage in ("assign_grnas", "set_analysis_parameters"):
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder) / "analysis"
        shutil.copytree(low, target)
        sf.clear_stage(target, stage)
        results.add(f"clearing {stage} removes the single NT cache", not sf.table_path(target, sf.FITS).exists())

# A failed cache removal must stop before changing QC.
with tempfile.TemporaryDirectory() as folder:
    target = Path(folder) / "analysis"
    shutil.copytree(low, target)
    cache = sf.table_path(target, sf.FITS)
    original = cache.rename(target / "original.parquet")
    try:
        cache.symlink_to(original)
    except OSError:
        pass  # Windows may require privileges for symlinks.
    else:
        try:
            sf.clear_stage(target, "run_qc")
            refused = False
        except ValueError:
            refused = True
        results.add("a failed cache clear leaves QC intact", refused and (target / "run_qc/record.json").exists())

with tempfile.TemporaryDirectory() as folder:
    merged = Path(folder) / "analysis"
    shutil.copytree("conformance/valid/analyses/fits_from_two_jobs", merged)
    before = sf.read_fits(merged)
    written = sf.merge_fits(merged)
    after = sf.read_fits(merged)
    results.add("merging equivalent duplicates keeps one fit per response",
                len(written) == 1 and len(after) == len(fits) and sf.same_table(sf.rows_sorted(before), sf.rows_sorted(after)))
    results.add("the analysis conforms after the merge", sf.validate_analysis(merged).empty)

# A table with a list per row is written in row groups of at most 10,000 rows (A12.7).
with tempfile.TemporaryDirectory() as folder:
    import pandas as pd
    import pyarrow.parquet as pq
    rows = 25_000
    table = pd.DataFrame({"grna_target": [f"t{i // 100:04d}" for i in range(rows)], "response_id": [f"g{i % 100:03d}" for i in range(rows)],
                          "z_null": [[0.5, -0.5]] * rows})
    sf.write_table(table, Path(folder) / "resamples.parquet", ["grna_target", "response_id"], table_name="run_discovery_analysis/resamples")
    # only the footer is read, and the file is closed before the folder is removed
    metadata = pq.read_metadata(Path(folder) / "resamples.parquet")
    largest = max(metadata.row_group(i).num_rows for i in range(metadata.num_row_groups))
    results.add("resampled statistics are written in row groups of at most 10,000 rows", largest <= 10_000 and metadata.num_rows == rows, largest)

results.save()
