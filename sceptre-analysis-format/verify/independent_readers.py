"""Readers we did not write. The tables of the example analyses are read with
polars and duckdb, and what they return is compared with pyarrow.

    python verify/independent_readers.py
"""
import sys
import warnings
from pathlib import Path

import duckdb
import polars as pl
import pyarrow.parquet as pq

sys.path.insert(0, "../perturb-seq-data-format/verify")
from common import Results

warnings.simplefilter("ignore")
results = Results("independent-readers")
for folder in ("example/highmoi/analyses/left_sided", "example/highmoi/analyses/with_resamples", "example/highmoi/analyses/singleton", "example/lowmoi/analyses/default",
               "conformance/valid/analyses/left_sided_written_by_python", "conformance/valid/analyses/fits_from_two_jobs"):
    for path in sorted(Path(folder).rglob("*.parquet")):
        if path.is_dir() or "response_fits.parquet" in path.parent.parts:
            continue
        name = f"{path.relative_to(Path(folder).parent)}"
        arrow = pq.read_table(path)
        expected = arrow.to_pylist()
        polars = pl.read_parquet(path)
        results.add(f"polars reads {name} to the same rows as pyarrow", polars.columns == arrow.column_names and polars.to_dicts() == expected)
        duck = duckdb.sql(f"select * from read_parquet('{path}')").to_arrow_table()
        results.add(f"duckdb reads {name} to the same rows as pyarrow", duck.column_names == arrow.column_names and duck.to_pylist() == expected)
    # Also open the partitioned cache as one logical table.
    files = sorted(Path(folder).glob("cache/response_fits.parquet/*.parquet"))
    if files:
        parts = f"{folder}/cache/response_fits.parquet/*.parquet"
        rows = sum(pq.ParquetFile(p).metadata.num_rows for p in files)
        results.add(f"polars reads the part files of the fit cache of {folder} as one table", pl.read_parquet(parts).height == rows)
        results.add(f"duckdb reads the part files of the fit cache of {folder} as one table",
                    duckdb.sql(f"select count(*) from read_parquet('{parts}')").fetchall()[0][0] == rows)
        # the folder holds part files and nothing else (A13.1), so readers open the folder itself
        whole = f"{folder}/cache/response_fits.parquet"
        def opens(read):
            try:
                return read() == rows
            except Exception as error:
                return f"FAILS ({type(error).__name__})"
        import pandas as pd
        import pyarrow.dataset as ds
        for reader, read in {
            "pyarrow.dataset": lambda: ds.dataset(whole, format="parquet").count_rows(),
            "pyarrow.parquet.read_table": lambda: pq.read_table(whole).num_rows,
            "pandas.read_parquet": lambda: len(pd.read_parquet(whole)),
            "polars.scan_parquet": lambda: pl.scan_parquet(whole).collect().height,
            "duckdb read_parquet('folder/*')": lambda: duckdb.sql(f"select count(*) from read_parquet('{whole}/*')").fetchall()[0][0],
        }.items():
            outcome = opens(read)
            results.add(f"{reader} opens the fit cache folder of {folder} itself", outcome is True, "" if outcome is True else outcome)
results.save()
