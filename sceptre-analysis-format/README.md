# The sceptre analysis format

[![Analysis format checks](https://github.com/Katsevich-Lab/sceptre-hub/actions/workflows/sceptre-analysis-format.yml/badge.svg?branch=main)](https://github.com/Katsevich-Lab/sceptre-hub/actions/workflows/sceptre-analysis-format.yml)

> **Draft.** This revision is version 0.1. The format remains a draft until
> sceptre's first release that uses it, which freezes it as 1.0.

One folder per analysis of a Perturb-seq data file, with a subfolder for each
saved stage. R and Python use the same files. It builds on the
[Perturb-seq data file format](../perturb-seq-data-format/), which is separate,
has its own version, and knows nothing about analyses.

**Start with [the overview](https://katsevich-lab.github.io/sceptre-hub/file-formats/index.html#analysis).**
It shows the data file and analysis folder together. Separate pages cover
[reading and writing](https://katsevich-lab.github.io/sceptre-hub/file-formats/reading-and-writing.html#analysis)
and [validation](https://katsevich-lab.github.io/sceptre-hub/file-formats/validation.html#analysis).
This format’s sections come from `overview.qmd`.

Behind it are two reference documents: `SPEC.md` (the rules, numbered) and
`RATIONALE.md` (the full reasons and evidence, under the same numbers).

## Saving response fits

The first call to `write_fits` (Python) or `fmt_write_fits` (R) writes
`cache/response_fits.parquet`. A second serial write preserves that file as a
part and adds the new rows. For parallel jobs, use `partitioned=True` in
Python or `partitioned = TRUE` in R from the first write. Each worker adds
a separate part to the same directory. Finish all workers before merging
parts or replacing upstream inputs.

Pass the testing stage as `stage` when reading or saving fits for a test.
Omitting it is for inspecting or copying the current cache. With `nt_cells`
only calibration can use response fits. See [A13](SPEC.md#a13-response-fits)
for the fitting cells and invalidation rules.

## Running the checks

```sh
verify/run.sh     # the verification suite; SCEPTRE_FORMAT_PYTHON picks the Python to use
                  # `verify/run.sh format` runs the part that uses no writer, `verify/run.sh writers` the rest
sceptre-suite/run.sh   # the checks that need sceptre 0.99.1: sceptre's analyses, written and rebuilt
```

`verify/run.sh` uses standard libraries only, the committed files in `example/` and
`conformance/` as they are, and the data file format in
`../perturb-seq-data-format` (its code, examples and conformance files). It
needs what that format needs, and in R also `anndataR`, `nanoparquet`, `jsonvalidate` and
`arrow` (`nanoparquet` and `jsonvalidate` may be in
`../perturb-seq-data-format/rlib`); in Python also `pyarrow`, `jsonschema`, `polars` and
`duckdb`. `verify/README.md` says how another implementation is tested against
the same files. The GitHub workflow runs the suite on macOS, Linux and Windows.
