# Portable correctness pilot

Run a Cell Ranger import and a low-MOI permutation workflow against the frozen
0.99.1 checkpoints. Each implementation runs in a separate process. The
supplied R adapter works for installations using the 0.99.1 API. A different
adapter can use a renamed importer or a Python recipe and return the same
checkpoints.

## Run the two cases locally

Use an isolated R library for each checkout. Install each package into its
library with `R CMD INSTALL --library=PATH PATH_TO_SOURCE`. The Python
environment that launches the runner needs NumPy, pandas, and SciPy, as does
the Hub's existing comparator.

Create `baseline.json` and `candidate.json` using this example. Use distinct
source and library paths. Paths to the adapter and installations can be
absolute, which lets the same runner work from any directory.

```json
{
  "command": ["Rscript", "/path/to/reference-results/portable/r-adapter.R", "/path/to/sceptre-source", "/path/to/isolated-r-library"],
  "env": {
    "LANGUAGE": "en",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "MKL_NUM_THREADS": "1"
  }
}
```

Run from the Hub checkout. The output directory must be new.

```sh
python3 reference-results/portable/run.py \
  --baseline baseline.json --candidate candidate.json --out comparison
```

Pass `--case` to run a single case. Each target is checked independently
against the frozen reference. `report.json` gives the outcome and differences
by checkpoint, with the individual observations and adapter log for each run.
A discrepancy or execution failure exits nonzero. The regular R PR suite
continues to check the full legacy recording.

## Adapter interface

The runner appends the case ID and an absolute output file path to the
target's command. The process reads its inputs and writes a JSON object with
`schema_version` (currently 1), `case`, `implementation` (package, version,
and source or build identity), and `checkpoints`. The keys under
`checkpoints` are listed in `cases.json` and their values use the Hub's typed
reference JSON. The paths in the catalog apply to the frozen recording. Each
adapter produces those values from its own workflow. The pilot uses the
existing strict comparator, including row and column order and the
distinction between NA and NaN. Support for additional Python outputs or
randomness policies can be added when those workflows are executable.
