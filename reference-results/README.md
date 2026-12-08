# Reference results as JSON

The cases of sceptre's frozen behavior suite (see [its README](https://github.com/Katsevich-Lab/sceptre/tree/dev/tools/consistency/README.md)),
as JSON that can be read without R. This folder is the one copy of the
reference results: sceptre's suite records each case afresh and compares it
with its file here, and pysceptre is checked against the same files. Each file
holds a case's inputs, the exported sceptre functions it calls with every
argument and the state each call leaves, and what the suite observes.

- `manifest.json`: the sceptre version and commit, R version, platform, the
  digests of the inputs the cases read (`inputs`), and one entry per case:
  `case`, `group`, `description`, `file`, `functions_called`,
  `getters_called`, `error` and `rng`.
- `<group>/<case>.json`: one file per case. `api/api.json` is the API
  snapshot: the exports, their arguments with deparsed defaults, the S4
  methods and the `sceptre_object` slots. `../pysceptre-mirror` builds the
  mirror list from it.

The files are plain JSON, one field per line and each vector on one line, so a
changed result shows in a diff.

The files were written by sceptre 0.99.1 (commit `20c33349c`) with R 4.6.0 on
macOS arm64.

## Layout of a case

| Field | Contents |
|---|---|
| `case`, `group`, `description` | As in `consistency_cases()` in sceptre's `tools/consistency/harness.R` |
| `sceptre_version`, `sceptre_commit` | The sceptre that produced the file |
| `seed` | R's generator before the case: `set.seed(seed)` with `kind` |
| `rng` | Which random number sources the case used (see below) |
| `inputs` | Matrices and tables passed as arguments, by name |
| `calls` | The exported functions called, in order (see below) |
| `getters_called` | Exported getters the observation used (`get_result()`, ...) |
| `observation` | Public outputs at the end of the case: `value`, `warnings`, `error`, `rng_after` |
| `internal` | Internal state at the end of the case, by path: QC'd cells (`cells_in_use`), calibration pairs (`negative_control_pairs`), pairwise QC tables, cached fits. These are R slots and may change with the R internals |
| `notes` | What a case does outside exported functions, if anything |

Each element of `calls` has:

- `index`: its position, from 1.
- `function`: the exported function.
- `args`: the arguments passed, by formal name, in the order passed.
- `defaults_used`: formals left at their defaults.
- `result`: the returned value; a `sceptre_object` is
  `{"type": "sceptre_object", "call": index}`.
- `warnings`, `error`: what the call signalled.
- `rng`: `sources` (counts of the random number sources it called) and
  `r_state_changed` (whether R's global generator moved).
- `state_after`, when the call returns a `sceptre_object`: what that object
  holds, so that each call can be checked on its own (given its input object
  and arguments, the same state after it). Its parts are `tables` (the public
  tables: cell covariates, gRNA assignments, analysis results), `internal`
  (the R slots, as in the case's `internal`) and, after an import, `import`
  (the imported matrices and import slots). Only what changed is written:
  `changes_from` is the call whose result the call received, and the parts
  given replace that call's state, element by element; `removed` lists the
  elements of `tables` and `internal` it no longer has. With `changes_from`
  null (the first call on an object, the saved object, or an object the case
  changed by hand) the state is given whole. The full state after a call is
  therefore the chain of changes back to the first call.

Inputs read from files (`import_data_from_cellranger()`,
`import_data_from_parse()`) are paths into `inst/extdata/` of the sceptre
repository; the imported matrices are in the observation. A temporary
directory is written `<tempdir>/...`.

## Values

Every value is JSON `null` (R's `NULL`), a JSON object with a `type`, or a
list: a named list is a JSON object and an unnamed list a JSON array.

| `type` | Fields |
|---|---|
| `double`, `integer`, `logical`, `character` | `values`, and `names`, `dim`, `dimnames`, `attributes` when present |
| `factor` | `levels`, `values` (the labels) |
| `table` | A data frame: `class`, `names`, `row_names` (a vector), `columns` (a vector per column) |
| `matrix` | Sparse triplets: `class`, `dim`, `rownames`, `colnames`, `i` and `j` (0-based), `x` (a vector) |
| `formula` | `value`, the formula as text |
| `input` | `name`, an entry of `inputs` |
| `sceptre_object` | An argument: `from_call` (the result of that call, or an identical object), with `modified` if the case changed it by hand; or `source: "saved_object"` |
| `list` | `names`, `values`: a list whose names are duplicated, empty or include `type` |

**Missing values.** In `double` vectors, `"NA"`, `"NaN"`, `"Inf"` and `"-Inf"`
are strings; R's `NA` and `NaN` are different values. In every other type, `null`
is `NA`. Python's `float()` reads `"NaN"`, `"Inf"` and `"-Inf"`; map `"NA"`
yourself.

**Precision.** Doubles are written with 17 significant digits and read back
to the same bits.

**Row names.** `row_names` is R's attribute: the integer vector `[null, -n]`
means the default row names 1 to n.

**Matrices.** Sparse matrices keep their stored entries, including duplicates
(sum them) and explicit zeros. Dense matrices keep their nonzero entries.

## Random numbers

`rng.uses_random_draws` (in the manifest and each case) says whether a case's
results depend on random draws. No case moves R's global generator
(`r_state_changed` is false everywhere), so `seed` does not matter. The draws
come from fixed seeds, which a port must reproduce to match the results
exactly:

- `uses_cpp_mt19937`: every case that runs a calibration check, power check or
  discovery analysis. The C++ samplers seed a Mersenne Twister with 4 on each
  call. `fisher_yates_sampler` and `hybrid_fisher_iwor_sampler` (permutations)
  and `crt_index_sampler_fast` (conditional resampling, with binomial draws)
  use `boost::random`. `sample_undercover_pairs_v2` and
  `sample_combinations_v2` (calibration pairs) use `std::mt19937` and
  `std::uniform_real_distribution`.
- `uses_r_with_seed_4`: mixture assignment (`assign_low_mixture`,
  `assign_high_mixture`, `example_high_defaults`). It takes its starting
  values from `stats::runif()` after `set.seed(4)`.

The calibration pairs that were drawn are in `internal`
(`negative_control_pairs`), so a port can use them directly.

## Gaps

- `api` describes R functions; pysceptre's signatures are checked against
  `../pysceptre-mirror/mirror.json`, which is built from it, not against the
  file directly.
- `saved_object_0_99_0` starts from an object saved by sceptre 0.99.0, an R
  file Python cannot read. `inputs.saved_object` holds its slots instead.
- `cache_reuse` clears the cached fits by hand before one call; its argument
  says so (`modified`). `cache_control_switch_cleared` clears them too, but
  they are already empty there, so its calls and outputs match the uncleared
  case.
- Values are from macOS. On Linux, `edge_intercept_only_nt` gives different
  permutation p-values because of ties (see [the suite's README](https://github.com/Katsevich-Lab/sceptre/tree/dev/tools/consistency/README.md)).

## Regenerating

Install the sceptre to record. Then, from the root of a sceptre checkout, with
this repository checked out beside it as `../sceptre-hub` (or its
`reference-results/` folder named in `SCEPTRE_REFERENCE_DIR`):

```sh
export NOT_CRAN=true LANGUAGE=en R_KEEP_PKG_SOURCE=yes \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 R_DATATABLE_NUM_THREADS=1
Rscript tools/consistency/export.R
```

The script reads each file back and stops if it differs from the run.
Naming cases (`Rscript tools/consistency/export.R import_parse`) rewrites
only those files and leaves the manifest alone.

sceptre pins the commit of this repository whose files it must reproduce
(`tools/consistency/sceptre-hub-commit`). A change of results is accepted by
committing the re-recorded files here, with the reason in the commit message,
and moving that pin in the sceptre pull request that makes the change. When a
case differs in sceptre's CI, the run uploads every case as it recorded it, in
this folder's layout.

## Reading a case in Python

`reference.py` here reads cases (`read_case`, `read_manifest`), turns their
values into numpy, pandas and scipy objects and back (`decode`, `encode`),
rebuilds the full state after a call (`state_after`), and compares two values
with the rule sceptre's suite uses (`differences`). One exception: in `double`
vectors, `NA` and `NaN` both count as a missing number and match each other,
since Python marks a missing number with NaN; `nan_is_na=False` keeps them
apart. By hand, with the same libraries:

```python
import json
import numpy as np, pandas as pd, scipy.sparse as sp

def vec(v):  # a typed vector as numpy (NA becomes nan, or None)
    x = v["values"]
    if v["type"] == "double": return np.array([np.nan if e == "NA" else float(e) for e in x])
    if v["type"] == "factor": return pd.Categorical(x, categories=v["levels"])
    return np.array(x, dtype=object if None in x else None)

case = json.load(open("reference-results/workflow/workflow_low_nt_perm.json"))
m = case["inputs"]["import_data.response_matrix"]
response = sp.coo_matrix((vec(m["x"]), (m["i"], m["j"])), shape=m["dim"]).tocsr()
t = case["observation"]["value"]["tables"]["discovery_result"]
discovery = pd.DataFrame({k: vec(c) for k, c in t["columns"].items()})
```
