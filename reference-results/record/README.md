# Recording the reference cases

The code here defines sceptre's reference cases and records them as the JSON
files of `reference-results/`. sceptre's frozen behavior suite
([`tools/consistency`](https://github.com/Katsevich-Lab/sceptre/tree/dev/tools/consistency))
sources it from the commit of this repository it pins, records each case
afresh with the installed sceptre, and compares it with its file.

- `harness.R`: the inputs, the cases and how each case is observed.
- `export.R`: records a case: runs it with the exported functions
  instrumented, so the file holds every call with its arguments and the state
  of the analysis object after it. It also writes the reference files and
  compares a fresh recording with them (`reference_check_case()`).
- `inputs/saved-objects/`: a saved 0.99.0 object, a file-format input.

The code reaches into sceptre's internals (the `sceptre_object` slots, and
the internal functions that draw random numbers), so a change to those in
sceptre is matched here, in the commit that sceptre then pins.

## Cases

The cases call only exported functions. Every case starts from the same seed,
and its observation records the R random number generator state at the end.

| Case | Covers |
|---|---|
| `api` | Exports, their arguments and defaults, S4 methods, and the `sceptre_object` slots |
| `import_matrix_low` | `import_data()` from dense matrices |
| `import_matrix_vector` | `import_data()` with a `vector_id` column (guide counts summed per vector) |
| `import_dense_symmetric` | `import_data()` with a square symmetric dense matrix |
| `import_cellranger_two_directories` | `import_data_from_cellranger()` on the packaged two-directory example |
| `import_cellranger_one_directory` | The same with one directory |
| `import_cellranger_one_directory_covariates` | One directory with extra covariates; covariates only |
| `import_parse` | `import_data_from_parse()` on the packaged Parse example |
| `assign_low_maximum`, `assign_low_thresholding`, `assign_low_mixture` | `assign_grnas()` with each method on the low-MOI example data |
| `assign_high_mixture`, `assign_high_thresholding` | `assign_grnas()` on the high-MOI example data |
| `workflow_*` (8 cases) | The full workflow on synthetic data: import, parameters, assignment, QC, calibration, power and discovery. Low and high MOI; NT and complement controls; permutations and CRT; union, Bonferroni and singleton integration; each side; skew-normal or no approximation; output amounts 1 to 3 |
| `workflow_low_nt_crt` | Full low-MOI workflow using the CRT with non-targeting cells as controls |
| `workflow_low_nt_perm_ondisc` | Low-MOI workflow through discovery on 1,024 synthetic cells, with RNA and guide counts on disk and permutations with non-targeting controls |
| `example_low_defaults` | Low-MOI example data with package defaults (maximum assignment, NT controls, permutations), and `write_outputs_to_directory()` |
| `example_high_defaults` | High-MOI example data with package defaults (mixture assignment, complement controls, CRT) |
| `pairs_constructors` | `construct_positive_control_pairs()`, `construct_cis_pairs()` and `construct_trans_pairs()` |
| `pairs_trans_caller_mutation` | Whether `construct_trans_pairs()` changes the caller's table |
| `pairs_cis_unsorted_positions` | `construct_cis_pairs()` with an unsorted position table |
| `cache_reuse` | Reuse and invalidation of cached response fits |
| `cache_control_switch` | Switching from NT to complement controls after calibration |
| `cache_control_switch_cleared` | The same with the cached fits cleared by hand |
| `edge_duplicate_pairs`, `edge_no_passing_pairs` | Rejected requests |
| `edge_calibration_group_after_qc` | QC removes every cell assigned to two of four non-targeting guides. Calibration then rejects a requested group of three |
| `edge_two_sided_empirical_ties` | Constant expression and an intercept-only model give tied observed and resampled statistics. The two-sided empirical p-value is 1 and the pair is not significant |
| `edge_intercept_only_nt` | `~ 1` with NT controls |
| `saved_object_0_99_0` | Loading a saved 0.99.0 object, and running discovery on it |

**Inputs.** The synthetic data keep the guide design, covariates, pairs,
removed cells and workflow settings of the characterization suite of the
refactor (#234). The responses are negative binomial (size 2) instead of
Poisson. With Poisson counts the dispersion estimate sits near its cap of 1000
and moves with floating-point round-off, which changed p-values between
platforms. The covariate `z` is rounded to 6 digits, so the inputs are
bit-identical on every platform. The example-data cases use the data sets
shipped in `data/` and `inst/extdata/`. The manifest of the reference files
records the digests of the synthetic inputs, the shipped ones and the saved
0.99.0 object, and the list of cases; sceptre's frozen behavior suite checks
both. A changed
input is then reported as such rather than as changed behavior, and a dropped
case cannot silently stop being checked.

### Public outputs and internal state

Each case has two checks:

- **Public outputs**: what a user can see. This covers the exported getters,
  `get_result()`, the printed summary and the files of
  `write_outputs_to_directory()`. It also covers pair constructors, exports and
  their arguments, errors, warnings and the random number generator state.
- **Internal state**: `sceptre_object` slots, stored under elements named
  `internal`. These are cached response fits, resampling budgets, the QC'd cell
  and index lists, the requested pairs with their pairwise QC, and the slot
  list.

The public check covers the calls too: each call's arguments, result, warnings
and error, and the public tables of the analysis object after it. A change that
should keep results must pass it. A restructuring that moves or redefines
slots, such as the move to `SingleCellExperiment`, may set
`SCEPTRE_FROZEN_WAIVE_INTERNAL=true` in sceptre's suite. The cases then read no internal slots at
all, so removed or renamed slots do not break the public check, and the
internal checks are skipped; the pull request must say so. The cache cases are
the exception: they clear the fit cache (`response_precomputations`) as part
of what they test, so a change to the cache adapts them. Adapting
`consistency_observe()` in `harness.R` to the new object and recording the
cases again restores the internal checks.

## Comparison

The reference files write doubles with 17 significant digits, so they read
back to the same bits, and they are plain JSON, so a diff shows which values
changed. `reference_differences()` in `export.R` decides whether a case
recorded afresh matches its file, with the rule of
`consistency_differences()` in `harness.R`:

- **Doubles** are compared elementwise and relatively:
  |actual − expected| ≤ tolerance · |expected|. This holds at every magnitude,
  so a p-value of 1e-25 that becomes 1e-14 is a difference. An expected value
  of exactly 0 allows |actual| ≤ 1e-12 (nothing at a tolerance of 0, which the
  serial-versus-parallel check uses). The positions of `NA`, `NaN` and `Inf`
  must match. (testthat's own `tolerance` is relative to the average size of
  the values, so it would miss the p-value above.)
- **Everything else must be identical:** integers, logicals, strings, factors
  with their levels, names, dimensions, classes, row names, row order, error
  messages, warnings, and the random number generator state after each case.

A failure lists the differing paths, for example
`case$observation$value$tables$discovery_result$columns$p_value`. The fields
that say which sceptre wrote a file (`sceptre_version`, `sceptre_commit`) are
not compared.

**Platforms.** The files were recorded on macOS arm64 with R 4.6.0. sceptre's
suite compares at a relative tolerance of 1e-8 there, and at 1e-6 on Linux.
Every decision (QC, significance, pair identity, assignments) must be
identical under both.

In `edge_two_sided_empirical_ties`, the constant response's fitted intercept
is theoretically zero. For this internal coefficient alone, two finite values
whose absolute magnitudes are at most machine epsilon agree in a tolerant
comparison. The recorded values, exact comparisons, and public checks are
preserved.

Known Linux difference: in `edge_intercept_only_nt`, the permutation null
statistics take few distinct values, and some equal the observed statistic.
Whether a tie counts as "at least as extreme" then depends on the last bit of
floating-point arithmetic, so the empirical p-values of `r3` and `r5` differ
by platform (0.996 on macOS, 0.94 to 0.984 on Linux). This is sceptre's
behavior, not the harness's, so sceptre's suite skips that case's public check
on Linux; its internal check still runs.

Reading the gzipped Cell Ranger example files needs `R.utils`, which
`data.table::fread()` uses.

The disk-backed case uses ondisc 1.3.5 at upstream commit `589803e`
with the [pairwise QC fix](https://github.com/timothy-barry/ondisc/pull/29).
It creates both ODM files in a temporary directory, reads their counts
through ondisc’s row reader, and discards the files after the case.

## Recording

Install the sceptre to record, on the recording platform (macOS arm64, R
4.6.0), since other platforms can differ in the last digits. Then, from
anywhere:

```sh
export NOT_CRAN=true LANGUAGE=en R_KEEP_PKG_SOURCE=yes \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 R_DATATABLE_NUM_THREADS=1
SCEPTRE_SOURCE=path/to/sceptre Rscript reference-results/record/export.R
```

`SCEPTRE_SOURCE` is the checkout of the installed sceptre (by default
`../sceptre` beside this repository); its version must match the installed
one, and its commit goes into the files. The script writes into
`reference-results/`, reads each file back and stops if it differs from the
run. Naming cases (`... export.R import_parse`) rewrites only those files and
leaves the manifest alone.
