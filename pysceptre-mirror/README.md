# pysceptre mirror list

pysceptre ports every function that sceptre 0.99.1 exports, with the same
function names, arguments, defaults and results. It uses the Python counterpart
of each R object:

| R | Python |
| --- | --- |
| `data.frame` | pandas `DataFrame` |
| `dgCMatrix` | `scipy.sparse` matrix |
| `SingleCellExperiment` | `MuData` |
| `NULL` | `None` |
| `TRUE` / `FALSE` | `True` / `False` |
| `c(...)` | tuple or list |

`mirror.json` is the list pysceptre ports against: each sceptre function, its
group, its status, its Python name, and its arguments with the R default and
the Python default the checker accepts. `check_signatures.py` compares an
importable pysceptre with that list. Functions and keyword arguments that only
pysceptre has are the Python maintainer's call; the checker reports them for
information only.

## See the page for your own pysceptre

The site's page checks the released pysceptre v0.6.0. To see it for the
pysceptre you are working on, uncommitted changes included:

1. Install [Quarto](https://quarto.org/docs/get-started/), and clone this
   repository (it holds the list and the reference results):
   ```sh
   git clone https://github.com/Katsevich-Lab/sceptre-hub
   ```
2. Use the Python environment in which your pysceptre is installed, as an
   editable install (`pip install -e /path/to/pysceptre`), so that the page
   follows your working tree. The checks need nothing more than pysceptre
   itself already needs (numpy, pandas, scipy).
3. Run, with that environment's Python:
   ```sh
   cd sceptre-hub/pysceptre-mirror
   /path/to/pysceptre/.venv/bin/python preview.py
   ```

It checks your signatures, replays sceptre's reference cases against your
functions, renders the page into `_preview/` and opens it. After a change, run
it again and reload. The page names the branch and commit it checked, and
whether there were uncommitted changes. A few cases read sceptre's example
files; to include them, pass `--extdata /path/to/sceptre/inst/extdata` from a
sceptre checkout. More options are under
[Seeing the page for your pysceptre](#seeing-the-page-for-your-pysceptre).

## Files

| File | What it is |
| --- | --- |
| `mirror.json` | The mirror list. Generated; do not edit by hand. |
| `exceptions.json` | Hand-written decisions: groups, exceptions, counterparts, judgment calls, and the planned R changes. |
| `build_mirror.R` | Builds `mirror.json` from the API snapshot and `exceptions.json`. The snapshot is the `api` case of the reference results, `../reference-results/api/api.json`: exports, formals with deparsed defaults, S4 methods. |
| `check_signatures.py` | Compares pysceptre's signatures with `mirror.json` and prints a report; `--json` also writes it as JSON. Standard library only. |
| `report-v0.6.0.txt` | The group-1 report for pysceptre v0.6.0. |
| `check_results.py` | Replays the reference results against pysceptre and compares its results with R's; `--json` also writes the report as JSON. Needs numpy, pandas and scipy. |
| `test_check_results.py` | Tests of `check_results.py`, against a stand-in for pysceptre (pytest). |
| `results-v0.6.0.json` | The results report for pysceptre v0.6.0. |
| `overview.qmd`, `mirror.js`, `mirror.css` | The site's page for browsing the list. |
| `build_page_data.py` | Writes `mirror-data.js`, the page's data, from `mirror.json`, a signature report (text or JSON), the reference results' manifest and a results report. `site/build.sh` runs it with the v0.6.0 reports; the file is not committed. |
| `preview.py` | Shows the page for your own pysceptre: checks its signatures and results, renders the page and opens it. |

In `mirror.json`, each function has `r_arguments` (every R argument with its R
default, status and group) and `python_parameters` (the Python signature the
checker expects, in order).

## The two groups

**Group 1: analyses, QC, pairs, accessors and plots.** Portable now, against
sceptre 0.99.1. `set_analysis_parameters`, `assign_grnas`, `run_qc`,
`run_calibration_check`, `run_power_check`, `run_discovery_analysis`,
`construct_cis_pairs`, `construct_trans_pairs`,
`construct_positive_control_pairs`, `get_result`, `get_grna_assignments`,
`get_response_matrix`, `get_grna_matrix`, `get_cell_covariates`, the eight
`plot_*` functions, `print` and `plot`, and `import_data`,
`import_data_from_cellranger` and `import_data_from_parse` with counts in
memory. 27 functions: 25 ported, 2 counterparts.

**Group 2: import, data file and saving analyses.** Ported after the R update.
The `backed` argument (counts in the data file), importers writing the data
file (`directory_to_write`), `import_data_from_sce` (taking a MuData),
`read_sceptre_object`, `write_sceptre_object`, and the `seed` argument of
`set_analysis_parameters`. `write_outputs_to_directory` is expected to be
replaced by analysis folders and is deferred, not ported as is. The group-2
signatures come from the planned R update (sceptre commit ad139c946) and are
**planned, not final**. 6 functions: 3 new and planned, 1 deferred, 2 never
ported.

## Exceptions

| sceptre | pysceptre | Reason |
| --- | --- | --- |
| `read_ondisc_backed_sceptre_object`, `write_ondisc_backed_sceptre_object` | never | ondisc is not ported; pysceptre uses the data file. |
| `use_ondisc` argument | never | ondisc is not ported. |
| `parallel`, `n_processors`, planned `BPPARAM` | one `n_jobs` argument | R conventions for parallel work; Python uses `n_jobs`. |
| `...` | `**kwargs` (any name) | Method-specific settings, as in `assign_grnas`. |
| `print` method | `SceptreObject.__repr__` | S4 method; Python uses `__repr__`. |
| `plot` method | `SceptreObject.plot` | S4 method; Python uses a plot method. |
| `sceptre_object` S4 class, `updateObject` | never | S4 machinery; pysceptre has its own class. |
| `write_outputs_to_directory` | deferred to group 2 | Expected to be replaced by analysis folders. |

## Default translation rules

The checker accepts these Python defaults for each R default:

| R default | Python default accepted |
| --- | --- |
| none (required) | none (required) |
| `TRUE`, `FALSE` | `True`, `False` (a bool, not 1 or 0) |
| `NULL` | `None` |
| `"both"` | `"both"` |
| `7L` | `7`, an int |
| `0.2`, `1` | the same number, int or float |
| `c(0.01, 0.99)` | `(0.01, 0.99)` or `[0.01, 0.99]` |
| `integer()`, `character()` | `None`, or an empty list, tuple or array |
| `data.frame()`, `data.frame(grna_target = character(0), ...)` | `None`, or an empty DataFrame; if it has columns, they are the R columns |
| `tempdir()` | `None`, with a temporary directory chosen at run time |
| `NA_character_` | `None` (open, below) |
| `parallel = FALSE`, `n_processors = "auto"` | `n_jobs = 1` (open, below) |
| `...` | a `**kwargs` parameter |

Empty containers may be `None` because a Python default is created once and
shared between calls, so a mutable default such as an empty list or DataFrame
is avoided; `None` meaning "empty" is the usual idiom.

`n_jobs` maps as follows: `parallel = FALSE` is `n_jobs = 1`;
`parallel = TRUE, n_processors = "auto"` is `n_jobs = -1` (all cores);
`n_processors = k` is `n_jobs = k`.

## What the checker reports

For each mirrored function in the chosen group:

- **missing**: the function (or the `SceptreObject` method) does not exist.
- **argument mismatch**: an argument is missing; the ported arguments are in a
  different order; an argument is positional-only; `**kwargs` is missing where
  R has `...`; or pysceptre has an extra argument without a default, so a call
  written from the R signature would fail.
- **default mismatch**: a default does not satisfy the rules above.
- **present**: none of the above.

For information only: extra Python functions, extra Python arguments with
defaults, extra `**kwargs`, and group-2 arguments present ahead of group 2.
`n_jobs` and `**kwargs` are checked for presence and default, not position.
For `print` and `plot` the checker confirms that `SceptreObject` defines
`__repr__` and `plot`; it does not compare their arguments. Never-ported and
deferred functions are listed as not checked.

`--group 2` checks the group-2 functions and the group-2 arguments of group-1
functions (`backed`, `directory_to_write`, `seed`). `--group all` checks both.
The checker exits with status 1 if anything is missing or mismatched.

## Running the checker

pysceptre must be importable, installed or with its `src/` folder on
`PYTHONPATH`:

```sh
PYTHONPATH=/path/to/pysceptre/src python check_signatures.py --group 1
PYTHONPATH=/path/to/pysceptre/src python check_signatures.py --group all --label "my branch"
```

Options: `--group 1|2|all` (default 1), `--module` (default `pysceptre`),
`--mirror` (default `mirror.json` next to the script), `--label` (text for the
report header), `--json PATH` (also write the report as JSON).

The JSON report has `header` (the text report's header lines),
`summary_line`, `summary` (counts: `checked`, `matching`, `missing`,
`argument_mismatch`, `default_mismatch`, `not_checked`), `mirror`, `group`,
`module` (`name`, `version`, `label`, `location`), `functions`, `extras` (public
pysceptre functions not in the mirror) and `present_not_ported`. Each entry of
`functions` has `r_name`, `python_name`, `group`, `planned`, `status`
(`matching`, `missing`, `argument mismatch`, `default mismatch` or `not
checked`), `argument_problems`, `default_problems` and `info`; a function with
both kinds of problem has status `argument mismatch`. Not-checked functions
also have `mirror_status` and `reason`.

## Recorded cases on the page

`build_page_data.py` reads the manifest of the reference results
(`--reference`, by default `../reference-results`) and counts, for each
function, the recorded sceptre cases that call it, directly
(`functions_called`) or as a getter (`getters_called`). The page shows the
count on each function, lists the cases in its entry, and has a figure for the
functions with at least one case. Each function's data also has an
`agreement` entry, its entry in the results report (`--results`, by default
`results-v0.6.0.json`); with `--results ''` it is null and the page says "not
run yet".

## Checking results against R

`check_results.py` replays each recorded case against an importable pysceptre
and compares the results with R's:

```sh
PYTHONPATH=/path/to/pysceptre/src python check_results.py --signatures report.json --json results.json
```

- **Which functions run.** Only those whose signature matches, from
  `check_signatures.py`'s report (`--signatures`, text or JSON) or from the
  check run here. The others are "waiting on signature".
- **Calls.** Each recorded call runs the function's `python_name` with the
  recorded arguments, by their Python names. Arguments left at their defaults
  are left out, since the signature check ensures equal defaults. Arguments
  whose Python counterpart is marked `execution_only` in `exceptions.json`
  (`parallel` and `n_processors`, for `n_jobs`) are dropped. An argument the
  mirror cannot translate (one never ported, an object the case changed by
  hand, the object saved by sceptre 0.99.0, a path into R's temporary
  directory) makes the call "not replayable". A length-one vector is passed as
  a scalar, a longer one as a list, and a formula as its text. Paths into
  sceptre's `inst/extdata/` need `--extdata`, that folder of a sceptre
  checkout, whose files are checked against the recorded digests. A function
  may return the analysis object or change it in place and return `None`.
- **What is compared.** A returned value is compared with the recorded one.
  An analysis object is compared through the tables R recorded for the call,
  each read with the getter sceptre's harness used (`get_cell_covariates()`,
  `get_grna_assignments()`, `get_result()`, `get_response_matrix()`,
  `get_grna_matrix()`; see `reference-results/record/harness.R`), which must
  itself have a matching signature. The R internal slots are not compared. If
  R raised an error, Python must raise; messages and warnings are not compared.
- **The rule.** `reference.differences()`, at sceptre's relative tolerance of
  1e-8 (`--tolerance`). Only R bookkeeping is removed first: a table's class
  (data.table, tibble) and R's default row names. Column names, their order,
  types and values must match.
- **Random draws.** R and Python draw different random numbers, and how close
  results that depend on draws must be is not settled. For a call that drew
  random numbers, the values the draws decide are not compared: p-values,
  significance, the resampled null statistics, their skew-normal fit and the
  stopping stage (and, under bonferroni, each target's counts and fold change,
  taken from its gRNA with the smallest p-value); every value of a calibration
  result, whose pairs are drawn; and mixture assignments. Rows ordered by
  p-value are compared in pair order. The list is `RANDOM_DRAWS` in
  `check_results.py`.
- **Counting.** A case is a chain of calls, so it stops at the first call
  that does not agree, and the later calls are blocked by it. A case counts
  for a function only if every call before the function's last call in it
  agreed; otherwise it is listed as blocked, not counted. "20 of 23 agree, 3
  blocked" means 23 cases were compared. A difference in a table counts
  against both the function that produced it and the getter that read it.

The JSON report (`pysceptre-results-report/1`) has `module`, `reference`,
`signatures`, `tolerance`, `random_draws`, `summary`, `cases` (each call's
status and first difference) and `functions` (per R function: `status`,
`summary`, counts and the cases that do not agree); `json_report()` in
`check_results.py` describes the fields. The exit status is 1 if a call
disagrees. `results-v0.6.0.json` was made from pysceptre v0.6.0's source
with `--signatures report-v0.6.0.txt`, so the site shows the same pysceptre in
both columns.

## Seeing the page for your pysceptre

`preview.py` shows the site's page for the pysceptre you are working on: it
checks its signatures, replays the reference results against it, renders the
page with Quarto and opens it.
Run it with the Python that has your pysceptre installed, for example an
editable install in a virtual environment:

```sh
/path/to/pysceptre/.venv/bin/python preview.py
```

After a change, run it again and reload the page. The page says which branch
and commit it checked and whether there were uncommitted changes. It is written
to `_preview/` here, which is not committed. The page also shows the recorded
cases from `../reference-results` and how many agree. Options: `--group
1|2|all`, `--extdata DIR`, `--out DIR`, `--no-open`. Needs Quarto.

## Regenerating the list

When the sceptre API changes, re-record the reference results, including
`api/api.json` (see `../reference-results/record/README.md`), then rebuild the
list here (R with `jsonlite`):

```sh
Rscript build_mirror.R
```

`build_mirror.R` translates each R default by parsing it as R code. It stops on
a default it has no rule for; add that default to `default_overrides` in
`exceptions.json`. Groups, exceptions and the planned R changes are also edited
in `exceptions.json`.

## pysceptre v0.6.0 baseline

v0.6.0 is a stateless engine that takes matrices rather than a sceptre object,
so most of group 1 is missing (`report-v0.6.0.txt`): of 27 functions, 23 are
missing and 4 (`assign_grnas`, `run_calibration_check`,
`run_discovery_analysis`, `run_power_check`) exist with different arguments.
Its other functions (`assign_grnas_*`, `compute_power`, `dose_weights`,
`run_specificity_check`, `run_trans_analysis`) are reported as extra.

## Open judgment calls

For the pysceptre maintainer to confirm; each is recorded in `exceptions.json`
and can be changed there.

1. **Class name.** The sceptre object class is called `SceptreObject`, and
   `print`/`plot` map to `SceptreObject.__repr__` and `SceptreObject.plot`.
2. **`n_jobs` default.** `1` (serial, as R's `parallel = FALSE`), with `-1`
   for all cores, following joblib. The alternative is `None`.
3. **`response_names = NA_character_`** becomes `None` (no human-readable
   response names supplied).
4. **`formula_object`** is a formula string in Python (for example formulaic
   syntax); the default `"default"` is unchanged.
5. **`import_data_from_sce`** keeps its R name and argument names: `sce` takes
   a MuData and `grna_altexp` names the gRNA modality. The alternative is
   `import_data_from_mudata(mdata, ..., grna_modality = "grna")`.
