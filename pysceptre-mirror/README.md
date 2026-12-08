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

## Files

| File | What it is |
| --- | --- |
| `mirror.json` | The mirror list. Generated; do not edit by hand. |
| `exceptions.json` | Hand-written decisions: groups, exceptions, counterparts, judgment calls, and the planned R changes. |
| `build_mirror.R` | Builds `mirror.json` from the API snapshot and `exceptions.json`. The snapshot is the `api` case of the reference results, `../reference-results/api/api.json`: exports, formals with deparsed defaults, S4 methods. |
| `check_signatures.py` | Compares pysceptre's signatures with `mirror.json` and prints a report; `--json` also writes it as JSON. Standard library only. |
| `report-v0.6.0.txt` | The group-1 report for pysceptre v0.6.0. |
| `overview.qmd`, `mirror.js`, `mirror.css` | The site's page for browsing the list. |
| `build_page_data.py` | Writes `mirror-data.js`, the page's data, from `mirror.json`, a report (text or JSON) and the reference results' manifest. `site/build.sh` runs it; the file is not committed. |
| `preview.py` | Shows the page for your own pysceptre: checks it, renders the page and opens it. |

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
`agreement` entry for the comparison of pysceptre's results with R's; it is
null until that comparison runs, and the page says "not run yet".

## Seeing the page for your pysceptre

`preview.py` shows the site's page for the pysceptre you are working on: it
runs the checker, renders the page with Quarto and opens it, in a few seconds.
Run it with the Python that has your pysceptre installed, for example an
editable install in a virtual environment:

```sh
/path/to/pysceptre/.venv/bin/python preview.py
```

After a change, run it again and reload the page. The page says which branch
and commit it checked and whether there were uncommitted changes. It is written
to `_preview/` here, which is not committed. The page also shows the recorded
cases from `../reference-results`. Options: `--group 1|2|all`,
`--out DIR`, `--no-open`. Needs Quarto.

## Regenerating the list

When the sceptre API changes, re-record the reference results in sceptre
(`Rscript tools/consistency/export.R`, which writes `reference-results/`
including `api/api.json`; see `../reference-results/README.md`), then rebuild
the list here (R with `jsonlite`):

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
