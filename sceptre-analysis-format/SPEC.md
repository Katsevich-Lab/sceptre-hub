# The sceptre analysis format: specification

**Version 0.1 (draft), December 2026.**

**Status.** Draft revised following the December format review. The reference implementations and fixtures cover examples of 500 and 1,000 cells. Large-scale assignment trials used synthetic data.

**What it builds on.** An analysis is an analysis of one data file in the
[Perturb-seq data file format](../perturb-seq-data-format/SPEC.md). This document does not repeat that
format: rules numbered D (D7.6, D10.4, ...) are rules of [its
specification](../perturb-seq-data-format/SPEC.md), and the terms cell, modality, feature, gRNA and target
are defined there. The dependency runs one way. A data file knows nothing
about analyses; an analysis names its data file by identifier (A1).

**Scope.** This document fixes how sceptre's analyses of a Perturb-seq
dataset are stored: which files exist, what they are called, what they
contain and in what form. It covers the outputs of each stage of an analysis. The stages, their
settings and the columns of their outputs are those of sceptre 0.99.1.
It does not define what the numbers mean: what a p-value tests, how a fold
change is estimated, or what an assignment method does are defined by
sceptre's method documentation.

This document states the rules. It gives no reasons: for each rule, the
section of [`RATIONALE.md`](RATIONALE.md) with the same letter and number
(A1, A12, ...) explains the choice, its alternatives and the evidence.
[The overview](overview.qmd) is the introduction.

## Versions and changes

- **The version** has two parts, `MAJOR.MINOR`, and is in every analysis as
  `analysis_format` in `analysis.json` (A1.1). The data file records its own
  version in `uns/data_format`.
  - A **minor** increase adds something an older reader can safely ignore: an
    optional column, table, file or setting. Files that do not use the
    addition are unchanged.
  - A **major** increase is any change after which an older reader could
    misread a file: a rule removed or changed, or an addition that changes the
    meaning of what was already there.
- **What a reader does.** A reader MUST either read a file correctly or detect
  that it cannot. It reads any analysis whose major version it knows, ignoring
  what it does not know, and MUST refuse an analysis with another major
  version.
- **Major version 0 is the draft.** Until the format is frozen as 1.0, its
  rules may change without a major increase and no migration is promised. It
  is frozen at sceptre's first release that reads and writes it, separately
  from the data file format.
- **How the specification changes.** Nothing enters this document until the R
  library and the Python library both implement it and a file in
  `conformance/` exercises it.

| Version | What it added |
|---|---|
| 0.1 | Initial draft |

## How to read this

**Three kinds of statement.** Every numbered statement is one of these, and
its table says which:

| Kind | What it is | How it is tested |
|---|---|---|
| **file** | True of every conforming analysis | By the validator, `validate_analysis()`, in R and in Python |
| **behaviour** | What a reader or a writer does | By the conformance run and the checks in `verify/` |
| **guidance** | Advice or a definition. Not binding, and not tested | — |

**Key words.** In file and behaviour rules, **MUST**, **MUST NOT**, **SHOULD**
and **MAY** have their usual meanings. A rule without one of these words
states a fact about the format with the force of MUST. Rule wording is not
final; the sorting into kinds is.

**The Check column** says what tests a rule today:

- **V**: the validators check it, and a file in `conformance/` exercises it;
- **v**: the validators check it, with no conformance file;
- **tests**: a check in `verify/` or the conformance run exercises it, named in brackets;
- **none**: nothing tests it yet.

**The machine-readable parts** are in [`spec/`](spec/), and both validators and
both prototype libraries read them:

| File | What it defines |
|---|---|
| `spec/tables.json` | Every table of an analysis: its stage, key, columns and types (rules A7 to A14) |
| `spec/analysis.schema.json` | `analysis.json` (rule A1.1), as a JSON Schema |
| `spec/stage.schema.json` | The shared structure for stages with settings and all five stage record definitions (rule A2.1) |

**Precedence.** Where a file of `spec/` and the prose of this document
disagree, `spec/` is the rule and the prose is the mistake.

**Conforming.** An analysis conforms when it breaks no file rule, and
otherwise it does not. The validators cover the checks marked **V** or **v** below. Some rules also depend on how the files were produced.

**An analysis and its data file.** Checking an analysis in full needs its
data file, because some rules are about the two together: that the dataset IDs
match, that the file contains the named response modality (A1.2), and that
the identifiers in the tables resolve to the data file (A7.5, A9.1, A11). From the folder alone, the validators can check records against schemas, stage prerequisites, required outputs and table structure. Checking formula inputs and the number of cached coefficients also needs the data file. `validate_analysis()` takes the data
file as an optional second argument and checks what it can with what it is
given.

## Terms

Cell, modality, feature, gRNA and target are defined in the [data file
format's specification](../perturb-seq-data-format/SPEC.md#terms).

| Term | Meaning |
|---|---|
| **Response** | A feature of the modality an analysis tests. Which modality that is, is the analysis's choice |
| **Pair** | A target (or, under some strategies, a gRNA) and a response, tested for association |
| **Stage** | One of the six steps of an analysis: `set_analysis_parameters`, `assign_grnas`, `run_qc`, `run_calibration_check`, `run_power_check`, `run_discovery_analysis` |
| **Writer** | Software that produces the files of a stage |
| **Reader** | Any software that uses the contents of an analysis folder: a package, a script, a person's own code |
| **Conforming** | Of an analysis: breaking no file rule. Of a reader or writer: following every behaviour rule |

## References

The format uses these encodings as they are, and is defined against the
versions it was tested with:

| What | Version |
|---|---|
| The Perturb-seq data file format | 0.1 |
| Apache Parquet | as written by pyarrow 26.0.0 and nanoparquet 0.5.2 |
| JSON Schema | draft 7 |

A later version of one of these libraries that writes a file differently does
not change this document.

---

## Layout

You choose the analysis folder’s name and location. Any number of analyses
can refer to the same data file. Each saved stage has its own folder.

```
analysis.json
set_analysis_parameters/
├── record.json
├── discovery_pairs.parquet
├── positive_control_pairs.parquet
└── cell_covariates.parquet           (optional)
assign_grnas/
├── record.json
└── assignments.h5ad
run_qc/
├── record.json
├── cells.parquet
├── discovery_pair_qc.parquet
└── positive_control_pair_qc.parquet
run_calibration_check/
├── record.json
├── results.parquet
└── resamples.parquet                 (optional)
run_power_check/
├── results.parquet
└── resamples.parquet                 (optional)
run_discovery_analysis/
├── record.json
├── results.parquet
└── resamples.parquet                 (optional)
cache/                                (optional)
└── response_fits.parquet
```

Any `.parquet` file may instead be a directory of the same name containing Parquet part files with the same schema (A7.6).

---

## The analysis folder

### A1. `analysis.json`

| Rule | Kind | | Check |
|---|---|---|---|
| A1.1 | file | `analysis.json` MUST exist and conform to `spec/analysis.schema.json`. It records the format version in `analysis_format` (`0.1` here), the name and version of the software that created the analysis in `software` and `software_version` (both nonempty strings), the modality to test in `response_modality` (never `grna`), and a nonempty string `dataset_id`. A reader MUST refuse an unsupported major version. | V |
| A1.2 | file | The caller supplies the data file's location. When given a data file, a reader MUST verify that it supports the file's `data_format`, that its `uns/dataset_id` equals `dataset_id` in the analysis, and that the file contains the named response modality. | V |
| A1.8 | behaviour | Which modality an analysis tests is recorded in `analysis.json` (A1.1); the data file does not mark one. A reader MUST find it there, never by a fixed name. A package MAY choose it for the user when the data file has exactly one modality besides `grna`. | tests (the validators take the name from `analysis.json`: the conformance folder that names a modality its data file lacks). The package's choice: none |
| A1.9 | behaviour | A reader MUST ignore every modality of the data file other than `grna` and the one the analysis names. | none (testing it needs a package) |
| A1.10 | behaviour | The creator MUST write `analysis.json` once, when it creates the analysis. Writers MUST leave it unchanged when adding, clearing or rerunning stages, even if the software or its version changes. | tests (`verify/writers` in R and Python) |

### A2. Stage folders and records

The stages are `set_analysis_parameters`, `assign_grnas`, `run_qc`, then `run_calibration_check`, `run_power_check`
and `run_discovery_analysis`. The last three do not depend on one another.

| Rule | Kind | | Check |
|---|---|---|---|
| A2.1 | file | Each saved stage except `run_power_check` MUST have a `record.json` conforming to `spec/stage.schema.json#/definitions/<stage>`. It MUST NOT contain top-level `stage` or `provenance` fields. Power has no settings or significance threshold and MUST NOT have a `record.json`. | V |
| A2.2 | file | A saved stage MUST have all its prerequisite stages in the analysis. Assignment requires parameters, QC requires assignment and each testing stage requires QC. | V |
| A2.3 | behaviour | Readers MUST identify saved stages by the presence of their named directories. A reader MUST reject a present stage that lacks a prerequisite, required record or required output. | tests (conformance and `verify/writers`) |
| A2.4 | file | The parameters, assignment, QC and calibration records MUST contain `settings` with defaults filled in. QC MUST include `cells_removed` alongside `settings` (A9). Calibration also records `significance_threshold`. Discovery has no stage-specific settings and its record MUST contain only `significance_threshold` (A12.3). | V (through A2.1) |

### A3. Settings and JSON

| Rule | Kind | | Check |
|---|---|---|---|
| A3.1 | file | The four stages with settings MUST use the names and allowed values in `spec/stage.schema.json`. The parameters record MUST include the seed the analysis used, whether the user supplied it or the package generated it. Store `seed` as an integer from 0 through 2147483647 so R can represent it. R and Python may draw different values from the same seed. The other settings use the names from sceptre 0.99.1. The parameters record includes the arguments of `set_analysis_parameters()` and the resampling budgets `B1`, `B2` and `B3`. The assignment record gives the method and its hyperparameters, the QC record gives the thresholds and `B3`, and the calibration record gives the group size, pair count and `B3`. | V (through A2.1) |
| A3.2 | file | A formula names covariates as A14.4 does (`rna_n_umis`). Setting names keep role words (`response_n_umis_range`). | none (testing it needs a package) |
| A3.3 | file | JSON files are UTF-8. A missing value is `null`. NaN and infinity MUST NOT appear. | V (a record that is not valid JSON fails A1.1 or A2.1) |
| A3.4 | behaviour | A writer MUST write a real number with 17 significant digits, so that the number read is the number written. | tests (the threshold reproduces every call) |
| A3.5 | behaviour | The resampling budget `B3` in force is that of the latest stage record that carries one. The parameters, QC and calibration records carry it. | none (testing it needs a package) |
| A3.6 | file | The parameters record's `moi` setting is `high` or `low`: the preset from which a package chose its defaults, such as the control group and what is done with cells carrying several gRNAs. It is a choice of the analysis, and the data file does not record it. | V (through A2.1) |

### A4. Reading saved analyses

An analysis saved through QC alone is valid. A missing `run_power_check/` means
power is absent. If the folder exists it must contain `results.parquet`, even
when there are zero positive-control pairs. The only optional power output is
`resamples.parquet`. Both tables can be partitioned (A5, A7).

The format defines the contents of a saved analysis. Workflows decide how to
schedule stages, publish outputs and recover from interrupted writes.

| Rule | Kind | | Check |
|---|---|---|---|
| A4.3 | behaviour | A reader MUST ignore files it does not know. | V (a valid conformance case) |

### A5. Files of a stage

| Rule | Kind | | Check |
|---|---|---|---|
| A5.1 | file | A saved stage MUST contain its required outputs at their standard paths, including tables with zero rows. An optional table may be absent. A present Parquet directory must contain at least one readable part. | V |
| A5.2 | file | QC and testing outputs with independently known keys MUST cover the expected IDs. In particular, check all screen cells in QC, all requested discovery and positive-control pairs in pairwise QC, and the corresponding pairs in discovery and power results, expanding by guide when the integration strategy requires it. If resamples are present, their pair keys must match the stage’s results. | V |

### A6. Writing

| Rule | Kind | | Check |
|---|---|---|---|
| A6.2 | behaviour | No stage modifies a file that an earlier stage wrote. | none |

---

## The tables

`spec/tables.json` gives, for each table: its path, its stage (if any), whether it is required, its key, and its
columns with their types. This section states
the rules that apply to all tables and the meaning of each table.

### A7. Every table

| Rule | Kind | | Check |
|---|---|---|---|
| A7.1 | file | A table MUST have every required column of its definition, each of the type given there, with no missing values except where the definition says a column is nullable. | V |
| A7.2 | file | The rows of each file MUST be sorted by the table's key, comparing identifiers as UTF-8 bytes. | V |
| A7.3 | file | A row group MUST NOT have more than 1,000,000 rows. | v |
| A7.4 | file | No two rows of a table may have the same key. The fit cache is the one exception: two of its part files may hold the same response (A13.4), though one file may not. | V |
| A7.5 | file | Cells, gRNAs, responses and targets are named by identifier, and every identifier MUST exist in the data file. For a calibration group, this applies to its individual guide IDs (A11). | V |
| A7.6 | file | A table is one `.parquet` file, or a directory of that name holding Parquet parts with the same schema. Each part is sorted; parts need not be sorted across each other. | V (a valid conformance case) |
| A7.7 | file | An identifier column MAY be plain text or dictionary-encoded. | V (a valid conformance case) |
| A7.8 | behaviour | A reader MUST ignore columns it does not know. In the tables whose definition says `extra_columns: kept`, a reader keeps them. | V (a valid conformance case) |
| A7.9 | file | Tables are Parquet, compressed with snappy, zstd or gzip, or not at all. Types are those of [Types](#types). | types: V (through A7.1); compression: none |

`grna_id` belongs to the key of the pair-QC and results tables when it is
present. A10.3 and A12.6 say when that is, so a table's key follows from the
analysis's strategy and the table's stage; `spec/tables.json` records it as
`present_under`.

### A8. `assign_grnas/assignments.h5ad`

| Rule | Kind | | Check |
|---|---|---|---|
| A8.1 | file | Write an AnnData H5AD. `obs_names` and `var_names` MUST be the complete ordered screen cell and guide IDs, including empty rows and columns. Store these axes as UTF-8 string arrays. `X` has shape cells × guides and uses AnnData CSC encoding (scalar `encoding-type=csc_matrix`, `encoding-version=0.1.0`). Each positive call is one stored signed int8 value of 1. Cell positions within a guide are strictly increasing. Positions and pointers each use signed int32 or int64 independently, wide enough for their values. | V |
| A8.2 | file | `obs["assignment_flagged"]` MUST be a nonmissing Boolean for every cell and every method. It is true when the assignment method flagged the cell for QC exclusion. Use all false when no cell was flagged. Retain the original calls in `X`. | V (missing flag column) |
| A8.3 | behaviour | QC takes the assignment flags from the saved column and combines them with its other exclusions. Assignment workers may write intermediate parts. The saved stage contains one H5AD. | tests (sceptre suite) |

### A9. Cells retained and removed by QC

| Rule | Kind | | Check |
|---|---|---|---|
| A9.1 | file | `run_qc/cells.parquet` has one row per cell of the data file with `cell_id` and `in_use`, true for the cells that passed QC. | V |
| A9.2 | file | Every saved `run_qc/record.json` MUST contain `cells_removed` with six nonnegative integer counts. The five reasons are `n_umis` (response UMI count), `n_responses` (number of detected responses), `p_mito` (mitochondrial fraction), `zero_twoplus_grnas` (cells flagged during assignment) and `user_specified` (user exclusions). A cell can count toward several reasons. The `total` counts each excluded cell once. | V through A2.1 for names and types. The sceptre suite checks values. |
| A9.3 | behaviour | Readers MUST use `in_use` to identify retained cells. The counts summarize exclusions and do not identify individual cells. | tests (`verify/writers` and the sceptre suite) |

### A10. The pairs to test, and their QC

| Rule | Kind | | Check |
|---|---|---|---|
| A10.1 | file | `set_analysis_parameters/discovery_pairs.parquet` and `set_analysis_parameters/positive_control_pairs.parquet` hold the pairs to test as the user gave them: `grna_target`, `response_id`. Row order carries no meaning. | V (through A7) |
| A10.2 | file | `run_qc/discovery_pair_qc.parquet` and `run_qc/positive_control_pair_qc.parquet` hold the outcome of pairwise QC: the key columns, `n_nonzero_trt` and `n_nonzero_cntrl` (the number of treated cells and of control cells with a nonzero count of the response), and `pass_qc`. | V (through A7) |
| A10.3 | file | The pair-QC tables MUST have a `grna_id` column under the `singleton` and `bonferroni` strategies, where each gRNA is tested on its own, and MUST NOT have one under `union`. | V |
| A10.4 | file | In a pair-QC table, `pass_qc` MUST be true exactly when `n_nonzero_trt` is at least the QC record's `n_nonzero_trt_thresh` and `n_nonzero_cntrl` is at least its `n_nonzero_cntrl_thresh`. | V |

### A11. Calibration group membership

| Rule | Kind | | Check |
|---|---|---|---|
| A11.1 | file | In an analysis with calibration results, non-targeting guide IDs MUST be free of `&`. Each calibration group name encodes its member guide IDs joined by `&`. Every member must be a non-targeting guide on the screen. | V |
| A11.2 | behaviour | Read the group from `grna_target` under `union` and from `grna_id` under `singleton` or `bonferroni`. Split the name on the literal `&`. | tests (derived values) |

### A12. Results: `<stage>/results.parquet`

| Rule | Kind | | Check |
|---|---|---|---|
| A12.1 | file | A results table has the key columns, `n_nonzero_trt`, `n_nonzero_cntrl`, `pass_qc`, `p_value` and `log_2_fold_change`. `fold_change` and `se_fold_change` MAY follow, and so MAY the diagnostic columns `stage`, `z_orig`, `xi`, `omega` and `alpha`. A pair that failed pairwise QC has a row, with missing values in every column after `pass_qc`. | V (through A7.1) |
| A12.2 | file | In a table that has `fold_change`, a row's `log_2_fold_change` MUST equal `log(fold_change) / log(2)` to a relative difference of at most 10^-9, wherever neither is missing. A reader takes the stored value and does not recompute it. | V |
| A12.3 | file | `significant` MUST NOT be stored. The record of the `run_calibration_check` and `run_discovery_analysis` stages has `significance_threshold`: the largest p-value called significant, or `null` if none was. A row is significant when its `p_value` is at most the threshold. | V |
| A12.4 | file | Rows are sorted by key (A7.2), not by p-value. | V (through A7.2) |
| A12.5 | file | `<stage>/resamples.parquet` is optional: the key columns and `z_null`, a list of the pair's resampled statistics. | V (through A7) |
| A12.6 | file | A results table and its resamples table MUST have a `grna_id` column under the `singleton` strategy and, for the calibration stage, under `bonferroni`. They MUST NOT have one otherwise: not under `union`, and not for the power and discovery stages under `bonferroni`, whose results are per target. | V |
| A12.7 | file | A row group of a resamples table MUST NOT have more than 10,000 rows. Every row holds a list, and software that wants one pair reads the pair's whole row group. | v; tests (`verify/writers`: a table of 25,000 rows is written in row groups of at most 10,000) |

### A13. Response fits

`cache/response_fits.parquet` is an optional cache for the current analysis. It can be
partial. A reader may ignore it and recompute any missing fits. Removing the cache
does not change the statistical results beyond numerical tolerance.

| Rule | Kind | | Check |
|---|---|---|---|
| A13.1 | file | The cache uses the same file or directory layout as any other table (A7.6). When `cache/response_fits.parquet` is a directory, it MUST contain only Parquet parts. The format defines no cache identity metadata or sidecar. | V |
| A13.2 | file | Each row holds `response_id`, `coefficients` in design-column order and `theta`. There MUST be one coefficient per design column. | V |
| A13.3 | file | The cache requires parameters, assignment and QC. It MUST contain only response fits for the current analysis. | V for prerequisites. The values depend on the writer. |
| A13.4 | behaviour | Workers MAY add distinct parts for the same fixed analysis. Repeated response IDs across parts MUST have equivalent coefficients and dispersion. The reference readers compare both with absolute and relative tolerances of 10^-8. Readers may keep either equivalent row. Merge parts only after writers finish. | V for conflicting rows, tests for appends and merging |
| A13.5 | behaviour | Only reuse fits for the same model, covariate values and fitting cells. With `complement`, calibration, power and discovery share response fits on all retained cells. With `nt_cells`, only calibration may use the cache, fitted on the retained non-targeting cells determined by assignment. Group-specific fits for power and discovery MUST NOT enter or use this cache. | tests (writers and sceptre suite) |
| A13.6 | behaviour | Writers MUST remove the cache and verify removal before changing upstream inputs, including parameters, covariates, assignments or QC. On failure they MUST stop before publishing or using the changed inputs. Rerunning only a testing stage MUST preserve the cache. Workflows MUST isolate prior workers from the new analysis and publish only compatible results. | tests (writers) |
| A13.7 | guidance | The name `cache/grna_fits.parquet` is reserved for possible future gRNA fits. This draft defines no such table. | — |
| A13.8 | guidance | A job SHOULD write all its fits together to limit the number of files a reader opens. | — |

### A14. The design matrix

| Rule | Kind | | Check |
|---|---|---|---|
| A14.1 | file | The formula in the parameters record MUST be additive, each term one of: a covariate name (A14.4), `log(x)`, `log(x + 1)`, or `0` or `1` for the intercept. | V |
| A14.2 | file | The parameter record stores the formula. The design matrix and its column names are derived. | tests (two writers) |
| A14.3 | behaviour | Rebuild the design in formula term order, with the intercept first when present. Expand a categorical term into indicator columns in stored level order, named by concatenating the covariate and level. With an intercept, omit the first level of each factor. Without an intercept, include every level of the first factor and omit the first level of subsequent factors. | tests (R/Python design matrices) |
| A14.4 | behaviour | The covariate table of a model is the columns of the data file's shared cell table together with the columns of the cell tables of `grna` and of the response modality, each modality's columns prefixed with the modality's name and an underscore: `rna_n_umis`, `grna_n_umis`. To these are added the columns of `set_analysis_parameters/cell_covariates.parquet` (A14.6), under their own names. The data file's column names (D5.1, D5.3) keep these names distinct and usable in a formula. | tests (R and Python compare designs using shared and modality-specific columns in `verify/two_writers`. Conformance cases check additional covariates.) |
| A14.5 | behaviour | Use treatment contrasts for categorical predictors. The reference level is the first stored category (D7.6). | tests (R/Python design matrices) |
| A14.6 | file | `set_analysis_parameters/cell_covariates.parquet` is optional. It holds covariates that the analysis brings beside those of the data file: a value some method computed (a score, a cluster, a cell-type label), or one the data file does not store. It has `cell_id` and one column per covariate, and one row per cell of the data file. A covariate is a `double`, which may be missing, or text, which may not. Its name starts with a letter and contains only letters, digits, underscores and dots. | V |
| A14.7 | file | A covariate of `set_analysis_parameters/cell_covariates.parquet` MUST NOT have the name of a covariate that the data file provides (A14.4). | V |
| A14.8 | file | Every covariate that the formula names MUST be a column of the model's covariate table (A14.4): a covariate of the data file, or one of `set_analysis_parameters/cell_covariates.parquet`. | V |
| A14.9 | behaviour | The levels of a text covariate of `set_analysis_parameters/cell_covariates.parquet` are its distinct values, sorted as UTF-8 bytes. The first is its baseline in the design matrix. | none (testing it needs a package) |

---

## Types

| Value | In a table | In a JSON record |
|---|---|---|
| Integers | 32-bit signed integer | a JSON number |
| Real numbers | 64-bit float | a JSON number, written with 17 significant digits (A3.4) |
| True/false | Parquet boolean | `true`, `false` |
| Text | UTF-8, plain or dictionary-encoded | UTF-8 (A3.3) |
| A list of numbers | list of 64-bit floats | a JSON array |
| Missing | null | `null`; NaN and infinity do not appear (A3.3) |

---

## Conformance

- **Files.** `conformance/` holds analysis folders that conform and analysis
  folders that each break one rule or a few. `conformance/cases.json` lists
  them with the rules a validator must report for each, and the data file each
  is an analysis of, which is under `../perturb-seq-data-format/`.
  `verify/make_conformance.py` builds them from `example/`.
- **Validators.** `validate_analysis(directory, screen_file)` exists with the
  same name in `format/sceptre_analysis.R` and `format/sceptre_analysis.py`,
  which load the data file format's code. It reads files directly, builds no
  package object, and returns every problem it finds as rows of `rule`,
  `where` and `message`. No rows means that the validators found no violations in the supplied inputs. Whether
  the data file itself conforms is the data file format's validator's
  question.
- **No canonical writer.** The format is defined by this document and `spec/`.
  Any code whose files pass the validators and read back correctly in the
  standard libraries is a conforming writer. The writers in `format/` are
  temporary.
- **The verification suite.** `verify/run.sh` runs the checks independent of the analysis packages.
  It needs neither sceptre nor pysceptre, and neither do the validators.
  `sceptre-suite/run.sh` runs the checks that need sceptre: that an analysis
  by sceptre 0.99.1 is the same after being written to these files and
  rebuilt from them. `verify/run.sh format` runs the
  checks that use no writer, and `verify/run.sh writers` the checks of the
  two writers in `format/`.
- **Agreement.** `verify/check_conformance.R` and `verify/check_conformance.py` run the two
  validators over every case. Both MUST report exactly the expected rules.
- **Scientific checks.** With a linked screen, the validators can reconstruct the design width for cached fits. They do not recompute assignments, fitted coefficients or test statistics.

## What the two libraries support

"Tested" means a check in `verify/` or the conformance set passes in that
language, on the small examples, or that the round trip with sceptre
passed it (`RATIONALE.md`, Appendix B).

| Feature | R | Python |
|---|---|---|
| Write and read an analysis | tested | tested |
| An analysis written by the other language | tested | tested |
| High MOI; low MOI with the "maximum" assignment method and flagged cells; the "mixture" and "thresholding" methods | tested | tested |
| The `union`, `singleton` and `bonferroni` strategies | tested | tested |
| Resampled statistics as a list column | tested | tested |
| A table as a folder of part files | tested | tested |
| An analysis of a response modality with another name | tested | tested |
| Cache invalidation and stage-specific reuse | tested | tested |
| Continue an analysis the other language stopped | tested | tested |
| Validators, on all conformance cases | tested | tested |
| A covariate name with a dot in a formula | tested | tested through an alias: pysceptre's own formula parser does not take dots |
| The tables of an analysis at real size | measured with made-up content (`scale-test/`); no real analysis | measured with made-up content (`scale-test/`); no real analysis |
| Writing a stage while it runs (the libraries accept finished stage outputs) | not implemented | not implemented |
