# The sceptre analysis format: rationale

[`SPEC.md`](SPEC.md) states the rules of the sceptre analysis format, numbered,
with no reasons. This document gives the reasons: for each choice, the
alternatives, the evidence, what it locks in, and how it compares with the
IGVF pipeline's format. Sections here and there share their letters and
numbers (A1, A12, ...), so rule `A12.2` of the specification is explained in
section A12 below.

An analysis is an analysis of one data file in the Perturb-seq data file
format. [That format's rationale](../perturb-seq-data-format/RATIONALE.md) holds what the two share, and this
document refers to it instead of repeating it: the
sections D1 to D12 that the D numbers here cite, how the evidence is tagged
and where the IGVF and code facts come from, and [how a format is defined
and checked](../perturb-seq-data-format/RATIONALE.md#how-the-format-is-defined-and-checked).

**Status:** draft (format 0.1), December 2026. Every choice below is
implemented in the prototype beside this file. None has been reviewed.
[The overview](overview.qmd) is the introduction. Until
sceptre's first release that reads and writes these files, the format may
change and no migration code is promised. At that release it is frozen as
format 1.0. [Fixed now, free to grow](#fixed-now-free-to-grow) says which parts would be
expensive to change after that and which can grow.

Each choice is labelled **Decided** (the maintainer has ruled on it) or
**Adopted** (the author's recommendation, taken up so that the draft is
complete, and more open to challenge).

**How to read this.** [The format at a glance](#the-format-at-a-glance) gives
the whole format in a page. The three sections after it, from
[Types in tables and records](#types-in-tables-and-records) to [The tables](#the-tables),
defend each choice in a fixed form: the decision, the alternatives, why,
and what it locks into files. Where this document and `SPEC.md` disagree,
`SPEC.md` is the rule and the disagreement is a mistake to fix. Evidence is
tagged *(verified)*, *(measured)*, *(inferred)* or *(not independently
checked)*, as the data file format's rationale defines.

---

## The principles

Every choice below follows from these. Where a choice needed a trade-off, the
earlier principle wins. Several are the [data file format's
principles](../perturb-seq-data-format/RATIONALE.md#the-eight-principles), applied to an analysis folder.

| # | Principle | Why | What follows |
|---|---|---|---|
| 1 | **The same files for R and Python.** | An analysis is started in one language and continued or read in the other, and what a file means should not depend on which wrote it. | Tables are Parquet, with the few column types both languages read and write correctly (A7.1). A real number in a record is written with 17 significant digits, so the number read is the number written (A3.4). Nothing depends on arithmetic giving the same bits on two platforms: a stored value is read, never rebuilt (`log_2_fold_change`, A12). |
| 2 | **An analysis is kept apart from its data.** | One dataset is analysed many times, with different settings. The data is large and fixed at import; an analysis is small and gets redone. | An analysis is a folder of its own. It names its data file by its dataset ID (A1), never modifies it, can be stored anywhere, and can be read for its results without it. Every analysis choice lives here: which modality is the response (A1), the low or high MOI preset (A3.6), the assignments (A8), the cells in use (A9) and the grouping of gRNAs (A11). Extra covariates that a user supplies for an analysis are part of it and are saved with it, in its own covariate table (A14.6), so that the data file stays data only. |
| 3 | **Each stage owns its outputs.** | A file edited in place can be left half-written, cannot be written safely by parallel jobs, and no longer shows which step produced what. | No stage edits a file an earlier stage wrote: stages add files (A6.2). The three testing stages can save their results independently. Parallel jobs each write a part file of their own. A column that could only be filled in once every job had finished, such as `significant`, is not stored (A12.3). |
| 4 | **Identifiers, never positions.** | A row number means something only for one file in one order, and R counts from 1 where Python counts from 0. | Tables name cells, gRNAs and responses by identifier, and resolve the IDs against the data file (A7.5). Calibration group names encode member IDs (A11). Tables survive subsetting, reordering and being written in pieces. |
| 5 | **Existing conventions before invented ones.** | An existing format comes with readers, tools and users. An invented encoding needs code in two languages and has no other reader. | Parquet and JSON are used as specified, and the records are defined by JSON Schemas. Saved response fits use the same ordinary Parquet layout as the other tables (A13.1). The data is a file of the Perturb-seq data file format, not something redefined here. |
| 6 | **Readers ignore what they do not know.** | The format will grow, and files outlive the code that wrote them. Older software has to keep working on newer files where it can, and fail cleanly where it cannot. | Columns and files the format does not define are ignored, or kept where a table says so (A7.8). They can be added with a minor version. Software refuses an analysis of a major version it does not know (A1.1). |
| 7 | **What follows from other stored values is not stored.** | Two copies of one fact can disagree, and the file then does not say which is right. | There is no `significant` column (A12.3) and no count of gRNAs per cell (A9). The exception is a value that cannot be rebuilt to the same number on every platform: `log_2_fold_change` is required, and the validators compare it with `fold_change` when present (A12.2). `pass_qc` is stored beside the two counts it follows from, as sceptre reports it, and the validators check it against them and the QC record's thresholds (A10.4). |
| 8 | **Files are harder to change than code.** | Code is corrected in the next release. A file already written stays as it is for years. | The format keeps existing conventions when readers can interpret them unambiguously. Each calibration group name joins its non-targeting guide IDs with a literal `&` (A11). Readers can recover the members without a separate table. See [Code changes this implies](#code-changes-this-implies) for changes to package code. |

---

## The format at a glance

You choose the analysis folder’s name and location. Any number of analyses
can refer to the same data file. Each saved stage has its own folder.

```
analysis.json                         dataset ID, response modality, format version, software and its version
set_analysis_parameters/
├── record.json
├── discovery_pairs.parquet           the pairs to test
├── positive_control_pairs.parquet
└── cell_covariates.parquet           (optional) covariates supplied with the analysis
assign_grnas/
├── record.json
└── assignments.h5ad
run_qc/
├── record.json
├── cells.parquet                     one row per cell indicating whether it was kept
├── discovery_pair_qc.parquet         which pairs pass pairwise QC
└── positive_control_pair_qc.parquet
run_calibration_check/
├── record.json
├── results.parquet                   one row per tested pair
└── resamples.parquet                 (optional) resampled statistics
run_power_check/
├── results.parquet                   one row per tested pair
└── resamples.parquet                 (optional) resampled statistics
run_discovery_analysis/
├── record.json
├── results.parquet                   one row per tested pair
└── resamples.parquet                 (optional) resampled statistics
cache/                                (optional) cache for this analysis (A13)
└── response_fits.parquet             one row per fitted response
```

Any `.parquet` file may instead be a directory of the same name containing Parquet part files with the same schema.

The data file and each analysis carry separate format versions, because the
data file is read on its own and the two can change independently.

---

## Types in tables and records

One rule per kind of value, the same in both languages. The types of the data
file are in [its rationale](../perturb-seq-data-format/RATIONALE.md#number-and-text-types).

| Value | Type in the file | Why |
|---|---|---|
| Integers in tables | 32-bit signed integer | R's integer is 32-bit. *(measured)* R's Parquet reader returns 64-bit integers as doubles. No value in the format needs more than 32 bits. |
| Real numbers | 64-bit float (double) | p-values need the range. Never 32-bit. |
| True/false in Parquet tables | Parquet boolean | Round-trips both ways, with missing values. *(measured)* |
| Text | UTF-8 | In Parquet, plain or dictionary-encoded. |
| A list of numbers per row | Parquet list of doubles | *(measured)* Round-trips both ways between the two Parquet libraries. Used for fit coefficients and resampled statistics. |
| Missing values | Parquet: null. JSON: `null`. | No NaN or infinity in JSON (A3). |
| Sort order | byte order of the UTF-8 text | *(measured)* R's radix sort and Python's byte sort agree; R's default sort follows the locale and does not. |

**IGVF.** Effect sizes in
result tables may be rounded to 32-bit floats, with p-values left as doubles
(`bin/compact_result_dtypes.py`). This format keeps every real number a double:
one rule, and no rounding between what a package computed and what it reads back.

---

## The analysis folder

### A1. Linking an analysis to its dataset and its response modality — *Adopted*

- **Decision.** Each analysis starts with five fields in `analysis.json`.
  - `analysis_format`, the analysis format version
  - `software` and `software_version`, for example `sceptre` and `0.99.1`
  - `response_modality`, the name of the modality this analysis tests (D2). It is always written, even when the file has only one candidate.
  - `dataset_id`, the same identifier as in the data file’s `uns/dataset_id`.

- **Why record the creator once.** An analysis can start in R and continue in Python or Nextflow. Recording the creator when the folder is made tells readers where the analysis began. Later stages can run independently without updating a shared file or keeping a history of software upgrades. The creator version says nothing about which software ran a particular stage. Readers check `analysis_format` and the data file’s `data_format` independently.
- **The response modality is found here, never by a fixed name** *(Decided)*. The data file names its modalities for what was measured and marks none as the one to test (D2). So a reader takes the response modality from `analysis.json`, and ignores the modalities the analysis does not name: a file may carry a hashing modality, for instance.
- **In the packages.** Both packages call the response modality `response` in memory today, and users write `response_n_umis` in formulas. The packages' own readers and writers translate between that and the file's names, so no package behaviour changes *(measured for sceptre: every round trip in [Appendix B](#appendix-b-what-the-prototype-implements) passed)*.
- **Not in this format.** Testing two modalities in one analysis. Under this naming it is two analyses of one file.
- **Why the response modality is here and not in the parameters record.** The screen can contain several modalities. The analysis records which one it tests as soon as it is created, before any stage runs.
- **Alternatives for the link.**
  - A path only: breaks when either side is moved.
  - Size and checksum of the data file (the fork's newest branch, *verified, `io/analysis_files.py` on `sceptre3-dsfix`*): breaks if the file is recompressed, and a checksum of a 100 GB file is slow.
  - Requiring the analysis to live inside the dataset's folder: impossible for a shared, read-only dataset.
- **Why the dataset ID suffices.** The screen is imported once and treated as fixed. A copy keeps its ID, and a new import gets a new ID. The link alone cannot detect a file edited or subset by another tool that preserves the ID. Stage-specific checks still apply, including the cell and guide labels in the assignment matrix (A8.1).
- **Defaults are for packages.** A package may choose the response modality for the user when the file has one candidate. The file is always explicit.
- **Convention.** Analyses live in `analyses/<name>/` beside the data file unless there is a reason not to.
- **Locating the data.** The caller supplies the file. This lets several analyses share a read-only dataset and lets either side move without editing the analysis. Readers can open results without a data file. When given one, they check its format version, dataset ID and response modality. The optional title belongs to the data file alone.
- **Dataset identity.** A new import receives a new `dataset_id`, so writers need no separate dataset version.
- **IGVF.** Its checkpoint manifest links a continuation to its parent by a SHA-256 of the whole parent file, plus cell and feature counts, the pipeline commit and a hash of the gene annotation file (`bin/preinference_checkpoint.py`). That catches an in-place edit of the counts, which this format's link does not. It costs a full read of the file and breaks if the file is recompressed. An optional whole-file checksum could be added here for those who want that guarantee ([Fixed now, free to grow](#fixed-now-free-to-grow)).

### A2. One folder per saved stage — *Adopted*

- **Decision.** Each folder holds the stage's outputs. Parameters, assignment, QC and calibration have settings. QC also records removal counts. Calibration and discovery record the significance threshold.
- **Why discovery has only a threshold.** Its statistical choices are already recorded upstream. The threshold alone tells a reader how to recover the significance calls, including the case where no pair was called.
- **Why power has no record.** Its results and optional resamples hold everything the stage produces. There are no power settings or significance threshold to save. The folder already identifies the stage.
- **Alternative.** One `analysis.json` holding everything, rewritten by each stage.
- **Why.**
  - It keeps principle 3. Rerunning a stage can replace its own outputs while leaving earlier files and `analysis.json` untouched.
  - sceptre's settings arrive stage by stage (`assign_grnas(method = ...)`, `run_qc(...)`) *(verified, both codebases)*, so they have a natural home.
  - The calibration check, power check and discovery analysis do not depend on one another's results *(verified, same rank in both codebases)*. A pipeline could run them at once, and they would race to rewrite a single record.
- **Cost.** Up to five stage records. Reading all settings means reading several.
- **A folder per stage** *(Decided)*. Each stage's outputs and any record are together in a folder named for the stage. The alternative is records in one folder (`stages/`) and tables grouped by kind (`pairs/`, `pair_qc/`, `results/`, `cache/`), with stage ownership recorded only inside the records.
  - *Grouping by kind mixes two organising ideas*, and uses two vocabularies for one three-way split: pair sets named by pair type and results by stage, so `pairs/positive_control` goes with `results/power`.
  - *Parallel testing stages write into separate folders*, which suits a pipeline.
  - *Cost.* Results are in three folders, not one `results/` folder.
  - *One name chosen with care:* the QC verdicts are `discovery_pair_qc.parquet` and `positive_control_pair_qc.parquet`, not `discovery_pairs.parquet`, so that a file copied out of its folder is not mistaken for the pairs-to-test table of `set_analysis_parameters/`.
- **Stage names.** `set_analysis_parameters`, `assign_grnas`, `run_qc`, `run_calibration_check`, `run_power_check`, `run_discovery_analysis`: the stage names used in the book and Nextflow.
- **Why the folder names the stage.** Repeating the name in the record gives two places that can disagree. The folder selects the schema directly. For example, an assignment record in `run_qc/` fails validation because it lacks the required QC settings.
- **IGVF.** Settings are spread over several places: a resolved run configuration (`full_run_config.json`), the resolved control regime (`inference_mode.json`), a list of covariate options in the file's `uns`, and per-step JSON files in the work folders. They describe one pipeline run. This format's stage records describe one analysis stage and are what a reader in either language needs to continue it.

### A3. What a stage record contains — *Adopted*

- **Settings** are what the user chose, with defaults filled in: everything needed to rerun the stage. They use plain words, not R's internal codes:

  | Setting | Values | Replaces |
  |---|---|---|
  | `side` | `left`, `both`, `right` | `side_code` −1, 0, 1 |
  | `control_group` | `complement`, `nt_cells` | `control_group_complement` true/false |
  | `resampling_mechanism` | `crt`, `permutations` | `run_permutations` true/false |
  | `formula` | text | an R formula with its environment |

- **Names inside settings.** A formula names covariates by the modality's name (`rna_n_umis`, A14), including the formula among the "mixture" assignment method's hyperparameters. What stays in role words: table columns (`response_id`, `grna_id`, `grna_target`) and setting names (`response_n_umis_range`, `response_n_nonzero_range`). A pair is a target and a response whatever was measured.
- **`moi`** *(Decided)*. Whether a screen is treated as low or high multiplicity of infection selects an analysis's defaults: the control group, and what is done with cells that carry several gRNAs. The same data can reasonably be analysed either way, and real screens are not all one or the other. So it is a setting of the parameters record, and the data file has no such entry.
- **QC counts.** The required `cells_removed` object sits beside `settings` in `run_qc/record.json`. Its name describes the counts directly, so a grouping level would add no information.
- **Not included.** R-only values: the design matrix's `assign` and `contrasts` attributes, table classes, and the old pipeline flags (`nuclear`, `nf_pipeline`, `integer_id`, `elements_to_analyze`).
- **JSON rules.** UTF-8. Missing is `null`. No NaN or infinity. Each field's type is fixed by `SPEC.md` and its schemas; a reader does not infer integer-versus-double from how a number is printed. Doubles are written with 17 significant digits, so that the number read is the number written. *(measured)* With 15 digits, the stored significance threshold (A12) came back a hair smaller and misclassified the boundary pair.
- **The resampling budget** (`B1`, `B2`, `B3`) is in the parameters record. QC and the calibration check reset `B3` when `resampling_approximation` is `no_approximation` *(verified, `R/s4_analysis_functs_1.R`, `R/s4_analysis_functs_2.R`)*, so their records carry `B3` too, and the value in force is that of the latest record carrying one (A3.5).
- **IGVF.** The control group is recorded with the same two words, `complement` and `nt_cells` (`bin/inference_sceptre.R`). The formats agree.

### A4. Reading saved analyses — *Adopted*

An analysis can stop after QC, or include any combination of calibration, power
and discovery. Each testing stage requires QC. The folder names tell readers
which stages to expect. A missing required output makes the analysis invalid.
For example, an empty power folder is invalid, while a power results table with
zero rows is valid when there are no positive-control pairs.

The format describes saved contents. A workflow decides how to handle work in
progress, retries and crash recovery. Readers need no completion marker.

### A5. Checking stage outputs

Readers discover each required output at its standard path and can read Parquet tables in parts. Independent row keys, such as the full screen cell axis for QC, also detect missing rows after a copy. An optional diagnostic can be absent. Its absence cannot establish whether the original writer produced it.

### A6. Writing safely — *Adopted*

The reference writers use temporary files and rename them into place.
Parallel jobs each write their own part file into a table's folder. Public
pysceptre's shard scripts already work this way *(verified,
`scripts/run_trans_background.py`)*. In the Nextflow pipeline each stage writes
a new object file in its own work folder and hands it on, so no job appears to
modify a file another job reads *(inferred from `main.nf` and the `bin/` scripts)*.

---

## The tables

### A7. Rules for every table — *Decided*

1. Parquet. Types as in [Types in tables and records](#types-in-tables-and-records).
2. Rows sorted by the table's key, in byte order.
3. Row groups of at most one million rows. *(measured)* R's Parquet writer defaults to 122,880 and takes the setting.
4. A table is one `.parquet` file or a directory of the same name containing Parquet parts with the same schema. Each part is sorted; parts from parallel jobs need not be sorted across each other.
5. Cells, gRNAs and responses are named by identifier.
6. A reader takes the columns it knows and ignores the rest.
7. An identifier column may be plain text or dictionary-encoded.

Parquet nullability and optional columns have different meanings. R’s writer marks a column without missing values as required and Python’s marks every column optional *(measured)*. The table definitions say which columns must exist. A7.9 permits uncompressed tables and snappy, zstd or gzip compression.

Deferred to reader code, not the format: chunked reads, filtered reads.

### A8. Guide assignments

A labelled cells-by-guides CSC matrix supports guide-wise access and preserves unassigned cells and empty guides. A single portable H5AD can be opened on its own. Workers can produce calls independently and gather them by guide. A signed one-byte value interoperates with R and Python. The pointers may need 64 bits long before the cell positions do. The [assignment scale trials](https://github.com/Katsevich-Lab/sceptre-hub/blob/main/sceptre-analysis-format/scale-test/README.md#guide-assignments) measured the size of the labels and the cost of gathering worker output.

The assignment method owns its flags. With maximum assignment, a cell can have a top-guide call and still fail the method’s dominance threshold. The guide calls stay in `X`. Every cell has a Boolean `obs["assignment_flagged"]`, so QC can combine assignment exclusions with its own criteria on restart.

### A9. Cells retained and removed by QC — *Adopted*

- **Retained cells.** `run_qc/cells.parquet` stores `cell_id` and `in_use` for every cell. This table determines which cells the analysis uses.
- **No `n_grnas` column.** It is the number of ones in the cell’s row of the assignment matrix (principle 7).
- **Removal counts.** `cells_removed` preserves sceptre’s `cell_removal_metrics` with the common `n_cells_rm_` prefix removed. The five reasons can overlap. In the low-MOI example the counts sum to 194 and `total` is 189 distinct cells. The counts alone cannot identify which rules excluded an individual cell. The QC plot needs these counts, and `in_use` cannot reconstruct the overlapping reasons. Every saved QC stage therefore includes all six counts. An analysis saved before QC needs none.
- **IGVF.** Cells that fail QC are removed from the file; only the retained cells are stored, with aggregate before-and-after counts in `uns`. A second analysis with different QC then needs a second copy of the data. Here every cell stays in the data file and each analysis says which it used.

### A10. The pairs to test, and their QC — *Adopted*

- **Decision.** The pairs to test are inputs, written once by the parameters stage: `set_analysis_parameters/discovery_pairs.parquet` and `set_analysis_parameters/positive_control_pairs.parquet`, columns `grna_target`, `response_id`. Pairwise QC writes its verdict separately: `run_qc/discovery_pair_qc.parquet` and `run_qc/positive_control_pair_qc.parquet`, the same columns plus `n_nonzero_trt`, `n_nonzero_cntrl` and `pass_qc`.
- **The counts behind the verdict.** sceptre's pairwise QC passes a pair when the number of treated cells with a nonzero count of the response reaches `n_nonzero_trt_thresh` and the number of control cells with a nonzero count reaches `n_nonzero_cntrl_thresh` *(verified, `R/pairwise_qc_functs.R`)*. The two counts are stored as 32-bit integers, the two thresholds are settings of the QC record, and the validators check that `pass_qc` is true exactly when both counts reach them (A10.4).
- **Under the singleton and bonferroni strategies** each gRNA is tested on its own *(verified, `R/preprocessing_functions.R`)*, so the QC verdict is per gRNA and the pair-QC tables have a `grna_id` column as well. The pairs themselves stay as the user gave them, per target; a reader expands them through the gRNA table.
- **The `grna_id` column is a rule, not an option** *(Adopted)*. Whether a pair-QC or results table has the column follows from the strategy and the stage: never under `union`; always under `singleton`; under `bonferroni` in pair QC and calibration, and not in power or discovery, whose results sceptre reports per target. A reader can therefore know a table's key without opening it. The bonferroni irregularity is sceptre's, and the rule changes when sceptre's output does ([Suggested changes to what the packages produce](#suggested-changes-to-what-the-packages-produce)).
- **Alternative.** One table with a `pair_type` column and a `pass_qc` column filled in later. That makes the QC stage rewrite a file from the parameters stage, against principle 3.
- **Cost.** The key columns are stored twice. *(measured)* A sorted key-only table takes 2 bytes per row, so 0.7 GB at 339 million pairs.
- **Row order.** Not kept. Duplicate pairs are an error *(verified, `R/check_functions.R`)* and results are re-sorted, so order carries no meaning.
- **Not stored.** `grna_group` (D8).
- **IGVF.** The pairs are a table in the data file's `uns` (`pairs_to_test`), one row per (guide, gene). sceptre's unit is the target, so IGVF's sceptre step converts guides to targets before testing (`bin/inference_sceptre.R`). This format stores the pairs as sceptre takes them, per target, in the analysis.

### A11. Calibration group membership

SCEPTRE encodes a group as its non-targeting guide IDs joined by `&`. Reserving this separator in calibration inputs makes the result sufficient to recover the group’s members.

### A12. Results: `<stage>/results.parquet` — *Adopted*

- **Decision.** Three tables, one per testing stage. Key: `grna_target`, `response_id` (and `grna_id` where A12.6 requires it). Columns as sceptre reports them, less what follows from others: `n_nonzero_trt`, `n_nonzero_cntrl`, `pass_qc`, `p_value`, `log_2_fold_change`. The columns `fold_change` and `se_fold_change` are optional. The diagnostic columns sceptre writes at `output_amount = 2` (`stage`, `z_orig`, `xi`, `omega`, `alpha`) are optional, and other columns may follow (A7.8).
- **`log_2_fold_change` is always stored** *(Decided)*.
  - It follows from `fold_change`, and principle 7 would leave it out. It is stored because rebuilding it does not give the same number everywhere: the last bit of a logarithm differs between platforms. On the example, 136 of 15,768 values rebuilt on Linux differ from those computed on macOS, by at most 3 parts in 10^16 *(measured)*; and `log2(x)` differs from `log(x) / log(2)`, sceptre's expression *(verified, `R/aux_functions.R`)*, in the last bit of about 30% of rows *(measured)*. Stored, the value a user sees is the one the writer computed, in both languages and on every platform.
  - Under the bonferroni strategy, sceptre's discovery and power results have no `fold_change` and no `se_fold_change`, only `log_2_fold_change` *(verified, `R/s4_analysis_functs_2.R`)*. So it is the one effect size every results table has, and the required one.
  - Where a table has both, the validators check that they agree to a relative difference of 10^-9 (A12.2). That is the guard against two copies of one fact disagreeing, which is what principle 7 is for.
  - **Rejected.** Storing it only where there is no `fold_change`, and having readers rebuild it: that needs a named expression, a tolerance and an equality test in every writer, to save 8 bytes a row. Storing only `log_2_fold_change`: the standard error sceptre reports is on the fold-change scale.
- **Sorted by key, not by p-value.** Sorting by key lets parts be written independently and lets a reader find one target's rows. Packages sort by p-value when they hand the table to a user. This also removes a dependence on job order among tied rows *(inferred from `bin/process_association_analysis_results.R`)*.
- **Size.** *(measured, synthetic, without `log_2_fold_change`, which adds 8 bytes)* 33 bytes per row, so about 11 GB at 339 million pairs. Reading two columns of 20 million rows takes 0.05 s in Python and 0.8 s in R; as 20 part files, 1.7 s in R.
- **Resampled statistics** (the largest output setting, `output_amount = 3`) go in `<stage>/resamples.parquet`: the key columns and one list column, `z_null`. Today packages hold them as thousands of columns `z_null_1`, `z_null_2`, ..., padded with missing values *(verified, both codebases)*. *(measured)* Asked to keep them for the example's 1,406 pairs, the R build used here failed outright; the overview therefore uses `with_resamples`, with 40 discovery pairs. Each pair that failed QC has an empty list in this example.
  - *Row groups of at most 10,000 rows* (A12.7) *(Decided)*. Software that wants one pair reads the pair's whole row group. *(measured, made-up tables, `scale-test/`)* With 499 statistics per pair and row groups of a million rows, reading one pair of a million takes 7 seconds and 11 GB of memory; with row groups of 10,000 rows it takes 0.1 seconds and 0.3 GB. Writing 10 million pairs needs 14 GB of memory with the large groups and 0.3 GB with the small ones.
  - *Kept as 64-bit numbers.* They take 4 GB per million pairs, and compression does not help; 32-bit numbers would halve that *(measured)*. They stay 64-bit because they are then exactly what the package computed.
- **The `significant` column is not stored.** It depends on the whole table, so parallel jobs could not write it. Calibration and discovery store `significance_threshold`, the largest p-value called significant (or `null` if none was), and a reader computes `significant` as `p_value <= threshold`. This is exact for every correction sceptre offers, because each calls significant exactly the pairs up to some p-value. *(measured)* It reproduces R's column for every pair of every example.
- **Very small p-values.** A p-value below about 1e-308 becomes zero in a double. A `log_p_value` column can be added when a method needs it (A7.8); none does today.
- **IGVF.** Two tables per scope, per guide and per element, which correspond to this format's singleton and union strategies. They differ from this format in four ways:
  - *Columns carry the method's name* (`sceptre_p_value`, `sceptre_log2_fc`, `sceptre_fc_se`), because one table holds two methods' results. Here an analysis is one method's, so the names are plain.
  - *Annotations are copied into every row* (guide sequence, coordinates, gene symbol, number of perturbed cells). Here a row has keys and results, and annotations are joined from the data file.
  - *Adjusted p-values are stored* (`sceptre_q_value`) along with `sceptre_negLog10p`. Both follow from the p-values. Here neither is stored; the threshold plays the role of the adjusted column.
  - *Each table is stored three times*: in the file's `uns`, as Parquet and as TSV. Here once, as Parquet.

  IGVF's working table format is Parquet with zstd, the same as here. Its per-row count of perturbed cells is a useful diagnostic that these tables do not carry; it is listed in [Fixed now, free to grow](#fixed-now-free-to-grow).

### A13. Response fits for the current analysis — *Decided*

- **Decision.** `cache/response_fits.parquet` is an optional table with `response_id`, `coefficients` in design-column order and `theta`. Missing fits can be recomputed. Testing stages can run in any order, so the cache sits outside their folders.
- **Which fits can be shared.** With complement controls, all three tests fit a response on all retained cells. With non-targeting controls, calibration fits the response on just the retained non-targeting cells. Power and discovery then fit group-specific models, which cannot be keyed by response alone.
- **Why clear the cache.** The same formula can be evaluated on different covariate values. Changing assignments can change non-targeting membership even when the same cells pass QC. Formula text and a digest of retained cell IDs miss those changes. Writers clear the cache before replacing upstream inputs and stop if removal fails. Rerunning a test preserves existing fits.
- **Responsibility for reuse.** A writer saves only compatible models fitted on the current cells. A reader unsure of compatibility can recompute them. The validator checks the table, duplicate rows and coefficient count. It cannot infer the fitting data from the coefficients.
- **Parallel work.** Workers on one fixed analysis add independent parts. Two jobs may fit the same response, in which case the rows must agree up to rounding. The workflow keeps older jobs away from replacement inputs. Without that isolation, an old worker could publish a stale fit after clearing. The format has no generation identifiers or sidecar files.
- **Cost.** The scale experiment showed substantial overhead from opening thousands of small files. A job can write its fits together and a single writer can merge parts after all jobs finish. The name `cache/grna_fits.parquet` is reserved for possible future use.

### A14. The design matrix — *Decided*

- **Decision.** Not stored. The parameters record holds the formula text; each language rebuilds the matrix. Only additive formulas of covariate names, `log(x)` and `log(x + 1)` are allowed, and a writer refuses others. No stored-matrix fallback.
- **The covariate table** *(Decided)*. The model's covariate table is the data file's shared cell table together with the cell tables of `grna` and of the response modality, a modality's columns prefixed with the modality's name and an underscore: `rna_n_umis`, `grna_n_umis`. The formula and derived term names use these names (`log(rna_n_umis)`). The data file keeps a shared column from taking such a name (D5).
  - *Alternative.* A role prefix (`response_n_umis`) whatever was measured. A role prefix cannot name the RNA depth in an analysis of protein.
  - *The cost.* Today's covariate names are `response_n_umis` and so on, and users write them in formulas. In a file they become `rna_n_umis`. Most users never type them, because the default formula is built automatically, and a package can keep accepting the old names; the prototype translates in both directions.
  - *Dots in names.* The data file allows a dot in a column name (D5). *(measured)* R takes a dotted name in a formula as it is. pysceptre's formula parser rejects it, so the prototype's Python reader gives the column a dot-free alias for the call; with that, R and Python build bitwise-equal matrices for `~log(rna_n_umis) + S.Score + batch`. The parser change is listed in [Suggested changes to what the packages produce](#suggested-changes-to-what-the-packages-produce).
  - *Locks in.* The prefix rule and the underscore. MuData's own `rna:n_umis` colon style is not used, because a colon is not valid in a formula.
- **The baseline of a factor.** The data file stores a categorical's levels in order (D7). The first stored category is the baseline of the model. This is R's default contrasts; nothing is invented.
- **Evidence.** *(measured)* On the example, R's `model.matrix()` and pysceptre's `model_matrix()` give bitwise-equal matrices on one machine.
- **Covariates the analysis brings: `set_analysis_parameters/cell_covariates.parquet`** *(Decided)*.
  - *What it is for.* The data file holds data and nothing a method computed from it. A covariate such as a cell-cycle score, a cluster or a cell-type label is such a value, so it is stored with the analysis that uses it: one row per cell, one column per covariate. The same table carries `rna_n_umis` and the other count summaries when the data file does not store them, since the data file format leaves them optional and a data file is written once.
  - *Worked example.* The overview uses the high-MOI `with_resamples` analysis. Both it and `left_sided` add only a synthetic `cell_cycle` phase label alongside `cell_id`. The label repeats G1, S and G2M in screen order. The fitted formula uses batch and four count summaries from the screen and leaves the phase label unused. The separate `covariates_brought_by_the_analysis` case tests a screen that omits those summaries.
  - *One source for each name* (A14.7, A14.8). A formula names a covariate of the data file or one of this table, never one that both provide. The validators check, against the data file, that every covariate of the formula is found.
  - *Types.* A number or text. Parquet text has no level order, so the levels of a text covariate are its distinct values in byte order (A14.9); a covariate that needs another baseline is recoded before it is stored.
  - *What sceptre does today.* `import_data()` takes `extra_covariates` and keeps them with the data *(verified, `R/check_functions.R`)*. Under this format, covariates that a user passes to an analysis are stored in this table, and the data file keeps the ones it was written with.
- **IGVF.** The design is recorded as a list of covariate options in the file's `uns`, and each method builds its own design from them. There is no check that two methods, or two languages, built the same matrix.
- **No hash of the matrix.** A hash of exact values fails on a correct matrix, because a logarithm's last bit differs between platforms: the natural logarithms of the whole numbers 1 to 200,000 differ in 16 values between macOS and Linux *(measured, numpy on both)*. With a logarithm in the default formula, an analysis written on one would be refused on the other. A check that survives this, such as a hash of the covariates before any arithmetic, can be added later ([Fixed now, free to grow](#fixed-now-free-to-grow)).
- **Restriction to state plainly.** R sceptre accepts any formula today. Under this rule an analysis with an interaction or a spline cannot be saved.

---

## Code changes this implies

The format is chosen on its merits; these are the places where package code
would follow, for the data file as well as for the analysis. The prototype's
writers already do the file side of each.

| Where | Change | Why |
|---|---|---|
| R writer | Write counts as 32-bit integers and both index arrays in the index type; write file metadata as a native record | D4, D10 |
| Python writer | Turn off `nullable-string-array`; write 32-bit counts (scipy already gives the index type) | D7, D4 |
| R sceptre | Check at import that counts are integers | D4 |
| Both | Convert text and true/false covariates to categoricals at import | D7 |
| Both | In analyses with calibration results, reject non-targeting guide IDs containing `&` so readers can split calibration group names unambiguously | A11 |
| Both | Sort results by p-value when returning them, not when storing them | A12 |
| Both | Hold resampled statistics as one list per pair, not thousands of columns | A12 |
| R sceptre | Clear later stages' values when a stage is rerun, not only their flags | A4 |
| R sceptre | Record which QC rule removed each cell | A9 |
| pysceptre | Read and write these files in the package, not only in scripts | D1 |
| Pipeline | Replace the `.rds` object passed between stages with stage files | A2, A6 |
| Both | Translate between the packages' `response_` covariate names and the file's modality names, as the prototype does; later, accept the modality names directly | A1, A14 |
| Both | Translate the gRNA table's `chr`, `start`, `end` to and from `target_chr`, `target_start`, `target_end` | D8 |
| Both | Store `log_2_fold_change` as computed, and take the stored value on read | A12 |

---

## Compared with IGVF and pertpy

How the data files compare is in [the data file format's
rationale](../perturb-seq-data-format/RATIONALE.md#compared-with-igvf-and-pertpy), which also says where the
facts about IGVF and pertpy come from.

### IGVF

**Where the two agree**

| Area | Both |
|---|---|
| Identifiers | Table rows are named by identifier, not position |
| Control group | `complement` or `nt_cells` |
| Two levels of testing | Per element and per guide there; union and singleton here |
| Result tables | Parquet with zstd as the working format |
| Continuing an analysis | The parent data stays unchanged and the continuation identifies it |

**Where they differ**

| Area | IGVF | This format | Which is better, and why | See |
|---|---|---|---|---|
| Data and analysis | One file holds both | Separate | This format: one dataset, many analyses. IGVF's own code shows the cost of patching results into the data file | D12 |
| Cells | Only cells that passed QC | All cells; each analysis says which it used | This format: QC is an analysis choice | A9 |
| Assignments | 0/1 matrix layer in the data file | Sparse 0/1 matrix in `assign_grnas/assignments.h5ad` | Each analysis can keep its own assignments for the same screen | A8 |
| MOI | `high` or `low`, in the data file | `high` or `low`, in the analysis's parameters | This format: it selects an analysis's defaults, and one dataset can be analysed either way | D10, A3 |
| Results | Three copies; method-prefixed columns; annotations in every row; adjusted p-values stored | One copy; keys and results only | This format: nothing stored twice | A12 |
| Settings | Several run-level files | Records for the four stages with settings | This format, for continuing an analysis | A2 |
| Link to the data | SHA-256 of the whole file | Dataset ID | Mixed: IGVF's catches in-place edits; this format's survives recompression and is fast | A1 |
| Names | `guide_id`, `gene_id`, `intended_target_name` | `grna_id`, `response_id`, `grna_target` | Neither is a standard. An importer maps one to the other | A3 |

An IGVF importer aligns the assignment layer to the full cell and guide axes, writes the matrix and per-cell assignment flags to `assignments.h5ad`, and moves pairs and results into the analysis folder.

### pertpy

pertpy defines no file format and works on in-memory AnnData objects.

| Area | pertpy | This format |
|---|---|---|
| What a perturbation is | A text label on each cell (`perturbation`, control label `control` or `NT`) | A labelled sparse cells × guides matrix |
| Several gRNAs in a cell | Names joined with `+`, capped at five, then `multiple` | One nonzero entry per assigned guide in the cell’s row |
| Assignments | 0/1 matrix layer, `assigned_guides` | Sparse 0/1 matrix in `assign_grnas/assignments.h5ad` |
| Results | In-memory tables: `variable`, `p_value`, `adj_p_value`, `log_fc`, `statistic` | Parquet tables |

The per-cell label works at low MOI and breaks down at high MOI; a label can
be derived from a row of the assignment matrix when a tool wants one. pertpy's `log_fc`
is base 2 but does not say so.

---

## Fixed now, free to grow

### What would be expensive to change after the freeze

| Kind | What |
|---|---|
| Structure | Tables keyed by identifier and one folder per saved stage |
| Names | The table and column names in [The analysis folder](#the-analysis-folder) and [The tables](#the-tables); the stage names; the covariate prefix rule (A14) |
| Removals | A column or file that readers rely on cannot be taken away |

Everything else can be added with a minor version, because readers ignore what
they do not know (principle 6), or loosened, because old files stay valid. The
table of planned additions below says which additions are not safe to ignore.

### To settle before the freeze

- **Review.**
- **An analysis at scale.** The tables of an analysis have been written and read at real size with made-up content (`scale-test/README.md`); the limit of A12.7 and the advice of A13.8 come from those measurements. No real analysis larger than the 1,000-cell examples has been written or read in this format.

### Planned additions to the format

None of these is in format 0.1. The last column says what kind of version
change each would be once the format is frozen: **minor** if an older
reader can safely ignore it, **major** if it could misread the file.

| Addition | Where | Why wait | Version |
|---|---|---|---|
| Which kinds of control the calibration stage used, where the data file records `grna_type` | Calibration record | Today every gRNA whose target is `non-targeting` is a control, of whichever kind. Using only some kinds is a choice no package offers yet | minor |
| An optional checksum for verifying a screen’s identifiers or contents | `analysis.json`, alongside the dataset ID | Could detect edits made by tools that preserve the dataset ID. Including the counts would require reading the matrices. | minor |
| A check that a rebuilt design matrix is the writer's | Parameters record | A hash of exact values is not portable (A14). A hash of the covariates before any arithmetic would be | minor |
| A small stamp in every stage table's Parquet metadata: format version, `dataset_id`, stage, table name | Key-value metadata of each table file | A convenience, not needed for correctness: a results file copied out of its folder would identify itself, and a validator could confirm each file belongs. It duplicates information in `analysis.json` and the table path, so those copies would have to agree. | minor: an old reader ignores the metadata |
| Why each cell was removed (`removed_by`) | `run_qc/cells.parquet` | sceptre does not record it (A9) | minor |
| An assignment score (posterior probability or p-value) | a future assignment H5AD layer | Depends on the assignment method | minor |
| Per-gRNA values an assignment method computes, such as fitted thresholds | A new optional table of the assignment stage, keyed by `grna_id` | They are computed by an analysis, so they are not data and not settings. Nothing needs them now: sceptre's thresholding uses one threshold, stored as a setting | minor |
| `log_p_value`, for p-values below a double's range | Results tables | No method needs it today | minor |
| A per-pair count of the cells carrying the perturbation | Results tables | sceptre does not report it | minor |
| A SHA-256 per file, and one of the data file | Stage records, `analysis.json` | For those who want IGVF's stronger integrity check | minor |
| Possible future gRNA model fits | `cache/grna_fits.parquet` (reserved name only) | This draft defines no gRNA cache. A future table would need its own key, columns and invalidation rules. | minor |
| Two measured modalities tested in one analysis | Analysis folder | No dataset needs it yet | major: it changes what `response_modality` means |

### Suggested changes to what the packages produce

These are changes to sceptre and pysceptre, not to the format. None is made
here: Each would
remove a workaround in the format or its readers.
The suggestions about the data file are in [its
rationale](../perturb-seq-data-format/RATIONALE.md#suggested-changes-to-what-the-packages-produce).

| Change | What it would remove | Evidence |
|---|---|---|
| Bonferroni results carry `fold_change` and `se_fold_change` of the reported gRNA, like the other strategies | Results tables with `log_2_fold_change` and no `fold_change` (A12) | `R/s4_analysis_functs_2.R` keeps only the log2 value |
| One expression for `log_2_fold_change` everywhere | A last-bit difference waiting to happen: pysceptre has `np.log2(fc)` in `pipeline/analysis_result.py` and `log(fc)/log(2)` in `pipeline/result_fields.py` | *(verified)* |
| Track calibration group members explicitly inside each package | Splitting names during computation. The file format would still use `&` to join non-targeting guide IDs (A11). | Both codebases split names |
| Record which QC rule removed each cell | The need to store aggregate QC counts separately (A9) | `R/cellwise_qc_functs.R` |
| Hold resampled statistics as one list per pair | Thousands of padded columns; the failure when keeping them for 1,406 pairs (A12) | *(measured)* |
| Sort results by p-value when showing them, not when storing them | Order depending on job order among ties (A12) | *(inferred)* |
| Clear later stages' values when a stage is rerun | Stale values behind a "not run" flag in R (A4) | `R/s4_helpers.R` |
| Resolve a `dataset_id` to a location from the user's configuration (a search path or a small registry) | Passing the data file's path by hand every time (A1) | Not built |
| Accept modality-name covariates (`rna_n_umis`), keeping `response_n_umis` as an alias; add a response-modality argument and a modality name at import | The translation layer in the readers and writers (A1, A14) | — |
| Let pysceptre's formula parser take covariate names with dots | An alias where pysceptre reads the file; a pysceptre analysis with such a covariate fails today (A14) | *(measured)* `model_matrix` raises on `S.Score` |
| Combine a vector's gRNAs in the assignment stage, not at import: a setting in the assignment record, and an assignment table that names the unit assigned | Summing at import, which a written-once data file of per-gRNA counts cannot hold (A8) | sceptre sums within a vector in `import_data()` |

---

## How the format is defined and checked

The method is the data file format's: numbered rules of three kinds,
definitions a machine can read, conformance files and validators. [Its
rationale](../perturb-seq-data-format/RATIONALE.md#how-the-format-is-defined-and-checked) explains it, with
what counts as evidence, what is taken from Apache Arrow's practice and where
the code lives. This section gives what is particular to analyses.

### The pieces

| Piece | Where | What it is for |
|---|---|---|
| The rules | `SPEC.md` | Numbered statements, each a file rule, a behaviour rule or guidance, with a scope, a glossary and the library versions it is defined against. A validator's report cites them (`A12.2`) |
| The introduction | `overview.qmd` | The interactive example, code and checks for the Overview, Reading and writing, and Validation pages |
| The reasons | this document | Why each rule is what it is |
| Table definitions | `spec/tables.json` | Every table's stage, key, columns and types. Both prototype libraries and both validators read this one file, so the two languages cannot drift apart |
| Record schemas | `spec/analysis.schema.json`, `spec/stage.schema.json` | JSON Schemas (draft 7) for `analysis.json` and the five stage records |
| Conformance files | `conformance/`, built by `verify/make_conformance.py` | Conforming and deliberately invalid analysis folders, with the rules a validator must report. Each names its data file, which is among the data file format's files |
| Validator | `validate_analysis()` in `format/sceptre_analysis.R` and `format/sceptre_analysis.py` | Checks an analysis folder, with its data file when one is given, without building a package object, and reports every problem, not only the first |

**Scope.** The specification fixes the structure of results. The Overview explains the fields, and sceptre’s method documentation defines what each p-value tests. Method-specific schemas for assignment `hyperparameters` and an independent implementation remain future work.

### What counts as evidence

Beyond the points in the data file format's rationale:

1. **Whether sceptre and pysceptre compute the same thing from the same files
   is not the format's job.** That is parity between the packages. The
   format's part is to make the comparison possible: it records the formula,
   the settings and the software that created the analysis. Cross-language tests compare the expanded columns and values.
2. **Sufficiency is the format's job, and needs a package.** Whether the files
   hold everything an analysis needs can only be tested by rebuilding a
   package's object from them.
3. **What a standard reader returns still has to be interpreted.** The link
   between an analysis and its data and the covariate table with modality
   prefixes are each package's own code, as the data file format's rationale
   says of the data file's interpretation.

### What is checked

**The verification suite** (`verify/run.sh`) loads neither sceptre nor
pysceptre and runs on the committed files with standard libraries only.
The GitHub workflow runs the suite on macOS, Linux and Windows. Each group runs in R and Python. The checks that need sceptre are a separate suite,
`sceptre-suite/run.sh` (Appendix B):

- the validators on the conformance set. Both validators accept the conforming analyses and report the rules listed in `conformance/cases.json` for the invalid ones. Reordering the cell axis breaks A8.1. A missing per-cell assignment flag breaks A8.2. The validators also check row group limits without dedicated invalid fixtures (A7.3 and A12.7). The writer tests check the tighter limit for resamples on generated tables.
- two writers on seeded random content, a data file and an analysis of it,
  compared array by array and with the source;
- readers written elsewhere, on the tables: pandas, polars, duckdb, arrow;
- an encoding matrix for the tables: each kind of column written by each
  language's standard Parquet library and read by the other's. The Validation page counts supported round trips. The suite also records how readers handle excluded encodings for maintainers reviewing a restriction;
- how writers preserve `analysis.json` across stage writes and reruns, reject incompatible settings and missing QC counts, read power results in parts and invalidate the cache on upstream changes.
- what a reader derives from the files, against values sceptre computed,
  stored beside the examples.

**The [Overview](https://katsevich-lab.github.io/sceptre-hub/file-formats/index.html#analysis)** shows the example as an interactive tree.
The same source (`overview.qmd`) supplies the code on [Reading and writing](https://katsevich-lab.github.io/sceptre-hub/file-formats/reading-and-writing.html#analysis)
and the verification results on [Validation](https://katsevich-lab.github.io/sceptre-hub/file-formats/validation.html#analysis). It renders R and Python in one process *(measured,
macOS only)*. R's arrow and Python's pyarrow cannot both be loaded in that
process, so its R side reads Parquet with nanoparquet.

**Scope of the checks.** The separate sceptre suite repeats the object reconstruction and rerun checks with sceptre 0.99.1 (Appendix B). Neither suite establishes statistical validity or agreement between analysis packages.

**The example files are fixed.** Both suites check committed examples. The sceptre suite also writes fresh analyses for comparison in a separate location (Appendix C).

### How adoption would go

None of this has started, and it is not a format question.

1. **Finish the format side first**: the verification suite, the harness, and
   a review of structure and names. Package code written before that review
   risks being rewritten.
2. **Settle what the package branches start from.** This is the real blocker.
3. **In each package, two layers**: the plain layer, lifted from the prototype,
   and a small new adapter to the package's own object.
4. **Small changes in this order**: R writer, R reader, Python reader, Python
   writer. The writer comes first in R because R is the reference
   implementation and a writer has independent evidence at once (the validators
   and the standard Python libraries), while a reader has nothing real to read
   until a writer exists.

---

## Appendix A. Measurements

One run each, on one Mac, with warm file caches. Synthetic data unless noted.
The library versions are those of [the data file format's
measurements](../perturb-seq-data-format/RATIONALE.md#appendix-a-measurements).

**Tables:**

| Test | Result |
|---|---|
| Results table, 20 million rows, 8 columns | 33 bytes per row with zstd, 35 with snappy |
| Read 2 columns of it | 0.05 s Python; 0.8 s R; 1.7 s R from 20 part files; identical to the single file |
| Read all 8 columns in R | 1.9 s, 917 MB in memory |
| Sorted key-only pairs table, 20 million rows | 2.0 bytes per row |
| List-of-doubles column | Python → R and R → Python both correct |
| 64-bit integer column read in R | arrives as a double (exact up to 2⁵³) |
| R writer's default row group | 122,880 rows; 1 million when set |
| SHA-256 of 10 million cell identifiers | 0.3 s Python; 2.4 s R |
| Sort order | R radix sort = Python byte sort; R default sort differs |

**Records, formulas and results:**

| Test | Result |
|---|---|
| Design matrix, R against pysceptre, on the example | bitwise equal |
| A double written to JSON with 15 significant digits | the significance threshold came back smaller; 1 pair misclassified. With 17 digits: exact |
| R sceptre keeping resampled statistics as columns | fails for 1,406 pairs; works for 40 (4,999 columns) |
| `log_2_fold_change` recomputed as `log(x) / log(2)`, the 16,347 result rows of the examples that have both values | identical to the stored value on every row, in R and in Python |
| The same recomputed with `log2(x)` | a different last bit on about 30% of rows |
| `fold_change` recomputed from the log2 value | a different last bit on a few rows per table |

**At real size.** In the scale run on a real screen of 207,324 cells, which
[the data file format's rationale](../perturb-seq-data-format/RATIONALE.md#scale-test-on-real-data) reports:

| Check | Result |
|---|---|
| Historical Parquet trial before the H5AD revision: an assignment table of 6.6 million rows, written by Python and rewritten by R | Equal |
| Read the assignment table | 5 s in Python; 1 s in R |
| Write the assignment table | Python: 111 s, measured with a writer that sorted rows one at a time; the writer in `format/` sorts with numpy and was not timed. R: 1 s |

The tables of an analysis were also measured at real size with made-up
content; `scale-test/README.md` has those numbers. No real analysis at that
size has been written or read.

## Appendix B. What the prototype implements

Everything from [Types in tables and records](#types-in-tables-and-records) to [The tables](#the-tables), and the validator of [How the format is defined and checked](#how-the-format-is-defined-and-checked). The code is
`format/sceptre_analysis.R` and `format/sceptre_analysis.py`, which load the
data file format's code; `example/` holds analyses in the format.

**Sufficiency, checked with sceptre 0.99.1.** For each of the eight example
analyses, a `sceptre_object` produced by sceptre 0.99.1 was written to files
and rebuilt from them. The code that does so is in `sceptre-suite/`: it reads
the object's internal slots, so it works with that version of sceptre only.
`sceptre-suite/run.sh` runs these checks locally and in a separate Linux job in the analysis workflow.

| What | Result |
|---|---|
| sceptre object written to files, then validated | Conforms, for all eight |
| sceptre object rebuilt from the data file and the analysis folder: the data through `import_data()`, the parameters through `set_analysis_parameters()` from the recorded settings, the rest from the tables | Every slot the format stores comes back identical, or identical up to row order or integer-versus-double storage of a whole number. `cells_w_zero_or_twoplus_grnas` comes back as the same set of cells in a different order |
| Derived QC arrays | The adapter recomputes `M_matrix` and `n_nonzero_tot_vector` from the data, retained cells and guide assignments for calibration reruns. |
| sceptre run again and its objects written to files | Equal to the committed examples, with numbers compared to a relative tolerance of 10^-8 |
| The whole pipeline rerun from only the data file and the settings recorded in the files | Calibration, power and discovery results equal the original's (every p-value identical for the 1,406 discovery pairs of `left_sided`), apart from the order of tied rows, which follows the order the pairs were given in and which the format does not keep (A10.1) |

No round trip through pysceptre, in either direction, has been done for this
version of the format.

**Limits that remain.** These are limits of the prototype or of what was
tested, not open choices:

- Nothing here writes a stage while an analysis runs: the writers are given
  finished tables. Writing stage by stage belongs in the packages.
- A value may come back equal but not identical: a whole-number setting such
  as a threshold of `5` is an integer in JSON.
- Refused with a message: a formula outside the additive subset.
- The packages call the response modality `response`; a package's reader and
  writer translate.
- Scale measurements use synthetic tables. They do not cover a full analysis at scale or methods outside the examples.

## Appendix C. The examples

| Dataset | Analyses |
|---|---|
| `example/highmoi` | Of sceptre's built-in high-MOI data (500 cells, 100 responses, 60 gRNAs): `left_sided`, `two_sided`, `singleton`, `bonferroni`, `stopped_after_qc` (through QC only), `with_resamples` (40 discovery pairs, every resampled statistic of each testing stage), and `mixture_assignment` (the "mixture" assignment method) |
| `example/lowmoi` | Of sceptre's built-in low-MOI data (1,000 cells, 100 responses, 50 gRNAs): `default`: the "maximum" assignment method and the NT cells as controls |

The data files are the examples of the data file format, under
`../perturb-seq-data-format/example/`. Each analysis was written from a
`sceptre_object` produced by sceptre 0.99.1, by the code in `sceptre-suite/`
(`sceptre-suite/make_example.R` writes them again). `example/*/expected/`
holds what sceptre itself held for each analysis, for the checks that load no
package.
