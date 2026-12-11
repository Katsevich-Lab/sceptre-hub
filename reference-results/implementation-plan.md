# SCEPTRE reference infrastructure plan

Draft for the SCEPTRE development team · December 11, 2026

Keep one reference program in `sceptre-hub` with a fast correctness suite and an on-demand performance suite. Both suites use named cases, fixed inputs, and explicit checkpoints. A version of sceptre or pysceptre plugs in through a package-specific adapter. The shared runner launches the selected installation, executes the case, compares its outputs, and records the result. Most package revisions should require only a different installed version. An API change should require an edit to the affected adapter, with the case and comparison rules preserved.

## Starting point and scope

The Hub already holds 35 cases recorded from sceptre 0.99.1 at `20c33349c`, including demo and synthetic inputs, an API snapshot, call traces, and intermediate state. The R integration on `test/reference-export` still pins the earlier Hub revision `f1b79870`, which has 32 cases. R PR #246 is open. Bring the integration forward to the 35-case manifest and wire it into routine PR CI through the frozen-behavior work. Preserve the existing suite while introducing a shared way to run selected cases. Older output files retain their provenance and remain available for investigating discrepancies. [Hub manifest](https://github.com/Katsevich-Lab/sceptre-hub/blob/main/reference-results/manifest.json) · [R integration branch](https://github.com/Katsevich-Lab/sceptre/tree/test/reference-export/tools/consistency) · [R PR #246](https://github.com/Katsevich-Lab/sceptre/pull/246)

The October `tools/maturity/run-public.R` already separates setup, the measured public operation, and verification. Reuse that design and the saved Gasperini and Replogle workload definitions. The October comparator `21f9ea09` and maintained R snapshot `862572f7` both identify as 0.99.0. Their timings belong to those source revisions. Record a performance baseline by running pinned 0.99.1 on Betty. [December RD7 import benchmark](https://github.com/Katsevich-Lab/sceptre3-project-v2/tree/main/benchmarking/import-benchmark)

The first implementation targets the R package. Python joins when a representative workflow is ready, using its native API and any documented Scanpy recipe involved. Nextflow can later execute the same logical cases through its workflow entry point. Its pipeline smoke test belongs with the pipeline. R-only checks of exports, defaults, caches, and legacy archives remain meaningful within R.

## Repository responsibilities

| Location | Responsibility |
| --- | --- |
| Hub `reference-results/` | Preserve the 0.99.1 files. Add a small catalog of portable cases and checkpoint definitions, a shared runner and comparator, the pinned legacy adapter, and a directory for performance case manifests and run summaries. |
| `sceptre/tools/consistency/` | Keep the development CI entry point and the adapter for the current R API. Pin the Hub revision used by CI. |
| PySCEPTRE development tooling | Add its adapter beside the tested package or versioned executable recipe. Pin the recipe revision and any Scanpy dependencies used by the case. |
| Betty project storage | Keep staged real-screen inputs, full outputs, timing and resource logs, and validation evidence. Hub records carry checksums and artifact references. |

The Hub maintainers own the case catalog and agreed expectations. Each package's maintainers own its adapter. The person who runs a Betty benchmark verifies the recorded inputs, measurement boundaries, and access to archived evidence before adding the summary to the Hub.

## How versions plug in

A **case** specifies the input manifest and checksums, dataset and parameters, requested operations and checkpoints, and comparison rules. A performance case also specifies storage mode, timed boundary, resources, and repeat policy. Each case has a stable ID and revision. Revising a workload creates a distinguishable revision, so reports can tell which historical runs remain comparable.

A **target** names the exact package commit or release artifact, a pinned environment, and a compatible adapter. Each target runs in a fresh subprocess with its own R library or Python environment. Verify the loaded installation path and source or artifact identity against the target declaration, since multiple development builds can share a version number. Record both package and adapter revisions. Development commits using the same API reuse the same adapter. A genuine API transition gets a new adapter only where the old one cannot cover the new call path. The legacy 0.99.1 adapter stays usable with its pinned environment.

An **adapter** receives a case specification and output directory. It prepares the target's native input, invokes ordinary public calls or a documented recipe, and emits the declared checkpoints in a shared shape. For performance, the case declares where the operation starts and ends. The adapter places those markers on the implementation's public workflow. The shared runner handles selection, subprocess lifecycle, timeout, output validation, comparison, and reporting. Implement this with ordinary subprocess commands and versioned JSON files. A target declares its launch command and the cases it supports. Each attempt receives the case manifest and a fresh output directory, and writes versioned metadata pointing to its observed checkpoint artifacts. Keep paths, serialization, and timers in shared helpers. Reuse the existing Hub reader for the legacy recordings and use the smallest set of portable checkpoint formats needed by the pilot.

For the first example, reuse `import_cellranger_two_directories`. The legacy R adapter invokes the 0.99.1 importer. Current R uses the supported import route for that revision. Python can eventually use a Scanpy recipe followed by native screen construction. The shared checkpoint contains RNA and guide counts, cell and feature IDs, and covariates. The case specifies whether axis order matters. Reports identify which checkpoint failed and show a few concrete IDs or values.

## Correctness and performance suites

### Where checks run

- **Local development.** Run the fast correctness suite, or select one case while debugging, against the package installed in a local environment. Use the small Hub fixtures to smoke-test timing and report generation too.

- **Pull request CI.** Run the same fast command against the proposed R build and the pinned Hub reference revision. Add Python CI through the same interface as its adapters become ready.

- **Betty on demand.** Run the real-screen Gasperini and Replogle cases on Betty for wall-time and memory measurements. Compare the scientific outputs there as well. Keep the bulk artifacts on Betty and save the compact run summary in the Hub.

Use one runner, case catalog, comparator, and report format. Locally and in CI, invoke the runner directly. On Betty, a thin Slurm job script resolves the staged data, sets the CPU, memory, and scratch allocation, and invokes the same runner inside the job. Resolve dataset IDs through the configured data root for each environment so the shared case files travel with the runner.

### Fast correctness cases

Run the existing small checks on R PRs through the current developer lane. Introduce portable cases in parallel, starting with an import and a small end-to-end analysis already represented in the 0.99.1 files. For each one, verify that the new comparator extracts the intended observations from the legacy recording and reproduces them when running 0.99.1. Expand coverage by distinct paths that would catch a different regression, such as storage-backed access and QC edge cases. The legacy migration case is R-specific and takes the saved object plus both matching ODM files. Keep the complete R compatibility check active during the transition. The runner lists supported and outstanding portable cases per target so a missing adapter cannot look like a pass. Mark any expected platform exception at the affected checkpoint.

### On-demand real-screen cases

Use the October Gasperini and Replogle RD7 definitions with fixed source data and the small association panels. Run on one Betty CPU worker initially. Use one stable input manifest per workload and freeze data preparation, placement of response and guide counts, assignments or control choices where supplied, and actual requested pair IDs.

| Workload | Gasperini | Replogle RD7 |
| --- | --- | --- |
| Raw Matrix Market import | Full input to RAM and disk-backed storage | Full input to disk-backed storage at release and storage checkpoints |
| Maximum and threshold assignment | Full guide input, measured separately | Full guide input, measured separately |
| Mixture assignment | Fixed 10-guide RAM panel using all input cells and full-screen covariates | Same design with 10 frozen Replogle guides |
| QC and preparation | October selected pair family, RAM and disk-backed | October selected pair family, with matched response selection and pre-QC metadata for RAM and disk-backed runs |
| Permutation | October 1,024 discovery pairs, in RAM and disk-backed. Time calibration, power, and discovery separately. | October 64 genes × 32 targets, in RAM and disk-backed. Time calibration, power, and discovery separately. |
| CRT | Same small panel in RAM. Add a new-R disk-backed measurement where supported. | Same small panel in RAM. Add a new-R disk-backed measurement where supported. |

For Gasperini, recover the configuration that requested 1,024 calibration pairs and the original eight positive-control pairs. The October measurement starts with an empty fit cache, then runs calibration → power → discovery once, carrying fitted caches forward. Preserve that sequence for historical workload reproduction and report the individual stage clocks. Give discovery from a fresh prepared object its own case when that is the intended operation. Replogle's October small panel specifies discovery. Freeze its calibration settings and a validated positive-control list before adding calibration and power. The legacy public calibration call samples its own pairs. Pin its count, group-size, and control settings, capture the realized pair IDs, and compare per-pair results only for matched pairs. When pair generation differs, report that explicitly and retain the calibration timing at its actual workload.

The legacy in-memory import computes built-in covariates from the supplied counts. For Replogle RAM analysis and the 10-guide mixture panels, establish an untimed preparation route that preserves full-screen covariates and the intended design after selecting rows. Use a supported input route if available. A version-specific prepared-object fixture is acceptable if its pre-QC IDs, counts, full-screen covariates, design matrix and factor levels are verified against the intended inputs. Check resulting assignments and treatment/control nonzero counts as well. The October Replogle discovery workload started from 480,618 retained cells and 21,684 ordered non-targeting cells. Full RD7 raw import has 616,184 source cells. Keep all input cells and all response features required by the selected cases. If input equivalence cannot be demonstrated, leave that benchmark pending. The 0.99.1 full RD7 RNA matrix exceeds the legacy in-memory sparse matrix's entry limit. Treat selected-response RAM analysis and full raw disk-backed import as separate workloads.

For mixture, freeze 10 guide IDs per dataset spanning count support. On an untimed diagnostic run, record which guides reach the EM fit, which converge, and which use threshold fallback. Freeze the resolved formula and design, five default restarts, and RNG settings. Require most guides to exercise the EM fit before accepting the panel. Compare per-guide membership by cell ID, including guides with empty assignments. The Gasperini maximum case is a standalone assignment diagnostic. Use the original high-MOI assignment method for its biological analysis.

Sceptre 0.99.1 restricts ondisc-backed resampling to permutations. Record disk-backed CRT as unsupported for the 0.99.1 target. A paired comparison of the candidate's disk-backed and RAM CRT on the same input is useful as its own comparison. Association timing for this program uses permutation and CRT on the bounded panels. [0.99.1 resampling check](https://github.com/Katsevich-Lab/sceptre/blob/20c33349c2c5a0df66589e37f67238e67c53bcb0/R/check_functions.R#L388-L396)

## What counts as agreement

- **Check identities before numbers.** Compare count values and their axes, guide-to-cell memberships, retained cells, requested and eligible pair keys, and QC decisions. Join result tables by stable scientific IDs, checking duplicates and missing or extra rows before applying numeric tolerances. Preserve order where it is part of the case contract. For large matrices, compute an off-clock logical digest of sorted, typed sparse entries and the ID axes when a full comparison is needed. Label sampled validation by its actual coverage. Missing entries, unexpected IDs, or mismatched totals must remain visible.

- **Declare comparison rules per checkpoint.** Use exact checks for discrete facts and explicit field-specific tolerances and missing-value rules for numeric outputs. Report changes in test statistics, effect sizes, raw and adjusted p-values where applicable, and rejection decisions on the full eligible panel. For a case that specifies Benjamini–Hochberg adjustment, independently calculate it on the declared eligible family when an API omits adjusted p-values, and compare the native decisions as well. Preserve the narrow R-specific checks for defaults, call behavior, and expected errors.

- **Handle randomized outputs explicitly.** Record the seed, RNG configuration, resampling budget and calibration pair identities as applicable. Use pointwise checks where the procedure and random inputs support them. Otherwise compare the meaningful upstream checkpoints and flag the stochastic outputs as requiring a separate comparison criterion. Establish such a criterion with the team before declaring stochastic agreement across implementations.

- **Keep the old reference intact.** An accepted correction to package behavior gets a scoped expectation keyed to the case, field, and applicable target, with the allowed difference, a reason, and a linked decision. A later difference outside that expectation remains a failure. Only replace the baseline as a deliberate reference revision. Results distinguish pass, discrepancy, expected change, unsupported, and execution failure at the relevant checkpoint.

## Measurements and saved run records

Record 0.99.1 once per benchmark setup, with enough repeats to characterize variation where practical. Use the saved baseline for routine comparisons when the workload, Betty hardware, resource settings, and measurement boundaries match. Refresh the baseline when the benchmark setup changes. If ordinary variation could change a release or optimization decision, run the two versions back-to-back in the same Betty allocation. Identify which baseline record the comparison uses and whether it was saved or freshly paired. Use fresh working directories and processes, pin worker and BLAS settings, and record cache condition, run order, and actual fit or draw counts where available.

Time the declared public operation with a monotonic clock. For raw import, include opening the staged files and writing a usable native backing. Verify reopening and agreement afterward. For QC and inference, start from the declared equivalent prepared inputs. Specify whether each call starts fresh or inherits fits and state from earlier calls in a workflow. Match that starting condition across versions. Clock the normal call without a profiler, asynchronous memory observer, or independent verification in the measured process. Keep acquisition, installation, and independent checks outside the clock.

Use the October separation of correctness, timing, and memory for matched observations when collection would disturb timing. Run equivalent fresh processes and record the exact scope, collector, and units. Publish a sampled process-tree high-water mark or a whole-process peak under its own name. Match counters and boundaries before computing ratios. Admission of a performance comparison requires usable output and the declared agreement check from the timed attempt or a traceable verification attempt on equivalent prepared input. Keep timeouts, missing measurements, and correctness failures visible.

Save one append-only record per official run. Record **what ran** (case and input revision, package and adapter versions, settings, and environment), **what it produced** (scientific checkpoints and artifact references), and **what it cost** (wall time and peak memory, with units and measurement scope). Keep compact records in the Hub and large outputs and logs on Betty, referenced by artifact ID and checksum. Record failures and missing measurements as such. Generate comparison reports from the saved run records, so the same 0.99.1 result can be compared with multiple candidates.

## Implementation sequence and acceptance

| Step | Deliverable and evidence |
| --- | --- |
| 1. Land and pin the existing R lane | Keep the 35 frozen records intact. Advance the R integration's 32-case Hub pin and its test-group lists together. Verify deterministic regeneration on the recording setup and all 35 cases through the PR job. Keep the existing Linux informational lane and documented tie exception visible until there is evidence to revise them. |
| 2. Prove the adapter boundary in R | Run `import_cellranger_two_directories` and `workflow_low_nt_perm` from identical fixture bytes with both the pinned 0.99.1 library and a current R checkout through one command. Verify that both emit the same declared checkpoints and that swapping compatible package builds changes only the target declaration. When the import API changes, demonstrate that only the relevant adapter changes. |
| 3. Prove that failures are visible | Exercise a missing or extra pair, reordered IDs, an out-of-tolerance result, unsupported backed CRT, an unexpected loaded package version, and a failed or interrupted run. Each produces a distinct outcome and useful diagnostics. A fresh rerun creates a valid record without replacing earlier evidence. |
| 4. Add the performance matrix | Lock the October inputs and analysis settings, including the selected-gene RAM route and bounded mixture. Pilot Gasperini RAM permutation using the October sequence and Replogle discovery on prepared counts. Use the documented single-batch RD7 pilot to validate the import runner before using full RD7. Set per-case time, memory, and scratch limits from the existing observations and revise them from the pilots. Verify output agreement, the timing and memory boundaries, and reproducible report generation from saved summaries. Use these runs for the format work and later fitting/resampling comparisons. |
| 5. Add Python as workflows become executable | Start with the import recipe and a small complete analysis. Keep recipe and environment versions in the target record. Review intermediate and stochastic output rules before promoting those cases to Python CI. Reuse the same case catalog for subsequent pipeline coverage. |

The first deliverable is one comparison spanning two installed R versions and two portable cases. Its report gives execution status and scientific agreement for each checkpoint. The first Betty pilots add resource observations through the same report format.

## Roadmap and decisions before expansion

Issue #17 covers finishing the small reference and establishing the common runner. Issue #19 uses the on-demand comparisons to check the format migration and Bioconductor changes. Issue #25 uses the same measurements to quantify fitting and resampling gains on equivalent work. Issue #20 starts Python adoption when its representative workflow is executable. [Reference results #17](https://github.com/Katsevich-Lab/sceptre-hub/issues/17) · [Formats and Bioconductor #19](https://github.com/Katsevich-Lab/sceptre-hub/issues/19) · [Python port #20](https://github.com/Katsevich-Lab/sceptre-hub/issues/20) · [R speed #25](https://github.com/Katsevich-Lab/sceptre-hub/issues/25)

Before expanding the Betty pilots, confirm the exact October inputs, requested pair lists, and prepared-object routes available on Betty. Confirm the Replogle controls and the clock and memory definitions shared by the two installations. Set performance budgets from the paired evidence. Decide cross-language stochastic criteria after the first executable Python workflow produces comparable intermediate outputs.
