# Betty performance reference

The first two workloads reuse the October Gasperini and Replogle definitions.

- **Gasperini** runs calibration, power, and discovery in that order, with an empty fit cache at the start and 1,024 requested discovery pairs. Model fits carry forward between stages.
- **Replogle RD7** runs discovery for the original 64-response by 32-target panel. The selected RNA counts are in RAM and the original guide counts stay disk-backed. Setup retains the original full-screen RNA covariates and checks the retained cells, control cells, and treatment groups before timing.

These workloads use the association panels in the [reference plan](../implementation-plan.md). The Gasperini raw-import cases use the October Matrix Market files arranged as Cell Ranger inputs. The bounded Replogle raw-import case uses RD7 batch 1 and checks its per-cell covariates against the saved December import. Assignment and QC have their own measured calls. Each mixture case retains all cells and the full-screen covariates for ten selected guides, whose IDs and EM outcomes are saved in its run record. The complete matrix is tracked in [Hub issue #17](https://github.com/Katsevich-Lab/sceptre-hub/issues/17).

In 0.99.1, backed response counts support permutations. The CRT cases hold response counts in RAM. Full RD7 import is reserved for release-scale checks.

## Saved 0.99.1 runs

| Case | Timed public calls | Whole-process peak RSS |
| --- | --- | ---: |
| [Gasperini backed permutation](records/0.99.1-betty/gasperini-backed-permutation.json) | calibration 880.4 s, power 7.0 s, discovery 74.6 s | 2.22 GiB |
| [Gasperini backed QC](records/0.99.1-betty/gasperini-backed-qc.json) | qc 202.7 s | 0.48 GiB |
| [Gasperini Matrix Market import to ODM](records/0.99.1-betty/gasperini-cellranger-backed.json) | import 233.8 s | 17.27 GiB |
| [Gasperini Matrix Market import to RAM](records/0.99.1-betty/gasperini-cellranger-ram.json) | import 301.1 s | 30.05 GiB |
| [Gasperini maximum assignment](records/0.99.1-betty/gasperini-maximum-assignment.json) | assignment 12.6 s | 11.51 GiB |
| [Gasperini mixture assignment](records/0.99.1-betty/gasperini-mixture-assignment.json) | assignment 7.0 s | 11.52 GiB |
| [Gasperini QC](records/0.99.1-betty/gasperini-qc.json) | qc 21.1 s | 14.39 GiB |
| [Gasperini RAM CRT](records/0.99.1-betty/gasperini-ram-crt.json) | calibration 571.3 s, power 7.5 s, discovery 93.9 s | 14.71 GiB |
| [Gasperini RAM permutation](records/0.99.1-betty/gasperini-ram-permutation.json) | calibration 531.5 s, power 6.2 s, discovery 70.2 s | 15.25 GiB |
| [Gasperini thresholding assignment](records/0.99.1-betty/gasperini-thresholding-assignment.json) | assignment 5.6 s | 9.23 GiB |
| [Replogle RD7 backed QC](records/0.99.1-betty/replogle-backed-qc.json) | qc 4.2 s | 1.81 GiB |
| [Replogle RD7 backed permutation](records/0.99.1-betty/replogle-backed-selected-rna-permutation.json) | discovery 597.3 s | 2.48 GiB |
| [Replogle RD7 Cell Ranger batch 1](records/0.99.1-betty/replogle-cellranger-one-batch.json) | import 16.8 s | 1.27 GiB |
| [Replogle RD7 maximum assignment](records/0.99.1-betty/replogle-maximum-assignment.json) | assignment 5.0 s | 1.93 GiB |
| [Replogle RD7 mixture assignment](records/0.99.1-betty/replogle-mixture-assignment.json) | assignment 190.5 s | 3.67 GiB |
| [Replogle RD7 QC](records/0.99.1-betty/replogle-qc.json) | qc 3.4 s | 2.11 GiB |
| [Replogle RD7 selected-RNA CRT](records/0.99.1-betty/replogle-selected-rna-crt.json) | discovery 542.7 s | 2.38 GiB |
| [Replogle RD7 selected-RNA permutation](records/0.99.1-betty/replogle-selected-rna-permutation.json) | discovery 558.8 s | 2.86 GiB |
| [Replogle RD7 thresholding assignment](records/0.99.1-betty/replogle-thresholding-assignment.json) | assignment 76.0 s | 1.93 GiB |

Each record gives the package and runner revisions, input and output digests, Slurm job ID, and Betty artifact directory. The RSS column is the high-water mark for the whole R process, including preparation and verification.

The Gasperini RAM and backed permutation runs produced byte-identical calibration, power, and discovery tables. The Replogle RAM and backed discovery tables were also byte-identical. The Gasperini import covariates matched across all 207,324 cells for defined values. Four zero-guide cells retained their storage-specific representation of the undefined top-guide fraction.

## Run a pilot

Use a clean checkout of `sceptre` at `20c33349c2c5a0df66589e37f67238e67c53bcb0` and a dedicated R library installed from that checkout. For the Replogle ODM input, use the pinned [`ondisc` QC fix](https://github.com/timothy-barry/ondisc/commit/589803edea2a66ad15e7f07186bee16c7739ab8c). Use the same R runtime and dependency paths for installation and execution. Record the SHA-256 of `sceptre/libs/sceptre.so` immediately after that installation.

On Betty, point `SCEPTRE_BENCH_DATA_ROOT` to the project root containing the staged October inputs and `SCEPTRE_BENCH_RUNNER` to the absolute path of `run.py`. Create a target JSON with the following command and any dependency-library environment settings needed for that installation.

```json
{
  "command": ["Rscript", "--vanilla", "/hub/reference-results/performance/r-adapter.R", "/source/sceptre-0.99.1", "/lib/sceptre-0.99.1", "0.99.1", "20c33349c2c5a0df66589e37f67238e67c53bcb0", "NATIVE_LIBRARY_SHA256"],
  "env": {"R_LIBS": "/path/to/dependency-library"}
}
```

Select `r-adapter.R` for association, `r-import-adapter.R` for Cell Ranger import, or `r-prep-adapter.R` for assignment and QC. Submit `betty.sbatch` with the workload JSON, target JSON, and a new output directory as its three arguments. Set the Betty account, partition, QoS, wall limit, and memory reservation when submitting. The script binds the benchmark to one logical CPU within that allocation.

`prepare-replogle-odm.py` stages the small native response ODM for backed Replogle runs. It compares the count values and column indices for each selected row against both the raw ODM and the archived HDF5 view. Keep the staged backing and its identity receipt together. The `replogle-backed-*.json` cases reference the receipt generated for these runs.

`run.json` records the case and target digests, public-call wall time by stage, the whole R process's peak RSS including setup and checks, and the location and checksum of each result CSV. Preparation, result extraction, and validation sit outside the stage clocks. Save the result tables, case and target JSON, adapter log, and Slurm accounting together on Betty. Copy the verified `run.json` and its Betty artifact location to the Hub when the run passes.
