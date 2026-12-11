# Betty performance pilots

The first two workloads reuse the October Gasperini and Replogle definitions.

- **Gasperini** runs calibration, power, and discovery in that order, with an empty fit cache at the start and 1,024 requested discovery pairs. Model fits carry forward between stages.
- **Replogle RD7** runs discovery for the original 64-response by 32-target panel. The selected RNA counts are in RAM and the original guide counts stay disk-backed. Setup retains the original full-screen RNA covariates and checks the retained cells, control cells, and treatment groups before timing.

These workloads are the first association cases in the [reference plan](../implementation-plan.md). Raw import, assignment, and the other storage and resampling cases also need performance records.

## Run a pilot

Use a clean checkout of `sceptre` at `20c33349c2c5a0df66589e37f67238e67c53bcb0` and a dedicated R library installed from that checkout. For the Replogle ODM input, use the pinned [`ondisc` QC fix](https://github.com/timothy-barry/ondisc/commit/589803edea2a66ad15e7f07186bee16c7739ab8c). Use the same R runtime and dependency paths for installation and execution. Record the SHA-256 of `sceptre/libs/sceptre.so` immediately after that installation.

On Betty, point `SCEPTRE_BENCH_DATA_ROOT` to the project root containing the staged October inputs and `SCEPTRE_BENCH_RUNNER` to the absolute path of `run.py`. Create a target JSON with the following command and any dependency-library environment settings needed for that installation.

```json
{
  "command": ["Rscript", "--vanilla", "/hub/reference-results/performance/r-adapter.R", "/source/sceptre-0.99.1", "/lib/sceptre-0.99.1", "0.99.1", "20c33349c2c5a0df66589e37f67238e67c53bcb0", "NATIVE_LIBRARY_SHA256"],
  "env": {"R_LIBS": "/path/to/dependency-library"}
}
```

Submit `betty.sbatch` with the workload JSON, target JSON, and a new output directory as its three arguments. Set the Betty account, partition, QoS, wall limit, and memory reservation when submitting. The script binds the benchmark to one logical CPU within that allocation.

`run.json` records the case and target digests, public-call wall time by stage, the whole R process's peak RSS including setup and checks, and the location and checksum of each result CSV. Preparation, result extraction, and validation sit outside the stage clocks. Save the result tables, case and target JSON, adapter log, and Slurm accounting together on Betty. Copy the verified `run.json` and its Betty artifact location to the Hub when the run passes.
