# SCEPTRE roadmap

This roadmap covers the R package (sceptre), the Python package (pysceptre)
and the Nextflow pipeline. The goals say what is to be delivered. The work plan
says in what order.

## Goals

| Goal | What it delivers | Priority | Target |
| ------------------------ | ------------------------------------------------------------ | ------------ | ------------ |
| [**One analysis in R, Python and Nextflow**](https://github.com/Katsevich-Lab/sceptre-hub/issues/9) | The same [core analysis](CORE.md), started from the same data file and settings, runs in the R package, the Python package and the pipeline, and writes the same result tables. | Must | February 26, 2027 |
| [**One file format**](https://github.com/Katsevich-Lab/sceptre-hub/issues/10) | One data file (h5mu) and one set of result tables (Parquet), read and written by the R package, the Python package and the pipeline. Data already imported with today's R package or pipeline (an `.odm` pair or a saved `sceptre_object`) converts to the new data file in one step, without going back to the raw output. The ondisc package will be deprecated. The drafts are in [`perturb-seq-data-format/`](perturb-seq-data-format/) and [`sceptre-analysis-format/`](sceptre-analysis-format/). | Must | February 26, 2027 |
| [**One manual**](https://github.com/Katsevich-Lab/sceptre-hub/issues/12) | One manual that shows every step of the [core analysis](CORE.md) in R, Python and the pipeline. | Must | March 10, 2027 |
| [**Improved scalability**](https://github.com/Katsevich-Lab/sceptre-hub/issues/13) | The R package gets faster model fitting and resampling code, with unchanged results. pysceptre supports NVIDIA GPUs: the association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install. | If capacity allows | February 12, 2027 |
| [**MIT-licensed release**](https://github.com/Katsevich-Lab/sceptre-hub/issues/15) | sceptre, pysceptre and the pipeline released under the MIT license. | If capacity allows | March 10, 2027 |
| **New methods** | New statistical methods, for example the saddlepoint approximation and pairwise QC. | Later | Not yet scheduled |

## Work plan

The goals are reached through five blocks of work. A goal's target is the date
of the last block that serves it.

| Block | What it covers | Goals it serves | Complete by |
| ------------------------ | ---------------------------------------- | ------------------------------ | -------------- |
| **1. Format and reference results** | The data file format agreed, and a starting version of the analysis format, which holds the result tables. Results from sceptre 0.99.1 recorded on reference datasets. | One analysis in R, Python and Nextflow; One file format | December 18, 2026 |
| **2. R package on the new files** | The R package reads and writes the new files, with unchanged results. The converter for existing data. Faster model fitting and resampling. | One analysis in R, Python and Nextflow; One file format; Improved scalability | January 29, 2027 |
| **3. Python workflow** | Import, the covariate formula, quality control, and file reading and writing in pysceptre, with results matching R. GPU support. | One analysis in R, Python and Nextflow; One file format; Improved scalability | February 12, 2027 |
| **4. Pipeline on the new files** | The pipeline runs on the new data file and writes the result tables, with both tests. The analysis format frozen. | One analysis in R, Python and Nextflow; One file format | February 26, 2027 |
| **5. Manual and release** | The manual. The Bioconductor submission. The MIT license. | One manual; MIT-licensed release | March 10, 2027 |
