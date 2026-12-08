# SCEPTRE roadmap

This roadmap covers the R package (sceptre), the Python package (pysceptre)
and the Nextflow pipeline. The goals say what is to be delivered. The work plan
says in what order and by when.

## Goals

Every goal is to be delivered. A hard deadline is one we must meet; a soft
deadline is one we aim for but can miss.

| Goal | What it delivers | Deadline | Type |
| ------------------------ | ------------------------------------------------------------ | ------------ | ------------ |
| **One analysis in R, Python and Nextflow** | The same analysis, started from the same data file and settings, runs in the R package, the Python package and the pipeline, and writes the same result tables. Between R and Python, the analysis is every function listed on the [pysceptre port status](pysceptre-mirror/) page; what the pipeline provides is still to be defined. | End of January 2027 | Hard |
| **One file format** | One data file (h5mu) and one set of result tables (Parquet), read and written by the R package, the Python package and the pipeline. Data already imported with today's R package or pipeline (an `.odm` pair or a saved `sceptre_object`) converts to the new data file in one step, without going back to the raw output. The ondisc package will be deprecated. The drafts are in [`perturb-seq-data-format/`](perturb-seq-data-format/) and [`sceptre-analysis-format/`](sceptre-analysis-format/). | End of January 2027 | Hard |
| **One manual** | One manual that shows every step of the analysis in R, Python and the pipeline. | End of February 2027 | Hard |
| **Improved scalability** | The R package gets faster model fitting and resampling code, with unchanged results. pysceptre supports NVIDIA GPUs: the association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install. | End of February 2027 | Soft |
| **MIT-licensed release** | sceptre, pysceptre and the pipeline released under the MIT license. | End of February 2027 | Soft |
| **Submitted to Bioconductor and scverse** | sceptre submitted to Bioconductor, and pysceptre submitted to the scverse ecosystem, set up the scverse way (the cookiecutter-scverse layout, tests in CI, API documentation with Sphinx). The deadline is for the submissions, which are in our hands; acceptance, the end goal, follows the reviews. | End of February 2027 | Soft |

## Work plan

Each box is a step of work, coloured by where it lands, with its status in
its top right corner. An arrow runs from a
step to one that cannot start without it: left to right, or straight up or down
between two steps in the same month. Where no arrow forces it, left to right is
still the intended order. The band at the bottom is a rough timeline, and a
goal's deadline is the end of the month of its last step. Each step has an issue
that says what it covers, when it is done and which goals it serves, and the
[work plan project](https://github.com/orgs/Katsevich-Lab/projects/10) lists them.

[The work plan is drawn on the SCEPTRE site.](https://katsevich-lab.github.io/sceptre-hub/roadmap.html#work-plan)
