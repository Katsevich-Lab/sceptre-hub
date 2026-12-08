# SCEPTRE roadmap

This roadmap covers the R package (sceptre), the Python package (pysceptre)
and the Nextflow pipeline. The goals say what is to be delivered. The work plan
says in what order and by when.

## Goals

| Goal | What it delivers | Priority | Target |
| ------------------------ | ------------------------------------------------------------ | ------------ | ------------ |
| **One analysis in R, Python and Nextflow** | The same analysis, started from the same data file and settings, runs in the R package, the Python package and the pipeline, and writes the same result tables. Between R and Python, the analysis is every function listed in [What pysceptre mirrors](pysceptre-mirror/); what the pipeline provides is still to be defined. | Must | End of January 2027 |
| **One file format** | One data file (h5mu) and one set of result tables (Parquet), read and written by the R package, the Python package and the pipeline. Data already imported with today's R package or pipeline (an `.odm` pair or a saved `sceptre_object`) converts to the new data file in one step, without going back to the raw output. The ondisc package will be deprecated. The drafts are in [`perturb-seq-data-format/`](perturb-seq-data-format/) and [`sceptre-analysis-format/`](sceptre-analysis-format/). | Must | End of January 2027 |
| **One manual** | One manual that shows every step of the analysis in R, Python and the pipeline. | Must | End of February 2027 |
| **Improved scalability** | The R package gets faster model fitting and resampling code, with unchanged results. pysceptre supports NVIDIA GPUs: the association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install. | If capacity allows | End of February 2027 |
| **MIT-licensed release** | sceptre, pysceptre and the pipeline released under the MIT license. | If capacity allows | March 10, 2027 |
| **New methods** | New statistical methods, for example the saddlepoint approximation and pairwise QC. | Later | Not yet scheduled |

## Work plan

Each box is a step of work, coloured by where it lands. An arrow runs from a
step to one that cannot start without it: left to right, or straight up or down
between two steps in the same month. Where no arrow forces it, left to right is
still the intended order. The band at the bottom is a rough timeline, and a
goal's target is the end of the month of its last step. Each step has an issue
that says what it covers, when it is done and which goals it serves; see
[the list of steps](https://github.com/Katsevich-Lab/sceptre-hub/issues?q=is%3Aissue%20label%3A%22work%20plan%22).

![The work plan: steps, their dependencies and a rough timeline](roadmap/work-plan.svg)
