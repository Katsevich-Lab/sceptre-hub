# SCEPTRE roadmap

This roadmap covers the R package (sceptre), the Python package (pysceptre)
and the Nextflow pipeline. The goals say what is to be delivered. The work plan
says in what order and by when.

## Goals

| Goal | What it delivers | Priority | Target |
| ------------------------ | ------------------------------------------------------------ | ------------ | ------------ |
| [**One analysis in R, Python and Nextflow**](https://github.com/Katsevich-Lab/sceptre-hub/issues/9) | The same analysis, started from the same data file and settings, runs in the R package, the Python package and the pipeline, and writes the same result tables. Between R and Python, the analysis is every function listed in [What pysceptre mirrors](pysceptre-mirror/); what the pipeline provides is still to be defined. | Must | End of January 2027 |
| [**One file format**](https://github.com/Katsevich-Lab/sceptre-hub/issues/10) | One data file (h5mu) and one set of result tables (Parquet), read and written by the R package, the Python package and the pipeline. Data already imported with today's R package or pipeline (an `.odm` pair or a saved `sceptre_object`) converts to the new data file in one step, without going back to the raw output. The ondisc package will be deprecated. The drafts are in [`perturb-seq-data-format/`](perturb-seq-data-format/) and [`sceptre-analysis-format/`](sceptre-analysis-format/). | Must | End of January 2027 |
| [**One manual**](https://github.com/Katsevich-Lab/sceptre-hub/issues/12) | One manual that shows every step of the analysis in R, Python and the pipeline. | Must | End of February 2027 |
| [**Improved scalability**](https://github.com/Katsevich-Lab/sceptre-hub/issues/13) | The R package gets faster model fitting and resampling code, with unchanged results. pysceptre supports NVIDIA GPUs: the association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install. | If capacity allows | End of February 2027 |
| [**MIT-licensed release**](https://github.com/Katsevich-Lab/sceptre-hub/issues/15) | sceptre, pysceptre and the pipeline released under the MIT license. | If capacity allows | March 10, 2027 |
| **New methods** | New statistical methods, for example the saddlepoint approximation and pairwise QC. | Later | Not yet scheduled |

## Work plan

Each box is a step of work, coloured by where it lands. An arrow runs from a
step to one that cannot start without it: left to right, or straight up or down
between two steps in the same month. Where no arrow forces it, left to right is
still the intended order. The band at the bottom is a rough timeline, and a
goal's target is the end of the month of its last step.

![The work plan: steps, their dependencies and a rough timeline](roadmap/work-plan.svg)

The steps, what each covers and when it is done are listed in
[`roadmap/build_diagram.py`](roadmap/build_diagram.py), which draws the diagram.
