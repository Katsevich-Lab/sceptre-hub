# SCEPTRE roadmap

This roadmap covers the R package (sceptre), the Python package (pysceptre)
and the Nextflow pipeline. The goals say what is to be delivered. The work plan
says in what order and by when.

## Goals

Every goal is to be delivered. A hard deadline is one we must meet; a soft
deadline is one we aim for but can miss.

| Goal | What it delivers | Deadline | Type |
| ------------------------ | ------------------------------------------------------------ | ------------ | ------------ |
| **One analysis in R, Python and Nextflow** | The same core statistical workflow runs in R and Python, with equivalent settings and agreement on the scientific outputs. Each language can use its own functions, objects and documented recipes. Nextflow runs an agreed subset of the workflow with the same inputs and settings and produces the same results as R. The analyses and options it will support still need to be scoped. | End of January 2027 | Hard |
| **One file format** | One shared screen file (H5MU) and a portable analysis folder for R, Python and Nextflow. A complete legacy archive converts without re-importing the raw input. [The R migration issue](https://github.com/Katsevich-Lab/sceptre-hub/issues/19) defines the required files. The ondisc package will be deprecated. The drafts are in [the screen format](perturb-seq-data-format/) and [the analysis format](sceptre-analysis-format/). | End of January 2027 | Hard |
| **One manual** | One manual that shows every step of the analysis in R, Python and the pipeline. | End of February 2027 | Hard |
| **Improved scalability** | The R package gets faster model fitting and resampling code, with unchanged results. pysceptre supports NVIDIA GPUs: the association test runs on one NVIDIA GPU, for data loaded in memory, as an optional install. | End of February 2027 | Soft |
| **MIT-licensed release** | sceptre, pysceptre and the pipeline released under the MIT license. | End of February 2027 | Soft |
| **Submitted to Bioconductor and scverse** | sceptre submitted to Bioconductor, and pysceptre submitted to the scverse ecosystem, set up the scverse way (the cookiecutter-scverse layout, tests in CI, API documentation with Sphinx). The deadline is for the submissions, which are in our hands; acceptance, the end goal, follows the reviews. | End of February 2027 | Soft |

## Work plan

We plan to finish the work outlined below before releasing the next version
of sceptre.

[GitHub issues labelled `work plan`](https://github.com/Katsevich-Lab/sceptre-hub/issues?q=label%3A%22work+plan%22)
hold the steps, their milestones, dependencies and native issue statuses. The
[work plan Project](https://github.com/orgs/Katsevich-Lab/projects/10) and the
published diagram show those issues. Edit the issue or its milestone to update
the plan. Each box is coloured by where the work lands and dashed when all its
goals have soft deadlines. Arrows run from prerequisites to the steps they
enable. The month labels link to the milestones.

[The work plan is drawn on the SCEPTRE site.](https://katsevich-lab.github.io/sceptre-hub/roadmap.html#work-plan)
