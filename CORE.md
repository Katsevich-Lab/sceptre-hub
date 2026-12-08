# The core analysis

The core analysis is what the R package (sceptre), the Python package
(pysceptre) and the Nextflow pipeline all will provide, with the same settings
and the same results.

## Definition

- **The R package.** Everything sceptre 0.99.1 does is core. To it, sceptre
  adds import from a standard object of the Bioconductor ecosystem
  (SingleCellExperiment).
- **The Python package.** pysceptre is a port of the R package: the same
  functions, with the same arguments under the same names, the same defaults
  and the same results. Where a function takes or returns an R object, it uses
  the Python counterpart: a pandas data frame for a data frame, a SciPy sparse
  matrix for a sparse matrix, and the standard object of the scverse ecosystem
  (MuData) for SingleCellExperiment. It may offer more than the R package.
- **The pipeline.** The pipeline starts from a
  [data file](perturb-seq-data-format/), which the packages write; it does not
  import. From there it provides the rest of the core: every step with every
  setting, writing an [analysis](sceptre-analysis-format/), and the pair
  constructors, the result tables at every amount of detail, the analysis
  summary and the plots.

## Where things stand

The columns give the current state of sceptre 0.99.1, pysceptre 0.6.0 and the
`main` branch of the pipeline: ✓ means provided, ✗ means not provided, — means
not part of that surface, and a number refers to the notes below the table.

| Part of the analysis | R | Python | Pipeline |
| ------------------------------------------------------------ | :------: | :------: | :------: |
| Import from Cell Ranger output, Parse output and count matrices in memory | ✓ | ✗ | — |
| Import from a standard object | ✗ | ✗ | — |
| Analysis parameters | ✓ | (1) | (2) |
| Guide assignment | ✓ | ✓ | ✓ |
| Quality control | ✓ | (3) | ✓ |
| Calibration check, power check and discovery analysis | ✓ | ✓ | ✓ |
| Constructing positive-control, *cis* and *trans* pairs | ✓ | ✗ | ✗ |
| Amount of detail in the result tables | ✓ | ✗ | ✗ |
| Analysis summary | ✓ | ✗ | ✓ |
| Plots | ✓ | ✗ | (4) |
| Counts kept on disk, for data larger than memory | (5) | (6) | (5) |

Notes:

1. pysceptre takes a design matrix that the user builds, not a formula. It
   takes the level of multiple testing; the method cannot be chosen.
2. The pipeline runs on data stored on disk, so it has the permutation test
   only (note 5).
3. pysceptre applies the pairwise filters only, not the cell filters.
4. Every plot but that of a single response and guide-target pair.
5. With the counts on disk, sceptre 0.99.1 provides the permutation test only.
6. pysceptre's analysis functions accept a reader that serves the counts from
   disk. The reader is a script beside the package, not part of it.
