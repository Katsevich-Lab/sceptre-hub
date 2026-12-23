# What a writer does beyond producing a conforming analysis, for the R writer in
# format/. verify/writers.py is the same for the Python writer.
#     Rscript verify/writers.R
source("format/setup.R")
source("../perturb-seq-data-format/verify/common.R")
# Continue an analysis across implementations, preserving the original creator.
retry <- file.path(tempfile(), "analysis")
invisible(dir.create(dirname(retry)))
source_analysis <- "conformance/valid/analyses/left_sided_written_by_python"
invisible(file.copy(source_analysis, dirname(retry), recursive = TRUE))
invisible(file.rename(file.path(dirname(retry), basename(source_analysis)), retry))
# R continues an analysis created by the Python prototype (A1.10).
header <- file.path(retry, "analysis.json")
original <- readBin(header, "raw", file.size(header))
saved <- fmt_read_analysis(retry)
check("R reads the Python creator and version",
    identical(saved$software, "sceptre_analysis.py") && identical(saved$software_version, "prototype"))
# The worked example keeps the screen's four count summaries in H5MU.
phases <- saved$tables[[COVARIATES]]
cells <- saved$tables[["assign_grnas/assignments"]]$cells
check("Python's example includes only the synthetic phase label for each screen cell",
    identical(names(phases), c("cell_id", "cell_cycle")) && nrow(phases) == length(cells) &&
    identical(phases$cell_cycle[match(cells, phases$cell_id)], rep_len(c("G1", "S", "G2M"), length(cells))))
fmt_clear_stage(retry, "assign_grnas")
record <- saved$stages$assign_grnas
fmt_write_stage(retry, "assign_grnas", record, list("assign_grnas/assignments" = saved$tables[["assign_grnas/assignments"]]))
check("a rerun preserves analysis.json", identical(original, readBin(header, "raw", file.size(header))))
check("the assignment record holds only settings", identical(names(read_json(stage_file(retry, "assign_grnas"))), "settings"))
check("the analysis conforms after assignment", nrow(validate_analysis(retry)) == 0L)

# QC requires all six counts, even when no cells failed a particular check.
qc <- saved$stages$run_qc
qc_tables <- saved$tables[startsWith(names(saved$tables), "run_qc/")]
fmt_write_stage(retry, "run_qc", qc, qc_tables)
expected <- list(n_umis = 10L, n_responses = 7L, p_mito = 0L, zero_twoplus_grnas = 0L, user_specified = 0L, total = 17L)
check("QC preserves the six removal counts alongside settings",
    identical(fmt_read_analysis(retry)$stages$run_qc, list(settings = qc$settings, cells_removed = expected)))
settings_only <- list(settings = qc$settings)
write_json(settings_only, stage_file(retry, "run_qc"))
refused <- tryCatch({
    fmt_read_analysis(retry)
    FALSE
}, error = function(e) grepl("cells_removed", conditionMessage(e)))
check("a saved QC record without counts is invalid", refused && identical(validate_analysis(retry)$rule, "A2.1"))
fmt_clear_stage(retry, "run_qc")
refused <- tryCatch({
    fmt_write_stage(retry, "run_qc", settings_only, qc_tables)
    FALSE
}, error = function(e) grepl("cells_removed", conditionMessage(e)))
check("the writer rejects missing counts before saving QC", refused && !dir.exists(file.path(retry, "run_qc")))
fmt_write_stage(retry, "run_qc", qc, qc_tables)

# A QC-only analysis is valid. A power folder without results is invalid.
power <- file.path(retry, "run_power_check")
check("power can be absent after QC", !("run_power_check" %in% names(fmt_read_analysis(retry)$stages)) &&
    nrow(validate_analysis(retry)) == 0L)
dir.create(power)
refused <- tryCatch({
    fmt_read_analysis(retry)
    FALSE
}, error = function(e) grepl("run_power_check/results", conditionMessage(e), fixed = TRUE))
check("an empty power directory is invalid", refused && identical(validate_analysis(retry)$rule, "A5.1"))
fmt_clear_stage(retry, "run_power_check")

# Power has only tables. Read the required results back from two parts.
output <- saved$tables[["run_power_check/results"]]
fmt_write_stage(retry, "run_power_check", tables = list("run_power_check/results" = output))
path <- file.path(power, "results.parquet")
unlink(path)
dir.create(path)
nanoparquet::write_parquet(output[1, ], file.path(path, "a.parquet"))
nanoparquet::write_parquet(output[-1, ], file.path(path, "b.parquet"))
back <- fmt_read_analysis(retry)
check("partitioned power results need no record", "run_power_check" %in% names(back$stages) &&
    !file.exists(file.path(power, "record.json")) && same_table(back$tables[["run_power_check/results"]], output) &&
    nrow(validate_analysis(retry)) == 0L)

# A new analysis already identifies its creator before the first stage (A1.10).
analysis <- tempfile()
fmt_init_analysis(analysis, saved$dataset_id, saved$response_modality,
                  software = "example", software_version = "2.3")
header <- file.path(analysis, "analysis.json")
original <- readBin(header, "raw", file.size(header))
info <- read_json(header)
check("creation records the supplied software and version",
    identical(info$software, "example") && identical(info$software_version, "2.3"))

# The writer rejects settings from another stage.
stage <- "set_analysis_parameters"
pairs <- saved$tables[startsWith(names(saved$tables), paste0(stage, "/"))]
rejected <- tryCatch({
    fmt_write_stage(analysis, stage, saved$stages$assign_grnas, pairs)
    FALSE
}, error = function(e) grepl("record.json", conditionMessage(e), fixed = TRUE))
check("a writer rejects settings from another stage", rejected)

# R must be able to restore the seed as a nonnegative integer.
for (seed in list(NULL, -1, 0.5, 2147483648)) {
    record <- saved$stages[[stage]]
    record$settings$seed <- seed
    rejected <- tryCatch({
        fmt_write_stage(analysis, stage, record, pairs)
        FALSE
    }, error = function(e) grepl("record.json", conditionMessage(e), fixed = TRUE))
    check(paste("the writer rejects seed", deparse(seed)), rejected)
}
fmt_clear_stage(analysis, stage)
fmt_write_stage(analysis, stage, saved$stages[[stage]], pairs)
check("the first stage preserves analysis.json", identical(original, readBin(header, "raw", file.size(header))))

# Discovery has only its cutoff, including an explicit null when nothing passes.
for (example in c("left_sided", "with_resamples")) {
    folder <- file.path("example/highmoi/analyses", example)
    record <- fmt_read_analysis(folder)$stages$run_discovery_analysis
    check(paste0(example, ": discovery has only a cutoff"), identical(names(record), "significance_threshold") &&
        is.null(record$significance_threshold) == (example == "with_resamples"))
}

copy_analysis <- function(source) {
    root <- tempfile()
    dir.create(root)
    stopifnot(file.copy(source, root, recursive = TRUE))
    file.path(root, basename(source))
}
# Preserve the first file when more fits arrive. Workers then add independent parts.
target <- copy_analysis("example/highmoi/analyses/left_sided")
cache <- table_path(target, FITS)
fits <- fmt_read_fits(target)
unlink(cache)
fmt_write_fits(target, fits[1:25, ])
check("the first write is one file", file.exists(cache) && !dir.exists(cache))
original <- unname(tools::md5sum(cache))
fmt_write_fits(target, fits[26:50, ])
fmt_write_fits(target, fits[51:nrow(fits), ], partitioned = TRUE)
check("appending preserves the original file and all fits",
    length(table_files(cache)) == 3L && original %in% tools::md5sum(table_files(cache)) &&
    same_table(rows_sorted(fmt_read_fits(target)), rows_sorted(fits)))
for (stage in c("run_calibration_check", "run_power_check", "run_discovery_analysis")) {
    fmt_clear_stage(target, stage)
    check(paste("clearing", stage, "keeps complement fits"), !is.null(fmt_read_fits(target, stage)))
}
fmt_clear_stage(target, "run_qc")
check("clearing QC removes all cache parts", !file.exists(cache))

low <- "example/lowmoi/analyses/default"
check("only calibration can use NT response fits", !is.null(fmt_read_fits(low, "run_calibration_check")) &&
    is.null(fmt_read_fits(low, "run_power_check")) && is.null(fmt_read_fits(low, "run_discovery_analysis")))
for (stage in c("assign_grnas", "set_analysis_parameters")) {
    target <- copy_analysis(low)
    fmt_clear_stage(target, stage)
    check(paste("clearing", stage, "removes the single NT cache"), !file.exists(table_path(target, FITS)))
}

# A failed cache removal must stop before changing QC.
target <- copy_analysis(low)
cache <- table_path(target, FITS)
original <- file.path(target, "original.parquet")
stopifnot(file.rename(cache, original))
if (isTRUE(suppressWarnings(file.symlink(original, cache)))) {
    refused <- inherits(try(fmt_clear_stage(target, "run_qc"), silent = TRUE), "try-error")
    check("a failed cache clear leaves QC intact", refused && file.exists(stage_file(target, "run_qc")))
}

merged <- copy_analysis("conformance/valid/analyses/fits_from_two_jobs")
before <- fmt_read_fits(merged)
written <- fmt_merge_fits(merged)
after <- fmt_read_fits(merged)
check("merging equivalent duplicates keeps one fit per response",
    length(written) == 1L && nrow(after) == nrow(fits) && same_table(rows_sorted(before), rows_sorted(after)))
check("the analysis conforms after the merge", nrow(validate_analysis(merged)) == 0L)

# A table with a list per row is written in row groups of at most 10,000 rows (A12.7).
rows <- 25000L
table <- data.frame(grna_target = sprintf("t%04d", (seq_len(rows) - 1L) %/% 100L), response_id = sprintf("g%03d", (seq_len(rows) - 1L) %% 100L))
table$z_null <- rep(list(c(0.5, -0.5)), rows)
path <- tempfile(fileext = ".parquet")
write_table(table, path, c("grna_target", "response_id"), name = "run_discovery_analysis/resamples")
groups <- nanoparquet::read_parquet_metadata(path)$row_groups$num_rows
check("resampled statistics are written in row groups of at most 10,000 rows", max(groups) <= 10000L && sum(groups) == rows, max(groups))

save_results("writers")
