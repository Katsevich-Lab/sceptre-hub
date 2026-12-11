# Adapter for the R API used by the recorded 0.99.1 cases. A different
# implementation can emit the same checkpoints without replaying R calls.
args <- commandArgs(TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript r-adapter.R SOURCE LIBRARY CASE OUTPUT", call. = FALSE)
}
source_dir <- normalizePath(args[[1L]], mustWork = TRUE)
library_dir <- normalizePath(args[[2L]], mustWork = TRUE)
case_name <- args[[3L]]
output <- args[[4L]]
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
portable_dir <- dirname(normalizePath(script))
record_dir <- file.path(dirname(portable_dir), "record")

.libPaths(c(library_dir, .libPaths()))
suppressPackageStartupMessages(library(sceptre, lib.loc = library_dir))
installed_path <- normalizePath(find.package("sceptre"))
if (!identical(dirname(installed_path), library_dir)) {
    stop("sceptre was not loaded from the requested library")
}
source(file.path(record_dir, "harness.R"))
source(file.path(record_dir, "export.R"))

catalog <- reference_read_json(file.path(portable_dir, "cases.json"))
selectors <- catalog[[case_name]]
if (is.null(selectors)) {
    stop("Unsupported portable case: ", case_name)
}
meta <- reference_meta(source_dir)
source_commit <- reference_git("-C", source_dir, "rev-parse", "HEAD")
if (length(source_commit) != 1L) {
    stop("Expected a sceptre Git checkout")
}
input_dir <- file.path(record_dir, "inputs")
recorded <- reference_record_case(case_name, consistency_cases(), input_dir, meta)$case
if (!is.null(recorded$observation$error)) {
    stop(reference_decode(recorded$observation$error))
}

checkpoints <- lapply(selectors, function(path) {
    value <- recorded
    for (key in path) value <- value[[key]]
    if (is.null(value)) {
        stop("Missing checkpoint: ", paste(path, collapse = "."))
    }
    value
})
reference_write_json(list(
    schema_version = reference_scalar(1L),
    case = reference_scalar(case_name),
    implementation = list(
        package = reference_scalar("sceptre"),
        version = reference_scalar(meta$sceptre_version),
        source_commit = reference_scalar(source_commit),
        library = reference_scalar(library_dir),
        native_md5 = reference_scalar(unname(tools::md5sum(
            getLoadedDLLs()[["sceptre"]][["path"]]
        ))),
        r_version = reference_scalar(R.version.string)
    ),
    checkpoints = checkpoints
), output)
