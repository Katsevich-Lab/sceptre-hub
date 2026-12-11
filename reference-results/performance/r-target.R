# Shared target binding for the R benchmark adapters.
sha256 <- function(path) digest::digest(file = path, algo = "sha256")

load_target <- function(args) {
    if (length(args) != 7L) {
        stop("Usage: Rscript ADAPTER SOURCE LIBRARY VERSION COMMIT NATIVE_SHA256 CASE OUTPUT")
    }
    source_dir <- normalizePath(args[[1L]])
    lib <- normalizePath(args[[2L]])
    .libPaths(c(lib, .libPaths()))
    suppressPackageStartupMessages(library(sceptre, lib.loc = lib))
    commit <- system2("git", c("-C", shQuote(source_dir), "rev-parse", "HEAD"), stdout = TRUE)
    version <- as.character(packageVersion("sceptre"))
    native <- sha256(getLoadedDLLs()[["sceptre"]][["path"]])
    description <- read.dcf(file.path(source_dir, "DESCRIPTION"), fields = "Version")
    stopifnot(
        identical(unname(description[1L, 1L]), version),
        identical(dirname(normalizePath(find.package("sceptre"))), lib),
        identical(version, args[[3L]]), identical(commit, args[[4L]]), identical(native, args[[5L]])
    )
    data.table::setDTthreads(1L)
    list(case = jsonlite::read_json(args[[6L]], simplifyVector = TRUE),
         out = normalizePath(args[[7L]]), version = version, commit = commit, native = native)
}
