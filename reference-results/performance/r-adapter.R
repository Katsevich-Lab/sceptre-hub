# SCEPTRE adapter for timing public analysis calls on prepared inputs.
args <- commandArgs(TRUE)
if (length(args) != 7L) {
    stop("Usage: Rscript r-adapter.R SOURCE LIBRARY VERSION COMMIT NATIVE_SHA256 CASE OUTPUT")
}
source_dir <- normalizePath(args[[1L]])
lib <- normalizePath(args[[2L]])
out <- normalizePath(args[[7L]])
adapter <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(sceptre, lib.loc = lib))
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
commit <- system2("git", c("-C", shQuote(source_dir), "rev-parse", "HEAD"), stdout = TRUE)
version <- as.character(packageVersion("sceptre"))
native <- sha256(getLoadedDLLs()[["sceptre"]][["path"]])
case <- jsonlite::read_json(args[[6L]], simplifyVector = TRUE)
description <- read.dcf(file.path(source_dir, "DESCRIPTION"), fields = "Version")
stopifnot(
    identical(unname(description[1L, 1L]), version),
    identical(dirname(normalizePath(find.package("sceptre"))), lib),
    identical(version, args[[3L]]),
    identical(commit, args[[4L]]),
    identical(native, args[[5L]])
)
data.table::setDTthreads(1L)

preparation_sha256 <- NULL
if (is.null(case[["prepare"]])) {
    archive <- case$prepared
    backings <- archive[intersect(names(archive), c("response", "guide"))]
    files <- c(list(screen = archive[c("path", "sha256")]), backings)
    hashes <- lapply(files, function(file) {
        actual <- sha256(file$path)
        stopifnot(identical(actual, file$sha256))
        actual
    })
    object <- if (length(files) == 1L) {
        result <- readRDS(archive$path)
        if (inherits(get_response_matrix(result), "odm") || inherits(get_grna_matrix(result), "odm")) {
            stop("An ondisc-backed input requires the saved object and both matching ODM files")
        }
        result
    } else {
        stopifnot(length(files) == 3L)
        read_ondisc_backed_sceptre_object(archive$path, archive$response$path, archive$guide$path)
    }
    prepared <- list(object = object, inputs = hashes)
} else {
    preparation <- file.path(dirname(adapter), "prepare.R")
    preparation_sha256 <- sha256(preparation)
    source(preparation)
    prepared <- prepare_case(case)
}
object <- prepared$object
stopifnot(isTRUE(object@functs_called[["run_qc"]]), !length(object@response_precomputations))
stopifnot(!any(object@functs_called[startsWith(names(object@functs_called), "run_") &
    names(object@functs_called) != "run_qc"]))

operations <- c(
    calibration = "run_calibration_check", power = "run_power_check", discovery = "run_discovery_analysis"
)
stopifnot(all(case$stages %in% names(operations)), !anyDuplicated(case$stages))
settings <- list(print_progress = FALSE, parallel = FALSE, output_amount = 2L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(case$seed)
invisible(gc())
timings <- list()
for (stage in case$stages) {
    call <- getExportedValue("sceptre", operations[[stage]])
    options <- c(list(object), settings)
    if (stage == "calibration") options <- c(options, case$calibration)
    start <- proc.time()[["elapsed"]]
    object <- do.call(call, options)
    timings[[stage]] <- proc.time()[["elapsed"]] - start
}

# Export and check results after the clocks. Earlier stages' results are
# preserved in the object while the subsequent calls reuse its fitted models.
observations <- lapply(case$stages, function(stage) {
    result <- get_result(object, operations[[stage]])
    eligible <- result[result$pass_qc, , drop = FALSE]
    stopifnot(nrow(eligible) > 0L, all(is.finite(eligible$p_value)),
              all(eligible$p_value >= 0 & eligible$p_value <= 1))
    if (stage == "discovery" && "adjusted_p_value" %in% names(eligible)) {
        adjusted <- p.adjust(eligible$p_value, "BH")
        stopifnot(isTRUE(all.equal(eligible$adjusted_p_value, adjusted, tolerance = 1e-12)))
    }
    expected <- prepared$expected[[stage]]
    if (!is.null(expected)) {
        keys <- c("response_id", "grna_target", "n_nonzero_trt", "n_nonzero_cntrl", "pass_qc")
        canonical <- function(df) {
            df <- as.data.frame(df)[keys]
            df[3:4] <- lapply(df[3:4], as.double)
            df <- df[order(df$response_id, df$grna_target), , drop = FALSE]
            rownames(df) <- NULL
            df
        }
        stopifnot(identical(canonical(result), canonical(expected)))
    }
    filename <- paste0(stage, ".csv")
    path <- file.path(out, filename)
    data.table::fwrite(result, path)
    list(stage = stage, seconds = timings[[stage]], requested = nrow(result),
         eligible = nrow(eligible), artifact = filename, sha256 = sha256(path))
})
jsonlite::write_json(list(
    case = case$case, sceptre = version, source_commit = commit, native_sha256 = native,
    adapter_sha256 = sha256(adapter), preparation_sha256 = preparation_sha256,
    inputs = prepared$inputs, stages = observations, seed = case$seed, rng = RNGkind(),
    retained_cells = length(object@cells_in_use),
    resamples = list(B1 = object@B1, B2 = object@B2, B3 = object@B3),
    session = capture.output(sessionInfo())
), file.path(out, "observation.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
