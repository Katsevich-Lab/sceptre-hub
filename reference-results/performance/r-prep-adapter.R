# Time assignment or QC with upstream preparation kept outside the clock.
adapter <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
runtime <- file.path(dirname(adapter), "r-target.R")
preparation <- file.path(dirname(adapter), "prepare.R")
source(runtime)
source(preparation)
target <- load_target(commandArgs(TRUE))
case <- target$case
out <- target$out
base_case_file <- file.path(dirname(adapter), "cases", paste0(case$prepare_from, ".json"))
base_case <- jsonlite::read_json(base_case_file, simplifyVector = TRUE)
case$prepare <- base_case$prepare
case$mechanism <- base_case$mechanism
prepared <- withCallingHandlers(prepare_case(case, stop_before = case$operation),
    warning = function(w) {
        message("Preparation warning: ", conditionMessage(w))
        invokeRestart("muffleWarning")
    })
object <- prepared$object
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

restrict_guides <- function(matrix, archive) {
    if (inherits(matrix, "odm")) {
        pointers <- as.double(rhdf5::h5read(archive, "ptr"))
        support <- diff(pointers)
    } else {
        support <- Matrix::rowSums(matrix > 0)
    }
    candidates <- which(support >= 10L)
    candidates <- candidates[order(support[candidates], rownames(matrix)[candidates])]
    stopifnot(length(candidates) >= 10L)
    rows <- candidates[unique(round(seq(1, length(candidates), length.out = 10L)))]
    if (!inherits(matrix, "odm")) return(matrix[rows, , drop = FALSE])
    read_rows <- function(key) {
        unlist(lapply(rows, function(i) {
            rhdf5::h5read(archive, key, start = pointers[[i]] + 1, count = support[[i]])
        }), use.names = FALSE)
    }
    Matrix::sparseMatrix(j = as.integer(read_rows("j")) + 1L, x = as.double(read_rows("x")),
        p = c(0, cumsum(support[rows])), dims = c(length(rows), ncol(matrix)),
        dimnames = list(rownames(matrix)[rows], NULL), repr = "R")
}

run_assignment <- function(object) {
    method <- case$assignment$method
    parameters <- case$assignment$parameters
    if (!is.null(parameters$formula_object)) parameters$formula_object <- as.formula(parameters$formula_object)
    matrix <- get_grna_matrix(object)
    if (method == "mixture" || (method == "maximum" && !object@low_moi)) {
        if (method == "mixture") matrix <- restrict_guides(matrix, prepared$inputs$guides$path)
        covariates <- get_cell_covariates(object)
        covariates$grna_feature_w_max_expression <- object@import_grna_assignment_info$max_grna
        covariates$grna_frac_umis_max_feature <- object@import_grna_assignment_info$max_grna_frac_umis
        annotation <- object@grna_target_data_frame
        annotation <- annotation[annotation$grna_id %in% rownames(matrix), , drop = FALSE]
        object <- getFromNamespace("init_sceptre_object", "sceptre")(
            get_response_matrix(object), matrix, covariates,
            if (method == "maximum" || object@low_moi) "low" else "high", annotation
        )
        object <- set_analysis_parameters(object, control_group = "complement")
    }
    arguments <- c(list(object, method = method, print_progress = FALSE, parallel = FALSE), parameters)
    set.seed(case$seed)
    start <- proc.time()[["elapsed"]]
    result <- do.call(assign_grnas, arguments)
    seconds <- proc.time()[["elapsed"]] - start
    assignments <- get_grna_assignments(result)
    order <- match(rownames(matrix), rownames(assignments))
    stopifnot(nrow(assignments) == nrow(matrix), !anyNA(order), !anyDuplicated(order),
              ncol(assignments) == ncol(matrix))
    assignments <- assignments[order, , drop = FALSE]
    audit <- NULL
    if (method == "mixture") {
        # The diagnostic replay happens after the timed, untraced call.
        .benchmark_em_audit <<- new.env(parent = emptyenv())
        .benchmark_em_audit$em <- logical()
        trace("obtain_em_assignments", where = asNamespace("sceptre"), print = FALSE,
              exit = quote({
                  .GlobalEnv$.benchmark_em_audit$em <- c(.GlobalEnv$.benchmark_em_audit$em,
                                                         threshold_em_probabilities)
              }))
        on.exit(untrace("obtain_em_assignments", where = asNamespace("sceptre")))
        set.seed(case$seed)
        replay <- do.call(assign_grnas, arguments)
        flags <- .benchmark_em_audit$em
        stopifnot(length(flags) == 10L, sum(flags) >= 6L,
                  identical(replay@initial_grna_assignment_list, result@initial_grna_assignment_list))
        audit <- list(em_guides = sum(flags), fallback_guides = sum(!flags))
    }
    list(seconds = seconds, value = assignments, guides = rownames(assignments),
         assigned_memberships = length(assignments@j), mixture_diagnostic = audit)
}

if (identical(case$operation, "assignment")) {
    observed <- run_assignment(object)
} else if (identical(case$operation, "qc")) {
    start <- proc.time()[["elapsed"]]
    result <- do.call(run_qc, c(list(object), prepared$qc_args))
    seconds <- proc.time()[["elapsed"]] - start
    stopifnot(identical(result@cells_in_use, prepared$retained))
    pairs <- as.data.frame(result@discovery_pairs_with_info)
    expected <- prepared$discovery
    keys <- function(response, guide) paste(response, guide, sep = "\t")
    positions <- match(keys(pairs$response_id, pairs$grna_group), keys(expected$response_id, expected$grna_target))
    stopifnot(nrow(pairs) == nrow(expected), !anyNA(positions), !anyDuplicated(positions))
    for (field in c("n_nonzero_trt", "n_nonzero_cntrl", "pass_qc")) {
        stopifnot(all(pairs[[field]] == expected[[field]][positions]))
    }
    observed <- list(seconds = seconds, retained_cells = length(result@cells_in_use),
                     value = list(cells = result@cells_in_use, discovery = result@discovery_pairs_with_info))
} else {
    stop("Unknown preparation operation: ", case$operation)
}
artifact <- paste0(case$operation, ".rds")
saveRDS(observed$value, file.path(out, artifact))
observed$value <- NULL
jsonlite::write_json(list(
    case = case$case, sceptre = target$version, source_commit = target$commit, native_sha256 = target$native,
    adapter_sha256 = sha256(adapter), runtime_sha256 = sha256(runtime), preparation_sha256 = sha256(preparation),
    inputs = prepared$inputs, base_case_sha256 = sha256(base_case_file),
    seed = case$seed, session = capture.output(sessionInfo()),
    stages = list(c(list(stage = case$operation, artifact = artifact, sha256 = sha256(file.path(out, artifact))), observed))
), file.path(out, "observation.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
