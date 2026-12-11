# Untimed preparation for the two bounded October association workloads.
verify_inputs <- function(files) {
    hashes <- lapply(files, function(file) {
        path <- file.path(Sys.getenv("SCEPTRE_BENCH_DATA_ROOT"), file$path)
        actual <- sha256(path)
        if (!is.null(file$sha256) && !identical(actual, file$sha256)) {
            stop("Unexpected input bytes: ", path)
        }
        list(path = path, sha256 = actual)
    })
    hashes
}

read_int32 <- function(path, n) {
    readBin(path, integer(), n = n, size = 4L, endian = "little")
}

prepare_gasperini <- function(case, stop_before) {
    prepare <- case$prepare
    inputs <- verify_inputs(prepare$files)
    files <- lapply(inputs, `[[`, "path")
    object <- if (is.null(files$response_odm)) {
        readRDS(files$screen)
    } else {
        read_ondisc_backed_sceptre_object(files$screen, files$response_odm, files$guide_odm)
    }
    stopifnot(identical(dim(get_response_matrix(object)), c(13135L, 207324L)),
              identical(dim(get_grna_matrix(object)), c(13077L, 207324L)))
    family <- readRDS(files$family)
    stopifnot(nrow(family$discovery) == 1024L, nrow(family$positive) == 8L)
    object <- set_analysis_parameters(
        object, discovery_pairs = family$discovery, positive_control_pairs = family$positive,
        formula_object = ~log1p(response_n_umis) + log1p(grna_n_umis) + response_p_mito,
        side = "both", grna_integration_strategy = "union", control_group = "complement",
        resampling_mechanism = case$mechanism, resampling_approximation = "skew_normal",
        multiple_testing_method = "BH", multiple_testing_alpha = 0.1
    )
    if (identical(stop_before, "assignment")) return(list(object = object, inputs = inputs))
    object <- assign_grnas(object, method = "thresholding", threshold = 5, print_progress = FALSE)
    retained <- read_int32(files$retained_cells, 201158L) + 1L
    if (identical(stop_before, "qc")) {
        return(list(object = object, inputs = inputs, retained = retained, qc_args = list(),
                    discovery = read.csv(files$discovery, stringsAsFactors = FALSE)))
    }
    object <- run_qc(object)
    stopifnot(identical(object@cells_in_use, retained))
    expected <- lapply(files[c("calibration", "power", "discovery")], read.csv, stringsAsFactors = FALSE)
    list(object = object, inputs = inputs, expected = expected)
}

prepare_replogle <- function(case, stop_before) {
    prepare <- case$prepare
    root <- file.path(Sys.getenv("SCEPTRE_BENCH_DATA_ROOT"), prepare$panel_directory)
    input <- function(name) file.path(root, name)
    family <- jsonlite::read_json(input("FAMILY-FREEZE.json"), simplifyVector = TRUE)
    cohort <- jsonlite::read_json(input("COHORT-FREEZE.json"), simplifyVector = TRUE)
    known_hashes <- c(as.list(family$files), as.list(cohort$files))
    covariates <- c("response_n_umis", "response_n_nonzero", "response_p_mito", "grna_n_umis", "grna_n_nonzero")
    names_needed <- c(
        "FAMILY-FREEZE.json", "COHORT-FREEZE.json", "analysis-source-cells.bin", "gene-ids.txt",
        "ordered-vector-annotation.csv", "source-cell-ids.txt", "gene-native-view.h5",
        "grna-native-view.h5", paste0(covariates, ".bin"),
        "batch.txt", "maximum-guide-index.bin", "maximum-guide-count.bin", "pilot-pairs.csv",
        "ordered-NT-analysis-cells.bin", "target-cells.json", "analysis-full-library-UMIs.bin"
    )
    files <- setNames(lapply(names_needed, function(name) {
        list(path = file.path(prepare$panel_directory, name), sha256 = known_hashes[[name]])
    }), names_needed)
    files$guides <- prepare$guides
    if (!is.null(prepare$selected_response)) {
        files$selected_response <- prepare$selected_response
        files$response_identity <- prepare$response_identity
    }
    inputs <- verify_inputs(files)

    n <- 616184L
    rows <- as.integer(family$pilot$source_gene_indices) + 1L
    genes <- readLines(input("gene-ids.txt"))[rows]
    expected_cells <- read_int32(input("analysis-source-cells.bin"), n) + 1L
    expected_nt <- read_int32(input("ordered-NT-analysis-cells.bin"), n) + 1L
    expected_groups <- jsonlite::read_json(input("target-cells.json"))
    stopifnot(length(genes) == 64L, length(expected_cells) == 480618L, length(expected_nt) == 21684L)
    response_view <- t(HDF5Array::TENxMatrix(input("gene-native-view.h5"), group = "counts"))[rows, , drop = FALSE]
    response <- if (is.null(prepare$selected_response)) {
        methods::as(Matrix::Matrix(as.matrix(response_view), sparse = TRUE), "RsparseMatrix")
    } else {
        ondisc::initialize_odm_from_backing_file(inputs$selected_response$path)
    }
    guide <- ondisc::initialize_odm_from_backing_file(inputs$guides$path)
    cell_ids <- readLines(input("source-cell-ids.txt"))
    stopifnot(identical(dim(response), c(64L, n)), identical(rownames(response), genes),
              identical(dim(guide), c(2666L, n)), identical(colnames(response_view), cell_ids))
    # Legacy ODM does not store cell IDs. Match its full sparse arrays to the
    # archived guide view whose cell IDs are stored in the same column order.
    guide_view <- input("grna-native-view.h5")
    stopifnot(identical(as.character(rhdf5::h5read(guide_view, "counts/genes")), cell_ids),
              identical(as.character(rhdf5::h5read(guide_view, "counts/barcodes")), rownames(guide)))
    arrays <- c(ptr = "indptr", j = "indices", x = "data")
    for (name in names(arrays)) {
        actual <- rhdf5::h5read(inputs$guides$path, name)
        expected <- rhdf5::h5read(guide_view, paste0("counts/", arrays[[name]]))
        if (!identical(as.double(actual), as.double(expected))) {
            stop("Guide ODM array differs from the archived guide view: ", name)
        }
    }
    annotation <- read.csv(input("ordered-vector-annotation.csv"), stringsAsFactors = FALSE)
    stopifnot(identical(rownames(guide), annotation$grna_id))
    read_floats <- function(name, count = n) {
        values <- readBin(input(paste0(name, ".bin")), numeric(), n = count, size = 8L, endian = "little")
        stopifnot(length(values) == count)
        values
    }
    covariate_table <- as.data.frame(setNames(lapply(covariates, read_floats), covariates))
    batch <- readLines(input("batch.txt"))
    covariate_table$batch <- factor(batch, levels = sort(unique(batch)))
    winner <- read_int32(input("maximum-guide-index.bin"), n)
    maximum <- read_int32(input("maximum-guide-count.bin"), n)
    covariate_table$grna_feature_w_max_expression <- annotation$grna_id[pmax(winner + 1L, 1L)]
    covariate_table$grna_frac_umis_max_feature <- ifelse(covariate_table$grna_n_umis > 0,
        maximum / covariate_table$grna_n_umis, 0)
    rownames(covariate_table) <- cell_ids
    stopifnot(identical(covariate_table$response_n_umis[expected_cells],
                        read_floats("analysis-full-library-UMIs", length(expected_cells))))

    # The public RAM importer recomputes RNA depth after row selection.
    # Preserve the full-screen covariates with the pinned legacy initializer.
    initialize <- getFromNamespace("init_sceptre_object", "sceptre")
    object <- initialize(response, guide, covariate_table, "low", annotation)
    pairs <- read.csv(input("pilot-pairs.csv"), stringsAsFactors = FALSE)
    stopifnot(nrow(pairs) == 2048L, length(unique(pairs$grna_target)) == 32L)
    object <- set_analysis_parameters(
        object, discovery_pairs = pairs[c("grna_target", "response_id")],
        formula_object = ~log(response_n_umis) + log(response_n_nonzero) + batch,
        control_group = "nt_cells", side = "both", resampling_mechanism = case$mechanism,
        resampling_approximation = "skew_normal", multiple_testing_alpha = 0.1,
        grna_integration_strategy = "union"
    )
    if (identical(stop_before, "assignment")) return(list(object = object, inputs = inputs))
    object <- assign_grnas(object, method = "maximum", umi_fraction_threshold = 1e-12,
                           min_grna_n_umis_threshold = 5L, print_progress = FALSE)
    qc_args <- list(additional_cells_to_remove = which(maximum < 5L))
    if (identical(stop_before, "qc")) {
        pairs$pass_qc <- TRUE
        return(list(object = object, inputs = inputs, retained = expected_cells, qc_args = qc_args,
                    discovery = pairs))
    }
    object <- do.call(run_qc, c(list(object), qc_args))
    stopifnot(identical(object@cells_in_use, expected_cells),
              identical(object@grna_assignments$all_nt_idxs, expected_nt))
    for (target in unique(pairs$grna_target)) {
        stopifnot(identical(object@grna_assignments$grna_group_idxs[[target]],
                            as.integer(unlist(expected_groups[[target]])) + 1L))
    }
    pairs$pass_qc <- TRUE
    list(object = object, inputs = inputs, expected = list(discovery = pairs))
}

prepare_case <- function(case, stop_before = NULL) {
    root <- Sys.getenv("SCEPTRE_BENCH_DATA_ROOT")
    if (!nzchar(root) || !dir.exists(root)) stop("Set SCEPTRE_BENCH_DATA_ROOT to the staged project root")
    switch(case$prepare$dataset,
           gasperini = prepare_gasperini(case, stop_before),
           replogle = prepare_replogle(case, stop_before),
           stop("No preparation adapter for ", case$prepare$dataset))
}
