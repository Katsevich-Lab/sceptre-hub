# Time the public Cell Ranger import, then verify and reopen the output.
adapter <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
runtime <- file.path(dirname(adapter), "r-target.R")
source(runtime)
target <- load_target(commandArgs(TRUE))
case <- target$case
out <- target$out
root <- Sys.getenv("SCEPTRE_BENCH_DATA_ROOT")
stopifnot(nzchar(root), dir.exists(root))
manifest_sha <- NULL
if (is.null(case$manifest)) {
    batches <- case$batches
    batches$directory <- file.path(root, batches$directory)
} else {
    manifest_path <- file.path(root, case$manifest$path)
    manifest_sha <- sha256(manifest_path)
    stopifnot(identical(manifest_sha, case$manifest$sha256))
    batches <- read.delim(manifest_path, stringsAsFactors = FALSE)
}
stopifnot(nrow(batches) > 0L, all(dir.exists(batches$directory)))
files <- unlist(lapply(batches$directory, function(directory) {
    file.path(directory, c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
}))
input_hashes <- setNames(lapply(files, sha256), files)
if (!is.null(case$input_sha256)) {
    stopifnot(identical(unname(unlist(input_hashes)), unname(case$input_sha256)))
}

features <- read.delim(gzfile(file.path(batches$directory[[1L]], "features.tsv.gz")),
                       header = FALSE, quote = "", comment.char = "")
guide_ids <- features[[1L]][features[[3L]] == "CRISPR Guide Capture"]
guide_metadata <- data.frame(grna_id = guide_ids, grna_target = guide_ids)
backing_dir <- file.path(out, "counts")
disk_backed <- !identical(case$storage, "ram")
moi <- if (is.null(case$moi)) "low" else case$moi
start <- proc.time()[["elapsed"]]
object <- import_data_from_cellranger(
    directories = batches$directory, moi = moi, grna_target_data_frame = guide_metadata,
    use_ondisc = disk_backed, directory_to_write = backing_dir
)
seconds <- proc.time()[["elapsed"]] - start
jsonlite::write_json(list(import_seconds = seconds), file.path(out, "measurement.json"), auto_unbox = TRUE)

rna <- get_response_matrix(object)
guides <- get_grna_matrix(object)
cells <- get_cell_covariates(object)
stopifnot(nrow(cells) == sum(batches$cells), ncol(rna) == nrow(cells), ncol(guides) == nrow(cells),
          sum(cells$response_n_nonzero + cells$grna_n_nonzero) == sum(batches$nnz))
barcodes <- Map(function(directory, batch) {
    paste0(batch, ":", readLines(gzfile(file.path(directory, "barcodes.tsv.gz"))))
}, batches$directory, batches$batch)
observed <- data.frame(
    cell = unlist(barcodes, use.names = FALSE), batch = rep(batches$batch, batches$cells),
    rna_nnz = cells$response_n_nonzero, rna_umis = cells$response_n_umis,
    mito_fraction = cells$response_p_mito, guide_nnz = cells$grna_n_nonzero,
    guide_umis = cells$grna_n_umis,
    top_guide = ifelse(cells$grna_n_umis > 0, object@import_grna_assignment_info$max_grna, ""),
    top_guide_fraction = object@import_grna_assignment_info$max_grna_frac_umis
)
artifact <- "covariates.csv"
data.table::fwrite(observed, file.path(out, artifact))
if (!is.null(case$reference_covariates)) {
    previous_path <- file.path(root, case$reference_covariates)
    previous <- read.delim(gzfile(previous_path), stringsAsFactors = FALSE, quote = "\"",
                           colClasses = c(cell = "character", batch = "character", top_guide = "character"))
    stopifnot(isTRUE(all.equal(observed, previous, tolerance = 1e-10)))
} else {
    previous_path <- file.path(root, case$reference_screen$path)
    stopifnot(identical(sha256(previous_path), case$reference_screen$sha256))
    previous <- readRDS(previous_path)
    expected <- get_cell_covariates(previous)
    columns <- c("response_n_nonzero", "response_n_umis", "response_p_mito", "grna_n_nonzero", "grna_n_umis")
    for (column in columns) {
        comparison <- all.equal(as.double(cells[[column]]), as.double(expected[[column]]),
                                tolerance = if (column == "response_p_mito") 1e-10 else 0)
        if (!isTRUE(comparison)) stop("Covariate ", column, ": ", paste(comparison, collapse = "; "))
    }
    # A top-guide fraction is undefined when the cell has zero guide UMIs.
    # Keep the native values in the artifact and compare only defined entries.
    defined <- cells$grna_n_umis > 0
    actual <- object@import_grna_assignment_info
    reference <- previous@import_grna_assignment_info
    stopifnot(
        identical(as.character(actual$max_grna[defined]), as.character(reference$max_grna[defined])),
        isTRUE(all.equal(as.double(actual$max_grna_frac_umis[defined]),
                         as.double(reference$max_grna_frac_umis[defined]), tolerance = 1e-10))
    )
}

backing_hashes <- NULL
if (disk_backed) {
    write_ondisc_backed_sceptre_object(object, backing_dir)
    backing <- file.path(backing_dir, c("sceptre_object.rds", "gene.odm", "grna.odm"))
    reopened <- do.call(read_ondisc_backed_sceptre_object, as.list(backing))
    stopifnot(identical(dimnames(get_response_matrix(reopened)), dimnames(rna)),
              identical(dimnames(get_grna_matrix(reopened)), dimnames(guides)),
              identical(as.data.frame(get_cell_covariates(reopened)), as.data.frame(cells)))
    backing_hashes <- setNames(lapply(backing, sha256), basename(backing))
}
jsonlite::write_json(list(
    case = case$case, sceptre = target$version, source_commit = target$commit, native_sha256 = target$native,
    adapter_sha256 = sha256(adapter), runtime_sha256 = sha256(runtime),
    inputs = list(manifest_sha256 = manifest_sha, files = input_hashes,
                  comparison_file_sha256 = sha256(previous_path)),
    file_backed = disk_backed, backing = backing_hashes,
    response_dim = dim(rna), guide_dim = dim(guides), zero_guide_cells = sum(cells$grna_n_umis == 0),
    stages = list(list(stage = "import", seconds = seconds, cells = nrow(cells),
                      artifact = artifact, sha256 = sha256(file.path(out, artifact)))),
    session = capture.output(sessionInfo())
), file.path(out, "observation.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
