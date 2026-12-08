# Build mirror.json: the list of sceptre functions pysceptre mirrors.
#
# Usage (from this folder):
#   Rscript build_mirror.R [api.json] [exceptions.json] [mirror.json]
#
# Inputs: the sceptre API snapshot (the `api` case of ../reference-results:
# exports, formals with deparsed defaults, and S4 methods) and the
# hand-written exceptions.json.
# Every R default is translated to a Python default rule by translate_default();
# a default with no rule stops the build until exceptions.json covers it.

args <- commandArgs(trailingOnly = TRUE)
here <- local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
})
exceptions_path <- if (length(args) >= 2) args[2] else file.path(here, "exceptions.json")
output_path <- if (length(args) >= 3) args[3] else file.path(here, "mirror.json")

`%||%` <- function(a, b) if (is.null(a)) b else a

ex <- jsonlite::fromJSON(exceptions_path, simplifyVector = FALSE)
snapshot_path <- if (length(args) >= 1) args[1] else file.path(here, ex$source$snapshot)
# The reference files' typed values, as plain R: character vectors, and lists.
plain <- function(x) {
  if (!is.list(x)) return(x)
  if (identical(x$type, "character")) return(unlist(x$values))
  if (identical(x$type, "list")) return(stats::setNames(lapply(x$values, plain), unlist(x$names)))
  lapply(x, plain)
}
snapshot <- plain(jsonlite::fromJSON(snapshot_path, simplifyVector = FALSE)$observation$value)

# --- R default -> Python default rule -----------------------------------------

literal <- function(e) {
  if (is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 2) {
    inner <- literal(e[[2]])
    if (!is.null(inner) && is.numeric(inner$value)) {
      inner$value <- -inner$value
      return(inner)
    }
    return(NULL)
  }
  if (is.atomic(e) && length(e) == 1 && !is.na(e)) {
    if (is.logical(e)) return(list(value = e, type = "logical"))
    if (is.character(e)) return(list(value = e, type = "character"))
    if (is.integer(e)) return(list(value = e, type = "integer"))
    if (is.double(e)) return(list(value = e, type = "double"))
  }
  NULL
}

is_empty_vector_call <- function(e) {
  is.call(e) && is.name(e[[1]]) &&
    as.character(e[[1]]) %in% c("character", "integer", "numeric", "double", "logical") &&
    (length(e) == 1 || (length(e) == 2 && identical(as.numeric(e[[2]]), 0)))
}

equals_rule <- function(value, type) {
  rule <- list(rule = "equals")
  rule["value"] <- list(value)
  if (type %in% c("integer", "double")) rule$type <- type
  rule
}

translate_default <- function(text) {
  if (identical(text, "")) return(list(rule = "required"))
  override <- ex$default_overrides[[text]]
  if (!is.null(override)) {
    rule <- override$default
    rule$note <- override$reason
    if (isTRUE(override$open)) rule$open <- TRUE
    return(rule)
  }
  e <- parse(text = text, keep.source = FALSE)[[1]]
  if (is.null(e)) return(equals_rule(NULL, "NULL"))
  lit <- literal(e)
  if (!is.null(lit)) return(equals_rule(lit$value, lit$type))
  if (is.call(e) && is.name(e[[1]])) {
    fn <- as.character(e[[1]])
    call_args <- as.list(e)[-1]
    if (fn == "c") {
      lits <- lapply(call_args, literal)
      if (length(lits) && !any(vapply(lits, is.null, logical(1)))) {
        types <- unique(vapply(lits, `[[`, "", "type"))
        return(list(rule = "sequence", value = lapply(lits, `[[`, "value"),
                    type = if (length(types) == 1) types else "mixed"))
      }
    }
    if (is_empty_vector_call(e)) {
      return(list(rule = "none_or_empty", container = "sequence"))
    }
    if (fn == "data.frame" && all(vapply(call_args, is_empty_vector_call, logical(1)))) {
      return(list(rule = "none_or_empty", container = "DataFrame",
                  columns = as.list(names(call_args) %||% character())))
    }
    if (fn == "tempdir" && length(call_args) == 0) {
      return(list(rule = "none",
                  note = "R's tempdir() is chosen at run time; Python uses None and picks a temporary directory at run time."))
    }
  }
  stop("No translation rule for R default `", text, "`; add it to default_overrides in exceptions.json")
}

# --- assemble functions ---------------------------------------------------------

planned <- ex$planned
planned_new <- names(Filter(function(p) isTRUE(p$new), planned$functions))
all_functions <- c(snapshot$exports, planned_new)

unknown <- setdiff(c(names(ex$functions), names(planned$functions)), all_functions)
if (length(unknown)) stop("exceptions.json names functions not in the snapshot: ", toString(unknown))

pairs_to_list <- function(pairs) {
  stats::setNames(lapply(pairs, `[[`, 2), vapply(pairs, `[[`, "", 1))
}

argument_exception <- function(fn, arg) {
  general <- ex$arguments[[arg]] %||% list()
  specific <- ex$arguments[[paste0(fn, ".", arg)]] %||% list()
  utils::modifyList(general, specific)
}

build_function <- function(fn) {
  fx <- ex$functions[[fn]] %||% list()
  pl <- planned$functions[[fn]]
  is_new <- isTRUE(pl$new)
  group <- if (is_new) planned$group else (fx$group %||% ex$default_group)
  status <- fx$status %||% pl$status %||% "port"
  current <- if (is_new) list() else snapshot$formals[[fn]]
  planned_formals <- if (!is.null(pl)) pairs_to_list(pl$formals) else NULL
  if (!is.null(planned_formals)) {
    dropped <- setdiff(names(current), names(planned_formals))
    if (length(dropped)) stop(fn, ": planned formals drop ", toString(dropped))
  }
  order <- names(planned_formals %||% current)

  r_arguments <- lapply(order, function(a) {
    ax <- argument_exception(fn, a)
    is_planned_arg <- !is.null(planned_formals) && !(a %in% names(current))
    a_status <- ax$status %||% "port"
    entry <- list(name = a)
    entry["r_default"] <- list(if (is_planned_arg) NULL else current[[a]])
    if (!is.null(planned_formals) && !identical(planned_formals[[a]], current[[a]])) {
      entry$r_default_planned <- planned_formals[[a]]
    }
    entry$status <- a_status
    entry$group <- ax$group %||% (if (is_planned_arg) planned$group else group)
    if (is_planned_arg || is_new) entry$planned <- TRUE
    if (a_status == "counterpart") entry$python_name <- ax$python_name
    if (a_status == "port") {
      entry$python_name <- a
      entry$python_default <- translate_default(current[[a]] %||% planned_formals[[a]])
    }
    if (!is.null(ax$reason)) entry$reason <- ax$reason
    entry
  })

  python_parameters <- list()
  check_arguments <- !isFALSE(fx$check_arguments) && status %in% c("port", "counterpart")
  if (check_arguments) {
    for (ra in r_arguments) {
      if (ra$status == "port") {
        p <- list(name = ra$python_name, default = ra$python_default, group = ra$group,
                  order_checked = TRUE, from_r = list(ra$name))
        if (isTRUE(ra$planned)) p$planned <- TRUE
        python_parameters[[length(python_parameters) + 1]] <- p
      } else if (ra$status == "counterpart") {
        target <- ra$python_name
        idx <- which(vapply(python_parameters, `[[`, "", "name") == target)
        if (length(idx)) {
          python_parameters[[idx]]$group <- min(python_parameters[[idx]]$group, ra$group)
          python_parameters[[idx]]$from_r <- c(python_parameters[[idx]]$from_r, list(ra$name))
        } else {
          cp <- ex$counterpart_parameters[[target]]
          if (is.null(cp)) stop("No counterpart_parameters entry for ", target)
          p <- list(name = target,
                    kind = if (identical(cp$default$rule, "var_keyword")) "var_keyword" else "parameter",
                    default = cp$default, group = ra$group, order_checked = FALSE,
                    from_r = list(ra$name))
          python_parameters[[length(python_parameters) + 1]] <- p
        }
      }
    }
    # A parameter whose R sources are all planned is planned too.
    python_parameters <- lapply(python_parameters, function(p) {
      srcs <- Filter(function(ra) ra$name %in% unlist(p$from_r), r_arguments)
      if (all(vapply(srcs, function(ra) isTRUE(ra$planned), logical(1)))) p$planned <- TRUE
      p
    })
  }

  entry <- list(r_name = fn, python_name = fx$python_name %||% fn, group = group, status = status)
  if (is_new || !is.null(pl)) entry$planned <- if (is_new) "new function, planned, not final" else "signature change planned, not final"
  if (!is.null(fx$reason %||% pl$reason)) entry$reason <- fx$reason %||% pl$reason
  if (!is.null(fx$note)) entry$note <- fx$note
  if (isTRUE(fx$open)) entry$open <- TRUE
  methods <- snapshot$methods[[fn]]
  if (!is.null(methods)) entry$s4_methods <- as.list(names(methods))
  entry$check_arguments <- check_arguments
  entry$r_arguments <- r_arguments
  entry$python_parameters <- python_parameters
  entry
}

functions <- lapply(all_functions, build_function)

# --- exceptions and open judgment calls ---------------------------------------

exceptions <- list()
for (f in functions) {
  if (f$status != "port") {
    exceptions[[length(exceptions) + 1]] <- list(
      item = f$r_name, kind = "function", status = f$status, group = f$group,
      python_name = if (f$status == "counterpart") f$python_name else NULL, reason = f$reason)
  }
}
seen <- character()
for (f in functions) for (ra in f$r_arguments) {
  key <- if (!is.null(ex$arguments[[paste0(f$r_name, ".", ra$name)]])) paste0(f$r_name, ".", ra$name) else ra$name
  if (key %in% seen || is.null(ex$arguments[[key]])) next
  seen <- c(seen, key)
  exceptions[[length(exceptions) + 1]] <- list(
    item = key, kind = "argument", status = ra$status, group = ra$group,
    python_name = ra$python_name, reason = ra$reason)
}
for (o in planned$other) {
  exceptions[[length(exceptions) + 1]] <- c(o[c("item", "status")], list(kind = "planned export", group = planned$group, reason = o$reason))
}
exceptions <- lapply(exceptions, function(x) Filter(Negate(is.null), x))

open_calls <- list()
add_open <- function(item, text) open_calls[[length(open_calls) + 1]] <<- list(item = item, note = text)
for (nm in names(ex$functions)) if (isTRUE(ex$functions[[nm]]$open)) {
  add_open(nm, paste(ex$functions[[nm]]$reason, ex$functions[[nm]]$note))
}
for (nm in names(ex$counterpart_parameters)) if (isTRUE(ex$counterpart_parameters[[nm]]$open)) {
  add_open(nm, paste(ex$counterpart_parameters[[nm]]$reason, ex$counterpart_parameters[[nm]]$note))
}
for (nm in names(ex$default_overrides)) if (isTRUE(ex$default_overrides[[nm]]$open)) {
  add_open(nm, ex$default_overrides[[nm]]$reason)
}
for (tn in ex$translation_notes) if (isTRUE(tn$open)) add_open(tn$item, tn$note)

mirror <- list(
  about = "Generated by build_mirror.R from the sceptre API snapshot and exceptions.json. Do not edit by hand.",
  source = c(ex$source, list(snapshot_md5 = unname(tools::md5sum(snapshot_path)))),
  planned_source = list(status = planned$status, source = planned$source, group = planned$group),
  groups = ex$groups,
  functions = functions,
  exceptions = exceptions,
  counterpart_parameters = ex$counterpart_parameters,
  open_judgment_calls = open_calls
)

json <- jsonlite::toJSON(mirror, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
writeLines(json, output_path)
counts <- table(vapply(functions, function(f) paste0("group ", f$group, " ", f$status), ""))
message("Wrote ", output_path, ": ", length(functions), " functions")
for (n in names(counts)) message("  ", n, ": ", counts[[n]])
