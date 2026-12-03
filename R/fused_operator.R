# Fused load operator ("W") for load_bold_data.
#
# Resampling to `resamp_res` and smoothing (Workbench, via ciftiTools) are
# linear and use template geometry only (surfaces for cortex, the volume grid
# for subcortical voxels), so they equal one fixed sparse matrix per brain
# structure, whatever the settings. This file defines that operator (class
# "hrf_fused_operator"): how it is built (by probing the Workbench load path
# itself; see fused_operator_probe.R), how it is checked against a call's
# settings, and how it is applied in place of Workbench. The raw read is
# read_cifti_direct() (read_cifti_direct.R).

#' The load settings a fused operator reproduces
#'
#' @inheritParams load_bold_data
#' @return \code{list(structures, resamp_res, smoothing, surf_FWHM)},
#'   normalized so that two calls with the same effect compare
#'   \code{identical}: \code{surf_FWHM} is \code{NULL} without smoothing.
#' @keywords internal
fused_spec <- function(brainstructures, resamp_res, smoothing, surf_FWHM) {
  list(structures = fused_structures(brainstructures),
       resamp_res = if (is.null(resamp_res)) NULL else as.numeric(resamp_res),
       smoothing = isTRUE(smoothing),
       surf_FWHM = if (isTRUE(smoothing)) as.numeric(surf_FWHM) else NULL)
}

#' Brain structures as multiGLM interprets them
#' @param brainstructures \code{"left"}, \code{"right"}, \code{"subcortical"}
#'   (or abbreviations), \code{"both"} (cortex) or \code{"all"}.
#' @return Subset of \code{c("left", "right", "subcortical")}.
#' @keywords internal
normalize_brainstructures <- function(brainstructures) {
  if ("both" %in% brainstructures) brainstructures <- c("left", "right")
  if ("all" %in% brainstructures) brainstructures <- c("left", "right", "subcortical")
  fMRItools::match_input(brainstructures, c("left", "right", "subcortical"),
                         user_value_label = "brainstructures")
}

# xifti data names of the brain structures, by ciftiTools brainstructure name.
.xifti_structures <- c(left = "cortex_left", right = "cortex_right", subcortical = "subcort")

#' xifti data names of the structures in \code{brainstructures}
#' @inheritParams normalize_brainstructures
#' @return Subset of \code{c("cortex_left", "cortex_right", "subcort")}, in that order.
#' @keywords internal
fused_structures <- function(brainstructures) {
  unname(.xifti_structures[intersect(names(.xifti_structures), normalize_brainstructures(brainstructures))])
}

#' ciftiTools brainstructure names of xifti structures
#' @param structures xifti data names.
#' @keywords internal
brainstructure_names <- function(structures) names(.xifti_structures)[match(structures, .xifti_structures)]

#' Can the fused operator load these structures?
#' @inheritParams fused_spec
#' @return \code{TRUE}, or a string saying why not.
#' @keywords internal
fused_supports <- function(brainstructures) {
  if (!length(fused_structures(brainstructures))) return("no brain structure requested")
  TRUE
}

#' The settings an operator was built for
#'
#' Operators saved before \code{smoothing} and \code{structures} were recorded
#' were always built with smoothing, for both cortical hemispheres.
#'
#' @param op An operator.
#' @return As \code{fused_spec}.
#' @keywords internal
operator_spec <- function(op) {
  smoothing <- if (is.null(op$smoothing)) TRUE else op$smoothing
  list(structures = op$structures %||% op$hemis %||% names(op$W),
       resamp_res = if (is.null(op$resamp_res)) NULL else as.numeric(op$resamp_res),
       smoothing = smoothing,
       surf_FWHM = if (smoothing) as.numeric(op$surf_FWHM) else NULL)
}

#' Does loading leave this structure's data unchanged?
#'
#' Cortex changes with resampling or smoothing; subcortical voxels only with
#' smoothing (\code{load_bold_data} smooths them with \code{vol_FWHM = 3}).
#'
#' @param structure xifti data name.
#' @param spec From \code{fused_spec}.
#' @keywords internal
structure_is_identity <- function(structure, spec) {
  if (structure == "subcort") !spec$smoothing else is.null(spec$resamp_res) && !spec$smoothing
}

#' @export
print.hrf_fused_operator <- function(x, ...) {
  spec <- operator_spec(x)
  cat("Fused load operator (resample + smooth as one matrix per brain structure)\n")
  cat("  resamp_res:", if (is.null(spec$resamp_res)) "none (native mesh)" else spec$resamp_res, "\n")
  cat("  smoothing: ", if (spec$smoothing) paste0("surf_FWHM = ", spec$surf_FWHM, ", vol_FWHM = 3") else "none", "\n")
  for (s in spec$structures) {
    W <- x$W[[s]]
    cat(sprintf("  %-13s %s\n", paste0(s, ":"),
                if (is.null(W)) "identity" else sprintf("%d x %d, %d nonzeros", nrow(W), ncol(W), length(W@x))))
  }
  if (!is.null(x$build_info)) {
    b <- x$build_info
    sep <- b$separation
    cat(sprintf("  built in %.1f s; %s probe columns; separation %s%s\n", b$build_sec %||% NA_real_,
                b$n_probe_columns %||% 0,
                if (length(sep) && !all(is.na(sep))) paste(sprintf("%s %.1f mm", names(sep), sep), collapse = ", ") else "n/a",
                if (isTRUE(b$verified)) "; verified by two colourings" else ""))
  }
  invisible(x)
}

#' Load BOLD through a fused operator
#'
#' See the \code{fused_operator} argument of \code{\link{load_bold_data}}.
#' Signals \code{"hrf_cifti_unsupported"} (from \code{read_cifti_direct}) for
#' a file it cannot read directly.
#'
#' @inheritParams load_bold_data
#' @return The xifti \code{load_bold_data} would return without the operator.
#' @keywords internal
apply_fused_operator <- function(BOLD_file, brainstructures, resamp_res, smoothing, surf_FWHM, fused_operator) {
  op <- if (is.character(fused_operator)) read_fused_operator(fused_operator) else fused_operator
  want <- fused_spec(brainstructures, resamp_res, smoothing, surf_FWHM)
  have <- operator_spec(op)
  if (!identical(want, have)) {
    describe <- function(s) sprintf("structures = %s, resamp_res = %s, smoothing = %s, surf_FWHM = %s",
                                    paste(s$structures, collapse = "+"), format(s$resamp_res %||% "NULL"),
                                    s$smoothing, format(s$surf_FWHM %||% "NULL"))
    stop("`fused_operator` was built for ", describe(have), "; this call needs ", describe(want), ".")
  }
  raw <- read_cifti_direct(BOLD_file, operator_layout(op)[want$structures])
  BOLD_xii <- op$template_xii
  for (s in want$structures) {
    W <- op$W[[s]]
    BOLD_xii$data[[s]] <- if (is.null(W)) raw[[s]] else as.matrix(W %*% raw[[s]])
  }
  BOLD_xii
}

#' An operator's input layout (see \code{template_layout})
#'
#' Operators saved before subcortical support kept it as \code{input_vertices}.
#' @param op An operator.
#' @keywords internal
operator_layout <- function(op) op$layout %||% op$input_vertices

# Operators read from disk, keyed by normalized path (one read per R process).
.fused_operator_cache <- new.env(parent = emptyenv())

#' Read a fused operator from an .rds path, caching it for this R process
#'
#' @param path Path to an \code{.rds} written for \code{fused_operator}.
#' @return The operator.
#' @keywords internal
read_fused_operator <- function(path) {
  key <- normalizePath(path, mustWork = TRUE)
  if (is.null(.fused_operator_cache[[key]])) {
    op <- readRDS(key)
    missing <- setdiff(c("W", "template_xii"), names(op))
    if (is.null(operator_layout(op))) missing <- c(missing, "layout")
    if (length(missing)) stop("Fused operator at ", key, " is missing: ", paste(missing, collapse = ", "))
    .fused_operator_cache[[key]] <- op
  }
  .fused_operator_cache[[key]]
}

#' Build the fused load operator
#'
#' Measures, for each requested brain structure, the matrix \code{W} with
#' \code{load_bold_data(x) = W x} for these settings, by running the
#' Workbench load path of \code{\link{load_bold_data}} on probe CIFTIs whose
#' columns are unit impulses (see \code{probe_fused_operator}). A structure
#' the load leaves unchanged (no resampling or smoothing for cortex, no
#' smoothing for subcortical voxels) has the identity (\code{NULL}) and is
#' not probed.
#'
#' \code{W} is local: an input only reaches outputs within some reach (for
#' 10k resampling and 5 mm surface smoothing, 8.5 mm). Inputs further apart
#' than twice the reach can share one probe column, so a graph colouring
#' (Curtis-Powell-Reid sparse Jacobian estimation) needs hundreds of probe
#' columns instead of one per location. The reach is measured first, per
#' structure (\code{calibrate_reach}), unless \code{separation} is given. With
#' \code{verify}, a second, differently ordered colouring must give the same
#' \code{W} exactly; if a check fails, the build retries with a wider
#' separation.
#'
#' @param template_file A dense CIFTI with the subjects' structure (the same
#'   vertices and voxels); its data are not used.
#' @inheritParams load_bold_data
#' @param separation Minimum distance (mm; inflated template surface for
#'   cortex, volume coordinates for subcortical voxels) between inputs probed
#'   in the same column: one number, or one per probed structure (named).
#'   \code{NULL}: from each structure's measured reach, with a margin.
#' @param verify Build twice with different colourings and require equality.
#' @param n_processes R processes for probing.
#' @param max_attempts Builds to try, widening the separation by 1.5x after a
#'   failed check.
#' @return An \code{"hrf_fused_operator"}: \code{W} (sparse matrix per
#'   structure, or \code{NULL} for the identity), the settings
#'   (\code{structures}, \code{resamp_res}, \code{smoothing},
#'   \code{surf_FWHM}), \code{template_xii} (the output xifti with one zero
#'   column), \code{layout} (see \code{template_layout}), and
#'   \code{build_info}.
#' @keywords internal
build_fused_operator <- function(template_file, brainstructures = c("left", "right"), resamp_res = NULL,
                                 smoothing = TRUE, surf_FWHM = 5, separation = NULL, verify = TRUE,
                                 n_processes = 8L, max_attempts = 3L) {
  t0 <- Sys.time()
  supported <- fused_supports(brainstructures)
  if (!isTRUE(supported)) stop("The fused operator does not support ", supported, ".")
  spec <- fused_spec(brainstructures, resamp_res, smoothing, surf_FWHM)
  probed <- Filter(function(s) !structure_is_identity(s, spec), spec$structures)

  if (!length(probed)) {
    operator <- identity_operator(template_file, spec)
    operator$build_info <- list(separation = NULL, reach = NULL, verified = TRUE, n_probe_columns = 0,
                                attempts = 0L)
  } else {
    reach <- NULL
    if (is.null(separation)) {
      # The calibrated reach is a sample maximum: against operators built with a
      # wide separation it came within 6% of the true reach (10k/5k meshes,
      # native mesh, FWHM 2-10), so a 15% margin avoids a rebuild.
      reach <- calibrate_reach(template_file, spec)
      separation <- 2 * reach * 1.15 + 1
    }
    if (is.null(names(separation))) separation <- stats::setNames(rep_len(separation, length(probed)), probed)
    separation <- separation[probed]
    if (anyNA(separation)) stop("`separation` needs a value for each probed structure (", paste(probed, collapse = ", "), ")")
    seeds <- if (isTRUE(verify)) 1:2 else 1L
    operator <- NULL
    for (attempt in seq_len(max_attempts)) {
      failure <- tryCatch({
        per_seed <- probe_in_processes(template_file, spec, separation, seeds, n_processes)
        if (isTRUE(verify)) {
          diffs <- vapply(probed, function(s) max(abs(per_seed[[1]]$W[[s]] - per_seed[[2]]$W[[s]])), numeric(1))
          if (any(diffs != 0)) stop("colourings disagree (max |diff| ", max(diffs), ")")
        }
        operator <- per_seed[[1]]
        NULL
      }, hrf_probe_overlap = function(e) conditionMessage(e),
         error = function(e) if (grepl("colourings disagree", conditionMessage(e))) conditionMessage(e) else stop(e))
      if (is.null(failure)) break
      if (attempt == max_attempts) {
        stop("Fused operator build failed after ", max_attempts, " attempts (separation up to ",
             paste(sprintf("%s %.1f mm", names(separation), separation), collapse = ", "), "): ", failure)
      }
      separation <- separation * 1.5
    }
    operator$build_info <- list(separation = separation, reach = reach, verified = isTRUE(verify),
                                n_probe_columns = operator$n_probe_columns, attempts = attempt)
    operator$n_probe_columns <- NULL
  }
  operator$build_info$build_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  operator$build_info$ciftiTools <- as.character(utils::packageVersion("ciftiTools"))
  operator
}

#' The operator for a load that changes no structure
#'
#' @inheritParams build_fused_operator
#' @param spec From \code{fused_spec}.
#' @return Operator with identity (\code{NULL}) \code{W} for every structure.
#' @keywords internal
identity_operator <- function(template_file, spec) {
  template <- read_template(template_file, spec$structures)
  template$meta$cifti$misc$idx <- NULL  # added by reading one column; a full read has none
  new_fused_operator(W = stats::setNames(rep(list(NULL), length(spec$structures)), spec$structures), spec = spec,
                     template_xii = zero_template(template, spec$structures),
                     layout = template_layout(template, spec$structures))
}

#' Assemble an operator
#' @param W Named list of sparse matrices (or \code{NULL} for the identity).
#' @param spec From \code{fused_spec}.
#' @param template_xii Output xifti with one zero column per structure.
#' @param layout Input layout (\code{template_layout}).
#' @param ... Other fields.
#' @keywords internal
new_fused_operator <- function(W, spec, template_xii, layout, ...) {
  structure(c(list(W = W, structures = spec$structures, resamp_res = spec$resamp_res,
                   smoothing = spec$smoothing, surf_FWHM = spec$surf_FWHM, template_xii = template_xii,
                   layout = layout),
              list(...)),
            class = "hrf_fused_operator")
}

#' Read a template CIFTI's structure (first column only)
#' @inheritParams build_fused_operator
#' @param structures xifti data names.
#' @keywords internal
read_template <- function(template_file, structures) {
  ciftiTools::read_cifti(template_file, brainstructures = brainstructure_names(structures), idx = 1)
}

#' A xifti's data replaced by one zero column per structure (the output shell)
#' @param xii A xifti.
#' @inheritParams read_template
#' @keywords internal
zero_template <- function(xii, structures) {
  for (s in structures) xii$data[[s]] <- matrix(0, nrow(xii$data[[s]]), 1)
  xii
}

#' Where each structure's rows sit in a CIFTI (for \code{read_cifti_direct})
#'
#' @inheritParams zero_template
#' @return Named list: for each cortex, the 0-based surface vertex of each row
#'   (as the CIFTI XML lists them); for \code{subcort},
#'   \code{list(dims, index)}: the volume dimensions and the 1-based linear
#'   voxel index of each row (column-major, as \code{meta$subcort$mask}).
#' @keywords internal
template_layout <- function(xii, structures) {
  stats::setNames(lapply(structures, function(s) {
    if (s == "subcort") {
      mask <- xii$meta$subcort$mask
      return(list(dims = dim(mask), index = which(mask)))
    }
    mask <- xii$meta$cortex$medial_wall_mask[[brainstructure_names(s)]]
    if (is.null(mask)) seq_len(nrow(xii$data[[s]])) - 1L else which(mask) - 1L
  }), structures)
}

#' Prepare the fused operator for a fit_allHRFs run
#'
#' Resolves \code{fit_allHRFs}' \code{fused_operator} argument: \code{NULL} or
#' \code{FALSE} (load with Workbench); an operator or its path (checked
#' against the run's settings); or \code{TRUE} (build one for the run's
#' settings from the first subject file with a readable CIFTI header). A build
#' runs in a background process when \code{n_cores > 1} (unix), overlapping
#' the worker cluster's start-up. If the run's structures are not supported or
#' the build fails, the run loads with Workbench, with a warning.
#'
#' @inheritParams fit_allHRFs
#' @return \code{list(value, ready)}: \code{value} is what workers receive
#'   (\code{NULL}, an operator, or a path); \code{ready(cfg)} waits for a
#'   build and returns \code{cfg} with \code{fused_operator} set to what
#'   workers should use; \code{info()} reports \code{source} and
#'   \code{build_sec}.
#' @keywords internal
start_fused_operator <- function(fused_operator, BOLD, brainstructures, resamp_res, smoothing, surf_FWHM,
                                 work_dir, n_cores, verbose) {
  info <- new.env(parent = emptyenv())
  info$source <- "none"
  info$build_sec <- NA_real_
  done <- function(value, ready = function(cfg) cfg) {
    list(value = value, ready = ready, info = function() list(source = info$source, build_sec = info$build_sec))
  }
  if (is.null(fused_operator) || isFALSE(fused_operator)) return(done(NULL))

  if (!isTRUE(fused_operator)) {
    op <- if (is.character(fused_operator)) read_fused_operator(fused_operator) else fused_operator
    want <- fused_spec(brainstructures, resamp_res, smoothing, surf_FWHM)
    if (!identical(operator_spec(op), want)) {
      stop("`fused_operator` was built for different settings than this call (structures, resamp_res, ",
           "smoothing, surf_FWHM). Use `fused_operator = TRUE` to build one for this call.")
    }
    info$source <- if (is.character(fused_operator)) fused_operator else "supplied"
    return(done(fused_operator))
  }

  fall_back <- function(why) {
    warning("Not using the fused operator (", why, "); loading every subject with Workbench.", call. = FALSE)
    info$source <- "none"
    NULL
  }
  supported <- fused_supports(brainstructures)
  if (!isTRUE(supported)) return(done(fall_back(paste0("it does not support ", supported))))
  template_file <- Find(function(f) {
    is.character(f) && isTRUE(file.exists(f)) &&
      !inherits(tryCatch(read_cifti_direct(f, list()), error = function(e) e), "error")
  }, BOLD)
  if (is.null(template_file)) return(done(fall_back("no subject file has a readable CIFTI header")))

  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  operator_path <- file.path(work_dir, "fused_operator.rds")
  build_and_save <- function() {
    operator <- build_fused_operator(template_file, brainstructures = brainstructures, resamp_res = resamp_res,
                                     smoothing = smoothing, surf_FWHM = surf_FWHM,
                                     n_processes = min(8L, n_cores))
    saveRDS(operator, operator_path)
    operator$build_info
  }
  finish <- function(build_info, cfg) {
    failed <- if (is.null(build_info)) "the build process ended without a result"
              else if (inherits(build_info, "try-error")) conditionMessage(attr(build_info, "condition"))
              else if (inherits(build_info, "error")) conditionMessage(build_info)
    if (!is.null(failed)) {
      cfg$fused_operator <- fall_back(paste0("its build failed: ", failed))
      return(cfg)
    }
    info$build_sec <- build_info$build_sec
    info$source <- "built"
    if (verbose > 0) cat(sprintf("Built fused operator (%s probe columns%s) in %.1f sec\n",
                                 build_info$n_probe_columns,
                                 if (isTRUE(build_info$verified)) ", verified" else "", build_info$build_sec))
    cfg$fused_operator <- operator_path
    cfg
  }
  if (n_cores > 1 && .Platform$OS.type == "unix") {
    # Build in a background process while the worker cluster starts; the
    # subject loop calls ready() before dispatching.
    job <- parallel::mcparallel(build_and_save(), silent = TRUE)
    return(done(operator_path, ready = function(cfg) finish(parallel::mccollect(job)[[1]], cfg)))
  }
  build_info <- tryCatch(build_and_save(), error = function(e) e)
  done(operator_path, ready = function(cfg) finish(build_info, cfg))
}
