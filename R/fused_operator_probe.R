# Measuring a fused load operator by probing the Workbench load path.
#
# A probe is a CIFTI with the template's structure whose columns are unit
# impulses; running it through load_bold_data (Workbench, with the call's
# settings) returns one column of W per impulse. Inputs far enough apart share
# a column (graph colouring), and each response is attributed to the nearest
# input of its colour. Distances are in mm: on the inflated template surface
# for cortex, in volume coordinates for subcortical voxels. Structures are
# independent (Workbench resamples and smooths each on its own), so each has
# its own separation and colouring, and probe column k carries colour k of
# every structure. See build_fused_operator() for the overall build.

#' Template structure and input coordinates for probing
#'
#' @param template_file As for \code{build_fused_operator}.
#' @param spec From \code{fused_spec}.
#' @return \code{list(template, surfaces, input_xyz)}: the template xifti, the
#'   inflated surface per cortex (matching the template mesh), and the
#'   coordinates (mm) of each input row per structure.
#' @keywords internal
probe_geometry <- function(template_file, spec) {
  template <- read_template(template_file, spec$structures)
  surfaces <- list()
  input_xyz <- list()
  for (s in spec$structures) {
    if (s == "subcort") {
      input_xyz[[s]] <- voxel_xyz(template$meta$subcort)
      next
    }
    side <- brainstructure_names(s)
    mask <- template$meta$cortex$medial_wall_mask[[side]]
    n_mesh <- if (is.null(mask)) nrow(template$data[[s]]) else length(mask)
    surf <- ciftiTools::load_surf(side, "inflated")
    if (nrow(surf$vertices) != n_mesh) {
      stop("The template's ", s, " mesh has ", n_mesh, " vertices; the fused operator supports meshes matching ",
           "ciftiTools' template surfaces (", nrow(surf$vertices), ").")
    }
    surfaces[[s]] <- surf
    input_xyz[[s]] <- if (is.null(mask)) surf$vertices else surf$vertices[mask, , drop = FALSE]
  }
  list(template = template, surfaces = surfaces, input_xyz = input_xyz)
}

#' Coordinates (mm) of a xifti's subcortical voxels, in row order
#' @param subcort_meta \code{xifti$meta$subcort}.
#' @keywords internal
voxel_xyz <- function(subcort_meta) {
  ijk <- arrayInd(which(subcort_meta$mask), dim(subcort_meta$mask)) - 1  # 0-based, as the CIFTI transform expects
  trans <- subcort_meta$trans_mat
  sweep(ijk %*% t(trans[1:3, 1:3]), 2, trans[1:3, 4], "+")
}

#' Coordinates of the output rows of a probe response
#'
#' @param geometry From \code{probe_geometry}.
#' @param structure xifti data name.
#' @param response The probe's output xifti.
#' @inheritParams probe_geometry
#' @keywords internal
probe_output_xyz <- function(geometry, structure, response, spec) {
  if (structure == "subcort") {
    if (!identical(response$meta$subcort$mask, geometry$template$meta$subcort$mask)) {
      stop("The load changed the subcortical voxels")
    }
    return(geometry$input_xyz[[structure]])
  }
  side <- brainstructure_names(structure)
  surf <- geometry$surfaces[[structure]]
  if (!is.null(spec$resamp_res)) surf <- ciftiTools::resample_surf(surf, spec$resamp_res, side)
  mask <- response$meta$cortex$medial_wall_mask[[side]]
  xyz <- if (is.null(mask)) surf$vertices else surf$vertices[mask, , drop = FALSE]
  if (nrow(xyz) != nrow(response$data[[structure]])) {
    stop("Probe output for ", structure, " has ", nrow(response$data[[structure]]),
         " rows but its surface has ", nrow(xyz))
  }
  xyz
}

#' Run probe impulses through the Workbench load path
#'
#' @param geometry From \code{probe_geometry}.
#' @param impulses Named list (per structure) of inputs x columns matrices;
#'   structures without one get zeros.
#' @inheritParams probe_geometry
#' @return The output xifti of \code{load_bold_data}.
#' @keywords internal
run_probe <- function(geometry, impulses, spec) {
  n_cols <- max(vapply(impulses, ncol, integer(1)))
  probe <- geometry$template
  for (s in spec$structures) {
    m <- matrix(0, nrow(geometry$template$data[[s]]), n_cols)
    if (!is.null(impulses[[s]])) m[, seq_len(ncol(impulses[[s]]))] <- impulses[[s]]
    probe$data[[s]] <- m
  }
  # A dscalar template names each column; give the probe's columns names too.
  if (!is.null(probe$meta$cifti$names)) probe$meta$cifti$names <- paste0("probe_", seq_len(n_cols))
  probe_file <- tempfile(fileext = ".dtseries.nii")
  on.exit(unlink(probe_file), add = TRUE)
  ciftiTools::write_cifti(probe, probe_file, verbose = FALSE)
  invisible(utils::capture.output(
    out <- load_bold_data(probe_file, brainstructure_names(spec$structures), spec$resamp_res,
                          smoothing = spec$smoothing, surf_FWHM = spec$surf_FWHM %||% 5)$BOLD_xii
  ))
  out
}

#' Structures the load changes (the ones to probe)
#' @inheritParams probe_geometry
#' @keywords internal
probed_structures <- function(spec) Filter(function(s) !structure_is_identity(s, spec), spec$structures)

#' Impulse matrix: one column per colour in \code{columns}
#' @param colours Colour of each input.
#' @param columns Colours to probe, in column order.
#' @keywords internal
impulse_matrix <- function(colours, columns) {
  col <- match(colours, columns)
  m <- matrix(0, length(colours), length(columns))
  hit <- which(!is.na(col))
  m[cbind(hit, col[hit])] <- 1
  m
}

#' Squared Euclidean distances between the rows of two coordinate matrices
#' @param a,b n x 3 and m x 3.
#' @return n x m.
#' @keywords internal
squared_distances <- function(a, b) pmax(outer(rowSums(a^2), rowSums(b^2), "+") - 2 * tcrossprod(a, b), 0)

#' How far one input's response reaches, per structure, for these settings
#'
#' Probes \code{n_columns} colours of a colouring at spacing \code{S} (about a
#' thousand inputs spread over each structure) and returns the largest
#' distance from a responding output to its nearest input of the same column.
#' If that is not clearly below \code{S/2} the responses may have merged, so
#' \code{S} is doubled and the probe repeated. The estimate is a sample
#' maximum; the build's checks catch an input that reaches further.
#'
#' @inheritParams probe_geometry
#' @param seed Colouring seed.
#' @param n_columns Colours to probe.
#' @return Named reach in mm per probed structure.
#' @keywords internal
calibrate_reach <- function(template_file, spec, seed = 1L, n_columns = 128L) {
  geometry <- probe_geometry(template_file, spec)
  probed <- probed_structures(spec)
  S <- stats::setNames(rep(max(30, 10 * (spec$surf_FWHM %||% 0)), length(probed)), probed)
  reach <- stats::setNames(rep(NA_real_, length(probed)), probed)
  for (attempt in 1:5) {
    todo <- probed[is.na(reach)]
    if (!length(todo)) break
    colours <- lapply(stats::setNames(todo, todo), function(s) colour_inputs(geometry$input_xyz[[s]], S[[s]], seed))
    k <- min(n_columns, max(vapply(colours, max, integer(1))))
    response <- run_probe(geometry, lapply(colours, impulse_matrix, columns = seq_len(k)), spec)
    for (s in todo) {
      output_xyz <- probe_output_xyz(geometry, s, response, spec)
      r <- max(0, vapply(seq_len(k), function(cc) {
        rows <- which(response$data[[s]][, cc] != 0)
        sources <- which(colours[[s]] == cc)
        if (!length(rows) || !length(sources)) return(0)
        sqrt(max(matrixStats::rowMins(squared_distances(output_xyz[rows, , drop = FALSE],
                                                        geometry$input_xyz[[s]][sources, , drop = FALSE]))))
      }, numeric(1)))
      if (r < 0.4 * S[[s]]) reach[[s]] <- r else S[[s]] <- 2 * S[[s]]
    }
  }
  if (anyNA(reach)) stop("Could not measure the fused operator's reach for ", paste(probed[is.na(reach)], collapse = ", "))
  reach
}

#' Probe each colouring in chunks, possibly in separate R processes
#'
#' Each task is one (seed, chunk) pair: the colours \code{c} with
#' \code{(c - 1) \%\% n_chunks == chunk - 1}. Probe columns are independent
#' (the operator is linear), so chunks can be probed apart and their entries
#' combined. Separate processes each have their own tempdir (ciftiTools uses
#' fixed temp file names) and use the installed hrf and this session's
#' Workbench path; without an installed hrf, or with one process, the chunks
#' run in this process.
#'
#' @inheritParams build_fused_operator
#' @inheritParams probe_geometry
#' @param separation Named, per probed structure.
#' @param seeds Colouring seeds.
#' @return One operator (without \code{build_info}) per seed.
#' @keywords internal
probe_in_processes <- function(template_file, spec, separation, seeds, n_processes) {
  n_chunks <- max(1L, as.integer(n_processes) %/% length(seeds))
  tasks <- expand.grid(chunk = seq_len(n_chunks), seed = seeds)
  run_task <- function(k) {
    probe_fused_operator(template_file, spec, separation, seed = tasks$seed[k],
                         chunk = tasks$chunk[k], n_chunks = n_chunks)
  }
  pieces <- if (n_processes <= 1 || !nzchar(system.file(package = "hrf"))) {
    lapply(seq_len(nrow(tasks)), run_task)
  } else {
    # Its own port: fit_allHRFs may start its worker cluster (on the session's
    # default port, 11000-11999) while this build runs.
    cl <- NULL
    for (attempt in 1:10) {
      cl <- tryCatch(parallel::makeCluster(nrow(tasks), port = sample(20000:29999, 1)),
                     error = function(e) NULL)
      if (!is.null(cl)) break
    }
    if (is.null(cl)) stop("Could not start the processes for the fused operator build")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(wb_path) {
      ciftiTools::ciftiTools.setOption("wb_path", wb_path)
      invisible(NULL)
    }, ciftiTools::ciftiTools.getOption("wb_path"))
    results <- parallel::parLapply(cl, seq_len(nrow(tasks)), function(k, tasks, n_chunks, template_file,
                                                                     spec, separation) {
      tryCatch(utils::getFromNamespace("probe_fused_operator", "hrf")(
        template_file, spec, separation, seed = tasks$seed[k], chunk = tasks$chunk[k], n_chunks = n_chunks),
        error = function(e) e)
    }, tasks = tasks, n_chunks = n_chunks, template_file = template_file, spec = spec,
    separation = separation)
    for (r in results) if (inherits(r, "error")) stop(r)  # keeps the condition's class
    results
  }

  lapply(seeds, function(seed) {
    mine <- pieces[tasks$seed == seed]
    first <- mine[[1]]
    for (s in names(separation)) {
      first$W[[s]] <- Reduce(`+`, lapply(mine, function(p) p$W[[s]]))  # chunks cover disjoint columns
    }
    first$n_probe_columns <- sum(vapply(mine, function(p) p$n_probe_columns, numeric(1)))
    first
  })
}

#' One coloured probe of the Workbench load path
#'
#' @inheritParams build_fused_operator
#' @inheritParams probe_in_processes
#' @param seed Seeds the colourings' visiting order.
#' @param chunk,n_chunks Probe only the colours \code{c} with
#'   \code{(c - 1) \%\% n_chunks == chunk - 1} (default: all colours). The
#'   returned \code{W} then has entries only in those colours' columns.
#' @return Operator (without \code{build_info}) plus \code{n_probe_columns}.
#' @keywords internal
probe_fused_operator <- function(template_file, spec, separation, seed, chunk = 1L, n_chunks = 1L) {
  geometry <- probe_geometry(template_file, spec)
  probed <- names(separation)
  colours <- lapply(stats::setNames(probed, probed), function(s) {
    colour_inputs(geometry$input_xyz[[s]], separation[[s]], seed)
  })
  # This chunk's colours, numbered 1..k as probe columns.
  all_colours <- seq_len(max(vapply(colours, max, integer(1))))
  columns <- all_colours[(all_colours - 1L) %% n_chunks == chunk - 1L]
  response <- run_probe(geometry, lapply(colours, impulse_matrix, columns = columns), spec)

  W <- stats::setNames(rep(list(NULL), length(spec$structures)), spec$structures)
  for (s in probed) {
    output_xyz <- probe_output_xyz(geometry, s, response, spec)
    entries <- attribute_responses(response$data[[s]], match(colours[[s]], columns),
                                   geometry$input_xyz[[s]], output_xyz, separation[[s]])
    W[[s]] <- Matrix::sparseMatrix(i = entries$i, j = entries$j, x = entries$x,
                                   dims = c(nrow(output_xyz), length(colours[[s]])))
  }
  new_fused_operator(W = W, spec = spec, template_xii = zero_template(response, spec$structures),
                     layout = template_layout(geometry$template, spec$structures),
                     n_probe_columns = length(columns))
}

#' Greedy colouring: same-coloured points are more than `separation` apart
#'
#' Visits points in a seeded random order over a cubic grid of cell side
#' \code{separation} (points within \code{separation} share or neighbour a
#' cell) and gives each the smallest colour unused by its neighbours.
#'
#' @param xyz n x 3 coordinates.
#' @param separation Minimum distance between same-coloured points.
#' @param seed Seeds the visiting order.
#' @return Integer colours, 1..n_colours.
#' @keywords internal
colour_inputs <- function(xyz, separation, seed) {
  saved_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (!is.null(saved_seed)) assign(".Random.seed", saved_seed, envir = globalenv()), add = TRUE)
  set.seed(seed)
  greedy_colour(xyz, separation, sample(nrow(xyz)))
}

#' Attribute probe responses to their source inputs
#'
#' Signals \code{"hrf_probe_overlap"} if a response lies more than
#' \code{separation / 2} from every source of its column (the separation is
#' too small for these settings).
#'
#' @param response n_out x n_columns probe output.
#' @param colours Probe column of each input (\code{NA}: not probed).
#' @param input_xyz,output_xyz Coordinates, same space.
#' @param separation Minimum distance between same-coloured inputs.
#' @return data.frame(i, j, x) of operator entries.
#' @keywords internal
attribute_responses <- function(response, colours, input_xyz, output_xyz, separation) {
  out <- vector("list", ncol(response))
  for (cc in seq_len(ncol(response))) {
    rows <- which(response[, cc] != 0)
    sources <- which(colours == cc)
    if (!length(rows)) next
    if (!length(sources)) stop("Probe column ", cc, " responded but has no source input")
    d2 <- squared_distances(output_xyz[rows, , drop = FALSE], input_xyz[sources, , drop = FALSE])
    nearest <- max.col(-d2, ties.method = "first")
    if (any(sqrt(d2[cbind(seq_along(rows), nearest)]) > separation / 2)) {
      stop(structure(class = c("hrf_probe_overlap", "error", "condition"), list(
        message = paste0("a probe response lies over separation/2 (", format(separation / 2, digits = 3),
                         " mm) from every source"), call = NULL)))
    }
    out[[cc]] <- data.frame(i = rows, j = sources[nearest], x = response[rows, cc])
  }
  out <- Filter(Negate(is.null), out)
  if (!length(out)) return(data.frame(i = integer(), j = integer(), x = numeric()))
  do.call(rbind, out)
}
