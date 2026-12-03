# Collect per-subject results while fit_allHRFs' subject loop is still running.
#
# The main R process is idle during the parallel loop. A forked child reads
# each subject's saved result as soon as progress.txt reports it, in subject
# order, keeps the slim result (no design, no RSS) and adds the subject's RSS
# at its activated voxels into the regularize sums. Subject order makes the
# sums identical, bit for bit, to regularize_allHRFs summing them afterwards.
# The child only reads files (no Workbench, no temp files), so forking is safe.

#' Start collecting subject results in the background
#'
#' @param work_dir Directory the workers save \code{allhrf_subject_NNN.qs} to.
#' @param progress_file The loop's progress log (appended to across runs).
#' @param n_subjects Number of subjects in this run.
#' @param alpha Per-subject Bonferroni threshold (as create_activation_masks).
#' @param n_candidates Number of HRF models.
#' @param nthreads Decompression threads per file read.
#' @return A \code{parallel::mcparallel} job, or \code{NULL} where forking is
#'   unavailable (then fit_allHRFs reads results after the loop as before).
#' @keywords internal
start_result_stream <- function(work_dir, progress_file, n_subjects, alpha, n_candidates, nthreads) {
  if (.Platform$OS.type != "unix" || !isTRUE(getOption("hrf.stream_results", TRUE))) return(NULL)
  start_line <- if (file.exists(progress_file)) length(readLines(progress_file)) else 0L
  parallel::mcparallel(
    collect_results_in_order(work_dir, progress_file, start_line, n_subjects, alpha, n_candidates, nthreads),
    silent = TRUE)
}

#' Read subject results in order as the loop reports them
#'
#' @inheritParams start_result_stream
#' @param start_line Lines already in \code{progress_file} before this run.
#' @param poll_sec Wait between checks of \code{progress_file}.
#' @return \code{list(ok = TRUE, file, read_done_at)}: the collected
#'   \code{list(slim, masks, sum_rss, n_contributing)} saved with qs2 to
#'   \code{file} (multithreaded both ways, unlike returning ~4 GB through
#'   mccollect's pipe); or \code{list(ok = FALSE, reason)} if a subject did
#'   not succeed.
#' @keywords internal
collect_results_in_order <- function(work_dir, progress_file, start_line, n_subjects, alpha,
                                     n_candidates, nthreads, poll_sec = 0.2) {
  status <- rep(NA_character_, n_subjects)
  slim <- vector("list", n_subjects)
  masks <- NULL
  acc <- NULL
  next_i <- 1L
  while (next_i <= n_subjects) {
    lines <- if (file.exists(progress_file)) readLines(progress_file, warn = FALSE) else character()
    lines <- lines[seq_along(lines) > start_line]
    found <- regmatches(lines, regexec(" subj=([0-9]+) status=([A-Za-z]+)", lines))
    for (f in found) if (length(f) == 3) status[as.integer(f[2])] <- f[3]

    if (is.na(status[next_i])) { Sys.sleep(poll_sec); next }
    while (next_i <= n_subjects && !is.na(status[next_i])) {
      if (status[next_i] != "success") {
        return(list(ok = FALSE, reason = sprintf("subject %d status %s", next_i, status[next_i])))
      }
      obj <- load_object(file_path = file.path(work_dir, sprintf("allhrf_subject_%03d.qs", next_i)),
                         delete_after_load = FALSE, nthreads = nthreads)
      obj$design_3D <- NULL
      # The same per-subject mask create_activation_masks builds.
      pvals <- stats::p.adjust(as.vector(as.matrix(obj$working$glm_results$pvalF_xii)), method = "bonferroni")
      if (is.null(acc)) {
        masks <- matrix(NA, nrow = length(pvals), ncol = n_subjects)
        acc <- new_rss_accumulator(length(pvals), n_candidates)
      }
      masks[, next_i] <- pvals < alpha
      accumulate_subject_rss(acc, obj, masks[, next_i], next_i)
      slim[[next_i]] <- drop_subject_rss(obj)
      next_i <- next_i + 1L
    }
  }
  read_done_at <- Sys.time()
  # RAM-backed when available; this only hands the result to the parent.
  file <- tempfile("hrf_stream_", tmpdir = if (dir.exists("/dev/shm") && file.access("/dev/shm", 2) == 0) "/dev/shm" else tempdir(),
                   fileext = ".qs")
  qs2::qs_save(list(slim = slim, masks = masks, sum_rss = acc$sum_rss, n_contributing = acc$n_contributing),
               file, compress_level = 1, nthreads = nthreads)
  list(ok = TRUE, file = file, read_done_at = read_done_at, saved_at = Sys.time())
}

#' Finish a result stream
#'
#' @param job From \code{start_result_stream} (or \code{NULL}).
#' @param nthreads Decompression threads for reading the collected result.
#' @param loop_ok Whether every subject in the loop was saved; if not, the
#'   stream is stopped and discarded.
#' @return The stream's result if usable, else \code{NULL}.
#' @keywords internal
finish_result_stream <- function(job, loop_ok, nthreads = 8L) {
  if (is.null(job)) return(NULL)
  if (!loop_ok) {
    tools::pskill(job$pid)
    parallel::mccollect(job, wait = FALSE)
    return(NULL)
  }
  res <- parallel::mccollect(job)[[1]]
  if (inherits(res, "try-error") || !isTRUE(res$ok)) return(NULL)
  on.exit(unlink(res$file), add = TRUE)
  loaded_at <- Sys.time()
  out <- qs2::qs_read(res$file, nthreads = nthreads)
  out$timing <- c(reader_finished_before_collect_sec = as.numeric(loaded_at - res$read_done_at, units = "secs"),
                  save_sec = as.numeric(res$saved_at - res$read_done_at, units = "secs"),
                  load_sec = as.numeric(Sys.time() - loaded_at, units = "secs"))
  out
}
