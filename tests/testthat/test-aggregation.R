# Aggregation across subjects: failed subjects and every fitted structure.

fake_subject <- function(rss_by_structure) {
  list(status = "success",
       glm_result = list(mGLM0s = lapply(rss_by_structure, function(r) list(RSS = r))))
}

test_that("RSS sums skip failed subjects and match mask columns by subject index", {
  set.seed(1)
  rss <- function() matrix(runif(5 * 3), 5)
  subjects <- list(fake_subject(list(cortexL = rss()[1:3, ], cortexR = rss()[1:2, ])),
                   list(status = "error", error = "unreadable file"),
                   fake_subject(list(cortexL = rss()[1:3, ], cortexR = rss()[1:2, ])))
  masks <- matrix(TRUE, 5, 2, dimnames = list(NULL, c("1", "3")))  # subjects 1 and 3 succeeded
  out <- sum_rss_across_subjects(subjects, masks, n_candidates = 3, verbose = 0)
  stacked <- function(s) rbind(s$glm_result$mGLM0s$cortexL$RSS, s$glm_result$mGLM0s$cortexR$RSS)
  expect_equal(out$sum_rss, stacked(subjects[[1]]) + stacked(subjects[[3]]))
  expect_equal(out$n_contributing, rep(2L, 5))
})

test_that("RSS sums include subcortical voxels after both cortices", {
  set.seed(2)
  subj <- fake_subject(list(cortexL = matrix(runif(6), 2), cortexR = matrix(runif(3), 1),
                            subcort = matrix(runif(9), 3)))
  masks <- matrix(c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE), ncol = 1)
  out <- sum_rss_across_subjects(list(subj), masks, n_candidates = 3, verbose = 0)
  all_rss <- with(subj$glm_result$mGLM0s, rbind(cortexL$RSS, cortexR$RSS, subcort$RSS))
  expect_equal(out$sum_rss, all_rss * as.vector(masks))
  expect_null(drop_subject_rss(subj)$glm_result$mGLM0s$subcort$RSS)
})

test_that("activation masks ignore subjects without a working fit", {
  pv <- function(p) list(status = "success", glm_results = list(pvalF_xii = matrix(p, ncol = 1)))
  working <- list(pv(c(1e-9, 0.9, 1e-9, 1e-9)), NULL, pv(c(1e-9, 1e-9, 0.9, 1e-9)))
  masks <- suppressWarnings(create_activation_masks(working, alpha = 0.05, min_active_subjects = 1, verbose = 0))
  expect_identical(colnames(masks$masks), c("1", "3"))
  expect_equal(masks$n_subjects, 2)
})
