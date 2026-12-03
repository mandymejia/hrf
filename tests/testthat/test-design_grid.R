test_that("design_grid equals make_design called once per model", {
  ev <- function(onset, duration) data.frame(onset = onset, duration = duration)
  cases <- list(
    blocks = list(EVs = list(a = ev(c(10, 60, 110), 12), b = ev(c(35, 85, 135), 12)), onsets = TRUE, offsets = TRUE),
    no_on_off = list(EVs = list(a = ev(c(10, 60, 110), 12)), onsets = FALSE, offsets = FALSE),
    zero_duration = list(EVs = list(a = ev(c(10, 40, 70), 0), b = ev(c(25, 90), 5)), onsets = FALSE, offsets = FALSE),
    onset_at_zero = list(EVs = list(a = ev(c(0, 60), 12)), onsets = TRUE, offsets = TRUE)
  )
  grid <- set_hrf_grid(generate_hrf_grid)
  models <- c(1, 33, nrow(grid))
  for (cs in cases) {
    for (TR in c(0.72, 2)) {
      nT <- round(180 / TR)
      dg <- suppressWarnings(design_grid(cs$EVs, nT, TR, grid, onset = cs$onsets, offset = cs$offsets))
      for (pp in models) {
        hp <- extract_hrf_params(grid, pp)
        ts <- get_taper_start(a1 = hp$a1, b1 = hp$b1, a2 = hp$a2, b2 = hp$b2, c = hp$c, TR = TR, deriv = 0)
        md <- suppressWarnings(make_design(cs$EVs, nT, TR, dHRF = 0, onset = cs$onsets, offset = cs$offsets,
                                           taper_start = ts, a1 = hp$a1, b1 = hp$b1, c = hp$c,
                                           a2 = hp$a2, b2 = hp$b2, verbose = FALSE)$design)
        expect_equal(as.vector(dg[, , pp]), as.vector(md), tolerance = 1e-10)
        expect_equal(dim(dg)[1:2], dim(md))
        expect_identical(attr(dg, "field_names"), colnames(md))
      }
    }
  }
})

test_that("create_all_design_matrices handles one-column designs and one-model grids", {
  ev <- data.frame(onset = 20, duration = 10)
  grid <- set_hrf_grid(generate_hrf_grid)
  one_col <- suppressWarnings(create_all_design_matrices(list(only = ev), 250, 0.72, grid, FALSE, FALSE, 0, 1))
  expect_equal(dim(one_col$array), c(250, 1, nrow(grid)))
  expect_identical(colnames(one_col$list[[1]]), "only")
  one_model <- suppressWarnings(create_all_design_matrices(list(only = ev), 250, 0.72, grid[5, , drop = FALSE], FALSE, FALSE, 0, 1))
  expect_equal(dim(one_model$array), c(250, 1, 1))
})

test_that("generate_hrf_grid(taper_c0) sets how the grid's c = 0 HRFs are tapered", {
  ev <- list(a = data.frame(onset = c(10, 100), duration = 20))
  wide <- function(...) generate_hrf_grid(a1_range = c(12, 12), b1_range = c(4, 4), c_vals = 0, peak2_time_max = Inf, ...)
  peak <- wide(); none <- wide(taper_c0 = "none")
  expect_identical(c(grid_taper_c0(peak), grid_taper_c0(none)), c("peak", "none"))
  hp <- extract_hrf_params(none, 1)
  ts <- get_taper_start(a1 = hp$a1, b1 = hp$b1, a2 = hp$a2, b2 = hp$b2, c = 0, TR = 0.72, deriv = 0)
  expect_false(is.null(ts))   # this wide c = 0 HRF hasn't settled by 30 s
  expect_null(get_taper_start(a1 = hp$a1, b1 = hp$b1, a2 = hp$a2, b2 = hp$b2, c = 0, TR = 0.72, deriv = 0, taper_c0 = "none"))
  md <- function(taper_start) suppressWarnings(make_design(ev, 250, 0.72, dHRF = 0, taper_start = taper_start, a1 = hp$a1,
                                                           b1 = hp$b1, c = 0, a2 = hp$a2, b2 = hp$b2, verbose = FALSE)$design)
  expect_equal(as.vector(suppressWarnings(design_grid(ev, 250, 0.72, peak))), as.vector(md(ts)), tolerance = 1e-10)
  expect_equal(as.vector(suppressWarnings(design_grid(ev, 250, 0.72, none))), as.vector(md(NULL)), tolerance = 1e-10)
})
