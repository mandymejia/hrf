# The fused load path against the Workbench load path. Needs Connectome
# Workbench (ciftiTools' wb_path); builds are skipped on CRAN.

has_workbench <- function() {
  wb <- tryCatch(ciftiTools::ciftiTools.getOption("wb_path"), error = function(e) NULL)
  !is.null(wb) && nzchar(wb) && file.exists(wb)
}
example_file <- function(which) ciftiTools::ciftiTools.files()$cifti[[which]]
dtseries <- function() example_file("dtseries")      # cortex only, 32k
with_subcortex <- function() example_file("dscalar_ones")  # cortex + subcortical voxels

test_that("read_cifti_direct returns read_cifti's data exactly, subcortical order included", {
  skip_if_not(has_workbench())
  for (f in c(dtseries(), with_subcortex())) {
    xii <- suppressWarnings(ciftiTools::read_cifti(f, brainstructures = "all"))
    structures <- names(Filter(Negate(is.null), xii$data))
    raw <- read_cifti_direct(f, template_layout(xii, structures))
    for (s in structures) expect_identical(raw[[s]], xii$data[[s]])
  }
})

test_that("read_cifti_direct signals hrf_cifti_unsupported for files it cannot read", {
  empty <- tempfile(fileext = ".dtseries.nii")
  file.create(empty)
  expect_error(read_cifti_direct(empty, list(cortex_left = 0:9)), class = "hrf_cifti_unsupported")
  expect_error(read_cifti_direct(file.path(tempdir(), "none.dtseries.nii"), list()), class = "hrf_cifti_unsupported")
  skip_if_not(has_workbench())
  xii <- ciftiTools::read_cifti(dtseries(), brainstructures = "left")
  wrong <- template_layout(xii, "cortex_left")
  wrong$cortex_left <- wrong$cortex_left[-1]
  expect_error(read_cifti_direct(dtseries(), wrong), class = "hrf_cifti_unsupported")
})

test_that("fused_spec normalizes settings that load the same way", {
  expect_identical(fused_spec("both", NULL, FALSE, 5), fused_spec(c("left", "right"), NULL, FALSE, 10))
  expect_false(identical(fused_spec("left", 10000, TRUE, 5), fused_spec("left", 10000, TRUE, 6)))
  expect_identical(fused_spec("all", 1e4, TRUE, 5)$structures, c("cortex_left", "cortex_right", "subcort"))
  expect_true(isTRUE(fused_supports("all")))
  spec <- fused_spec("all", 1e4, FALSE, 5)
  expect_identical(probed_structures(spec), c("cortex_left", "cortex_right"))  # subcortex only changes with smoothing
})

test_that("an operator that changes nothing loads bit-identically", {
  skip_if_not(has_workbench())
  for (args in list(list(f = dtseries(), bs = c("left", "right")), list(f = with_subcortex(), bs = "all"))) {
    op <- build_fused_operator(args$f, brainstructures = args$bs, resamp_res = NULL, smoothing = FALSE, n_processes = 1)
    ref <- load_bold_data(args$f, args$bs, NULL, smoothing = FALSE)$BOLD_xii
    fused <- load_bold_data(args$f, args$bs, NULL, smoothing = FALSE, fused_operator = op)$BOLD_xii
    expect_identical(fused$data, ref$data)
    expect_identical(within(fused$meta, cifti$misc <- NULL), within(ref$meta, cifti$misc <- NULL))
  }
})

test_that("a built operator reproduces resample + smooth and rejects other settings", {
  skip_on_cran()
  skip_if_not(has_workbench())
  op <- build_fused_operator(dtseries(), brainstructures = "left", resamp_res = 4000, smoothing = TRUE,
                             surf_FWHM = 3, n_processes = 1)
  ref <- suppressWarnings(load_bold_data(dtseries(), "left", 4000, smoothing = TRUE, surf_FWHM = 3))$BOLD_xii
  fused <- load_bold_data(dtseries(), "left", 4000, smoothing = TRUE, surf_FWHM = 3, fused_operator = op)$BOLD_xii
  # Workbench writes float32 intermediates; W does not.
  expect_lt(max(abs(fused$data$cortex_left - ref$data$cortex_left)) / max(abs(ref$data$cortex_left)), 1e-5)
  expect_error(apply_fused_operator(dtseries(), "left", 4000, TRUE, 5, op), "built for")
})

test_that("a built operator reproduces subcortical volume smoothing", {
  skip_on_cran()
  skip_if_not(has_workbench())
  op <- build_fused_operator(with_subcortex(), brainstructures = "subcortical", resamp_res = NULL,
                             smoothing = TRUE, surf_FWHM = 5, n_processes = 1)
  expect_null(op$W$cortex_left)
  ref <- load_bold_data(with_subcortex(), "subcortical", NULL, smoothing = TRUE)$BOLD_xii
  fused <- load_bold_data(with_subcortex(), "subcortical", NULL, smoothing = TRUE, fused_operator = op)$BOLD_xii
  expect_lt(max(abs(fused$data$subcort - ref$data$subcort)) / max(abs(ref$data$subcort)), 1e-5)
})
