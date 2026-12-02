# Direct reader for the brain structures of a dense CIFTI file (no Workbench,
# no temporary files). Used by the fused load path (fused_operator.R).

#' Read brain structures straight from a dense CIFTI file
#'
#' A \code{dtseries.nii} is NIfTI-2: a 540-byte header, the CIFTI XML as a
#' header extension, then the data at \code{vox_offset}, grayordinates by
#' time with time varying fastest. Each brain model is one contiguous block
#' (its IndexOffset/IndexCount), read in one call. The values equal
#' \code{ciftiTools::read_cifti}'s (same bytes, same scaling), in its row
#' order: cortical vertices as the file lists them; subcortical voxels in
#' volume (column-major) order, as \code{xifti$meta$subcort$mask} lists them.
#'
#' Files this reader cannot handle (another data type, no CIFTI extension,
#' unexpected dimensions) or whose layout differs from \code{layout} signal
#' a condition of class \code{"hrf_cifti_unsupported"}, so the caller can load
#' that file another way.
#'
#' @param BOLD_file Path to a \code{.dtseries.nii}.
#' @param layout Named list by structure (see \code{template_layout}):
#'   \code{cortex_left} / \code{cortex_right}, the expected 0-based surface
#'   vertices in file order; \code{subcort}, \code{list(dims, index)}: the
#'   volume dimensions and the 1-based linear voxel index of each xifti row.
#'   An empty list only checks the header.
#' @return Named list of locations x time numeric matrices.
#' @keywords internal
read_cifti_direct <- function(BOLD_file, layout) {
  unsupported <- function(...) {
    stop(structure(class = c("hrf_cifti_unsupported", "error", "condition"),
                   list(message = paste0(BOLD_file, ": ", ...), call = NULL)))
  }
  if (!is.character(BOLD_file) || length(BOLD_file) != 1 || !file.exists(BOLD_file)) {
    unsupported("not a readable file path")
  }
  con <- file(BOLD_file, "rb")
  on.exit(close(con), add = TRUE)
  hdr <- readBin(con, "raw", 540)
  if (length(hdr) < 540) unsupported("shorter than a NIfTI-2 header")
  endian <- if (readBin(hdr[1:4], "integer", size = 4, endian = "little") == 540) "little" else "big"
  if (readBin(hdr[1:4], "integer", size = 4, endian = endian) != 540) unsupported("not a NIfTI-2 file")
  int16 <- function(at) readBin(hdr[at + 1:2], "integer", size = 2, endian = endian)
  int64 <- function(at) { w <- readBin(hdr[at + 1:8], "integer", size = 4, n = 2, endian = endian)
                          if (endian == "little") w[1] %% 2^32 + w[2] * 2^32 else w[2] %% 2^32 + w[1] * 2^32 }
  dbl <- function(at) readBin(hdr[at + 1:8], "double", size = 8, endian = endian)
  bytes <- c("16" = 4L, "64" = 8L)[as.character(int16(12))]  # float32, float64
  if (is.na(bytes)) unsupported("datatype ", int16(12), " (supported: 16 float32, 64 float64)")
  dims <- vapply(0:7, function(i) int64(16 + 8 * i), numeric(1))
  if (dims[1] != 6 || any(dims[2:5] != 1)) unsupported("unexpected dims ", paste(dims, collapse = " "))
  nT <- dims[6]
  slope <- dbl(176); inter <- dbl(184)
  vox_offset <- int64(168)

  ext <- readBin(con, "raw", 4)
  if (length(ext) < 4 || ext[1] == 0) unsupported("no CIFTI extension")
  esize <- readBin(con, "integer", size = 4, endian = endian)
  ecode <- readBin(con, "integer", size = 4, endian = endian)
  if (!length(ecode) || ecode != 32L) unsupported("first extension code ", ecode, ", expected 32 (CIFTI)")
  xml_bytes <- readBin(con, "raw", esize - 8)
  xml <- rawToChar(xml_bytes[xml_bytes != as.raw(0)])  # extension is NUL-padded

  read_rows <- function(offset, count) {
    seek(con, vox_offset + offset * nT * bytes)
    x <- readBin(con, "double", n = count * nT, size = bytes, endian = endian)
    if (length(x) != count * nT) unsupported("truncated data")
    if (slope != 0 && (slope != 1 || inter != 0)) x <- x * slope + inter
    t(matrix(x, nrow = nT, ncol = count))
  }
  model_numbers <- function(block, name) as.numeric(sub(paste0('.*', name, '="([0-9]+)".*'), "\\1", block))

  structures <- c(cortex_left = "CIFTI_STRUCTURE_CORTEX_LEFT", cortex_right = "CIFTI_STRUCTURE_CORTEX_RIGHT")
  out <- list()
  for (s in intersect(names(layout), names(structures))) {
    block <- regmatches(xml, regexpr(paste0("<BrainModel[^>]*", structures[[s]], "[^>]*>\\s*<VertexIndices>[^<]*"), xml))
    if (!length(block)) unsupported("no ", structures[[s]], " surface model")
    count <- model_numbers(block, "IndexCount")
    file_vertices <- scan(text = sub(".*<VertexIndices>", "", block), what = integer(), quiet = TRUE)
    if (count != length(layout[[s]]) || !identical(file_vertices, as.integer(layout[[s]]))) {
      unsupported(s, " vertices differ from the fused operator's")
    }
    out[[s]] <- read_rows(model_numbers(block, "IndexOffset"), count)
  }

  if (!is.null(layout$subcort)) {
    volume <- regmatches(xml, regexpr('<Volume VolumeDimensions="[0-9,]+"', xml))
    vol_dims <- as.integer(strsplit(sub('.*="([0-9,]+)"', "\\1", volume), ",")[[1]])
    if (!identical(vol_dims, as.integer(layout$subcort$dims))) unsupported("subcortical volume dimensions differ")
    blocks <- regmatches(xml, gregexpr('<BrainModel[^>]*CIFTI_MODEL_TYPE_VOXELS[^>]*>\\s*<VoxelIndicesIJK>[^<]*', xml))[[1]]
    if (!length(blocks)) unsupported("no subcortical voxel models")
    rows <- lapply(blocks, function(block) read_rows(model_numbers(block, "IndexOffset"), model_numbers(block, "IndexCount")))
    ijk <- matrix(scan(text = paste(sub(".*<VoxelIndicesIJK>", "", blocks), collapse = " "), what = integer(), quiet = TRUE),
                  ncol = 3, byrow = TRUE)
    file_index <- ijk[, 1] + ijk[, 2] * vol_dims[1] + ijk[, 3] * vol_dims[1] * vol_dims[2] + 1
    order <- match(layout$subcort$index, file_index)
    if (length(file_index) != length(layout$subcort$index) || anyNA(order)) {
      unsupported("subcortical voxels differ from the fused operator's")
    }
    out$subcort <- do.call(rbind, rows)[order, , drop = FALSE]
  }
  out
}
