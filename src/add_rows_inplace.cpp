#include <Rcpp.h>

//' Add selected rows of a matrix into an accumulator, in place
//'
//' For each \code{k}, adds row \code{rows[k]} of \code{x} into row
//' \code{offset + rows[k]} of \code{acc}: one IEEE double addition per
//' element, the same arithmetic as
//' \code{acc[offset + rows, ] <- acc[offset + rows, ] + x[rows, ]}, without
//' allocating row subsets or binding hemispheres together. \code{acc} is
//' modified in place, so it must not be shared with any other R object.
//'
//' @param acc Accumulator matrix (modified).
//' @param x Matrix with the same number of columns.
//' @param rows 1-based rows of \code{x}.
//' @param offset Row offset of \code{x} within \code{acc}.
//' @keywords internal
// [[Rcpp::export]]
void add_rows_inplace(Rcpp::NumericMatrix acc, Rcpp::NumericMatrix x, Rcpp::IntegerVector rows, int offset) {
  if (acc.ncol() != x.ncol()) Rcpp::stop("acc and x differ in columns");
  const int n_col = x.ncol(), n_row_x = x.nrow(), n_row_acc = acc.nrow();
  for (int k = 0; k < rows.size(); ++k) {
    if (rows[k] < 1 || rows[k] > n_row_x || offset + rows[k] > n_row_acc) Rcpp::stop("row index out of range");
  }
  double* a = acc.begin();
  const double* b = x.begin();
  for (int j = 0; j < n_col; ++j) {
    double* a_col = a + static_cast<R_xlen_t>(j) * n_row_acc + offset;
    const double* b_col = b + static_cast<R_xlen_t>(j) * n_row_x;
    for (int k = 0; k < rows.size(); ++k) {
      const int i = rows[k] - 1;
      a_col[i] += b_col[i];
    }
  }
}
