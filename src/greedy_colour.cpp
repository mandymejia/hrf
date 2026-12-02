#include <Rcpp.h>
#include <unordered_map>
#include <vector>
#include <cmath>

//' Greedy colouring of points: same-coloured points are more than
//' \code{separation} apart
//'
//' Visits points in \code{order} and gives each the smallest colour not used
//' by an already-coloured point within \code{separation} (found through a
//' cubic grid of cell side \code{separation}).
//'
//' @param xyz n x 3 coordinates.
//' @param separation Minimum distance between same-coloured points.
//' @param order 1-based visiting order (a permutation of 1..n).
//' @return Integer colours, 1..n_colours.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::IntegerVector greedy_colour(Rcpp::NumericMatrix xyz, double separation, Rcpp::IntegerVector order) {
  const int n = xyz.nrow();
  if (xyz.ncol() != 3) Rcpp::stop("xyz must have 3 columns");
  if (order.size() != n) Rcpp::stop("order must have one entry per point");
  double lo[3];
  for (int d = 0; d < 3; ++d) {
    lo[d] = R_PosInf;
    for (int i = 0; i < n; ++i) lo[d] = std::min(lo[d], xyz(i, d));
  }
  auto cell_of = [&](int i, int d) { return static_cast<long long>(std::floor((xyz(i, d) - lo[d]) / separation)); };
  auto key = [](long long a, long long b, long long c) { return (a * 1000003LL + b) * 1000003LL + c; };

  std::unordered_map<long long, std::vector<int>> cells;
  for (int i = 0; i < n; ++i) cells[key(cell_of(i, 0), cell_of(i, 1), cell_of(i, 2))].push_back(i);

  Rcpp::IntegerVector colours(n, 0);
  const double sep2 = separation * separation;
  std::vector<char> used;
  for (int k = 0; k < n; ++k) {
    const int v = order[k] - 1;
    if (v < 0 || v >= n) Rcpp::stop("order out of range");
    used.assign(used.size(), 0);
    const long long cx = cell_of(v, 0), cy = cell_of(v, 1), cz = cell_of(v, 2);
    for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) for (int dz = -1; dz <= 1; ++dz) {
      auto it = cells.find(key(cx + dx, cy + dy, cz + dz));
      if (it == cells.end()) continue;
      for (int u : it->second) {
        const int cu = colours[u];
        if (cu == 0) continue;
        double d2 = 0;
        for (int d = 0; d < 3; ++d) { const double diff = xyz(u, d) - xyz(v, d); d2 += diff * diff; }
        if (d2 <= sep2) {
          if (cu >= static_cast<int>(used.size())) used.resize(cu + 1, 0);
          used[cu] = 1;
        }
      }
    }
    int c = 1;
    while (c < static_cast<int>(used.size()) && used[c]) ++c;
    colours[v] = c;
  }
  return colours;
}
