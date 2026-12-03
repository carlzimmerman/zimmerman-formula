#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using Vec = std::vector<double>;
constexpr double outer = 10., share = 5.41;
double gaussian(double r) {
  return std::erf(r / std::sqrt(2.)) -
         std::sqrt(2. / std::acos(-1.)) * r * std::exp(-r * r / 2.);
}
// Deposit masses of affine segments from the initially labelled cold sheet.
double enclosed(const Vec &x, const Vec &w, double r) {
  double m = 0;
  for (size_t i = 0; i < w.size(); ++i) {
    double a = std::min(x[i], x[i + 1]), b = std::max(x[i], x[i + 1]);
    m +=
        w[i] * (b > a ? std::max(0., std::min(b, r) - std::max(a, -r)) / (b - a)
                      : double(std::abs(a) <= r));
  }
  return m;
}
struct Edge {
  double r;
  int q, d;
};
Edge find_edge(const Vec &x, int skip) {
  std::vector<Edge> edges;
  for (int i = skip; i + skip < int(x.size()); i += skip) {
    double l = x[i] * (x[i] - x[i - skip]), r = x[i] * (x[i + skip] - x[i]);
    if (l > 0 && r < 0)
      edges.push_back({std::abs(x[i]), i, 2});
    if (l < 0 && r > 0)
      edges.push_back({std::abs(x[i]), i, -2});
  }
  std::sort(edges.begin(), edges.end(),
            [](Edge a, Edge b) { return a.r > b.r; });
  int count = 1;
  for (auto e : edges) {
    if (e.r > std::abs(x.back()))
      continue;
    if (count == 5 && e.d == 2)
      return e;
    count += e.d;
  }
  return {0, 0, 0};
}
int main(int argc, char **argv) {
  if (argc != 8 && argc != 9)
    return 1;
  int n = std::atoi(argv[1]), nt = std::atoi(argv[3]),
      stride = std::atoi(argv[5]);
  double soft = std::atof(argv[2]), end = std::atof(argv[4]),
         fixed = std::atof(argv[6]);
  double dt = end / nt, dq = outer / n, s2 = soft * soft,
         target = std::atof(argv[7]);
  int m = n + 1;
  Vec x(m), v(m), bx(m), by(m), vx(m), vy(m), rb(m), ar(m), ax(m), ay(m),
      force(2 * m), rad(2 * m), w(2 * m), ws(n), bw(n);
  std::vector<int> ids(2 * m);
  std::iota(ids.begin(), ids.end(), 0);
  for (int i = 0; i < m; ++i) {
    x[i] = bx[i] = dq * i;
    if (i) {
      double wlo = i == 1 ? 0 : (i - .5) * dq;
      w[i] = gaussian(std::min(outer, (i + .5) * dq)) - gaussian(wlo);
      w[i + m] = w[i] / share;
      vy[i] = std::sqrt((1 + 1 / share) * gaussian(x[i]) / x[i]);
    }
    if (i < n) {
      ws[i] = gaussian((i + 1) * dq) - gaussian(i * dq);
      bw[i] = ws[i] / share;
    }
  }
  double potential;
  auto gravity = [&]() {
    for (int i = 0; i < m; ++i) {
      rad[i] = std::abs(x[i]);
      rad[i + m] = rb[i] = std::hypot(bx[i], by[i]);
    }
    std::sort(ids.begin(), ids.end(), [&](int i, int j) {
      return rad[i] < rad[j] || (rad[i] == rad[j] && i < j);
    });
    // Discrete Hamiltonian: pair potential -1/sqrt(max(r_i,r_j)^2+h^2).
    // Use equal half-field at coincident radii and include each shell's own
    // half-energy.
    double mu = 0;
    potential = 0.;
    for (int j = 0; j < 2 * m;) {
      int k = j + 1;
      double weight = w[ids[j]], r = rad[ids[j]];
      while (k < 2 * m && rad[ids[k]] == r) {
        weight += w[ids[k++]];
      }
      double smooth = std::sqrt(r * r + s2), inside = mu + .5 * weight;
      double fac = -inside / (smooth * smooth * smooth);
      potential -= weight * inside / smooth;
      for (int z = j; z < k; ++z)
        force[ids[z]] = fac;
      mu += weight;
      j = k;
    }
    for (int i = 0; i < m; ++i) {
      ar[i] = force[i] * x[i];
      ax[i] = force[i + m] * bx[i];
      ay[i] = force[i + m] * by[i];
    }
  };
  gravity();
  // Continuous-in-drift guard. A piecewise-linear inequality which holds at
  // both kick positions also holds at every intermediate drift position.
  const bool check_guard = argc == 9;
  const int split = int(std::lround(1.05 / dq));
  const int exterior = int(std::lround(1.125 / dq));
  double label_lo = 1., label_hi = 1.3;
  for (int it = 0; it < 50; ++it) {
    const double mid = (label_lo + label_hi) / 2;
    if (gaussian(mid) < target)
      label_lo = mid;
    else
      label_hi = mid;
  }
  const int target_cell = int(label_hi / dq);
  const double weight_fraction =
      (target - gaussian(target_cell * dq)) / ws[target_cell];
  double min_slope = 1e100, min_margin = 1e100, max_interior = 0,
         min_early = 1e100;
  int guard_steps = 0;
  std::puts(
      "t r3 q3 cold bary cold_fixed bary_fixed energy maxv dyadic_r3 fourth_r3 "
      "quarter_q3 node_mass foldcount_out foldcount_in outerfold cold_outer "
      "bary_outer fixed_streams mass_radius bary_at_target");
  for (int j = 0; j <= nt;) {
    int substep = (j * dt < 1.8 && j + 4 <= nt) ? 4 : 1;
    double hstep = dt * substep;
    double time = j * dt;
    if (check_guard && time <= 2.3 + 1e-12) {
      for (int k = split; k < n; ++k)
        min_slope = std::min(min_slope, (x[k + 1] - x[k]) / dq);
      if (time <= 2.270 + 1e-12) {
        const double target_position =
            x[target_cell] +
            weight_fraction * (x[target_cell + 1] - x[target_cell]);
        min_early = std::min(min_early, target_position - fixed);
      }
      if (time >= 2.245 - 1e-12) {
        double inner = 0;
        for (int k = 0; k <= split; ++k)
          inner = std::max(inner, std::abs(x[k]));
        min_margin = std::min(min_margin, x[exterior] - inner);
        max_interior = std::max(max_interior, inner);
        ++guard_steps;
      }
    }
    if (j % stride == 0 || j == nt) {
      auto e = find_edge(x, 1), f = find_edge(x, 2), g = find_edge(x, 4);
      double ke = 0, mv = 0, node = 0;
      for (int i = 0; i < m; ++i) {
        ke += .5 *
              (w[i] * v[i] * v[i] + w[i + m] * (vx[i] * vx[i] + vy[i] * vy[i]));
        mv = std::max({mv, std::abs(v[i]), std::hypot(vx[i], vy[i])});
        if (std::abs(x[i]) <= e.r)
          node += w[i];
      }
      // Independent crossing count on the complete signed-position map.
      // At a maximum choose a limiting regular point via nextafter on either
      // side.
      auto count = [&](double r) {
        int tot = 0;
        for (int i = 0; i < n; ++i)
          tot +=
              ((x[i] < r) != (x[i + 1] < r)) + ((x[i] < -r) != (x[i + 1] < -r));
        return tot;
      };
      double out = 0;
      for (int i = 1; i < n; ++i) {
        if ((x[i] - x[i - 1]) * x[i] > 0 && (x[i + 1] - x[i]) * x[i] < 0)
          out = std::max(out, std::abs(x[i]));
      }
      double l = 0, u = outer;
      for (int z = 0; z < 35; ++z) {
        double mid = .5 * (l + u);
        if (enclosed(x, ws, mid) < target)
          l = mid;
        else
          u = mid;
      }
      int co = e.r > 0 ? count(std::nextafter(e.r, INFINITY)) : 0;
      int ci = e.r > 0 ? count(std::nextafter(e.r, 0)) : 0;
      std::printf("%.12g %.13g %.13g %.13g %.13g %.13g %.13g %.13g %.13g %.13g "
                  "%.13g %.13g %.13g %d %d %.13g %.13g %.13g %d %.13g %.13g\n",
                  j * dt, e.r, dq * e.q, enclosed(x, ws, e.r),
                  enclosed(rb, bw, e.r), enclosed(x, ws, fixed),
                  enclosed(rb, bw, fixed), ke + potential, mv, f.r, g.r,
                  dq * g.q, node, co, ci, out, enclosed(x, ws, out),
                  enclosed(rb, bw, out), count(fixed), u, enclosed(rb, bw, u));
    }
    if (j == nt)
      break;
    for (int i = 0; i < m; ++i) {
      v[i] += .5 * hstep * ar[i];
      vx[i] += .5 * hstep * ax[i];
      vy[i] += .5 * hstep * ay[i];
      x[i] += hstep * v[i];
      bx[i] += hstep * vx[i];
      by[i] += hstep * vy[i];
    }
    gravity();
    for (int i = 0; i < m; ++i) {
      v[i] += .5 * hstep * ar[i];
      vx[i] += .5 * hstep * ax[i];
      vy[i] += .5 * hstep * ay[i];
    }
    j += substep;
  }
  if (check_guard)
    std::fprintf(stderr, "guard %.13g %.13g %.13g %.13g %.13g %.13g %d\n",
                 split * dq, exterior * dq, min_slope, min_margin, max_interior,
                 min_early, guard_steps);
}
