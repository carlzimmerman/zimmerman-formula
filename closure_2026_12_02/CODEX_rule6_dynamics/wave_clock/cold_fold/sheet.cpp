#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

// Dimensionless G=M_c=R_gaussian=1. Signed cold radii and planar baryon
// coordinates represent isotropically distributed shell orbital planes.
using Vec = std::vector<double>;
constexpr double box = 10., ratio = 5.41;
double cmass(double r) {
  return std::erf(r / std::sqrt(2.)) -
         std::sqrt(2. / std::acos(-1.)) * r * std::exp(-r * r / 2);
}

struct RadialGrid {
  int n;
  double h;
  Vec c, b, force, phi, temp;
  explicit RadialGrid(int bins)
      : n(bins), h(box / n), c(n + 1), b(n + 1), force(n + 1), phi(n + 1),
        temp(n + 2) {}
  // Accumulate exact mass in grid intervals for a sheet with affine signed
  // positions and uniform mass per initial-label interval. Long intervals
  // spanning many cells enter via a prefix-difference array.
  void span(Vec &mass, double l, double r, double value) {
    if (r < l)
      std::swap(r, l);
    if (r - l < 1e-11 * h) {
      mass[std::min(n - 1, int((r + l) / (2 * h)))] += value;
      return;
    }
    int first = std::min(n - 1, int(l / h)), last = std::min(n - 1, int(r / h));
    if (first == last) {
      mass[first] += value;
      return;
    }
    double slope = value / (r - l);
    mass[first] += slope * ((first + 1) * h - l);
    mass[last] += slope * (r - last * h);
    if (last > first + 1) {
      temp[first + 1] += slope * h;
      temp[last] -= slope * h;
    }
  }
  void sheet(Vec &mass, const Vec &signed_r, const Vec &weight) {
    std::fill(mass.begin(), mass.end(), 0.);
    std::fill(temp.begin(), temp.end(), 0.);
    for (size_t i = 0; i < weight.size(); ++i) {
      double l = signed_r[i], r = signed_r[i + 1];
      if (l * r < 0) {
        double a = std::abs(l), b = std::abs(r);
        span(mass, 0, a, weight[i] * a / (a + b));
        span(mass, 0, b, weight[i] * b / (a + b));
      } else
        span(mass, std::abs(l), std::abs(r), weight[i]);
    }
    double prefix = 0, cdf = 0;
    for (int j = 0; j < n; ++j) {
      prefix += temp[j];
      double cell = mass[j] + prefix;
      mass[j] = cdf;
      cdf += cell;
    }
    mass[n] = cdf;
  }
  void solve(const Vec &x, const Vec &rb, const Vec &weight, const Vec &bw) {
    sheet(c, x, weight);
    sheet(b, rb, bw);
    force[0] = 0;
    for (int j = 1; j <= n; ++j) {
      double r = j * h;
      force[j] = (c[j] + b[j]) / (r * r);
    }
  }
  double at(const Vec &a, double r) const {
    double u = std::min(r / h, n - 1e-10);
    int j = int(u);
    return a[j] + (u - j) * (a[j + 1] - a[j]);
  }
  void potential() {
    phi[n] = -(b[n] + c[n]) / box;
    for (int j = n - 1; j >= 0; --j)
      phi[j] = phi[j + 1] - .5 * h * (force[j] + force[j + 1]);
  }
};
// Solve the two signed preimage equations on every affine segment and push
// its mass into the interval [-r,r], independently of gravity-grid deposition.
double enclosed(const Vec &x, const Vec &wt, double r) {
  double total = 0;
  for (size_t i = 0; i < wt.size(); ++i) {
    double l = std::min(x[i], x[i + 1]), u = std::max(x[i], x[i + 1]);
    double span = u - l;
    total += wt[i] *
             (span > 0 ? std::max(0., std::min(u, r) - std::max(l, -r)) / span
                       : double(std::abs(l) <= r));
  }
  return total;
}

struct Edge {
  double radius;
  int index, change;
};
std::array<double, 3> fold(const Vec &x) {
  std::vector<Edge> edges;
  for (int i = 1; i < int(x.size()) - 1; ++i) {
    double left = (x[i] - x[i - 1]) * x[i], right = (x[i + 1] - x[i]) * x[i];
    if (left > 0 && right < 0)
      edges.push_back({std::abs(x[i]), i, 2});
    if (left < 0 && right > 0)
      edges.push_back({std::abs(x[i]), i, -2});
  }
  std::sort(edges.begin(), edges.end(),
            [](Edge a, Edge b) { return a.radius > b.radius; });
  int count = 1;
  for (auto e : edges) {
    if (e.radius > std::abs(x.back()))
      continue;
    if (count == 5 && e.change == 2)
      return {e.radius, double(e.index), double(edges.size())};
    count += e.change;
  }
  return {0., 0., double(edges.size())};
}

int main(int argc, char **argv) {
  if (argc != 7)
    return 1;
  int n = std::atoi(argv[1]), nq = std::atoi(argv[2]),
      steps = std::atoi(argv[3]);
  double end = std::atof(argv[4]);
  int stride = std::atoi(argv[5]);
  RadialGrid grid(n);
  double dt = end / steps, dq = box / nq;
  Vec x(nq + 1), v(nq + 1), bx(nq + 1), by(nq + 1), bvx(nq + 1), bvy(nq + 1),
      rb(nq + 1), ax(nq + 1), ay(nq + 1), ar(nq + 1), wt(nq), bw(nq);
  for (int i = 0; i <= nq; ++i) {
    x[i] = bx[i] = rb[i] = dq * i;
    if (i)
      bvy[i] = std::sqrt((1 + 1 / ratio) * cmass(x[i]) / x[i]);
    if (i < nq) {
      wt[i] = cmass((i + 1) * dq) - cmass(i * dq);
      bw[i] = wt[i] / ratio;
    }
  }
  auto gravity = [&]() {
    for (int i = 0; i <= nq; ++i)
      rb[i] = std::hypot(bx[i], by[i]);
    grid.solve(x, rb, wt, bw);
    for (int i = 0; i <= nq; ++i) {
      ar[i] = -std::copysign(grid.at(grid.force, std::abs(x[i])), x[i]);
      double f = rb[i] > 0 ? -grid.at(grid.force, rb[i]) / rb[i] : 0;
      ax[i] = f * bx[i];
      ay[i] = f * by[i];
    }
  };
  gravity();
  std::puts("t r3 q3 cold bary cold_fixed bary_fixed energy total_c total_b "
            "maxv edge_count r3_gridmass outerfold cold_outer fixed_streams");
  for (int s = 0; s <= steps; ++s) {
    if (s % stride == 0 || s == steps) {
      auto ed = fold(x);
      double r = ed[0], en = 0, mv = 0;
      grid.potential();
      for (int i = 0; i < nq; ++i) {
        double vel2 = (v[i] * v[i] + v[i] * v[i + 1] + v[i + 1] * v[i + 1]) / 3;
        double bv2 =
            (bvx[i] * bvx[i] + bvx[i] * bvx[i + 1] + bvx[i + 1] * bvx[i + 1] +
             bvy[i] * bvy[i] + bvy[i] * bvy[i + 1] + bvy[i + 1] * bvy[i + 1]) /
            3;
        en += .5 * (wt[i] * vel2 + bw[i] * bv2);
        mv = std::max({mv, std::abs(v[i]), std::hypot(bvx[i], bvy[i])});
      }
      for (int j = 0; j < n; ++j)
        en += .25 * (grid.phi[j] + grid.phi[j + 1]) *
              (grid.c[j + 1] - grid.c[j] + grid.b[j + 1] - grid.b[j]);
      // The native benchmark radius is used only for reporting.
      double fixed = std::atof(argv[6]);
      double largest = 0.;
      int fixed_count = 0;
      for (int i = 0; i < nq; ++i) {
        if (i > 0 && (x[i] - x[i - 1]) * x[i] > 0 &&
            (x[i + 1] - x[i]) * x[i] < 0)
          largest = std::max(largest, std::abs(x[i]));
        fixed_count += ((x[i] < fixed) != (x[i + 1] < fixed)) +
                       ((x[i] < -fixed) != (x[i + 1] < -fixed));
      }
      std::printf("%.12g %.13g %.13g %.13g %.13g %.13g %.13g %.13g %.13g %.13g "
                  "%.13g %.0f %.13g %.13g %.13g %d\n",
                  s * dt, r, ed[1] * dq, enclosed(x, wt, r),
                  enclosed(rb, bw, r), enclosed(x, wt, fixed),
                  enclosed(rb, bw, fixed), en, grid.c[n], grid.b[n], mv, ed[2],
                  grid.at(grid.c, r), largest, enclosed(x, wt, largest),
                  fixed_count);
    }
    if (s == steps)
      break;
    for (int i = 0; i <= nq; ++i) {
      v[i] += .5 * dt * ar[i];
      bvx[i] += .5 * dt * ax[i];
      bvy[i] += .5 * dt * ay[i];
      x[i] += dt * v[i];
      bx[i] += dt * bvx[i];
      by[i] += dt * bvy[i];
    }
    gravity();
    for (int i = 0; i <= nq; ++i) {
      v[i] += .5 * dt * ar[i];
      bvx[i] += .5 * dt * ax[i];
      bvy[i] += .5 * dt * ay[i];
    }
  }
}
