#include "reader.hpp"
// Pyramid contour fit for tilted guards. Each level gets a reserved
// share of the candidate budget, including the 33-degree transition.
namespace ms::quadfit {
struct P {
  double x, y;
  P operator+(P b) const { return {x + b.x, y + b.y}; }
  P operator-(P b) const { return {x - b.x, y - b.y}; }
  P operator*(double t) const { return {x * t, y * t}; }
  P perp() const { return {-y, x}; }
  double dot(P b) const { return x * b.x + y * b.y; }
  double cross(P b) const { return x * b.y - y * b.x; }
  double sq() const { return dot(*this); }
  double len() const { return sqrt(sq()); }
  P unit() const { return *this * (1 / max(1e-9, len())); }
};
using Quad = array<P, 4>;
struct H {
  double a, b, c, d, e, f, g = 0, h = 0;
  P operator()(double x = 0, double y = 0) const {
    double z = 1 / (1 + g * x + h * y);
    return {(a * x + b * y + c) * z, (d * x + e * y + f) * z};
  }
  H turn() const { return {b, -a, c, e, -d, f, h, -g}; }
  H scale(double k) const {
    return {a * k, b * k, c, d * k, e * k, f, g * k, h * k};
  }
  H shift(double x, double y) const {
    double z = 1 / (1 + g * x + h * y);
    P p = (*this)(x, y);
    return {a * z, b * z, p.x, d * z, e * z, p.y, g * z, h * z};
  }
  Quad corners(double r) const {
    return {(*this)(-r, -r), (*this)(r, -r), (*this)(r, r), (*this)(-r, r)};
  }
};
inline H fromQuad(Quad q, double r) {
  P b = q[1] - q[2], d = q[3] - q[2], v = q[0] - q[1] + q[2] - q[3];
  double z = 1 / b.cross(d), g = v.cross(d) * z, h = b.cross(v) * z;
  P x = q[1] * (1 + g) - q[0], y = q[3] * (1 + h) - q[0];
  return H{x.x, y.x, q[0].x, x.y, y.y, q[0].y, g, h}.shift(.5, .5).scale(.5 /
                                                                         r);
}
struct Image {
  const uint8_t *data;
  int w, h, stride;
  int at(int x, int y) const { return data[ptrdiff_t(y) * stride + x]; }
  double operator()(P p) const {
    if (!(p.x >= 0 && p.x < w - 1 && p.y >= 0 && p.y < h - 1))
      return -1;
    double t = ms::Image{data, w, h, stride}({p.x, p.y});
    return isfinite(t) ? t : -1;
  }
};
template <int N> struct Normal {
  double a[N][N + 1]{};
  void add(const double (&v)[N], double r, double w = 1) {
    for (int i = 0; i < N; i++) {
      double q = w * v[i];
      for (int j = i; j < N; j++)
        a[i][j] += q * v[j];
      a[i][N] += q * r;
    }
  }
  bool solve(double (&x)[N], double damp = 1e-8) {
    for (int i = 0; i < N; i++) {
      a[i][i] += damp * (a[i][i] + 1);
      for (int j = i + 1; j < N; j++)
        a[j][i] = a[i][j];
    }
    for (int i = 0; i < N; i++) {
      if (!(a[i][i] > 1e-13))
        return false;
      for (int j = i + 1; j < N; j++) {
        double m = a[j][i] / a[i][i];
        for (int k = i + 1; k <= N; k++)
          a[j][k] -= a[i][k] * m;
      }
    }
    for (int i = N - 1; i >= 0; i--) {
      double t = a[i][N];
      for (int j = i + 1; j < N; j++)
        t -= a[i][j] * x[j];
      x[i] = t / a[i][i];
      if (!isfinite(x[i]))
        return false;
    }
    return true;
  }
};
int hull(P *pts, int n, P *out) {
  sort(pts, pts + n,
       [](P a, P b) { return a.x == b.x ? a.y < b.y : a.x < b.x; });
  int k = 0;
  for (int j : {0, 1}) {
    int start = k;
    for (int i = 0; i < n; i++) {
      P p = pts[j ? n - i - 1 : i];
      while (k >= start + 2 &&
             (out[k - 1] - out[k - 2]).cross(p - out[k - 2]) <= 0)
        k--;
      out[k++] = p;
    }
    k--;
  }
  return k;
}
bool quad(P *p, int n, Quad &q) {
  if (n < 4 || n > 96)
    return false;
  double best = 0;
  for (int i = 0; i < n - 3; i++)
    for (int j = i + 2; j < n - 1; j++) {
      double a = 0, b = 0;
      int u = i, v = j;
      auto d = p[j] - p[i];
      for (int k = i + 1; k < j; k++) {
        double x = (p[k] - p[i]).cross(d);
        if (x > a)
          a = x, u = k;
      }
      for (int k = j + 1; k < n; k++) {
        double x = d.cross(p[k] - p[i]);
        if (x > b)
          b = x, v = k;
      }
      if (a + b > best)
        best = a + b, q = {p[i], p[u], p[j], p[v]};
    }
  if (best < 60)
    return false;
  for (int i = 0; i < 4; i++) {
    P v = q[(i + 1) % 4] - q[i], d = q[(i + 3) % 4] - q[i];
    if (v.sq() < 9 || v.cross(d) < 3 * v.len())
      return false;
  }
  return true;
}
struct Line {
  P p, v;
  int votes = 0;
};
// Oriented normal searches form edge chains even when the initial convex
// support is inset. Two-point consensus rejects curves and interrupted rays.
#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_DET_NOINLINE __attribute__((noinline))
#else
#define CARACAL_DET_NOINLINE
#endif
CARACAL_DET_NOINLINE Line segmentBlurredRamp(Image im, P a, P b, double width,
                                             double reach) {
  P v = b - a, n = v.perp().unit();
  int count = clamp(int(v.len()), 12, 110);
  const double t_off = 0.25 / count;
  auto sample_avg = [&](P q) -> double {
    double s0 = im(q - v * t_off), s1 = im(q + v * t_off);
    if (s0 >= 0.0 && s1 >= 0.0)
      return 0.5 * (s0 + s1);
    return im(q);
  };
  constexpr double kWidths[3] = {3.0, 9.0, 21.0};
  for (double hw : kWidths) {
    if (hw > 0.46 * width)
      break;
    const double reach_w = max(reach, min(0.36 * width, 1.35 * hw + 2.0));
    const double du = max(0.5, 0.25 * hw);
    P hits[110];
    int m = 0;
    for (int j = 0; j < count; ++j) {
      const double x = (j + 0.5) / count;
      const P p = a + v * x;
      double best = 0.0, z = 0.0;
      for (double u = -reach_w; u <= reach_w + 0.01; u += du) {
        const double wv = sample_avg(p + n * (u - hw));
        const double kv = sample_avg(p + n * (u + hw));
        if (wv < 0.0 || kv < 0.0 || wv - kv < 20.0)
          continue;
        const double s = (wv - kv) / (wv + kv + 32.0) *
                         (1.0 - 0.18 * u * u / (reach_w * reach_w));
        if (s > best) {
          best = s;
          z = u;
        }
      }
      if (best < 0.115)
        continue;
      const double dc =
          sample_avg(p + n * (z - hw)) - sample_avg(p + n * (z + hw));
      const double wo = sample_avg(p + n * (z - 2.0 * hw));
      const double ko = sample_avg(p + n * (z + 2.0 * hw));
      if (wo >= 0.0 && ko >= 0.0 && (2.0 * dc - (wo - ko)) < 0.18 * dc)
        continue;
      double sum = 0.0, mass = 0.0;
      const double c_step = 0.16 * hw, p_half = 0.5 * hw;
      for (int u = -4; u <= 4; ++u) {
        const double r = z + c_step * u;
        const double wv = sample_avg(p + n * (r - p_half));
        const double kv = sample_avg(p + n * (r + p_half));
        if (wv < 0.0 || kv < 0.0)
          continue;
        const double t = max(0.0, wv - kv);
        sum += t;
        mass += t * r;
      }
      if (sum > 36.0)
        hits[m++] = {x, mass / sum};
    }
    int votes = 0;
    double a0 = 0.0, a1 = 0.0;
    const double inl_tol = max(0.62, 0.11 * hw);
    for (int j = 0; j < 48 && m >= 4; ++j) {
      P l = hits[(13 * j + 1) % m], r = hits[(7 * j + m / 2) % m];
      if (abs(l.x - r.x) < 0.24)
        continue;
      const double slope = (l.y - r.y) / (l.x - r.x), off = l.y - slope * l.x;
      int t = 0;
      for (int i = 0; i < m; ++i)
        t += abs(hits[i].y - off - slope * hits[i].x) < inl_tol;
      if (t > votes) {
        votes = t;
        a0 = off;
        a1 = slope;
      }
    }
    if (votes < max(4, count / 5))
      continue;
    const double irls_s = max(0.38, 0.08 * hw);
    for (int j = 0; j < 4; ++j) {
      Normal<2> eq;
      for (int i = 0; i < m; ++i) {
        auto p = hits[i];
        double z = (p.y - a0 - a1 * p.x) / irls_s;
        eq.add({1.0, p.x}, p.y, 1.0 / (1.0 + z * z));
      }
      double x[2];
      if (eq.solve(x)) {
        a0 = x[0];
        a1 = x[1];
      }
    }
    return {a + n * a0, v + n * a1, votes};
  }
  return {a, v, 0};
}
Line segment(Image im, P a, P b, double width, double reach) {
  P v = b - a, n = v.perp().unit();
  int count = clamp(int(v.len()), 12, 110);
  P hits[110];
  int m = 0;
  double step = clamp(width * .038, .52, 1.08);
  for (int j = 0; j < count; j++) {
    double x = (j + .5) / count;
    P p = a + v * x;
    double best = 0, z = 0;
    for (double u = -reach; u <= reach + .01; u += .5) {
      double w = im(p + n * (u - step)), k = im(p + n * (u + step));
      if (w < 0 || k < 0 || w - k < 15)
        continue;
      double s = (w - k) / (w + k + 32) * (1 - .25 * u * u / (reach * reach));
      if (s > best)
        best = s, z = u;
    }
    if (best < .125)
      continue;
    double sum = 0, mass = 0;
    for (int u = -4; u <= 4; u++) {
      double r = z + .25 * u;
      double w = im(p + n * (r - .5)), k = im(p + n * (r + .5));
      if (w < 0 || k < 0)
        continue;
      double t = max(0., w - k);
      sum += t;
      mass += t * r;
    }
    if (sum > 30)
      hits[m++] = {x, mass / sum};
  }
  int votes = 0;
  double a0 = 0, a1 = 0;
  for (int j = 0; j < 48 && m >= 4; j++) {
    P l = hits[(13 * j + 1) % m], r = hits[(7 * j + m / 2) % m];
    if (abs(l.x - r.x) < .24)
      continue;
    double slope = (l.y - r.y) / (l.x - r.x), off = l.y - slope * l.x;
    int t = 0;
    for (int i = 0; i < m; i++)
      t += abs(hits[i].y - off - slope * hits[i].x) < .62;
    if (t > votes)
      votes = t, a0 = off, a1 = slope;
  }
  if (votes < max(4, count / 5))
    return width >= 24.0 ? segmentBlurredRamp(im, a, b, width, reach)
                         : Line{a, v, 0};
  for (int j = 0; j < 4; j++) {
    Normal<2> eq;
    for (int i = 0; i < m; i++) {
      auto p = hits[i];
      double z = (p.y - a0 - a1 * p.x) / .38;
      eq.add({1., p.x}, p.y, 1 / (1 + z * z));
    }
    double x[2];
    if (eq.solve(x))
      a0 = x[0], a1 = x[1];
  }
  return {a + n * a0, v + n * a1, votes};
}
bool intersect(Line a, Line b, P &p) {
  double det = a.v.cross(b.v);
  if (abs(det) < 1e-6)
    return false;
  p = a.p + a.v * ((b.p - a.p).cross(b.v) / det);
  return true;
}
bool align(Image im, Quad &q) {
  Line side[4];
  int sides = 0;
  for (int i = 0; i < 4; i++) {
    P a = q[i], b = q[(i + 1) % 4];
    double w = abs((b - a).unit().cross(q[(i + 3) % 4] - a));
    side[i] = segment(im, a, b, w, clamp(.065 * w, 2.5, 6.));
    sides += side[i].votes > 0;
  }
  if (sides < 3)
    return false;
  // A U with a short or missing return. Cast longer normal rays along
  // the predicted fourth side and close at a consistent contrast transition.
  if (sides == 3)
    for (int i = 0; i < 4; i++)
      if (!side[i].votes) {
        double w = side[(i + 1) % 4].v.len();
        side[i] = segment(im, q[i], q[(i + 1) % 4], w, clamp(.17 * w, 4., 18.));
      }
  Quad out;
  for (int i = 0; i < 4; i++) {
    if (!intersect(side[i], side[(i + 3) % 4], out[i]) ||
        (out[i] - q[i]).len() > max(12., side[i].v.len() * .22))
      return false;
  }
  q = out;
  return true;
}
// A quiet strip can be narrower than a segmentation tile, especially on
// the foreshortened side. Trace individual horizontal dark runs before
// rejecting the frame. Components store only run endpoints for their hull.
struct Run {
  int parent, next, first, count;
  uint16_t x, end, y;
};
template <class Accept>
bool contours(Image im, Run *runs, int capacity, P *points, int threshold,
              Accept accept) {
  [[maybe_unused]] auto ink = [&](int value, int, int) { return value < threshold; };
  int first = 0, n = 0;
  auto root = [&](int i) {
    while (runs[i].parent != i) {
      runs[i].parent = runs[runs[i].parent].parent;
      i = runs[i].parent;
    }
    return i;
  };
  for (int y = 0; y < im.h; y++) {
    const auto *row = im.data + ptrdiff_t(y) * im.stride;
    int prev = first;
    first = n;
    for (int x = 0; x < im.w;) {
#if defined(CARACAL_WASM_SIMD128_ENABLED)
      x = wasm_ms_skip_ge_u8(row, x, im.w, uint8_t(threshold));
      if (x == im.w)
        break;
      int a = x++;
      x = wasm_ms_skip_lt_u8(row, x, im.w, uint8_t(threshold));
#else
      while (x < im.w && !ink(row[x], x, y))
        ++x;
      if (x == im.w)
        break;
      int a = x++;
      while (x < im.w && ink(row[x], x, y))
        ++x;
#endif
      if (n == capacity)
        return false;
      runs[n] = {n, -1, -1, x - a, uint16_t(a), uint16_t(x), uint16_t(y)};
      while (prev < first && runs[prev].end < a + (threshold > 100))
        ++prev;
      int r = n++;
      for (int j = prev; j < first && runs[j].x <= x - (threshold > 100); j++) {
        int k = root(j);
        if (k == r)
          continue;
        if (runs[r].count < runs[k].count)
          swap(r, k);
        runs[k].parent = r;
        runs[r].count += runs[k].count;
      }
    }
  }
  for (int i = 0; i < n; i++) {
    auto &c = runs[root(i)];
    runs[i].next = c.first;
    c.first = i;
  }
  int tried = 0;
  for (int i = 0; i < n; i++) {
    auto &r = runs[i];
    if (r.parent != i || r.count < 90 || r.count > 38000)
      continue;
    int k = 0;
    for (int j = r.first; j >= 0 && k < 8192; j = runs[j].next) {
      auto &u = runs[j];
      int left = u.x, right = u.end - 1;
      points[k++] = {double(left), double(u.y)};
      points[k++] = {double(right), double(u.y)};
    }
    if (k < 12 || k >= 8192)
      continue;
    P *hp = points + 8192;
    int m = hull(points, k, hp);
    Quad q;
    if (!quad(hp, m, q))
      continue;
    double area = (q[2] - q[0]).cross(q[3] - q[1]) * .5;
    if (area < 130 || r.count < .23 * area || (r.count > 1.13 * area))
      continue;
    if (accept(q))
      return true;
    if (++tried == 36)
      break;
  }
  return false;
}
struct Scratch {
  Run runs[18000];
  P points[24576];
};
static_assert(sizeof(Scratch) < 1024 * 1024);
bool detect(const Pyramid &p, const cms_config &cfg, void *scratch,
            cms_detection &out) {
  auto &w = *new (scratch) Scratch;
  // Cap total admit() calls across all pyramid levels to 108 so the 512-trial
  // union bound in reader.cpp stays unchanged, while reserving headroom for
  // coarser levels so fine-level clutter cannot starve larger tilted targets.
  constexpr int kMaxTrials = 108;
  int total_trials = 0;
  for (int lvl = 0; lvl < 3; lvl++) {
    auto src = p.im[lvl];
    if (src.w < 64 || src.h < 64)
      break;
    int coarser = 0;
    for (int k = lvl + 1; k < 3; k++)
      if (p.im[k].w >= 64 && p.im[k].h >= 64)
        coarser++;
    int trial_limit = kMaxTrials - coarser * 24;
    if (total_trials >= trial_limit)
      continue;
    int x0 = max(0, (src.w - 264) / 2), y0 = max(0, (src.h - 264) / 2);
    Image im{src.data + ptrdiff_t(y0) * src.stride + x0, min(src.w, 264),
             min(src.h, 264), src.stride};
    double scale = double(1 << lvl);
    auto accept = [&](Quad q) {
      if (total_trials >= trial_limit)
        return false;
      double area = (q[2] - q[0]).cross(q[3] - q[1]) * .5;
      if (area < 330 || area > 30000)
        return false;
      if (!align(im, q))
        return false;
      auto h = fromQuad(q, 5);
      if (!(abs(h.g) + abs(h.h) < .065))
        return false;
      double guard = 0;
      for (int i = 0; i < 4; i++, h = h.turn())
        for (int j = 0; j < 12; j++) {
          double x = (j - 5.5) * .82;
          double a = im(h(x, 5.24)), b = im(h(x, 4.57));
          if (min(a, b) >= 0)
            guard += a - b;
        }
      if (guard < 48 * 17)
        return false;
      int8_t y[64];
      double sum = 0, sq = 0;
      for (int i = 0; i < 64; i++) {
        double s = 0;
        int count = 0;
        for (int b = -2; b <= 2; b++)
          for (int a = -2; a <= 2; a++) {
            double v = im(h(i % 8 - 3.5 + a * .175, i / 8 - 3.5 + b * .175));
            if (v >= 0) {
              count++;
              s += v;
            }
          }
        y[i] = count < 6 ? 0 : clamp(int((s / count - 124) * 2.3), -110, 110);
        sum += abs(y[i]);
        sq += y[i] * y[i];
      }
      if (sum < 1450)
        return false;
      total_trials++;
      cms_score r;
      cms_coarse(y, cfg.print.backend, &r);
      if (!admit(y, r) || (r.state & 8) || r.best < .88 * sum ||
          r.best - r.next < .22 * sum)
        return false;
      U word = action(kMsRep[r.state / 16], r.state % 16);
      int errors = 0;
      for (int i = 0; i < 64; i++)
        errors += y[i] && ((word >> i) & 1) != unsigned(y[i] < 0);
      if (errors > 5)
        return false;
      cms_detection cand{};
      cand.confidence = r.best / sqrt(64 * sq);
      cand.id = r.state / 16;
      cand.band = 1;
      cand.mirrored = (r.state >> 2) & 1;
      for (int j = 0; j < (r.state & 3); j++)
        h = h.turn();
      if (cand.mirrored) {
        h.a = -h.a;
        h.d = -h.d;
        h.g = -h.g;
      }
      double size = coarseSide(cfg.print);
      if (!(1.0 - 0.5 * size * (abs(h.g) + abs(h.h)) > 1e-8))
        return false;
      auto corners = h.corners(size * .5);
      for (int i = 0; i < 4; i++) {
        cand.corners[i * 2] = (corners[i].x + x0 + .5) * scale - .5;
        cand.corners[i * 2 + 1] = (corners[i].y + y0 + .5) * scale - .5;
        if (!isfinite(cand.corners[i * 2]) || !isfinite(cand.corners[i * 2 + 1]))
          return false;
      }
      using V = array<double, 3>;
      double fx = cfg.fx / scale, fy = cfg.fy / scale;
      double cx = (cfg.cx + .5) / scale - .5 - x0;
      double cy = (cfg.cy + .5) / scale - .5 - y0;
      V x{(h.a - cx * h.g) / fx, (h.d - cy * h.g) / fy, h.g};
      V z{(h.b - cx * h.h) / fx, (h.e - cy * h.h) / fy, h.h};
      auto norm = [](V v) { return hypot(v[0], v[1], v[2]); };
      auto cross = [](V a, V b) {
        return V{a[1] * b[2] - b[1] * a[2], a[2] * b[0] - b[2] * a[0],
                 a[0] * b[1] - b[0] * a[1]};
      };
      auto dot = [](V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
      double nx = norm(x), nz = norm(z);
      if (!(isfinite(nx) && isfinite(nz) && nx > 1e-15 && nz > 1e-15))
        return false;
      for (int i = 0; i < 3; i++) {
        x[i] /= nx;
        z[i] /= nz;
      }
      V normal = cross(x, z);
      double nn = norm(normal);
      if (!(isfinite(nn) && nn > 1e-6))
        return false;
      for (int i = 0; i < 3; i++)
        normal[i] /= nn;
      z = cross(normal, x);
      double det_r = dot(x, cross(z, normal));
      if (!(isfinite(det_r) && abs(det_r - 1.0) < 1e-4))
        return false;
      double depth = 2 * cfg.side_m / (size * (nx + nz));
      double tx = ((h.c - cx) / fx) * depth;
      double ty = ((h.f - cy) / fy) * depth;
      if (!(isfinite(tx) && isfinite(ty) && isfinite(depth) && depth > 0))
        return false;
      cand.translation[0] = tx;
      cand.translation[1] = ty;
      cand.translation[2] = depth;
      for (int i = 0; i < 3; i++) {
        cand.rotation[i * 3] = x[i];
        cand.rotation[i * 3 + 1] = z[i];
        cand.rotation[i * 3 + 2] = normal[i];
      }
      out = cand;
      return true;
    };
    for (int t : {104, 118, 89}) {
      if (total_trials >= trial_limit)
        break;
      if (contours(im, w.runs, 18000, w.points, t, accept))
        return true;
    }
  }
  return false;
}
// Recover perspective only when a lattice has measurable anisotropy.
// Fit a homography in local lattice coordinates near the principal ray,
// where a cropped target can still support several saddle observations.
bool meshPose(const Pyramid &py, const cms_config &c, const Hit &hit,
              cms_detection &out, const ProjPatch *proj) {
  if (hit.band != 3 || hit.h.axis.sq() == 0)
    return false;
  auto a = hit.h.a, b = hit.h.b();
  if (abs(a.dot(b)) < .035 * a.len() * b.len() &&
      abs(a.len() - b.len()) < .035 * a.len())
    return false;
  int n = side(c.print);
  auto local = hit.h.scale(1. / n);
  auto d = ms::P{c.cx, c.cy} - local.o;
  double det = local.a.perp().dot(local.b());
  if (det < 2)
    return false;
  double u = round(d.perp().dot(local.b()) / det),
         v = round(local.a.perp().dot(d) / det);
  auto o = local(u, v);
  H h{local.a.x, local.b().x, o.x, local.a.y, local.b().y, o.y};
  if (proj && proj->valid) {
    const auto &ph = proj->h;
    const auto pb = ph.b();
    o = {ph.o.x, ph.o.y};
    u = proj->u;
    v = proj->v;
    h = H{ph.a.x + o.x * proj->gu, pb.x + o.x * proj->gv, o.x,
          ph.a.y + o.y * proj->gu, pb.y + o.y * proj->gv, o.y,
          proj->gu, proj->gv};
  }
  auto im = py.im[0];
  double corner = .115;
  int good = 0;
  for (int iter = 0; iter < 6; iter++) {
    Normal<8> eq;
    good = 0;
    for (int j = -3; j <= 3; j++)
      for (int i = -3; i <= 3; i++) {
        auto p = h(i, j);
        double z = 1 + h.g * i + h.h * j;
        if (z < .5)
          continue;
        auto x = (h(i + corner, j) - p), y = (h(i, j + corner) - p);
        if (!im.inside({p.x, p.y}, max(x.len(), y.len()) * 2.2))
          continue;
        auto measure = [&](P a, P b) {
          auto edge = [&](double f) {
            auto q = p + a * f;
            return im({q.x + b.x, q.y + b.y}) - im({q.x - b.x, q.y - b.y});
          };
          double delta = min(.85, 1.5 / a.len());
          double l = edge(-delta), m = edge(0), r = edge(delta);
          return P{clamp(-2 * delta * m / max(1., r - l), -delta, delta),
                   r - l};
        };
        auto ax = measure(x, y), ay = measure(y, x);
        if (!isfinite(ax.x + ay.x + ax.y + ay.y) || min(ax.y, ay.y) < 60)
          continue;
        P error = x * ax.x + y * ay.x;
        double w = min(1., min(ax.y, ay.y) / 220.) / (1 + .2 * error.sq());
        eq.add({double(i), double(j), 1, 0, 0, 0, -i * (p.x - o.x),
                -j * (p.x - o.x)},
               error.x * z, w);
        eq.add({0, 0, 0, double(i), double(j), 1, -i * (p.y - o.y),
                -j * (p.y - o.y)},
               error.y * z, w);
        good++;
      }
    double t[8];
    if (good < 8 || !eq.solve(t, 1.e-4))
      return false;
    h.a += t[0] + o.x * t[6];
    h.b += t[1] + o.x * t[7];
    h.c += t[2];
    h.d += t[3] + o.y * t[6];
    h.e += t[4] + o.y * t[7];
    h.f += t[5];
    h.g += t[6];
    h.h += t[7];
    if (abs(h.g) + abs(h.h) > .15)
      return false;
  }
  if (1 - h.g * u - h.h * v < .3)
    return false;
  h = h.shift(-u, -v);
  for (int j = 0; j < (hit.g & 3); j++)
    h = h.turn();
  if ((hit.g >> 2) & 1) {
    h.a = -h.a;
    h.d = -h.d;
    h.g = -h.g;
  }
  const double min_depth = 1.0 - 0.5 * n * (abs(h.g) + abs(h.h));
  if (!(min_depth > 1e-8))
    return false;
  using V = array<double, 3>;
  auto cross = [](V x, V y) {
    return V{x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2],
             x[0] * y[1] - x[1] * y[0]};
  };
  auto dot = [](V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  auto norm = [](V a) { return hypot(a[0], a[1], a[2]); };
  V x{(h.a - c.cx * h.g) / c.fx, (h.d - c.cy * h.g) / c.fy, h.g};
  V y{(h.b - c.cx * h.h) / c.fx, (h.e - c.cy * h.h) / c.fy, h.h};
  double nx = norm(x), ny = norm(y);
  if (!(isfinite(nx) && isfinite(ny) && nx > 0 && ny > 0 &&
        min(nx, ny) > .7 * max(nx, ny)))
    return false;
  for (int i = 0; i < 3; i++) {
    x[i] /= nx;
    y[i] /= ny;
  }
  V normal = cross(x, y);
  double nn = norm(normal);
  if (!(isfinite(nn) && nn > .8))
    return false;
  for (int i = 0; i < 3; i++)
    normal[i] /= nn;
  y = cross(normal, x);
  double det_r = dot(x, cross(y, normal));
  if (!(isfinite(det_r) && abs(det_r - 1.0) < 1e-4))
    return false;
  double z = 2 * c.side_m / (n * (nx + ny));
  double tx = ((h.c - c.cx) / c.fx) * z;
  double ty = ((h.f - c.cy) / c.fy) * z;
  if (!(isfinite(tx) && isfinite(ty) && isfinite(z) && z > 0))
    return false;
  auto q = h.corners(.5 * n);
  cms_detection cand = out;
  for (int i = 0; i < 4; i++) {
    if (!isfinite(q[i].x) || !isfinite(q[i].y))
      return false;
    cand.corners[2 * i] = q[i].x;
    cand.corners[2 * i + 1] = q[i].y;
  }
  for (int i = 0; i < 3; i++) {
    cand.rotation[3 * i] = x[i];
    cand.rotation[3 * i + 1] = y[i];
    cand.rotation[3 * i + 2] = normal[i];
  }
  cand.translation[0] = tx;
  cand.translation[1] = ty;
  cand.translation[2] = z;
  out = cand;
  return true;
}
} // namespace ms::quadfit
namespace ms {
bool projective(const Pyramid &p, const cms_config &c, void *s,
                cms_detection &out) {
  return quadfit::detect(p, c, s, out);
}
} // namespace ms
