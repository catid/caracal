#include "internal.hpp"
namespace caracal {
namespace {
// Pixel-integrated edge model. The table includes a Gaussian approximation
// to the pixel aperture. The fit estimates its effective width from the data.
struct Kernel {
  float cdf, pdf;
};
// Integrate the Gaussian power series on [0,4]. Computed by the compiler
// in C++20 (std::erfc and std::exp need not be constexpr).
constexpr Kernel gaussian(double x) {
  double term = 1, density = 1, integral = 1;
  for (int k = 1; k <= 44; k++) {
    term *= -.5 * x * x / k;
    density += term;
    integral += term / (2 * k + 1);
  }
  constexpr double inv = .39894228040143268;
  return {float(.5 + inv * x * integral), float(inv * density)};
}
constexpr auto table = [] {
  array<Kernel, 4097> t{};
  for (int i = 0; i <= 2048; i++) {
    auto k = gaussian(i / 512.);
    t[2048 + i] = k;
    t[2048 - i] = {1 - k.cdf, k.pdf};
  }
  return t;
}();
struct Pattern {
  int n;
  double step, edge, width;
  U mask;
  float ink[36][36];
  double line[37];
  Pattern(Layout l, int id, bool inv_payload = false)
      : n(l.grid ? 32 : 8), step(8. / n), edge(l.edge), width(l.width),
        mask(l.mask) {
    line[0] = -width * .5;
    line[1] = -edge;
    line[n + 3] = edge;
    line[n + 4] = width * .5;
    for (int i = 0; i <= n; i++)
      line[i + 2] = -4 + i * step;
    for (int j = 0; j < n + 4; j++)
      for (int i = 0; i < n + 4; i++) {
        int a = min({i, j, n + 3 - i, n + 3 - j});
        ink[j][i] =
            a == 0   ? 1
            : a == 1 ? 0
            : l.grid
                ? ((micro(id, i - 2, j - 2) != 0) ^ inv_payload)
                : ((sign(word(id), i - 2 + (j - 2) * 8) > 0) ^ inv_payload);
      }
  }
  struct Axis {
    int first, end;
    double wt[36], du[36], ds[36];
  };
  void weights(double u, double r, Axis &ax) const {
    double reach = r * 3.25;
    int k = clamp(int((u - reach + 4) / step) + 2, 0, n + 2);
    if (u - reach < -4)
      k = u - reach < -edge ? 0 : 1;
    ax.first = k;
    double a = 0, b = 0, c = 0;
    for (; k < n + 4; k++) {
      double z = (line[k + 1] - u) / r;
      auto t = table[clamp(int(z * 512 + 2048.5), 0, 4096)];
      ax.wt[k] = t.cdf - a;
      ax.du[k] = b - t.pdf;
      ax.ds[k] = c - z * t.pdf;
      a = t.cdf;
      b = t.pdf;
      c = z * b;
      if (z > 3.25) {
        k++;
        break;
      }
    }
    ax.end = k;
  }
#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_POSE_NOINLINE __attribute__((noinline))
#else
#define CARACAL_POSE_NOINLINE
#endif
  struct Value {
    double v, x, y, s;
  };
  static inline double norm_pdf_fast(double z) noexcept {
    if (abs(z) >= 4.0)
      return 0.39894228040143268 * exp(-0.5 * z * z);
    return table[clamp(int(z * 512.0 + 2048.5), 0, 4096)].pdf;
  }
  static inline double norm_cdf_fast(double z) noexcept {
    if (z <= -4.0)
      return 0.5 * erfc(-z * 0.70710678118654752);
    if (z >= 4.0)
      return 1.0 - 0.5 * erfc(z * 0.70710678118654752);
    return table[clamp(int(z * 512.0 + 2048.5), 0, 4096)].cdf;
  }
  struct PlackettLut {
    double st[6], inv_2c2[6], w_scaled[6];
    void init(double rho) noexcept {
      static constexpr double gl6_x[6] = {
          -0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
          0.2386191860831969,  0.6612093864662645,  0.9324695142031521};
      static constexpr double gl6_w[6] = {
          0.1713244923791704, 0.3607615730481386, 0.4679139345726910,
          0.4679139345726910, 0.3607615730481386, 0.1713244923791704};
      const double half = 0.5 * asin(rho);
      const double scale = half * 0.15915494309189535;
      for (int k = 0; k < 6; ++k) {
        st[k] = sin(half + half * gl6_x[k]);
        inv_2c2[k] = -0.5 / max(1e-12, 1.0 - st[k] * st[k]);
        w_scaled[k] = scale * gl6_w[k];
      }
    }
    inline double eval(double x, double y, double cx, double cy) const noexcept {
      if (x <= -4.2 || y <= -4.2)
        return 0.0;
      if (x >= 4.2 && y >= 4.2)
        return 1.0;
      if (x >= 4.2)
        return cy;
      if (y >= 4.2)
        return cx;
      const double x2py2 = x * x + y * y, two_xy = 2.0 * x * y;
      double acc = 0.0;
      for (int k = 0; k < 6; ++k) {
        const double expo = (x2py2 - st[k] * two_xy) * inv_2c2[k];
        if (expo > -28.0)
          acc += w_scaled[k] * exp(expo);
      }
      return clamp(cx * cy + acc, 0.0, 1.0);
    }
  };
  CARACAL_POSE_NOINLINE Value sample_bvn(P p, double rx, double ry,
                                         double rho) const {
    rho = clamp(rho, -0.9995, 0.9995);
    const double omr2 = sqrt(max(1e-9, 1.0 - rho * rho));
    const double inv_omr2 = 1.0 / omr2;
    const double inv_rx = 1.0 / rx, inv_ry = 1.0 / ry;
    PlackettLut plut;
    plut.init(rho);

    int ix0 = 0;
    while (ix0 < n + 4 && line[ix0 + 1] < p.x - 3.8 * rx)
      ++ix0;
    int ix1 = ix0 + 1;
    while (ix1 < n + 4 && line[ix1] < p.x + 3.8 * rx)
      ++ix1;
    int iy0 = 0;
    while (iy0 < n + 4 && line[iy0 + 1] < p.y - 3.8 * ry)
      ++iy0;
    int iy1 = iy0 + 1;
    while (iy1 < n + 4 && line[iy1] < p.y + 3.8 * ry)
      ++iy1;

    double X[37], pdfX[37], cdfX[37], Y[37], pdfY[37], cdfY[37];
    for (int i = ix0; i <= ix1; ++i) {
      X[i] = (line[i] - p.x) * inv_rx;
      pdfX[i] = norm_pdf_fast(X[i]);
      cdfX[i] = norm_cdf_fast(X[i]);
    }
    for (int j = iy0; j <= iy1; ++j) {
      Y[j] = (line[j] - p.y) * inv_ry;
      pdfY[j] = norm_pdf_fast(Y[j]);
      cdfY[j] = norm_cdf_fast(Y[j]);
    }
    double C0[37], C1[37], dX0[37], dX1[37], dY0[37], dY1[37];
    for (int i = ix0; i <= ix1; ++i) {
      C0[i] = plut.eval(X[i], Y[iy0], cdfX[i], cdfY[iy0]);
      dX0[i] = pdfX[i] * norm_cdf_fast((Y[iy0] - rho * X[i]) * inv_omr2);
      dY0[i] = pdfY[iy0] * norm_cdf_fast((X[i] - rho * Y[iy0]) * inv_omr2);
    }
    Value v{};
    for (int j = iy0; j < iy1; ++j) {
      const double y_next = Y[j + 1], py_next = pdfY[j + 1],
                   cy_next = cdfY[j + 1];
      for (int i = ix0; i <= ix1; ++i) {
        C1[i] = plut.eval(X[i], y_next, cdfX[i], cy_next);
        dX1[i] = pdfX[i] * norm_cdf_fast((y_next - rho * X[i]) * inv_omr2);
        dY1[i] = py_next * norm_cdf_fast((X[i] - rho * y_next) * inv_omr2);
      }
      for (int i = ix0; i < ix1; ++i) {
        const double t = ink[j][i];
        if (t != 0.0) {
          const double pr = C1[i + 1] - C1[i] - C0[i + 1] + C0[i];
          const double gx = (dX1[i + 1] - dX0[i + 1]) - (dX1[i] - dX0[i]);
          const double gy = (dY1[i + 1] - dY1[i]) - (dY0[i + 1] - dY0[i]);
          const double gs =
              -((dX1[i + 1] - dX0[i + 1]) * X[i + 1] -
                (dX1[i] - dX0[i]) * X[i]) -
              ((dY1[i + 1] - dY1[i]) * Y[j + 1] - (dY0[i + 1] - dY0[i]) * Y[j]);
          v.v += t * pr;
          v.x += t * (-gx * inv_rx);
          v.y += t * (-gy * inv_ry);
          v.s += t * gs;
        }
      }
      for (int i = ix0; i <= ix1; ++i) {
        C0[i] = C1[i];
        dX0[i] = dX1[i];
        dY0[i] = dY1[i];
      }
    }
    return v;
  }
  Value sample(P p, double rx, double ry) const {
    Axis x, y;
    weights(p.x, rx, x);
    weights(p.y, ry, y);
    Value v{};
    for (int j = y.first; j < y.end; j++) {
      double a = 0, b = 0, c = 0;
      for (int i = x.first; i < x.end; i++) {
        double t = ink[j][i];
        a += x.wt[i] * t;
        b += x.du[i] * t;
        c += x.ds[i] * t;
      }
      v.v += a * y.wt[j];
      v.x += b * y.wt[j];
      v.y += a * y.du[j];
      v.s += c * y.wt[j] + a * y.ds[j];
    }
    v.x /= rx;
    v.y /= ry;
    return v;
  }
};
// Compose an inverse warp correction in macro-cell coordinates.
H compose(H a, const HInv &b) {
  if (!b.valid())
    return a;
  double s22 = a.g * b.m02 + a.h * b.m12 + b.m22;
  if (!(abs(s22) > 1e-12) || !isfinite(s22))
    return a;
  double z = 1.0 / s22;
  return {(a.a * b.m00 + a.b * b.m10 + a.c * b.m20) * z,
          (a.a * b.m01 + a.b * b.m11 + a.c * b.m21) * z,
          (a.a * b.m02 + a.b * b.m12 + a.c * b.m22) * z,
          (a.d * b.m00 + a.e * b.m10 + a.f * b.m20) * z,
          (a.d * b.m01 + a.e * b.m11 + a.f * b.m21) * z,
          (a.d * b.m02 + a.e * b.m12 + a.f * b.m22) * z,
          (a.g * b.m00 + a.h * b.m10 + b.m20) * z,
          (a.g * b.m01 + a.h * b.m11 + b.m21) * z};
}
struct Model {
  H h;
  double sigma = .75, white, black;
  Model(H a, Levels z) : h(a), white(z.white), black(z.black) {}
  P motion{};
};
double fit(Image im, const Pattern &t, Model &m, int rounds,
           bool moving = false) {
  bool has_tobit_clip = false;
  int y_sat = 246;
  {
    int roi_max = 0, roi_min = 255, roi_cnt = 0;
    uint8_t roi_vals[256];
    for (int gy = 0; gy < 16; ++gy) {
      const double vg = -t.edge + (2.0 * t.edge * gy) / 15.0;
      for (int gx = 0; gx < 16; ++gx) {
        const double ug = -t.edge + (2.0 * t.edge * gx) / 15.0;
        const P pg = m.h(ug, vg);
        if (pg.x >= 1 && pg.y >= 1 && pg.x < im.w - 1 && pg.y < im.h - 1) {
          const int iv = im.at(int(pg.x + 0.5), int(pg.y + 0.5));
          roi_vals[roi_cnt++] = uint8_t(iv);
          roi_max = max(roi_max, iv);
          roi_min = min(roi_min, iv);
        }
      }
    }
    if (roi_cnt >= 64 && roi_max >= 224 && roi_max - roi_min >= 35) {
      int pile = 0, below = 0;
      for (int k = 0; k < roi_cnt; ++k) {
        if (roi_vals[k] >= roi_max - 1)
          ++pile;
        else if (roi_vals[k] >= roi_max - 9)
          ++below;
      }
      if (below >= 3 &&
          ((roi_max <= 248 && pile >= max(14, roi_cnt / 14) &&
            pile * 2 > below + 4) ||
           (pile >= max(20, roi_cnt / 10) && pile * 2 > below + 6))) {
        has_tobit_clip = true;
        y_sat = max(224, roi_max - 1);
        if (m.white >= y_sat - 3.0)
          m.white = min(420.0, double(y_sat) + 22.0);
      }
    }
  }
  const int max_rounds = has_tobit_clip ? max(rounds, 12) : rounds;
  double error = 1;
  for (int iter = 0; iter < max_rounds; iter++) {
    auto inv = m.h.inv();
    auto q = m.h.corners(t.edge);
    double x0 = im.w, y0 = im.h, x1 = 0, y1 = 0;
    for (P p : q) {
      x0 = min(x0, p.x);
      y0 = min(y0, p.y);
      x1 = max(x1, p.x);
      y1 = max(y1, p.y);
    }
    if (!(x0 > -1e6 && x1 < 1e6 && y0 > -1e6 && y1 < 1e6 && x1 > x0 && y1 > y0))
      return 1;
    int skip = moving ? 2 : max(1, int(sqrt((x1 - x0) * (y1 - y0) / 8000)));
    if (!moving && inv.valid()) {
      P pc = m.h(0, 0);
      double zc = 1.0 / (inv.m20 * pc.x + inv.m21 * pc.y + inv.m22);
      P ac{inv.m00 * zc, inv.m01 * zc}, bc{inv.m10 * zc, inv.m11 * zc};
      double rho_c = abs(ac.dot(bc)) / max(1e-12, ac.len() * bc.len());
      if (rho_c > 0.65) {
        const double bvn_budget = (t.n == 32) ? 2000.0 : 3600.0;
        skip = max(2, int(sqrt((x1 - x0) * (y1 - y0) / bvn_budget)));
      }
    }
    Normal<13> eq;
    int n = 0;
    double loss = 0;
    for (int y = max(0, int(y0) - 1) + (moving ? 0 : (iter / skip) % skip);
         y <= min(im.h - 1, int(y1) + 1); y += skip) {
      for (int x = max(0, int(x0) - 1) + (moving ? 0 : iter % skip);
           x <= min(im.w - 1, int(x1) + 1); x += skip) {
        P p = inv(x, y);
        if (!isfinite(p.x) || !isfinite(p.y))
          continue;
        double r = max(abs(p.x), abs(p.y));
        if (!(r < t.edge + .42))
          continue;
        if (t.mask && r < 4 &&
            ((t.mask >> (int(p.x + 4) + 8 * int(p.y + 4))) & 1))
          continue;
        double z = 1.0 / (inv.m20 * x + inv.m21 * y + inv.m22);
        P a{(inv.m00 - p.x * inv.m20) * z, (inv.m01 - p.x * inv.m21) * z},
            b{(inv.m10 - p.y * inv.m20) * z, (inv.m11 - p.y * inv.m21) * z};
        double rx = a.len() * m.sigma, ry = b.len() * m.sigma;
        if (!(rx > .00001 && ry > .00001 && rx < 2.5 && ry < 2.5))
          continue;
        double bound = t.width * .5;
        if (abs(p.x) > min(t.edge + 2.65 * rx, bound - min(.4, rx * 1.6)) ||
            abs(p.y) > min(t.edge + 2.65 * ry, bound - min(.4, ry * 1.6)))
          continue;
        if (!moving && r < 4 &&
            abs(p.x / t.step - round(p.x / t.step)) > 2.8 * rx / t.step &&
            abs(p.y / t.step - round(p.y / t.step)) > 2.8 * ry / t.step)
          continue;
        int intensity = im.at(x, y);
        if (!has_tobit_clip && intensity >= 246)
          continue;
        Pattern::Value v{};
        P dm{};
        const double rho_ab = a.dot(b) / max(1e-12, a.len() * b.len());
        if (!moving)
          v = (abs(rho_ab) > 0.24 && max(rx, ry) <= 1.75 * t.step)
                  ? t.sample_bvn(p, rx, ry, rho_ab)
                  : t.sample(p, rx, ry);
        else {
          P shift{a.dot(m.motion), b.dot(m.motion)};
          if (abs(p.x) + abs(shift.x) * .5 > t.width * .5 - .08 ||
              abs(p.y) + abs(shift.y) * .5 > t.width * .5 - .08)
            continue;
          for (int j = -6; j <= 6; j++) {
            double u = j / 13.;
            auto f = t.sample(p + shift * u, rx, ry);
            v.v += f.v / 13;
            v.x += f.x / 13;
            v.y += f.y / 13;
            v.s += f.s / 13;
            dm = dm + (a * f.x + b * f.y) * (u / 13);
          }
        }
        if (max(rx, ry) > .25 && !moving && !has_tobit_clip) {
          // The surroundings are unknown beyond the edge of the print. Use
          // mid-gray as a nuisance background for a partially covered aperture.
          auto cover = [&](double p, double r) {
            return table[clamp(int((bound - abs(p)) / r * 512 + 2048.5), 0,
                               4096)]
                .cdf;
          };
          v.v += .5 * (1 - cover(p.x, rx) * cover(p.y, ry));
        }
        double range = max(20.0, m.white - m.black),
               res = (intensity - m.black) / range - v.v;
        double tobit_fw = 1.0;
        if (has_tobit_clip && intensity >= y_sat) {
          if (v.v < 0.45)
            continue;
          const double mu = m.black + range * v.v;
          const double sig_dn = max(4.0, 0.055 * range);
          const double alpha = (double(y_sat) - 0.5 - mu) / sig_dn;
          double hz = 0.0;
          if (alpha > 5.0)
            hz = alpha + 1.0 / (alpha + 2.0 / alpha);
          else if (alpha > -8.0) {
            const double sf = max(1e-15, 1.0 - Pattern::norm_cdf_fast(alpha));
            hz = Pattern::norm_pdf_fast(alpha) / sf;
          }
          res = (sig_dn / range) * hz;
          tobit_fw = clamp(hz * (hz - alpha), 0.02, 1.0);
        }
        double uv = p.x * v.x + p.y * v.y;
        double robust = (iter == 0 || (has_tobit_clip && iter < 4)) ? .35 : .13;
        double weight = tobit_fw / (1 + res * res / (robust * robust));
        if (r < 3.99 && min(rx, ry) > .15 && t.n == 32)
          weight *= .38;
        double jac[] = {
            v.x * p.x, v.x * p.y,     v.x, v.y * p.x, v.y * p.y, v.y, -p.x * uv,
            -p.y * uv, v.s / m.sigma, v.v, 1 - v.v,   dm.x,      dm.y};
        eq.add(jac, res, weight);
        loss += min(.25, res * res);
        n++;
      }
    }
    if (n < 40)
      return 1;
    error = sqrt(loss / n);
    double d[13];
    if (!eq.solve(d, .0001))
      break;
    if (abs(d[6]) + abs(d[7]) > .06 || abs(d[0]) + abs(d[4]) > .3)
      break;
    H delta{1 + d[0], d[1], d[2], d[3], 1 + d[4], d[5], d[6], d[7]};
    m.h = compose(m.h, delta.inv());
    m.sigma = clamp(m.sigma + d[8], .24, 3.5);
    double contrast = m.white - m.black;
    m.white =
        clamp(m.white + d[9] * contrast, 25., has_tobit_clip ? 460. : 255.);
    m.black = clamp(m.black + d[10] * contrast, 0., m.white - 20.);
    if (moving)
      m.motion = m.motion + P{clamp(d[11], -2., 2.), clamp(d[12], -2., 2.)};
    if (iter >= 2 && abs(d[2]) + abs(d[5]) + abs(d[0]) + abs(d[4]) < .00012 &&
        abs(d[8]) < .002)
      break;
  }
  return error;
}
struct V {
  double x, y, z;
  V operator+(V b) const { return {x + b.x, y + b.y, z + b.z}; }
  V operator-(V b) const { return {x - b.x, y - b.y, z - b.z}; }
  V operator*(double k) const { return {x * k, y * k, z * k}; }
  double dot(V b) const { return x * b.x + y * b.y + z * b.z; }
  V cross(V b) const {
    return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x};
  }
#if defined(__GNUC__) && !defined(__clang__)
  // Keep libstdc++'s three-argument hypot helper TU-local as well.
  __attribute__((flatten))
#endif
  double len() const { return hypot(x, y, z); }
  V unit() const { return *this * (1 / max(len(), 1e-12)); }
};
struct Rigid {
  V a, b, t;
  void fix() {
    a = a.unit();
    b = a.cross(b).cross(a).unit();
  }
  double optimize(const ReaderConfig &c, H h) {
    for (int iter = 0; iter < 18; iter++) {
      Normal<6> eq;
      for (double u : {-1., 0., 1.})
        for (double v : {-1., 0., 1.}) {
          auto q = a * u + b * v, p = q + t;
          double x = p.x / p.z, y = p.y / p.z;
          auto goal = h(u, v);
          double dx = (goal.x - c.cx) / c.fx - x,
                 dy = (goal.y - c.cy) / c.fy - y;
          eq.add({1., 0., -x, -x * q.y, q.z + x * q.x, -q.y}, dx * p.z);
          eq.add({0., 1., -y, -q.z - y * q.y, y * q.x, q.x}, dy * p.z);
        }
      double d[6];
      if (!eq.solve(d))
        return 1e10;
      t = t + V{d[0], d[1], d[2]};
      V w{d[3], d[4], d[5]};
      a = a + w.cross(a);
      b = b + w.cross(b);
      fix();
      if (w.len() < 1e-9)
        break;
    }
    if (!(a.len() > 0.99 && b.len() > 0.99 && t.z > 1e-6))
      return 1e10;
    double final_cost = 0;
    for (double u : {-1., 0., 1.})
      for (double v : {-1., 0., 1.}) {
        auto p = a * u + b * v + t;
        if (!(p.z > 1e-6))
          return 1e10;
        auto goal = h(u, v);
        double dx = (goal.x - c.cx) / c.fx - p.x / p.z,
               dy = (goal.y - c.cy) / c.fy - p.y / p.z;
        final_cost += dx * dx + dy * dy;
      }
    return isfinite(final_cost) ? final_cost : 1e10;
  }
};
} // namespace
bool verifySmall(Image im, Layout l, Hit &hit) {
  Pattern t(l, hit.id, hit.payload_inverted_only);
  auto z = measure(im, l, hit.h);
  double mid = (z.black + z.white) * .5;
  z.white = min(255., mid + .86 * z.range);
  z.black = max(0., mid - .86 * z.range);
  Model m{hit.h, z};
  double loss = fit(im, t, m, 8);
  if (loss > .065 && z.range < 125) {
    Model broad{hit.h, z};
    broad.sigma = 1.15;
    double err = fit(im, t, broad, 9);
    if (err < loss)
      m = broad, loss = err;
  }
  // Compare to the physical template including the two guard zones.
  if (loss > (l.grid ? .09 : .085) || m.sigma < .30 || m.sigma > 1.60 ||
      m.white - m.black < max(36., .35 * z.range))
    return false;
  // Under severe blur the frame alone can fit a chance alias.
  // Require independent payload support for weak optical fits.
  if (hit.bits < 7 && (m.sigma > .94 || hit.margin < 1.4))
    return false;
  // A sub-30 px, near-square candidate permits very little perspective.
  // Reject spurious fits which shrink the visible support to a sliver.
  auto a = m.h(1, 0) - m.h(), b = m.h(0, 1) - m.h();
  if (abs(m.h.g) + abs(m.h.h) > .028 ||
      abs(a.dot(b)) > .24 * a.len() * b.len() ||
      min(a.len(), b.len()) < .76 * max(a.len(), b.len()))
    return false;
  int strong = 0;
  double sum = 0;
  auto g = m.h;
  for (int i = 0; i < 4; i++, g = g.turn()) {
    double edge = 0;
    for (int j = -4; j <= 4; j++) {
      double w = im(g(j, -(l.width * .5 + l.edge) * .5)),
             z = im(g(j, -(4 + l.edge) * .5));
      if (min(w, z) < 0)
        return false;
      edge += w - z;
    }
    strong += edge > max(40., .40 * (m.white - m.black));
    sum += edge;
  }
  if (strong < 3 || sum < max(320., 2.6 * (m.white - m.black)))
    return false;
  hit.h = m.h;
  return true;
}
// ARRAY16 has no outer guard. Each interior intersection has two
// opposite-polarity edges. Fit all visible intersections to a common H.
static void refineSheet(Image im, Hit &hit) {
  H h = hit.h;
  if (abs(h.g) + abs(h.h) < 1e-7)
    return;
  // A short projective seed can drift by several pips at the far edge.
  // Match decoded 2x2 cells before fitting the continuous saddle centers.
  for (int iter = 0; iter < 3; iter++) {
    Normal<8> eq;
    int count = 0;
    for (int y = -7; y <= 7; y += 2)
      for (int x = -7; x <= 7; x += 2) {
        P p = h(x, y), a = h(x + .125, y) - p, b = h(x, y + .125) - p;
        if (!(a.sq() > .6 && b.sq() > .6 && a.sq() < 900 && b.sq() < 900))
          continue;
        P offsets[64];
        int signs[64];
        for (int i = 0; i < 64; i++) {
          int j = i % 8, k = i / 8;
          offsets[i] = h(x + (j - 3.5) * .25, y + (k - 3.5) * .25);
          signs[i] =
              micro(hit.id, (x + 7) * 4 + j, (y + 7) * 4 + k, true) ? 1 : -1;
        }
        double best = 0;
        P goal{};
        int radius = iter == 0 ? 4 : 2;
        for (int i = -radius; i <= radius; i++)
          for (int j = -radius; j <= radius; j++) {
            P shift = a * i + b * j;
            double score = 0;
            for (int k = 0; k < 64; k++) {
              double v = im(offsets[k] + shift);
              if (v < 0) {
                score = 0;
                break;
              }
              score += signs[k] * (v - 124);
            }
            score -= 60 * (i * i + j * j);
            if (score > best) {
              best = score;
              goal = p + shift;
            }
          }
        if (best > 3500) {
          fitPoint(eq, x, y, goal, best / 5000);
          count++;
        }
      }
    H next;
    if (count < 12 || !fitH(eq, next) || abs(next.g) + abs(next.h) > .09)
      break;
    h = next;
  }
  for (int step = 0; step < 5; step++) {
    Normal<8> eq;
    int n = 0;
    for (int y = -7; y <= 7; y++)
      for (int x = -7; x <= 7; x++) {
        P p = h(x, y), a = h(x + .12, y) - p, b = h(x, y + .12) - p;
        if (!(a.sq() > 1 && b.sq() > 1 && a.sq() < 900 && b.sq() < 900))
          continue;
        auto locate = [&](P u, P v, double &offset) {
          double prev = 0, sum = 0, mean = 0;
          for (int i = -4; i <= 4; i++) {
            auto t = p + u * (i * .25);
            double l = im(t - v), r = im(t + v);
            if (l < 0 || r < 0)
              return false;
            double z = r - l;
            if (i != -4) {
              double w = max(0., z - prev);
              sum += w;
              mean += w * (i - .5) * .25;
            }
            prev = z;
          }
          if (sum < 140)
            return false;
          offset = mean / sum;
          return true;
        };
        double dx, dy;
        if (locate(a, b, dx) && locate(b, a, dy)) {
          fitPoint(eq, x, y, p + a * dx + b * dy);
          n++;
        }
      }
    H next;
    if (n < 12 || !fitH(eq, next) || abs(next.g) + abs(next.h) > .09)
      break;
    h = next;
  }
  hit.h = h;
}
void refine(Image im, Layout l, Hit &hit) {
  H h = hit.h;
  double pitch = max((h(1, 0) - h()).len(), (h(0, 1) - h()).len());
  if (l.sheet) {
    refineSheet(im, hit);
    return;
  }
  if (hit.count || pitch < 1.15 || pitch > 80)
    return;
  Pattern t(l, hit.id, hit.payload_inverted_only);
  Model m{h, measure(im, l, h)};
  double loss = fit(im, t, m, 6);
  if (m.sigma > 1.08 && loss > .052 && loss < .195 && pitch > 5 && pitch < 16) {
    // Estimate the streak axis from the small eigenvector of the image
    // structure tensor. Jointly fit its components and the inverse warp.
    double xx = 0, xy = 0, yy = 0;
    for (int y = -30; y <= 30; y++)
      for (int x = -30; x <= 30; x++) {
        auto p = m.h(x / 8., y / 8.);
        double px = im(p + P{1, 0}), mx = im(p - P{1, 0}),
               py = im(p + P{0, 1}), my = im(p - P{0, 1});
        if (min({px, mx, py, my}) < 0)
          continue;
        double a = px - mx, b = py - my;
        xx += a * a;
        xy += a * b;
        yy += b * b;
      }
    double angle = .5 * atan2(2 * xy, xx - yy) + pi * .5;
    Model motion = m;
    motion.sigma = .8;
    motion.motion = P{cos(angle), sin(angle)} * clamp(m.sigma * 4.6, 4., 13.);
    double err = fit(im, t, motion, 8, true);
    if (err < loss * .85) {
      m = motion;
      loss = err;
    }
  }
  if (loss < .235)
    hit.h = m.h;
}
void pose(const ReaderConfig &c, Layout l, const Hit &hit,
          caracal_detection_t &out) {
  out = {};
  out.id = hit.id;
  out.vtc_bits = hit.bits;
  out.margin = hit.margin;
  out.mesh_count = hit.count;
  out.mirrored = hit.mirrored;
  out.inverted = hit.inverted;
  for (int i = 0; i < hit.count; i++)
    out.mesh_xy[2 * i] = hit.mesh[i].x, out.mesh_xy[2 * i + 1] = hit.mesh[i].y;
  auto corners = hit.h.corners(l.width * .5);
  for (int i = 0; i < 4; i++)
    out.corners[2 * i] = corners[i].x, out.corners[2 * i + 1] = corners[i].y;
  if (!c.pose || !isfinite(c.fx) || !isfinite(c.fy) || !isfinite(c.cx) ||
      !isfinite(c.cy) || !isfinite(c.side_m) ||
      !(c.fx > 0 && c.fy > 0 && c.side_m > 0))
    return;
  double radius = l.cells() * .5;
  H pose_h = hit.mirrored ? hit.h.flipX() : hit.h;
  H h = pose_h.scale(radius);
  V x{(h.a - c.cx * h.g) / c.fx, (h.d - c.cy * h.g) / c.fy, h.g},
      y{(h.b - c.cx * h.h) / c.fx, (h.e - c.cy * h.h) / c.fy, h.h},
      z{(h.c - c.cx) / c.fx, (h.f - c.cy) / c.fy, 1};
  double lx = x.len(), ly = y.len(), lz = z.len();
  if (!isfinite(lx) || !isfinite(ly) || !isfinite(lz) ||
      !(lx > 1e-9 && ly > 1e-9))
    return;
  Rigid p{x, y, z * (2 / (x.len() + y.len()))};
  p.fix();
  V ray = z.unit();
  Rigid alt{p.a - ray * (2 * p.a.dot(ray)), p.b - ray * (2 * p.b.dot(ray)),
            p.t};
  alt.fix();
  double e = p.optimize(c, h), other = alt.optimize(c, h);
  if (other < e)
    p = alt, e = other;
  if (!(e < 1e8))
    return;
  V t = p.t * (c.side_m * (radius / l.width)), a = p.a, b = p.b, d = a.cross(b);
  if (!isfinite(t.x) || !isfinite(t.y) || !isfinite(t.z) || !isfinite(a.x) ||
      !isfinite(a.y) || !isfinite(a.z) || !isfinite(b.x) || !isfinite(b.y) ||
      !isfinite(b.z) ||
      !(t.z > 0 && abs(a.len() - 1.0) < 1e-4 && abs(b.len() - 1.0) < 1e-4 &&
        abs(d.len() - 1.0) < 1e-4))
    return;
  double r[] = {a.x, b.x, d.x, a.y, b.y, d.y, a.z, b.z, d.z};
  copy_n(r, 9, out.rotation);
  out.translation[0] = t.x;
  out.translation[1] = t.y;
  out.translation[2] = t.z;
  out.pose_valid = 1;
}
} // namespace caracal
