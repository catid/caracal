#include "reader.hpp"
#include <numbers>
namespace ms {
namespace {
// DC difference at the outer transition. Weight all four sides so a
// single bright background edge cannot dominate the geometric search.
double border(Image im, Grid h) {
  double score = 0;
  int valid = 0;
  for (int j = 0; j < 4; j++) {
    double s = 0;
    for (int i = 0; i < 12; i++) {
      double x = (i - 5.5) * .81;
      if (h.a.sq() < 6.25) {
        double w = im(h(x, 5.33)), b = im(h(x, 4.54)), a = im(h(x, 3.1));
        if (!isfinite(w + b + a))
          continue;
        s += .66 * clamp(w - b, -40., 65.) + .34 * clamp(a - b, -40., 80.) +
             .17 * (124 - b);
      } else {
        double w = im(h(x, 5.23)), b = im(h(x, 4.52));
        if (!isfinite(w + b))
          continue;
        s += w - b;
      }
      ++valid;
    }
    score += s;
    h.a = h.a.perp();
  }
  return valid >= 24 ? score / valid : 0.0;
}
Grid adjust(Image im, Grid h, double &best) {
  best = abs(border(im, h));
  for (double step : {.7, .35, .16, .075}) {
    for (int k = 0; k < 2; k++) {
      Grid seed = h;
      for (int i = -1; i <= 1; i++)
        for (int j = -1; j <= 1; j++) {
          if (!i && !j)
            continue;
          Grid t = seed;
          if (!k)
            t.o = t.o + P{step * i, step * j};
          else
            t.a = t.a + P{step * i * .19, step * j * .19};
          double s = abs(border(im, t));
          if (s > best)
            h = t, best = s;
        }
    }
  }
  return h;
}
// Refine the similarity after decoding. For a resolved guard, integrate
// each normal derivative across the side before fitting the subpixel edge.
Grid edges(const Pyramid &py, Grid h, int polarity) {
  double pitch = h.a.len();
  int l = clamp(int(log2(max(1., pitch / 12))), 0, 3);
  for (int iter = 0; iter < 5; iter++) {
    double r = iter == 0 ? .32 : .18;
    P dc{}, da{};
    double count = 0, scale = 0;
    for (int side = 0; side < 4; side++) {
      P n{1, 0};
      for (int j = 0; j < side; j++)
        n = n.perp();
      for (int k = -18; k <= 18; k++) {
        P p = n * 5 + n.perp() * (k * .25);
        auto sample = [&](double t) {
          return py.area(l, h(p.x + n.x * t, p.y + n.y * t));
        };
        double prev = sample(-r), w = 0, d = 0;
        for (int i = -3; i <= 4; i++) {
          double v = sample(r * i / 4), s = max(0., (v - prev) * polarity);
          if (!isfinite(v) || !isfinite(prev)) {
            prev = v;
            continue;
          }
          d += s * r * (i - .5) / 4;
          w += s;
          prev = v;
        }
        if (w < 24)
          continue;
        dc = dc + n * d;
        count += w;
        da = da + P{5, -k * .25} * d;
        scale += w * 25;
      }
    }
    if (count < 500)
      break;
    auto a = h.a;
    h.o = h.o + (a * dc.x + a.perp() * dc.y) * (2 / count);
    h.a = a + (a * da.x + a.perp() * (da.y * 2.75)) * (1 / scale);
  }
  return h;
}

Hit read(const Pyramid &p, Grid h, cms_print d, bool partial = false) {
  double pitch = h.a.len();
  int l = clamp(int(log2(max(1., pitch / 5))), 0, 3);
  int n = pitch < 3 ? 1 : pitch < 6 ? 2 : pitch < 15 ? 4 : 6;
  int8_t y[64]{};
  double sum = 0, sq = 0;
  int m = 0;
  for (int j = 0; j < 64; j++) {
    double u = j % 8 - 3.5, v = j / 8 - 3.5;
    if (!p.im[0].inside(h(u, v), pitch * .23))
      continue;
    double s = 0;
    for (int b = 0; b < n; b++)
      for (int a = 0; a < n; a++)
        s += p.area(
            l, h(u + ((a + .5) / n - .5) * .86, v + ((b + .5) / n - .5) * .86));
    if (!isfinite(s))
      continue;
    double z = s / (n * n) - 124;
    y[j] = clamp(int(round(z * 2)), -110, 110);
    m++;
    sum += abs(y[j]);
    sq += y[j] * y[j];
  }
  if (m < 41 || sum < 22 * m || sq < 1)
    return {};
  cms_score r;
  cms_coarse(y, d.backend, &r);
  if (!admit(y, r))
    return {};
  double rho = r.best / sqrt(m * sq);
  int bad = 0;
  U w = action(kMsRep[r.state / 16], r.state % 16);
  for (int i = 0; i < 64; i++)
    if (y[i] && ((y[i] < 0) != bool(w >> i & 1)))
      bad++;
  if (bad > (partial ? 2 : 6) || rho < (partial ? .91 : .735) ||
      r.best - r.next < sum * (partial ? .21 : .17))
    return {};
  if (!partial && pitch < 3 && bad > 4 && rho < .78)
    return {};
  if (!partial && pitch >= 3)
    h = edges(p, h, (r.state & 8) ? -1 : 1);
  h.a = h.a * coarseSide(d);
  return {r.state / 16, 1, r.state & 15, h, rho};
}
constexpr int tile = 176;
struct Work {
  uint8_t mask[tile * tile];
  int points[tile * tile];
  P edge[4 * tile];
};
struct Guess {
  Grid h;
  double score = 0;
};
template <int N> void insert(Guess (&a)[N], Guess b) {
  if (b.score <= a[N - 1].score)
    return;
  int k = N - 1;
  while (k && a[k - 1].score < b.score) {
    a[k] = a[k - 1];
    k--;
  }
  a[k] = b;
}
void extract(Image im, Work &w, int threshold, bool inv, Guess (&out)[4]) {
  int left = max(0, (im.w - tile) / 2), top = max(0, (im.h - tile) / 2);
  int width = min(im.w, tile), height = min(im.h, tile);
  auto mask = w.mask;
  memset(mask, 0, sizeof(w.mask));
  for (int y = 1; y < height - 1; y++) {
    auto a = im.data + ptrdiff_t(y + top) * im.stride + left;
#if defined(CARACAL_WASM_SIMD128_ENABLED)
    wasm_ms_extract_row(a, mask + y * tile, width, threshold, inv);
#else
    for (int x = 1; x < width - 1; x++)
      mask[y * tile + x] = a[x] < 246 && (inv ? 248 - a[x] : a[x]) < threshold;
#endif
  }
  for (int j = tile; j < tile * (height - 1); j++) {
    if (!mask[j])
      continue;
    int m = 1;
    mask[j] = 0;
    w.points[0] = j;
    int xmin = tile, xmax = 0, ymin = tile, ymax = 0;
    for (int k = 0; k < m; k++) {
      int idx = w.points[k], x = idx % tile, y = idx / tile;
      xmin = min(xmin, x);
      xmax = max(xmax, x);
      ymin = min(ymin, y);
      ymax = max(ymax, y);
      for (int b : {idx - 1, idx + 1, idx - tile, idx + tile})
        if (mask[b]) {
          mask[b] = 0;
          w.points[m++] = b;
        }
    }
    int dx = xmax + 1 - xmin, dy = ymax + 1 - ymin;
    if (m < 48 || m > 13000 || dx > 135 || dy > 135 || m < .19 * dx * dy ||
        dx < 8 || dy < 8 || min(dx, dy) < .83 * max(dx, dy))
      continue;
    int lo[tile], hi[tile];
    fill(lo + ymin, lo + ymax + 1, tile);
    fill(hi + ymin, hi + ymax + 1, 0);
    for (int k = 0; k < m; k++) {
      int x = w.points[k] % tile, y = w.points[k] / tile;
      lo[y] = min(lo[y], x);
      hi[y] = max(hi[y], x);
    }
    int n = 0;
    for (int y = ymin; y <= ymax; y++) {
      w.edge[n++] = {double(lo[y] + left), double(y + top)};
      w.edge[n++] = {double(hi[y] + left), double(y + top)};
    }
    double low = 1e9;
    Grid best{};
    for (int r = 0; r < 36; r++) {
      double t = r * numbers::pi / 72;
      P a{cos(t), sin(t)}, b = a.perp();
      double u = 1e9, v = 1e9, U = -1e9, V = -1e9;
      for (int k = 0; k < n; k++) {
        auto p = w.edge[k];
        double x = a.dot(p), y = b.dot(p);
        u = min(x, u);
        v = min(y, v);
        U = max(x, U);
        V = max(y, V);
      }
      double size = (U - u + V - v) * .5;
      if (size < low) {
        low = size;
        best = {a * ((U + u) * .5) + b * ((V + v) * .5), a * ((size + 1) * .1)};
      }
    }
    if (low < 7 || m < .33 * low * low)
      continue;
    double score = (inv ? -1 : 1) * border(im, best);
    if (score > 11)
      insert(out, {best, score});
  }
}
// Integrate a unit square through the nominal Gaussian and pixel aperture.
// A regularized back-projection removes the strong intercell mixing at
// sub-2-pixel pitch. Validate in sensor space before accepting a tiny read.
Hit tinyRead(Image im, Grid h, cms_print d) {
  double pitch = h.a.len();
  if (pitch < .76 || pitch > 2.7 || !im.inside(h.o, 7 * pitch + 2))
    return {};
  struct Sample {
    double obs, weight[9];
    int x, y;
  };
  static_assert(640 * sizeof(Sample) <= 60000);
  auto samples = new (im.scratch + 80000) Sample[640];
  int count = 0;
  int r = ceil(5.8 * pitch);
  P a = h.a * (1 / h.a.sq());
  auto cdf = [&](double x) {
    return kMsErfLut[clamp(512 + int(x * 125), 0, 1024)];
  };
  double amp =
      111.5 * (d.design == CMS_M3 ? .625 : ((d.fill ? d.fill : 80) * .02 - 1));
  for (int j = -r; j <= r; j++)
    for (int i = -r; i <= r; i++) {
      int x = int(h.o.x) + i, y = int(h.o.y) + j;
      P b = P{double(x), double(y)} - h.o;
      double u = a.dot(b) + 4, v = a.perp().dot(b) + 4;
      if (min({u, v, 8 - u, 8 - v}) < .02)
        continue;
      if (im.at(x, y) >= 246)
        continue;
      Sample &z = samples[count++];
      z.x = int(u);
      z.y = int(v);
      z.obs = im.at(x, y) - 123.5;
      double wx[3], wy[3];
      for (int k = 0; k < 3; k++) {
        double dx = (z.x + k - u) * pitch, dy = (z.y + k - v) * pitch;
        wx[k] = cdf(dx) - cdf(dx - pitch);
        wy[k] = cdf(dy) - cdf(dy - pitch);
      }
      for (int k = 0; k < 9; k++)
        z.weight[k] = wx[k % 3] * wy[k / 3];
    }
  if (count < 36 || (pitch > 1.05 && count < 54))
    return {};
  double value[100]{};
  for (int j = 0; j < 100; j++)
    if (j % 10 == 0 || j % 10 == 9 || j < 10 || j >= 90)
      value[j] = -amp;
  for (int it = 0; it < (pitch < 1.15 ? 14 : 6); it++) {
    double residual[100]{};
    for (int i = 0; i < count; i++) {
      auto &z = samples[i];
      int l = z.x + 10 * z.y;
      double e = z.obs;
      for (int k = 0; k < 9; k++)
        e -= value[l + k % 3 + 10 * (k / 3)] * z.weight[k];
      for (int k = 0; k < 9; k++)
        residual[l + k % 3 + 10 * (k / 3)] += e * z.weight[k];
    }
    for (int j = 0; j < 64; j++) {
      int l = 11 + j % 8 + 10 * (j / 8);
      value[l] =
          clamp(value[l] + 1.55 * residual[l] / (pitch * pitch), -amp, amp);
    }
  }
  int8_t y[64];
  int sum = 0;
  for (int j = 0; j < 64; j++) {
    y[j] = int(110 * value[11 + j % 8 + 10 * (j / 8)] / amp);
    sum += abs(y[j]);
  }
  if (sum < 1750)
    return {};
  cms_score score;
  cms_coarse(y, d.backend, &score);
  if (!admit(y, score) || score.state & 8 ||
      score.best - score.next < .135 * sum)
    return {};
  U w = action(kMsRep[score.state / 16], score.state & 15);
  for (int j = 0; j < 64; j++)
    value[11 + j % 8 + 10 * (j / 8)] = (w >> j & 1) ? -amp : amp;
  double aa = 0, ab = 0, bb = 0;
  for (int i = 0; i < count; i++) {
    auto &z = samples[i];
    int l = z.x + 10 * z.y;
    double v = 0;
    for (int k = 0; k < 9; k++)
      v += value[l + k % 3 + 10 * (k / 3)] * z.weight[k];
    aa += v * v;
    ab += v * z.obs;
    bb += z.obs * z.obs;
  }
  double rho = ab / sqrt(aa * bb + 1);
  // Fit the decoded blurred payload in image space. At very low pitch
  // the brightest guard transition can be a fraction of a pixel too far
  // outwards. Use the decoded interior to estimate the residual scale.
  if (rho > .79) {
    auto fit = [&](Grid t) {
      P unit = t.a * (1 / t.a.sq());
      double scale = t.a.len();
      double aa = 0, bb = 0, ab = 0;
      for (int j = -r; j <= r; j++)
        for (int i = -r; i <= r; i++) {
          int x = int(h.o.x) + i, y = int(h.o.y) + j;
          P b = P{double(x), double(y)} - t.o;
          double u = unit.dot(b) + 4, v = unit.perp().dot(b) + 4;
          if (min({u, v, 8 - u, 8 - v}) < .02)
            continue;
          int ix = int(u), iy = int(v);
          double val = 0, wx[3], wy[3];
          for (int k = 0; k < 3; k++) {
            double dx = (ix + k - u) * scale, dy = (iy + k - v) * scale;
            wx[k] = cdf(dx) - cdf(dx - scale);
            wy[k] = cdf(dy) - cdf(dy - scale);
          }
          for (int k = 0; k < 3; k++) {
            auto row = value + ix + (iy + k) * 10;
            val += wy[k] * (wx[0] * row[0] + wx[1] * row[1] + wx[2] * row[2]);
          }
          if (im.at(x, y) >= 246)
            continue;
          double obs = im.at(x, y) - 123.5;
          aa += val * val;
          bb += obs * obs;
          ab += val * obs;
        }
      return ab / sqrt(aa * bb + 1);
    };
    for (double step : {.18, .09, .045, .0225, .01125}) {
      for (int j = 0; j < 4; j++) {
        Grid q = h;
        for (int sign : {-1, 1}) {
          Grid t = q;
          P off = j % 2 ? P{0, step * sign} : P{step * sign, 0};
          if (j < 2)
            t.o = t.o + off;
          else
            t.a = t.a + off * .28;
          double s = fit(t);
          if (s > rho)
            rho = s, h = t;
        }
      }
    }
  }
  if (rho < .905 || ab < .52 * aa || ab > 1.45 * aa)
    return {};
  h.a = h.a * coarseSide(d);
  return {score.state / 16, 1, score.state % 16, h, rho};
}
double guardFit(Image im, Grid h) {
  double s = 0;
  int valid = 0;
  for (int j = 0; j < 4; j++, h.a = h.a.perp()) {
    for (int i = 0; i < 9; i++) {
      double x = double(i - 4) * 1.075;
      double a = im(h(x, 4.52)), b = im(h(x, 5.36)), c = im(h(x, 3.34));
      if (!isfinite(a + b + c))
        continue;
      s += min(55., 124 - a) + .45 * clamp(b - a, -40., 55.) +
           .28 * clamp(c - a, -40., 60.) - .55 * abs(b - 144) -
           .21 * abs(c - 124);
      ++valid;
    }
  }
  return valid >= 18 ? s / valid : 0.0;
}
// Refit the low-resolution DC guard from a high-frequency texture peak.
// This independent proposal is useful when dark background touches a side.
Hit texturePeak(Image im, cms_print d) {
  int h = min(66, min(im.w, im.h) / 2 - 16);
  if (h < 16)
    return {};
  constexpr int side = 134;
  auto integral = new (im.scratch) float[side][side]{};
  for (int j = 0; j < 2 * h; j++) {
    float sum = 0;
    for (int i = 0; i < 2 * h; i++) {
      int x = im.w / 2 + i - h, y = im.h / 2 + j - h;
      int a = im.at(x + 1, y) - im.at(x - 1, y),
          b = im.at(x, y + 1) - im.at(x, y - 1);
      // Favor texture with two independent derivative directions.
      int xx = 0, yy = 0, xy = 0;
      for (int k : {-1, 1})
        for (int l : {-1, 1}) {
          int u = im.at(x + k + 1, y + l) - im.at(x + k - 1, y + l);
          int v = im.at(x + k, y + l + 1) - im.at(x + k, y + l - 1);
          xx += u * u;
          yy += v * v;
          xy += u * v;
        }
      double eig = (double(xx) * yy - double(xy) * xy) / (1. + xx + yy);
      sum += min(eig, 2600.) + min(a * a + b * b, 1800) * .15;
      integral[j + 1][i + 1] = sum + integral[j][i + 1];
    }
  }
  P o{};
  double best = 0;
  for (int y = 8; y < 2 * h - 8; y++)
    for (int x = 8; x < 2 * h - 8; x++) {
      auto box = [&](int r) {
        return integral[y + r][x + r] - integral[y + r][x - r] -
               integral[y - r][x + r] + integral[y - r][x - r];
      };
      double s = .45 * box(5) + box(7) + .3 * box(8);
      if (s > best)
        best = s,
        o = {double(im.w / 2 + x - h) - .5, double(im.h / 2 + y - h) - .5};
    }
  if (best < 80000 || best > 910000)
    return {};
  Guess opts[6]{};
  for (int j = -2; j <= 2; j++)
    for (int i = -2; i <= 2; i++) {
      P c = o + P{.9 * i, .9 * j};
      Grid g{};
      double high = 0;
      for (int r = 0; r < 8; r++) {
        double a = r * numbers::pi / 16;
        for (double size : {.84, .93, 1., 1.15, 1.35, 1.55, 1.8, 2., 2.2}) {
          Grid q{c, P{cos(a), sin(a)} * size};
          double t = guardFit(im, q);
          if (t > high)
            high = t, g = q;
        }
      }
      if (high > 9)
        insert(opts, {g, high});
    }
  for (auto [g, score] : opts) {
    if (score <= 0)
      continue;
    for (double step : {.48, .24, .12, .06}) {
      for (int axis = 0; axis < 2; axis++) {
        auto q = g;
        for (int j = -1; j <= 1; j++)
          for (int i = -1; i <= 1; i++) {
            auto t = q;
            P offset{step * i, step * j};
            if (!axis)
              t.o = t.o + offset;
            else
              t.a = t.a + offset * .21;
            double s = guardFit(im, t);
            if (s > score)
              g = t, score = s;
          }
      }
    }
    for (double f : {1., 1.05, .96, .90, .85, .81, 1.1}) {
      auto q = g;
      q.a = q.a * f;
      auto hit = tinyRead(im, q, d);
      if (hit.id >= 0)
        return hit;
    }
  }
  return {};
}

Hit tiny(const Pyramid &p, cms_print d) {
  auto im = p.im[0];
  // Locate a narrow dark guard using radial differences. The following
  // rotation search tests the actual square perimeter.
  Guess seeds[20]{};
  int w = min(im.w / 2 - 16, 56), v = min(im.h / 2 - 16, 56);
  for (int r = 4; r <= 12; r++) {
    ptrdiff_t offsets[16], outer[16], inner[16];
    for (int j = 0; j < 16; j++) {
      double a = j * numbers::pi / 8;
      auto off = [&](double q) -> ptrdiff_t {
        return ptrdiff_t(lround(q * cos(a))) +
               ptrdiff_t(lround(q * sin(a))) * ptrdiff_t(im.stride);
      };
      offsets[j] = off(r);
      outer[j] = off(r + 2);
      inner[j] = off(r - 2);
    }
    for (int y = im.h / 2 - v; y < im.h / 2 + v; y++) {
      auto u = im.data + ptrdiff_t(y) * im.stride + im.w / 2 - w;
      int16_t scores[112]{};
      for (int j = 0; j < 16; j++) {
        auto a = u + offsets[j], b = u + outer[j], c = u + inner[j];
#if defined(CARACAL_WASM_SIMD128_ENABLED)
        wasm_ms_tiny_radial_accum(a, b, c, scores, 2 * w);
#else
        for (int x = 0; x < 2 * w; x++)
          scores[x] += min(int(b[x]), 155) + min(int(c[x]), 175) -
                       2 * max(63, int(a[x]));
#endif
      }
      for (int x = 0; x < 2 * w; x++)
        if (scores[x] > max(260., seeds[19].score))
          insert(seeds,
                 {{{double(x + im.w / 2 - w), double(y)}, {double(r), 0}},
                  double(scores[x])});
    }
  }
  Guess opts[4]{};
  P centers[12];
  int seen = 0;
  for (auto [seed, s] : seeds) {
    if (!s || seen == 9)
      break;
    bool duplicate = false;
    for (int k = 0; k < seen; k++)
      duplicate |= (centers[k] - seed.o).sq() < 6;
    if (duplicate)
      continue;
    centers[seen++] = seed.o;
    Grid h{};
    double best = 0;
    for (int i = 0; i < 12; i++) {
      double t = i * numbers::pi / 24;
      for (double r = seed.a.x - 1; r <= seed.a.x + 1; r += .5) {
        Grid q{seed.o, P{cos(t), sin(t)} * (r * .2)};
        double v = border(im, q);
        if (v > best)
          best = v, h = q;
      }
    }
    if (best < 6)
      continue;
    h = adjust(im, h, best);
    if (best > 10 && border(im, h) > 0)
      insert(opts, {h, best});
  }
  Hit winner{};
  for (auto [h, s] : opts) {
    if (!s)
      break;
    for (int offset : {0, 1, 2})
      for (double factor : {.99, 1.04, .945}) {
        auto t = h;
        t.a = t.a * factor;
        if (offset > 0)
          t.o = t.o + P{offset == 1 ? .21 : -.21, offset == 1 ? .21 : -.21};
        auto r = tinyRead(im, t, d);
        if (r.quality > winner.quality)
          winner = r;
        if (r.quality > .93)
          return r;
      }
  }
  if (winner.id < 0)
    return texturePeak(im, d);
  return winner;
}

Hit complete(const Pyramid &p, cms_print d, Work &w) {
  for (int l : {3, 2, 1, 0}) {
    Image im = p.im[l];
    // Postpone high-detail views to the local reader.
    for (int pass = 0; pass < 2; pass++) {
      Guess best[4]{};
      int threshold = pass ? 116 : 90;
      extract(im, w, threshold, false, best);
      if (!pass)
        extract(im, w, threshold, true, best);
      for (auto g : best) {
        if (!g.score)
          break;
        double score;
        auto h = adjust(im, g.h, score);
        if (!(score >= 27))
          continue;
        h = h.up(1 << l);
        if (l && h.a.len() < 6) {
          h = adjust(p.im[0], h, score);
          if (score < 15)
            continue;
        }
        if (h.a.len() < 2.55) {
          for (double factor : {.975, 1.02, .935}) {
            auto k = h;
            k.a = k.a * factor;
            auto v = tinyRead(p.im[0], k, d);
            if (v.id >= 0)
              return v;
          }
        }
        auto hit = read(p, h, d);
        if (hit.id >= 0 && ((border(im, g.h) < 0) == bool(hit.g & 8)))
          return hit;
      }
    }
  }
  return {};
}
// Partial payload. At the two-band crossover the low-pass edges lie
// on a comb, even when all four corners have left the image.
struct Edge {
  double x, y, w;
};
struct Phase {
  double score, x, y;
};
struct Comb {
  Edge e[1536];
  int count = 0;
  Phase score(double a, double b) const {
    double c = 0, s = 0;
    // The squared gradients were sorted by axis. Project them onto
    // the predicted cell frequency.
    for (int j = 0; j < count; j++) {
      int i = int(e[j].x * a + e[j].y * b);
      c += e[j].w * kMsCosLut[i & 255];
      s += e[j].w * kMsCosLut[(i - 64) & 255];
    }
    return {sqrt(c * c + s * s), c, s};
  }
};
Hit partial(const Pyramid &p, cms_print d) {
  int l = p.im[0].w > 1024 ? 3 : 2;
  Image im = p.im[l];
  P o{im.w * .5, im.h * .5};
  double cs = 0, sn = 0;
  auto each = [&](auto fn) {
    for (int y = max(2, im.h / 2 - 67); y < min(im.h - 2, im.h / 2 + 67); y++)
      for (int x = max(2, im.w / 2 - 75); x < min(im.w - 2, im.w / 2 + 75);
           x++) {
        if (max({im.at(x + 1, y), im.at(x - 1, y), im.at(x, y + 1),
                 im.at(x, y - 1)}) >= 246)
          continue;
        double a = im.at(x + 1, y) - im.at(x - 1, y),
               b = im.at(x, y + 1) - im.at(x, y - 1);
        double q = a * a + b * b;
        if (q < 5500)
          continue;
        fn(P{x - o.x, y - o.y}, a, b, q);
      }
  };
  each([&](P, double a, double b, double q) {
    double x = a * a - b * b, y = 2 * a * b;
    cs += (x * x - y * y) / q;
    sn += 2 * x * y / q;
  });
  if (hypot(cs, sn) < 1e6)
    return {};
  double t = atan2(sn, cs) * .25;
  static_assert(2 * sizeof(Comb) <= 80000);
  auto axes = new (im.scratch) Comb[2];
  each([&](P p, double a, double b, double q) {
    int i = abs(a * cos(t) + b * sin(t)) < abs(b * cos(t) - a * sin(t));
    auto &v = axes[i];
    if (v.count < 1536)
      v.e[v.count++] = {p.x, p.y, q};
  });
  if (min(axes[0].count, axes[1].count) < 80)
    return {};
  Grid h{};
  double best = 0, step = 0;
  auto test = [&](double r, double pitch) {
    P u{cos(r), sin(r)}, k = u * (256 / pitch);
    auto x = axes[0].score(k.x, k.y), y = axes[1].score(-k.y, k.x);
    double s = x.score * y.score;
    if (s <= best)
      return;
    best = s;
    step = r;
    auto phase = [](Phase p) { return atan2(p.y, p.x) / (2 * numbers::pi); };
    h = Grid{o, u * pitch}.shift(phase(x), phase(y));
  };
  for (int j = -4; j <= 4; j++)
    for (double pitch = 5.; pitch < 17.; pitch *= 1.042)
      test(t + .023 * j, pitch);
  for (double r : {.009, .0025}) {
    double angle = step, size = h.a.len();
    for (int j = -3; j <= 3; j++)
      for (int i = -3; i <= 3; i++)
        test(angle + r * j, size * (1 + i * r));
  }
  if (!best)
    return {};
  Guess options[6]{};
  for (int y = -5; y <= 5; y++)
    for (int x = -5; x <= 5; x++) {
      auto t = h.shift(x, y);
      double s = 0;
      int m = 0;
      for (int j = 0; j < 4; j++, t.a = t.a.perp())
        for (int i = 0; i < 16; i++) {
          double a = (i - 7.5) * .59;
          if (!im.inside(t(a, 5.2), 1.))
            continue;
          double w_val = im(t(a, 5.23)), b_val = im(t(a, 4.56));
          if (!isfinite(w_val + b_val))
            continue;
          s += w_val - b_val;
          m++;
        }
      if (m >= 15 && isfinite(s))
        insert(options, {t, abs(s) / sqrt(m)});
    }
  for (auto g : options) {
    if (!(g.score >= 140))
      break;
    auto hit = read(p, g.h.up(1 << l), d, true);
    if (hit.id >= 0)
      return hit;
  }
  return {};
}
} // namespace
Hit coarse(const Pyramid &p, cms_print d, void *scratch, bool clipped) {
  if (clipped) {
    auto hit = partial(p, d);
    if (hit.id >= 0)
      return hit;
    // Look for a compact, two-axis texture island before searching
    // tiny guards. Broad texture is handled by mesh and projective.
    auto m = p.im[0];
    int textured = 0, edge = 0;
    for (int y = m.h / 2 - min(64, m.h / 2 - 2);
         y < m.h / 2 + min(64, m.h / 2 - 2); y += 2)
      for (int x = m.w / 2 - min(64, m.w / 2 - 2);
           x < m.w / 2 + min(64, m.w / 2 - 2); x += 2) {
        int a = abs(m.at(x + 1, y) - m.at(x - 1, y)),
            b = abs(m.at(x, y + 1) - m.at(x, y - 1));
        textured += min(a, b) > 24;
        edge += max(a, b) > 52;
      }
    if (textured < 2 || edge > 400 || textured > 180)
      return {};
    // Reject broad single-edge clutter before the rotation sweep.
    int peak = 0;
    for (int j = max(4, m.h / 2 - 60); j <= min(m.h - 5, m.h / 2 + 60); j += 4)
      for (int i = max(4, m.w / 2 - 60); i <= min(m.w - 5, m.w / 2 + 60);
           i += 4) {
        int sum = 0;
        for (int y = j - 3; y <= j + 3; y += 2)
          for (int x = i - 3; x <= i + 3; x += 2) {
            int a = m.at(x + 1, y), b = m.at(x - 1, y), c = m.at(x, y + 1),
                d = m.at(x, y - 1);
            if (max({a, b, c, d}) < 246)
              sum += min(abs(a - b), abs(c - d)) > 18;
          }
        peak = max(peak, sum);
      }
    if (peak < 4)
      return {};
    return tiny(p, d);
  }
  auto im = p.im[2];
  int edges = 0;
  for (int y = im.h / 2 - 12; y < im.h / 2 + 12; y++)
    for (int x = im.w / 2 - 12; x < im.w / 2 + 12; x++) {
      if (x < 0 || y < 0 || x >= im.w - 1 || y >= im.h - 1)
        continue;
      edges += abs(im.at(x, y) - im.at(x + 1, y)) > 52;
    }
  if (edges > 220)
    return {};
  static_assert(sizeof(Work) <= 724 * 1024);
  return complete(p, d, *new (scratch) Work);
}
} // namespace ms
