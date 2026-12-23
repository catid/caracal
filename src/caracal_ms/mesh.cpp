#include "reader.hpp"
#include <complex>
#include <numbers>
namespace ms {
namespace {
using C = complex<float>;
constexpr int N = 128;
constexpr double tau = 2 * numbers::pi;
[[maybe_unused]] inline void fftLine128Scalar(float *re, float *im) {
  for (int d = 1; d < N; d *= 2) {
    int step = N / (2 * d);
    for (int i = 0; i < N; i += 2 * d)
      for (int j = 0; j < d; j++) {
        float are = re[i + j], aim = im[i + j];
        float ure = re[i + j + d], uim = im[i + j + d];
        float wre = kMsFftRootsRe[j * step], wim = kMsFftRootsIm[j * step];
        float bre = ure * wre - uim * wim;
        float bim = ure * wim + uim * wre;
        re[i + j] = are + bre;
        im[i + j] = aim + bim;
        re[i + j + d] = are - bre;
        im[i + j + d] = aim - bim;
      }
  }
}
inline void fftLine128(float *re, float *im) {
#if defined(CARACAL_WASM_SIMD128_ENABLED)
  wasm_ms_fft_line128(re, im);
#else
  fftLine128Scalar(re, im);
#endif
}
inline void fftTransform2D(Image im, C (&out)[N][N], P o, bool energy = false) {
  alignas(16) float tmp_re[N][N];
  alignas(16) float tmp_im[N][N];
  alignas(16) float row_re[N];
  alignas(16) float row_im[N];
  for (int j = 0; j < N; j++) {
    int y = int(o.y) + ((j + N / 2) % N - N / 2);
    float wj = kMsFftWin[j];
    for (int i = 0; i < N; i++) {
      int x = int(o.x) + ((i + N / 2) % N - N / 2);
      float v = 0;
      if (!energy) {
        if (unsigned(y) < unsigned(im.h) && unsigned(x) < unsigned(im.w) &&
            im.at(x, y) < 246)
          v = float(im.at(x, y) - 124);
      } else if (x > 0 && x + 1 < im.w && y > 0 && y + 1 < im.h) {
        int a = im.at(x + 1, y), b = im.at(x - 1, y), c = im.at(x, y + 1),
            d = im.at(x, y - 1);
        if (max({a, b, c, d}) < 246)
          v = float(((a - b) * (a - b) + (c - d) * (c - d)) * .005);
      }
      int ri = kMsFftRev[i];
      row_re[ri] = v * kMsFftWin[i] * wj;
      row_im[ri] = 0.f;
    }
    fftLine128(row_re, row_im);
    int rj = kMsFftRev[j];
    for (int i = 0; i < N; i++) {
      tmp_re[i][rj] = row_re[i];
      tmp_im[i][rj] = row_im[i];
    }
  }
  for (int i = 0; i < N; i++) {
    fftLine128(tmp_re[i], tmp_im[i]);
    for (int j = 0; j < N; j++)
      out[j][i] = C(tmp_re[i][j], tmp_im[i][j]);
  }
}
struct Peak {
  double score = 0;
  int x = 0, y = 0;
};
// The diagonal (1,1) and (-1,1) harmonics of the X have opposite
// phase. Together they give two axes modulo a half-period translation.
double cross(Image im, Grid h, int r, double corner = .115) {
  double s = 0;
  int m = 0;
  auto a = h.a * corner, b = h.b() * corner;
  for (int y = -r; y <= r; y++)
    for (int x = -r; x <= r; x++) {
      auto p = h(x, y);
      if (!im.inside(p, .2 * h.a.len()))
        continue;
      double v = im(p + a + b) + im(p - a - b) - im(p - a + b) - im(p + a - b);
      if (!isfinite(v))
        continue;
      s += v;
      m++;
    }
  return m >= (corner == .065 ? 3 : 6) ? s / m : 0;
}
int bases(Image im, Grid *grids, P o, double corner, bool affine) {
  C z[N][N];
  fftTransform2D(im, z, o, corner == .065 && !affine);
  auto at = [&](int x, int y) { return z[y & (N - 1)][x & (N - 1)]; };
  if (affine) {
    Peak peaks[20]{};
    for (int y = 0; y < 52; y++)
      for (int x = -51; x <= 51; x++) {
        int k = x * x + y * y;
        if (k < 38 || k > 2600 || (!y && x <= 0))
          continue;
        double q = norm(at(x, y)), s = q * sqrt(double(k));
        if (s < max(2.e8, peaks[19].score) || q < norm(at(x - 1, y)) ||
            q < norm(at(x + 1, y)) || q < norm(at(x, y - 1)) ||
            q < norm(at(x, y + 1)))
          continue;
        int j = 19;
        while (j && peaks[j - 1].score < s) {
          peaks[j] = peaks[j - 1];
          j--;
        }
        peaks[j] = {s, x, y};
      }
    auto locate = [&](Peak t) {
      auto [score, x, y] = t;
      auto off = [&](int a, int b) {
        double l = log(1 + norm(at(x - a, y - b))),
               r = log(1 + norm(at(x + a, y + b))), m = log(1 + norm(at(x, y)));
        return clamp(.5 * (r - l) / max(1.e-6, 2 * m - l - r), -.5, .5);
      };
      return P{x + off(1, 0), y + off(0, 1)};
    };
    double strengths[8]{};
    int count = 0;
    for (int i = 0; i < 12 && peaks[i].score; i++)
      for (int j = i + 1; j < 20 && peaks[j].score; j++) {
        P k = locate(peaks[i]), l = locate(peaks[j]);
        double det = k.perp().dot(l);
        if (abs(det) < .19 * sqrt(k.sq() * l.sq()))
          continue;
        double phase = -arg(at(peaks[i].x, peaks[i].y)) / tau,
               second = -arg(at(peaks[j].x, peaks[j].y)) / tau;
        if (det < 0) {
          det = -det;
          l = l * (-1);
          second = -second;
        }
        P u = l.perp() * (-N / det), v = k.perp() * (N / det);
        Grid grid{o + u * (phase + .5) + v * second, u - v, u + v};
        if (min(grid.a.len(), grid.b().len()) < 3 ||
            max(grid.a.len(), grid.b().len()) > 45)
          continue;
        double best = 0;
        Grid chosen{};
        for (int x : {-1, 0})
          for (int y : {0, 1}) {
            auto t = grid.shift(.5 * x, .5 * y);
            double sc = cross(im, t, 1, corner);
            if (abs(sc) > abs(best)) {
              best = sc;
              chosen = sc > 0 ? t : t.quarter();
            }
          }
        if (abs(best) < 42)
          continue;
        double weight = abs(best) * pow(peaks[i].score * peaks[j].score, .12);
        if (weight <= strengths[7])
          continue;
        int r = 7;
        while (r && strengths[r - 1] < weight) {
          strengths[r] = strengths[r - 1];
          grids[r] = grids[r - 1];
          r--;
        }
        strengths[r] = weight;
        grids[r] = chosen;
        count = min(8, count + 1);
      }
    return count;
  }
  auto strength = [&](int x, int y) {
    return double(norm(at(x, y))) * norm(at(-y, x));
  };
  Peak best[6]{};
  for (int y = 0; y < 52; y++)
    for (int x = 1; x < 52; x++) {
      int k = x * x + y * y;
      if (k < 42 || k > 2700)
        continue;
      double t = strength(x, y);
      double sc = t * k;
      if (sc < max(1.e16, best[5].score) || strength(x + 1, y) > t ||
          strength(x - 1, y) > t || strength(x, y + 1) > t ||
          strength(x, y - 1) > t)
        continue;
      int j = 5;
      while (j && best[j - 1].score < sc) {
        best[j] = best[j - 1];
        j--;
      }
      best[j] = {sc, x, y};
    }
  int count = 0;

  for (auto [score, x, y] : best) {
    if (score < 1.e16)
      break;
    auto offset = [&](int a, int b) {
      double l = log(1 + strength(x - a, y - b)),
             r = log(1 + strength(x + a, y + b)), m = log(1 + strength(x, y));
      return clamp(.5 * (r - l) / max(1.e-6, 2 * m - l - r), -.5, .5);
    };
    P k{x + offset(1, 0), y + offset(0, 1)};
    P a = (k - k.perp()) * (N / k.sq());
    double d = .5 - arg(at(x, y)) / tau, e = -arg(at(-y, x)) / tau;
    if (corner == .065 && !affine) {
      Grid t{o, k * (N / k.sq())};
      t = t.shift(d - .5, e).scale(8);
      double high = 0;
      Grid cand{};
      for (int i = -4; i < 4; i++)
        for (int j = -4; j < 4; j++) {
          Grid v = t.shift(i / 8., j / 8.);
          double s = cross(im, v, 2, corner);
          if (abs(s) > high) {
            high = abs(s);
            cand = s > 0 ? v : v.quarter();
          }
        }
      if (high > 70)
        grids[count++] = cand;
      continue;
    }
    Grid g{o, a};
    double high = 0;
    Grid h;
    for (int i : {0, 1})
      for (int j : {0, 1}) {
        auto b = g.shift((d - e + i) * .5, (d + e + j) * .5);
        double v = cross(im, b, 2, corner);
        if (abs(v) > abs(high)) {
          high = v;
          h = b;
        }
      }
    if (corner == .083) {
      grids[count++] = high < 0 ? g.quarter() : g;
      continue;
    }
    if (abs(high) < 26)
      continue;
    if (high < 0)
      h.a = h.a.perp();
    grids[count++] = h;
  }
  return count;
}
// Estimate the translation and complex scale from the two zero crossings
// at each vertex. Four samples on each arm cancel common irradiance.
Grid refine(Image im, Grid h, double corner = .12) {
  for (int step = 0; step < 5; step++) {
    double pitch = min(h.a.len(), h.b().len()),
           r = min(corner * pitch, step < 2 ? 8. : 3.),
           delta = min(.085 * pitch, max(.65, r * .6));
    P u = h.a * (1 / h.a.len()), v = h.b() * (1 / h.b().len());
    double xx = 0, yy = 0, xy = 0;
    P dx{}, dy{};
    double den = 0, scale = 0;
    P off{}, rot{};
    int R = h.axis.sq() ? 2 : step < 2 ? 3 : 5;
    for (int j = -R; j <= R; j++)
      for (int i = -R; i <= R; i++) {
        P p = h(i, j);
        if (!im.inside(p, 2 * r))
          continue;
        auto err = [&](P a, P b) {
          auto edge = [&](double t) {
            return im(p + a * t + b * r) - im(p + a * t - b * r);
          };
          double l = edge(-delta), m = edge(0), s = edge(delta);
          return P{clamp(-2 * delta * m / max(1., s - l), -delta, delta),
                   s - l};
        };
        auto x = err(u, v), y = err(v, u);
        if (!isfinite(x.y + y.y + x.x + y.x))
          continue;
        double w = clamp((min(x.y, y.y) - 32) / 200., 0., 1.);
        P d = u * x.x + v * y.x;
        xx += w * i * i;
        yy += w * j * j;
        xy += w * i * j;
        dx = dx + d * (i * w);
        dy = dy + d * (j * w);
        den += w;
        off = off + d * w;
        scale += w * (i * i + j * j);
        rot = rot + (d * i - d.perp() * j) * w;
      }
    if (den < 3 || scale < 3)
      break;
    h.o = h.o + off * (.75 / den);
    double det = xx * yy - xy * xy;
    if (h.axis.sq() && det > 1) {
      h.a = h.a + (dx * yy - dy * xy) * (.8 / det);
      h.axis = h.axis + (dy * xx - dx * xy) * (.8 / det);
    } else
      h.a = h.a + rot * (.75 / scale);
  }
  return h;
}
struct Read {
  int x, y;
  int s[8], p[8], hard, reliability, gap, fill;
};
struct PatternView {
  int n;
  const uint8_t *rows[8];
  const int (*perm)[8];
};
inline PatternView pattern(int n) {
  const int (*pm)[8] = (n <= 22) ? kMsPermMid : kMsPermFine;
  if (n == 20)
    return {20, {kMsPat20[0], kMsPat20[1], kMsPat20[2], kMsPat20[3], kMsPat20[4], kMsPat20[5], kMsPat20[6], kMsPat20[7]}, pm};
  if (n == 22)
    return {22, {kMsPat22[0], kMsPat22[1], kMsPat22[2], kMsPat22[3], kMsPat22[4], kMsPat22[5], kMsPat22[6], kMsPat22[7]}, pm};
  if (n == 66)
    return {66, {kMsPat66[0], kMsPat66[1], kMsPat66[2], kMsPat66[3], kMsPat66[4], kMsPat66[5], kMsPat66[6], kMsPat66[7]}, pm};
  if (n == 80)
    return {80, {kMsPat80[0], kMsPat80[1], kMsPat80[2], kMsPat80[3], kMsPat80[4], kMsPat80[5], kMsPat80[6], kMsPat80[7]}, pm};
  return {88, {kMsPat88[0], kMsPat88[1], kMsPat88[2], kMsPat88[3], kMsPat88[4], kMsPat88[5], kMsPat88[6], kMsPat88[7]}, pm};
}
bool sample(const Pyramid &py, Grid h, cms_print d, bool mid, Read &z) {
  double pitch = h.a.len();
  if (!py.im[0].inside(h(.5, .5), .68 * pitch))
    return false;
  double c = mid || !triple(d) ? .25 : .2;
  auto coord = [&](int x) {
    if (mid)
      return .125 + .25 * x;
    return x == 0   ? c * .5
           : x == 5 ? 1 - c * .5
                    : c + (x - .5) * (.25 - .5 * c);
  };
  int l = mid ? clamp(int(log2(max(1., pitch / 16))), 0, 3) : 0;
  auto at = [&](int i, int j) {
    double x = coord(i), y = coord(j);
    if (!mid)
      return py.im[0](h(x, y));
    double sum = 0;
    for (int b = 0; b < 4; b++)
      for (int a = 0; a < 4; a++)
        sum += py.area(l, h(x + (a - 1.5) / 16, y + (b - 1.5) / 16));
    return sum / 16;
  };
  int m = mid ? 3 : 5;
  if (!(at(0, 0) + at(m, m) - at(m, 0) - at(0, m) >= (mid ? 38 : 60)))
    return false;
  int q = mid ? 4 : 8;
  double s[8], p[8], sum = 0;
  for (int i = 0; i < 8; i++) {
    auto a = slot(mid, false, i);
    sum += s[i] = at(a.x, a.y);
    if (i < q) {
      auto b = slot(mid, true, i);
      sum += p[i] = at(b.x, b.y);
    }
  }
  if (!isfinite(sum))
    return false;
  double sign = sum > (8 + q) * 123 ? -1 : 1;
  z.fill = sign < 0;
  auto convert = [&](double *in, int *out, int n) {
    double mean = 0;
    for (int j = 0; j < n; j++)
      mean += in[j] / n;
    int best = -999, next = -999;
    for (int j = 0; j < n; j++) {
      int v = out[j] = clamp(int(round(sign * (in[j] - mean) * .16)), -25, 25);
      if (v > best) {
        next = best;
        best = v;
      } else
        next = max(next, v);
    }
    return best - next;
  };
  z.reliability = convert(s, z.s, 8);
  z.gap = convert(p, z.p, q);
  z.hard = max_element(z.s, z.s + 8) - z.s;
  return true;
}
struct Candidate {
  int score = -100000, x = 0, y = 0, g = 0;
};
Hit joint(const PatternView &pat, Grid h, Read *z, int count, cms_print d) {
  bool flex = d.design == CMS_M3;
  const int n = pat.n, q = 1 << bits(n);
  if (count < (flex ? 9 : 16))
    return {};
  sort(z, z + count,
       [](auto &a, auto &b) { return a.reliability > b.reliability; });
  Candidate rank[6];
  int total = 0;
  for (int i = 0; i < count; i++)
    total += z[i].s[z[i].hard] + *max_element(z[i].p, z[i].p + q);
  if (total < 6 * count)
    return {};
  // Repeated edges can maximize many tied templates at once. Require
  // independent, resolved pulses before searching translations.
  if (n > 22) {
    int strong = 0;
    for (int i = 0; i < count; i++)
      strong += min(z[i].reliability, z[i].gap) >= (flex ? 3 : 2);
    if (strong * (flex ? 2 : 3) < count || strong < 7)
      return {};
  }
  // Per-cell pip maxima and suffix bounds for exact additive upper-bound
  // certification: T(a, id) = q * R(a) + t[id] <= q * (R(a) + sum_{c in V(a)} pmax[c]).
  int pmax[36]{}, smax[36]{}, rem_ub[37]{};
  int sum_pmax = 0;
  for (int i = 0; i < count; ++i) {
    pmax[i] = *max_element(z[i].p, z[i].p + q);
    smax[i] = z[i].s[z[i].hard];
    sum_pmax += pmax[i];
  }
  for (int i = count - 1; i >= 0; --i)
    rem_ub[i] = rem_ub[i + 1] + smax[i] + pmax[i];

  // Enforce strict 2D (x + r.x in [0, n), y + r.y in [0, n)) bounds in the 6-cell
  // prefix filter so flattened 1D offsets never wrap across a row boundary.
  auto prefixMatches2D = [&](const uint8_t *t, int x, int y) {
    int matches = 0;
    for (int i = 0; i < 6; ++i) {
      const int ux = x + z[i].x, uy = y + z[i].y;
      matches += unsigned(ux) < unsigned(n) && unsigned(uy) < unsigned(n) &&
                 t[ux + n * uy] == z[i].hard;
    }
    return matches;
  };

  int unranked_best_s = -100000;
#if defined(CARACAL_WASM_SIMD128_ENABLED)
  {
    const int off6[6] = {
        z[0].x + n * z[0].y, z[1].x + n * z[1].y, z[2].x + n * z[2].y,
        z[3].x + n * z[3].y, z[4].x + n * z[4].y, z[5].x + n * z[5].y};
    const uint8_t hard6[6] = {
        uint8_t(z[0].hard), uint8_t(z[1].hard), uint8_t(z[2].hard),
        uint8_t(z[3].hard), uint8_t(z[4].hard), uint8_t(z[5].hard)};
    uint16_t hits[8192];
    for (int g = 0; g < 8; g++) {
      const uint8_t *t = pat.rows[g];
      const int nhits = wasm_ms_joint_prefix_hits(t, n * n, off6, hard6, hits);
      for (int hi = 0; hi < nhits; ++hi) {
        const int a = hits[hi];
        const int x = a % n, y = a / n;
        if (prefixMatches2D(t, x, y) < 3)
          continue;
        int s = 0;
        for (int i = 0; i < count; i++) {
          auto &r = z[i];
          s +=
              unsigned(x + r.x) < unsigned(n) && unsigned(y + r.y) < unsigned(n)
                  ? r.s[t[a + r.x + n * r.y]]
                  : -10;
        }
        if (s <= rank[5].score) {
          unranked_best_s = max(unranked_best_s, s);
          continue;
        }
        unranked_best_s = max(unranked_best_s, rank[5].score);
        int j = 5;
        while (j && rank[j - 1].score < s) {
          rank[j] = rank[j - 1];
          j--;
        }
        rank[j] = {s, x, y, g};
      }
    }
  }
#else
  for (int g = 0; g < 8; g++) {
    const uint8_t *t = pat.rows[g];
    for (int y = 0; y < n; y++)
      for (int x = 0; x < n; x++) {
        if (prefixMatches2D(t, x, y) < 3)
          continue;
        int a = x + n * y;
        int s = 0;
        for (int i = 0; i < count; i++) {
          auto &r = z[i];
          s +=
              unsigned(x + r.x) < unsigned(n) && unsigned(y + r.y) < unsigned(n)
                  ? r.s[t[a + r.x + n * r.y]]
                  : -10;
        }
        if (s <= rank[5].score) {
          unranked_best_s = max(unranked_best_s, s);
          continue;
        }
        unranked_best_s = max(unranked_best_s, rank[5].score);
        int j = 5;
        while (j && rank[j - 1].score < s) {
          rank[j] = rank[j - 1];
          j--;
        }
        rank[j] = {s, x, y, g};
      }
  }
#endif
  int top = -100000, next = top, bx = 0, by = 0;
  Hit best{};
  auto fw = kernel();
  auto evalReg = [&](int sc, int x, int y, int g) {
    alignas(64) int16_t t[4096]{};
    for (int i = 0; i < count; i++) {
      auto &r = z[i];
      auto [u, v] = act(x + r.x, y + r.y, n, inverse(g));
      if (unsigned(u) >= unsigned(n) || unsigned(v) >= unsigned(n))
        continue;
      int col[8]{};
      for (int j = 1; j < q; j++)
        col[j] = col[j & (j - 1)] ^ column(n, u, v, countr_zero(unsigned(j)));
      // Walsh expansion of the 4/8 one-pip templates, accumulating all
      // characters, including the interaction terms.
      for (int j = 0; j < q; j++) {
        int v0 = 0;
        for (int l = 0; l < q; l++)
          v0 += (__builtin_parity((l ^ bias(n, u, v)) & j) ? -1 : 1) *
                r.p[pat.perm[g][l]];
        t[col[j]] += v0;
      }
    }
    fw(t, 4096);
    for (int i = 0; i < ids; i++) {
      int s = sc * q + t[i];
      if (s > top) {
        next = top;
        top = s;
        bx = x;
        by = y;
        Grid b = h.shift(n * .5 - x, n * .5 - y);
        b = b.scale(n);
        best = {i, n <= 22 ? 2 : 3, g + 8 * ((g ^ (g >> 2)) & 1), b, 0};
      } else if (s > next)
        next = s;
    }
  };

  int n_ranked = 0;
  for (auto [sc, x, y, g] : rank) {
    if (sc < 0)
      break;
    ++n_ranked;
    evalReg(sc, x, y, g);
  }

  // Exact additive upper-bound fallback: if the 6-sync shortlist failed to
  // produce a qualifying lock (e.g. corrupted leading sync symbols with strong
  // payload pips) or if an unranked registration's additive upper bound can
  // still affect (top, next), evaluate the highest-bound residual registrations.
  const int min_top = int(ceil((count < 18 ? .92 : .80) * total * q));
  const int min_margin = max(5 * q, int(total * q * .024));
  const bool fast_ok = (top >= min_top && (top - next) >= min_margin);
  if (!fast_ok || (unranked_best_s > -90000 &&
                   q * (unranked_best_s + sum_pmax) > next)) {
    struct UbCand {
      int ub = -100000, sc = -100000, x = 0, y = 0, g = 0;
    };
    constexpr int kMaxExtra = 24;
    UbCand extra[kMaxExtra];
    const int base_req_raw =
        (top >= min_top) ? (next / q) : ((min_top - 1) / q);

    for (int g = 0; g < 8; ++g) {
      const uint8_t *t = pat.rows[g];
      for (int y = 0; y < n; ++y) {
        for (int x = 0; x < n; ++x) {
          bool already = false;
          for (int k = 0; k < n_ranked; ++k)
            if (rank[k].g == g && rank[k].x == x && rank[k].y == y) {
              already = true;
              break;
            }
          if (already)
            continue;
          const int req_raw = max(base_req_raw, extra[kMaxExtra - 1].ub / q);
          const int a = x + n * y;
          int sc = 0, ub_raw = 0;
          bool pruned = false;
          for (int i = 0; i < count; ++i) {
            const auto &r = z[i];
            if (unsigned(x + r.x) < unsigned(n) &&
                unsigned(y + r.y) < unsigned(n)) {
              const int sv = r.s[t[a + r.x + n * r.y]];
              sc += sv;
              ub_raw += sv + pmax[i];
            } else {
              sc -= 10;
              ub_raw -= 10;
            }
            if ((i == 5 || i == 11) && ub_raw + rem_ub[i + 1] <= req_raw) {
              pruned = true;
              break;
            }
          }
          if (pruned || sc < 0)
            continue;
          const int ub = q * ub_raw;
          if (ub <= ((top >= min_top) ? next : (min_top - 1)) ||
              ub <= extra[kMaxExtra - 1].ub)
            continue;
          int j = kMaxExtra - 1;
          while (j > 0 && extra[j - 1].ub < ub) {
            extra[j] = extra[j - 1];
            --j;
          }
          extra[j] = {ub, sc, x, y, g};
        }
      }
    }
    for (int k = 0; k < kMaxExtra; ++k) {
      if (extra[k].sc < 0)
        break;
      if (top >= min_top && extra[k].ub <= next && extra[k].ub < top)
        break;
      evalReg(extra[k].sc, extra[k].x, extra[k].y, extra[k].g);
    }
  }
  best.quality = double(top) / (total * q);
  if (best.quality < (count < 18 ? .92 : .80) ||
      top - next < max(5 * q, int(total * q * .024)))
    return {};
  if (n > 22) {
    int bad = 0;
    for (int i = 0; i < count; i++) {
      auto [x, y] = act(bx + z[i].x, by + z[i].y, n, inverse(best.g));
      if (unsigned(x) >= unsigned(n) || unsigned(y) >= unsigned(n) ||
          (base(d, best.id, x, y) ^ (best.g >> 3)) != z[i].fill)
        bad++;
    }
    if (bad > count / 8)
      return {};
  }
  return best;
}
#include "headliners.hpp"
Hit window(const Pyramid &p, Grid h, cms_print d, bool mid, const RsIndex *rs_db) {
  if (rs(d))
    return decodeRS(p, h, d, *rs_db);
  if (sparse(d))
    return decodeSparse(p, h, d);
  int n = side(d) / (mid ? 4 : 1);
  Read cells[64];
  int count = 0;
  int index[8][8];
  memset(index, -1, sizeof(index));
  for (int y = -4; y < 4; y++)
    for (int x = -4; x < 4; x++) {
      Read z{};
      z.x = x;
      z.y = y;
      if (sample(p, h.shift(x, y), d, mid, z)) {
        cells[count] = z;
        index[y + 4][x + 4] = count++;
      }
    }
  if (count < 9)
    return {};
  // Use a connected flood from the innermost valid cell. Irregular
  // fragments are admissible for M3, including non-square 9-cell sets.
  int start = 0;
  for (int i = 1; i < count; i++) {
    auto radius = [&](int k) {
      auto &r = cells[k];
      return abs(r.x + .5) + abs(r.y + .5);
    };
    if (radius(i) < radius(start))
      start = i;
  }
  Read z[36];
  bool seen[64]{};
  z[0] = cells[start];
  seen[start] = true;
  int m = 1;
  for (int i = 0; i < m && m < 36; i++)
    for (XY delta : {XY{1, 0}, {-1, 0}, {0, 1}, {0, -1}}) {
      int a = z[i].x + 4 + delta.x, b = z[i].y + 4 + delta.y;
      if (unsigned(a) >= 8 || unsigned(b) >= 8)
        continue;
      int k = index[b][a];
      if (k < 0 || seen[k])
        continue;
      seen[k] = true;
      z[m++] = cells[k];
      if (m == 36)
        break;
    }
  return joint(pattern(n), h, z, m, d);
}
} // namespace
Hit mesh(const Pyramid &p, cms_print d, void *scratch) {
  const RsIndex *rs_db = rs(d) ? new (scratch) RsIndex(side(d)) : nullptr;
  double corner = rs(d) ? .083 : sparse(d) ? .065 : .115;
  for (int pass : {0, 1, 2})
    for (int l : {2, 1, 3, 0}) {
      auto im = p.im[l];
      if (min(im.w, im.h) < 45)
        continue;
      P center{double(im.w / 2), double(im.h / 2)};
      if (pass == 2) {
        if (min(im.w, im.h) < 160)
          continue;
        int high = 0;
        for (int y = 64; y <= im.h - 64; y += max(24, (im.h - 128) / 4))
          for (int x = 64; x <= im.w - 64; x += max(24, (im.w - 128) / 4)) {
            if (abs(x - im.w / 2) + abs(y - im.h / 2) < 36)
              continue;
            int sc = 0;
            for (int j = -48; j < 48; j += 6)
              for (int i = -48; i < 48; i += 6) {
                int u = im.at(x + i, y + j), v = im.at(x + i + 3, y + j),
                    w = im.at(x + i, y + j + 3);
                if (max({u, v, w}) < 246)
                  sc += min(abs(u - v), abs(u - w));
              }
            if (sc > high) {
              high = sc;
              center = {double(x), double(y)};
            }
          }
        if (high < 1800)
          continue;
      }
      // A fixed X requires variation in both axes, locally and repeatedly.
      int corners = 0;
      for (int y = max(2, int(center.y) - 60);
           y < min(im.h - 2, int(center.y) + 60); y += 3)
        for (int x = max(2, int(center.x) - 60);
             x < min(im.w - 2, int(center.x) + 60); x += 3) {
          int a = im.at(x - 2, y - 2), b = im.at(x + 2, y - 2),
              c = im.at(x - 2, y + 2), e = im.at(x + 2, y + 2);
          if (max({a, b, c, e}) < 246)
            corners += abs(a + e - b - c) > 54;
        }
      if (corners < 12)
        continue;
      Grid b[8]{};
      int k = bases(im, b, center, corner, pass > 0);
      for (int i = 0; i < k; i++) {
        auto raw = b[i].up(1 << l);
        if (rs(d) && raw.a.len() >= 5) {
          for (int harmonic : {0, 1}) {
            Grid proposal = harmonic ? Grid{raw.o, (raw.a + raw.b()) * .5,
                                            (raw.b() - raw.a) * .5}
                                     : raw;
            if (!pass)
              proposal.axis = {};
            double peak = 0;
            Grid chosen{};
            for (int j = -2; j <= 2; j++)
              for (int k = -2; k <= 2; k++) {
                auto t = proposal.shift(.2 * j, .2 * k);
                double v = cross(p.im[0], t, 1, corner);
                if (abs(v) > peak) {
                  chosen = v > 0 ? t : t.quarter();
                  peak = abs(v);
                }
              }
            if (peak < 30)
              continue;
            if (!pass)
              chosen.axis = {};
            for (double step : {.075, .03}) {
              auto seed = chosen;
              peak = 0;
              for (int j = -1; j <= 1; j++)
                for (int k = -1; k <= 1; k++) {
                  auto t = seed.shift(j * step, k * step);
                  double v = cross(p.im[0], t, 2, corner);
                  if (v > peak) {
                    chosen = t;
                    peak = v;
                  }
                }
            }
            if (peak < 27)
              continue;
            auto improved = refine(p.im[0], chosen, corner);
            auto hit = window(p, improved, d, false, rs_db);
            if (hit.id >= 0)
              return hit;
          }
        }
        auto h = refine(p.im[0], raw, corner);
        double s = cross(p.im[0], h, pass ? 2 : 3, corner);
        if (rs(d) || sparse(d)) {
          if (s > 64) {
            auto hit = window(p, h, d, false, rs_db);
            if (hit.id >= 0)
              return hit;
          }
          if (s < 12 || s > 220)
            continue;
          for (int factor : {2, 3}) {
            Grid t = h.scale(factor), best{};
            double score = 0;
            for (int j = 0; j < factor; j++)
              for (int k = 0; k < factor; k++) {
                auto r = t.shift((k - factor / 2) / double(factor),
                                 (j - factor / 2) / double(factor));
                double v = cross(p.im[0], r, 2, corner);
                if (abs(v) > score) {
                  score = abs(v);
                  best = v > 0 ? r : r.quarter();
                }
              }
            if (score < 110)
              continue;
            auto hit = window(p, refine(p.im[0], best, corner), d, false, rs_db);
            if (hit.id >= 0)
              return hit;
          }
          continue;
        }
        if (s > 155) {
          auto hit = window(p, h, d, false, rs_db);
          if (hit.id >= 0)
            return hit;
        }
        if (s >= 15 && s < 200 && h.a.len() > 7) {
          // A strong second harmonic is common with the smaller M2 corners.
          Grid b{};
          double score = 0;
          for (int y = -2; y <= 2; y++)
            for (int x = -2; x <= 2; x++) {
              Grid t = h.shift(x * .5, y * .5);
              t = t.scale(2);
              double r = cross(p.im[0], t, 2);
              if (abs(r) > abs(score)) {
                score = r;
                b = t;
              }
            }
          if (abs(score) > 170) {
            if (score < 0)
              b = b.quarter();
            auto hit = window(p, refine(p.im[0], b), d, false, rs_db);
            if (hit.id >= 0)
              return hit;
          }
        }
        if (triple(d) && h.a.len() > 10 && s < 165) {
          // Resolve the (1,2)/(2,1) harmonics. Their axes differ from
          // the principal diagonals by atan(1/3).
          for (int sign : {-1, 1, 0, 2}) {
            Grid t{h.o, sign == 2 ? h.a * .5
                                  : h.a * (sign ? 1.5 : 3.) +
                                        h.a.perp() * (.5 * sign)},
                b{};
            double score = 0;
            for (int y = -3; y < 3; y++)
              for (int x = -3; x < 3; x++) {
                Grid q = t.shift(x / 6., y / 6.);
                double u = cross(p.im[0], q, 1);
                if (abs(u) > abs(score)) {
                  score = u;
                  b = q;
                }
              }
            if (abs(score) < 270)
              continue;
            if (score < 0)
              b = b.quarter();
            b = refine(p.im[0], b);
            if (cross(p.im[0], b, 2) < 250)
              continue;
            auto hit = window(p, b, d, false, rs_db);
            if (hit.id >= 0)
              return hit;
          }
        }
        if (s > 90 && s <= 155 && h.a.len() < 8) {
          auto hit = window(p, h, d, false, rs_db);
          if (hit.id >= 0)
            return hit;
        }
        if (triple(d) && s > 44) {
          if (h.a.len() > 32) {
            auto t = h;
            t = t.scale(.25);
            if (cross(p.im[0], t, 2) > 160) {
              auto fine = window(p, refine(p.im[0], t), d, false, rs_db);
              if (fine.id >= 0)
                return fine;
            }
          }
          auto hit = window(p, h, d, true, rs_db);
          if (hit.id >= 0)
            return hit;
        }
      }
    }
  return {};
}

bool verifyMsRowWrapAndAdditiveBound() {
  // 1. Cross-row 1D wraparound rejection check (n = 22, CMS_M1 mid band):
  // Construct 16 cells placed near the right print edge x0 = 19, y0 = 4 where
  // z[3..5] have r.x in {3, 4, 5} (so x0 + r.x >= 22 wraps into row y0 + 1 in 1D!).
  {
    const int n = 22;
    const auto pat = pattern(n);
    const uint8_t *t0 = pat.rows[0];
    Read z[16]{};
    const int x0 = 19, y0 = 4, a0 = x0 + n * y0;
    // First 2 cells in-bounds at (19,4), (20,4) match t0; z[2] at (21,4) mismatches;
    // z[3..5] have r.x = 3, 4, 5 (out-of-bounds 2D, wrapped in-bounds 1D to (0..2, 5)!).
    for (int i = 0; i < 6; ++i) {
      z[i].x = i;
      z[i].y = 0;
      z[i].reliability = 40 - i;
      z[i].gap = 10;
      int k1d = a0 + i;
      int target = (i == 2) ? ((t0[k1d] + 1) & 7) : int(t0[k1d]);
      for (int s = 0; s < 8; ++s)
        z[i].s[s] = (s == target) ? 20 : -3;
      z[i].hard = target;
      for (int l = 0; l < 4; ++l)
        z[i].p[l] = (l == 0) ? 15 : -5;
    }
    // Remaining 10 cells in-bounds with random contradictory pips so no valid codeword locks
    for (int i = 6; i < 16; ++i) {
      z[i].x = -(i % 3);
      z[i].y = 1 + (i - 6) / 3;
      z[i].reliability = 12;
      z[i].gap = 8;
      int ux = x0 + z[i].x, uy = y0 + z[i].y;
      int target = t0[ux + n * uy];
      for (int s = 0; s < 8; ++s)
        z[i].s[s] = (s == target) ? -10 : 2;
      z[i].hard = (target + 1) & 7;
      for (int l = 0; l < 4; ++l)
        z[i].p[l] = (l == (i & 3)) ? 12 : -4;
    }
    Grid g{{100.0, 100.0}, {12.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 16, cms_print{CMS_M1, 80});
    if (h.id >= 0)
      return false;
  }

  // 2. Corrupted-leading-4-sync-cells exact additive upper-bound rescue (n = 66, CMS_M3):
  // Corrupt the 4 highest-reliability sync cells z[0..3] so the 6-cell prefix has
  // only 2 < 3 matches at the true registration (tx = 17, ty = 23, g = 3, id = 357),
  // excluding it from the 6-sync prefix fastpath, while keeping strong pips & remaining sync.
  {
    const int n = 66, true_id = 357, tx = 17, ty = 23, tg = 3;
    const cms_print pr{CMS_M3, 0};
    const auto pat = pattern(n);
    const uint8_t *t = pat.rows[tg];
    Read z[25]{};
    int idx = 0;
    for (int dy = 0; dy < 5; ++dy) {
      for (int dx = 0; dx < 5; ++dx) {
        Read &r = z[idx];
        r.x = dx;
        r.y = dy;
        const int sx = tx + dx, sy = ty + dy;
        const auto [u, v] = act(sx, sy, n, inverse(tg));
        const int true_sync = t[sx + n * sy];
        const int true_pip_local = payload(n, true_id, u, v);
        // Observed rotated pip slot for canonical local pip true_pip_local:
        const int obs_pip = pat.perm[tg][true_pip_local];
        const bool corrupt_sync = (idx < 4);
        const int chosen_sync = corrupt_sync ? ((true_sync + 3) & 7) : true_sync;
        r.reliability = corrupt_sync ? (50 - idx) : 24;
        r.gap = 24;
        r.fill = base(pr, true_id, u, v) ^ ((tg ^ (tg >> 2)) & 1);
        for (int s = 0; s < 8; ++s)
          r.s[s] = (s == chosen_sync) ? (corrupt_sync ? 6 : 24) : -3;
        r.hard = chosen_sync;
        for (int l = 0; l < 8; ++l)
          r.p[l] = (l == obs_pip) ? 25 : -3;
        ++idx;
      }
    }
    Grid g{{200.0, 200.0}, {16.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 25, pr);
    if (h.id != true_id || (h.g & 7) != tg)
      return false;
  }
  return true;
}
} // namespace ms
