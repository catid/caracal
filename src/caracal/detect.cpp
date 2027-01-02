#include "fwht.hpp"
#include "internal.hpp"
#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif
namespace caracal {
Levels measure(Image im, Layout l, H h) {
  // 5th/95th percentiles over the tile and measured guard strips. The
  // guard strips alone are biased toward gray once pitch approaches PSF.
  double tile[144], dark[40], light[40];
  int n = 0, k = 0;
  for (int j = 0; j < 4; j++, h = h.turn())
    for (int i = 0; i < 10; i++) {
      double x = (i - 4.5) * .85;
      double w = im(h(x, -(l.edge + l.width * .5) * .5)),
             b = im(h(x, -(4 + l.edge) * .5));
      if (min(w, b) < 0 || max(w, b) >= 246)
        continue;
      light[k] = tile[n++] = w;
      dark[k++] = tile[n++] = b;
    }
  for (int i = 0; i < 64; i++) {
    double z = im(h(i % 8 - 3.5, i / 8 - 3.5));
    if (z >= 0 && z < 246)
      tile[n++] = z;
  }
  if (!n)
    return {0, 255, 255};
  sort(tile, tile + n, [](double a, double b) { return a < b; });
  double lo = tile[n / 20], hi = tile[n - 1 - n / 20];
  if (k) {
    sort(dark, dark + k, [](double a, double b) { return a < b; });
    sort(light, light + k, [](double a, double b) { return a < b; });
    lo = .7 * lo + .3 * dark[k / 2];
    hi = .7 * hi + .3 * light[k / 2];
  }
  return {lo, max(lo + 20., hi), tile[n - 1 - n / 20] - tile[n / 20],
          k > 10 ? light[k / 5] : hi};
}

namespace {
struct Tile {
  int64_t energy;
  int parent, head;
  // Union by size finishes before we thread the component lists.
  union {
    int count;
    int next;
  };
  uint8_t low, high;
};
struct Component {
  int64_t key;
  int root;
};
struct Scene {
  Image im;
  Layout l;
  Tile *t;
  int nx, ny;
  int root(int i) {
    while (t[i].parent != i) {
      int p = t[i].parent;
      t[i].parent = t[p].parent;
      i = t[i].parent;
    }
    return i;
  }
  void link(int i, int j) {
    if (t[j].parent < 0)
      return;
    i = root(i);
    j = root(j);
    if (i == j)
      return;
    if (t[i].count < t[j].count)
      swap(i, j);
    t[j].parent = i;
    t[i].count += t[j].count;
    t[i].energy += t[j].energy;
  }
  int segment(Component *comps, int pass = 0) {
    // Fused extrema and saturation density. Saturated tiles can connect two
    // fragments across a highlight, but never contribute contour samples.
    if (!pass)
      for (int y = 0; y < ny; y++) {
        int x = 0;
#if defined(__aarch64__)
        if (!im.hflip && !im.invert) {
          const uint8_t *r0 = im.data + ptrdiff_t(4 * y) * im.stride;
          const uint8_t *r1 = r0 + im.stride;
          const uint8_t *r2 = r1 + im.stride;
          const uint8_t *r3 = r2 + im.stride;
          const uint8x16_t v246 = vdupq_n_u8(246);
          const uint8x16_t vz = vdupq_n_u8(0);
          for (; x + 4 <= nx; x += 4) {
            uint8x16_t row0 = vld1q_u8(r0 + 4 * x);
            uint8x16_t row1 = vld1q_u8(r1 + 4 * x);
            uint8x16_t row2 = vld1q_u8(r2 + 4 * x);
            uint8x16_t row3 = vld1q_u8(r3 + 4 * x);
            uint8x16_t mn = vminq_u8(vminq_u8(row0, row1), vminq_u8(row2, row3));
            uint8x16_t mx = vmaxq_u8(vmaxq_u8(row0, row1), vmaxq_u8(row2, row3));
            uint8x8_t mn2 = vpmin_u8(vget_low_u8(mn), vget_high_u8(mn));
            uint8x8_t mn4 = vpmin_u8(mn2, mn2);
            uint8x8_t mx2 = vpmax_u8(vget_low_u8(mx), vget_high_u8(mx));
            uint8x8_t mx4 = vpmax_u8(mx2, mx2);

            uint8x16_t s =
                vsubq_u8(vsubq_u8(vz, vcgeq_u8(row0, v246)), vcgeq_u8(row1, v246));
            s = vsubq_u8(vsubq_u8(s, vcgeq_u8(row2, v246)), vcgeq_u8(row3, v246));
            uint32x4_t sat4 = vpaddlq_u16(vpaddlq_u8(s));

            uint32_t lo_pack = vget_lane_u32(vreinterpret_u32_u8(mn4), 0);
            uint32_t hi_pack = vget_lane_u32(vreinterpret_u32_u8(mx4), 0);
            uint32_t sats[4];
            vst1q_u32(sats, sat4);
            for (int k = 0; k < 4; ++k) {
              auto &a = t[y * nx + x + k];
              a.low = uint8_t((lo_pack >> (8 * k)) & 0xFFu);
              a.high = uint8_t((hi_pack >> (8 * k)) & 0xFFu);
              a.head = -1;
              a.parent = -1;
              a.count = 1;
              a.energy = sats[k] >= 7 ? -1 : 0;
            }
          }
        }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
        if (!im.hflip && nx <= 8192) {
          const uint8_t *r0 = im.data + ptrdiff_t(4 * y) * im.stride;
          const uint8_t *r1 = r0 + im.stride;
          const uint8_t *r2 = r1 + im.stride;
          const uint8_t *r3 = r2 + im.stride;
          auto lo_row = l.scratch, hi_row = lo_row + 8192;
          auto en_row = reinterpret_cast<int8_t *>(lo_row + 16384);
          x = wasm_segment_row(r0, r1, r2, r3, nx, im.invert, lo_row, hi_row,
                               en_row);
          for (int k = 0; k < x; ++k) {
            auto &a = t[y * nx + k];
            a.low = lo_row[k];
            a.high = hi_row[k];
            a.head = -1;
            a.parent = -1;
            a.count = 1;
            a.energy = en_row[k];
          }
        }
#elif defined(__SSE2__)
        if (!im.hflip && !im.invert) {
          const uint8_t *r0 = im.data + ptrdiff_t(4 * y) * im.stride;
          const uint8_t *r1 = r0 + im.stride;
          const uint8_t *r2 = r1 + im.stride;
          const uint8_t *r3 = r2 + im.stride;
          const __m128i v246 = _mm_set1_epi8(char(uint8_t(246)));
          const __m128i vz = _mm_setzero_si128();
          for (; x + 4 <= nx; x += 4) {
            __m128i row0 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(r0 + 4 * x));
            __m128i row1 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(r1 + 4 * x));
            __m128i row2 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(r2 + 4 * x));
            __m128i row3 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(r3 + 4 * x));
            __m128i mn = _mm_min_epu8(_mm_min_epu8(row0, row1), _mm_min_epu8(row2, row3));
            __m128i mx = _mm_max_epu8(_mm_max_epu8(row0, row1), _mm_max_epu8(row2, row3));
            mn = _mm_min_epu8(mn, _mm_srli_epi32(mn, 16));
            mn = _mm_min_epu8(mn, _mm_srli_epi32(mn, 8));
            mx = _mm_max_epu8(mx, _mm_srli_epi32(mx, 16));
            mx = _mm_max_epu8(mx, _mm_srli_epi32(mx, 8));

            __m128i c0 = _mm_cmpeq_epi8(_mm_max_epu8(row0, v246), row0);
            __m128i c1 = _mm_cmpeq_epi8(_mm_max_epu8(row1, v246), row1);
            __m128i c2 = _mm_cmpeq_epi8(_mm_max_epu8(row2, v246), row2);
            __m128i c3 = _mm_cmpeq_epi8(_mm_max_epu8(row3, v246), row3);
            __m128i s = _mm_sub_epi8(_mm_sub_epi8(vz, c0), c1);
            s = _mm_sub_epi8(_mm_sub_epi8(s, c2), c3);

            uint32_t lo_w[4], hi_w[4], sat_w[4];
            _mm_storeu_si128(reinterpret_cast<__m128i *>(lo_w), mn);
            _mm_storeu_si128(reinterpret_cast<__m128i *>(hi_w), mx);
            _mm_storeu_si128(reinterpret_cast<__m128i *>(sat_w), s);
            for (int k = 0; k < 4; ++k) {
              auto &a = t[y * nx + x + k];
              a.low = uint8_t(lo_w[k] & 0xFFu);
              a.high = uint8_t(hi_w[k] & 0xFFu);
              a.head = -1;
              a.parent = -1;
              a.count = 1;
              a.energy = ((sat_w[k] * 0x01010101u) >> 24) >= 7u ? -1 : 0;
            }
          }
        }
#endif
        for (; x < nx; x++) {
          int lo = 255, hi = 0, sat = 0;
          for (int j = 0; j < 4; j++)
            for (int k = 0; k < 4; k++) {
              int v = im.at(4 * x + k, 4 * y + j);
              sat += v >= 246;
              lo = min(lo, v);
              hi = max(hi, v);
            }
          auto &a = t[y * nx + x];
          a.low = lo;
          a.high = hi;
          a.head = -1;
          a.parent = -1;
          a.count = 1;
          a.energy = sat >= 7 ? -1 : 0;
        }
      }
    else
      for (int i = 0; i < nx * ny; i++) {
        auto &a = t[i];
        a.parent = a.head = -1;
        a.energy = a.low >= 230 ? -1 : 0;
        a.count = 1;
      }
    for (int y = 1; y < ny - 1; y++)
      for (int x = 1; x < nx - 1; x++) {
        int i = y * nx + x;
        auto &a = t[i];
        if (a.low > 116 && a.energy == 0)
          continue;
        int hi = max({a.high, t[i - 1].high, t[i + 1].high, t[i - nx].high,
                      t[i + nx].high});
        // Ratio compared by cross multiplication, with a read noise floor.
        if (a.energy != -1) {
          if (pass == 3) {
            if (hi < 198 || a.low > 42)
              continue;
          } else if (pass != 1) {
            if (!((hi >= 172 && a.low < 87) || (a.low < 15 && hi >= 44)))
              continue;
          } else if (!(hi >= 140 && a.low < 116 && hi - a.low >= 63))
            continue;
        }
        a.parent = i;
        a.energy = max({0, int(a.high) - a.low - 28, (hi - a.low - 50) / 4});
        for (int j : {i - 1, i - nx - 1, i - nx, i - nx + 1})
          link(i, j);
      }
    int n = 0;
    for (int i = 0; i < nx * ny; i++)
      if (t[i].parent >= 0) {
        int r = root(i);
        if (r == i && t[i].count >= 3 && t[i].energy > 165)
          comps[n++] = {t[i].energy, r};
        t[i].next = t[r].head;
        t[r].head = i;
      }
    int k = min(n, 32);
    partial_sort(comps, comps + k, comps + n,
                 [](auto a, auto b) { return a.key > b.key; });
    return k;
  }
  int points(int r, P *pts, int pass = 0) const {
    int n = 0;
    for (int i = t[r].head; i >= 0; i = t[i].next) {
      int x = 4 * (i % nx), y = 4 * (i / nx);
      if (t[i].low > 115)
        continue;
      int hi = max({t[i].high, t[i - 1].high, t[i + 1].high, t[i - nx].high,
                    t[i + nx].high});
      int th = pass == 3   ? 32
               : pass == 1 ? 116
                           : (pass == 2 ? 92 : (hi >= 170 ? 48 : 14));
#if defined(__aarch64__)
      if (!im.hflip && !im.invert && x >= 2 && x + 6 <= im.w && y >= 2 &&
          y + 6 <= im.h) {
        const ptrdiff_t s = im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * s + x;
        uint32x4_t rows4 = vdupq_n_u32(0);
        uint32_t w0, w1, w2, w3;
        memcpy(&w0, r0, 4);
        memcpy(&w1, r0 + s, 4);
        memcpy(&w2, r0 + 2 * s, 4);
        memcpy(&w3, r0 + 3 * s, 4);
        rows4 = vsetq_lane_u32(w0, rows4, 0);
        rows4 = vsetq_lane_u32(w1, rows4, 1);
        rows4 = vsetq_lane_u32(w2, rows4, 2);
        rows4 = vsetq_lane_u32(w3, rows4, 3);
        if (vminvq_u8(vreinterpretq_u8_u32(rows4)) >= uint8_t(th))
          continue;
      }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
      if (!im.hflip && !im.invert && x >= 2 && x + 6 <= im.w && y >= 2 &&
          y + 6 <= im.h) {
        uint32_t mask = wasm_edges_4x4_mask(
            im.data + ptrdiff_t(y) * im.stride + x, im.stride, th, pass, hi);
        for (; mask; mask &= mask - 1u) {
          int i = __builtin_ctz(mask);
          pts[n++] = {double(x + (i & 3)), double(y + (i >> 2))};
          if (n == 8192)
            return n;
        }
        continue;
      }
#elif defined(__SSE2__)
      if (!im.hflip && !im.invert && x >= 2 && x + 6 <= im.w && y >= 2 &&
          y + 6 <= im.h) {
        const ptrdiff_t s = im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * s + x;
        uint32_t w0, w1, w2, w3;
        memcpy(&w0, r0, 4);
        memcpy(&w1, r0 + s, 4);
        memcpy(&w2, r0 + 2 * s, 4);
        memcpy(&w3, r0 + 3 * s, 4);
        __m128i rows4 = _mm_setr_epi32(int(w0), int(w1), int(w2), int(w3));
        __m128i vth = _mm_set1_epi8(char(uint8_t(th)));
        if (_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_min_epu8(rows4, vth), vth)) ==
            0xFFFF)
          continue;
      }
#endif
      for (int j = y; j < y + 4; j++)
        for (int k = x; k < x + 4; k++) {
          int z = im.at(k, j);
          if (z >= th)
            continue;
          int a = im.at(k - 2, j), b = im.at(k + 2, j), c = im.at(k, j - 2),
              d = im.at(k, j + 2);
          int peak = max(max(a, b), max(c, d));
          if (peak < 246 && (pass == 3   ? peak >= 210
                             : pass == 1 ? peak > z + 35
                             : pass == 2 ? peak >= 157
                                         : (peak >= 190 ||
                                            (peak > 42 && z < 12 && hi < 145))))
            pts[n++] = {double(k), double(j)};
          if (n == 8192)
            return n;
        }
    }
    return n;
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
        if (wv < 0.0 || kv < 0.0 || (wv >= 252.0 && kv >= 238.0) ||
            wv - kv < 20.0)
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
      if (w >= 246 || k < 0 || w - k < 15)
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
      if (w >= 246 || k < 0)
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
double border(Image im, Layout l, H h) {
  double sum = 0;
  for (int j = 0; j < 4; j++, h = h.turn())
    for (int i = 0; i < 10; i++) {
      double x = (i - 4.5) * .85;
      double w = im(h(x, -(l.edge + l.width * .5) * .5)),
             b = im(h(x, -(4 + l.edge) * .5));
      if (min(w, b) >= 0)
        sum += (w - b) / (w + b + 32);
    }
  return sum / 40;
}
// Binary channel with one precursor and one postcursor. State stores
// the last two symbols. A black frame terminates both ends of each line.
void sequence(int8_t *y, int step) {
  for (int k = 0; k < 8; k++) {
    auto v = y + (step == 8 ? k : 8 * k);
    double cost[4] = {0, 0, 1e12, 1e12};
    int prev[8][4]{};
    for (int i = 0; i < 8; i++) {
      double next[4] = {1e12, 1e12, 1e12, 1e12};
      for (int a = 0; a < 4; a++)
        for (int b = 0; b <= (i == 7 ? 0 : 1); b++) {
          int state = (a % 2) * 2 + b;
          int model = 24 * ((a / 2) * 2 - 1) + 72 * ((a % 2) * 2 - 1) +
                      24 * (2 * b - 1);
          double e = v[i * step] - model;
          double d = cost[a] + (v[i * step] ? e * e : 0);
          if (d < next[state])
            next[state] = d, prev[i][state] = a;
        }
      copy_n(next, 4, cost);
    }
    int state = cost[0] <= cost[2] ? 0 : 2;
    for (int i = 7; i >= 0; i--) {
      state = prev[i][state];
      int z = v[i * step];
      if (z)
        v[i * step] = clamp(z + (state % 2 ? 42 : -42), -127, 127);
    }
  }
}
// Spectral-null-aware forward blurred-cell likelihood for heavy Gaussian / Disk defocus on FAR.
CARACAL_DET_NOINLINE static bool decodeForwardBlurFAR(Image im, const Layout &l,
                                                      const H &h, double bs,
                                                      int8_t out_y[64],
                                                      double &out_norm) {
  if (l.grid || l.mask || bs < 0.055)
    return false;
  P c0 = h(0, 0), cx1 = h(1, 0) - c0, cy1 = h(0, 1) - c0;
  const double pitch_px = min(cx1.len(), cy1.len());
  if (!(pitch_px >= 6.5 && pitch_px <= 160.0))
    return false;

  float obs16[16][16];
  double sum_obs = 0.0, sum_sq = 0.0;
  for (int sy = 0; sy < 16; ++sy) {
    const double v = -3.75 + sy * 0.5;
    for (int sx = 0; sx < 16; ++sx) {
      const double u = -3.75 + sx * 0.5;
      const double z = im(h(u, v));
      if (z < 0.0 || z >= 248.0)
        return false;
      obs16[sy][sx] = float(z);
      sum_obs += z;
      sum_sq += z * z;
    }
  }
  double q_bright = 0.0, b_dark = 0.0;
  int qb_cnt = 0;
  for (int k = -4; k <= 4; k += 2) {
    double q0 = im(h(k, -5.5)), b0 = im(h(k, -4.5));
    double q1 = im(h(k, 5.5)), b1 = im(h(k, 4.5));
    if (q0 >= 0 && b0 >= 0) {
      q_bright += q0;
      b_dark += b0;
      ++qb_cnt;
    }
    if (q1 >= 0 && b1 >= 0) {
      q_bright += q1;
      b_dark += b1;
      ++qb_cnt;
    }
  }
  if (qb_cnt < 4 || (q_bright - b_dark) / qb_cnt < 10.0)
    return false;
  const double mean_o = sum_obs * (1.0 / 256.0);
  const double var_o = sum_sq * (1.0 / 256.0) - mean_o * mean_o;
  if (var_o < 9.0)
    return false;

  constexpr double radii[3] = {0.70, 1.10, 1.55};
  double best_r2 = 0.0;
  int8_t best_y[64]{};

  for (int ri = 0; ri < 3; ++ri) {
    const double R = radii[ri];
    double G[8][8]{}, Ginv[8][8]{};
    for (int a = 0; a < 8; ++a) {
      Ginv[a][a] = 1.0;
      const double ca = -3.5 + a;
      for (int b = 0; b < 8; ++b) {
        const double cb = -3.5 + b;
        const double s = 0.78 * R;
        const double p1 = 0.5 * erfc(-(cb + 0.5 - ca) / (1.41421356 * s));
        const double p0 = 0.5 * erfc(-(cb - 0.5 - ca) / (1.41421356 * s));
        G[a][b] = p1 - p0 + (a == b ? 0.06 : 0.0);
      }
    }
    for (int i = 0; i < 8; ++i) {
      int piv = i;
      for (int r = i + 1; r < 8; ++r)
        if (abs(G[r][i]) > abs(G[piv][i]))
          piv = r;
      if (abs(G[piv][i]) < 1e-9)
        continue;
      if (piv != i) {
        for (int c = 0; c < 8; ++c) {
          swap(G[i][c], G[piv][c]);
          swap(Ginv[i][c], Ginv[piv][c]);
        }
      }
      const double invd = 1.0 / G[i][i];
      for (int c = 0; c < 8; ++c) {
        G[i][c] *= invd;
        Ginv[i][c] *= invd;
      }
      for (int r = 0; r < 8; ++r) {
        if (r == i)
          continue;
        const double f = G[r][i];
        for (int c = 0; c < 8; ++c) {
          G[r][c] -= f * G[i][c];
          Ginv[r][c] -= f * Ginv[i][c];
        }
      }
    }

    double C_obs[8][8]{}, tmp[8][8]{}, S_hat[8][8]{};
    const double mid_ref = 0.5 * ((q_bright + b_dark) / qb_cnt);
    for (int r = 0; r < 8; ++r)
      for (int c = 0; c < 8; ++c)
        C_obs[r][c] = 0.25 * (obs16[2 * r][2 * c] + obs16[2 * r][2 * c + 1] +
                              obs16[2 * r + 1][2 * c] +
                              obs16[2 * r + 1][2 * c + 1]) -
                      mid_ref;

    for (int r = 0; r < 8; ++r)
      for (int c = 0; c < 8; ++c) {
        double acc = 0.0;
        for (int k = 0; k < 8; ++k)
          acc += Ginv[r][k] * C_obs[k][c];
        tmp[r][c] = acc;
      }
    int8_t y_cand[64];
    double max_abs = 1e-6;
    for (int r = 0; r < 8; ++r)
      for (int c = 0; c < 8; ++c) {
        double acc = 0.0;
        for (int k = 0; k < 8; ++k)
          acc += tmp[r][k] * Ginv[c][k];
        S_hat[r][c] = acc;
        max_abs = max(max_abs, abs(acc));
      }
    for (int r = 0; r < 8; ++r)
      for (int c = 0; c < 8; ++c)
        y_cand[r * 8 + c] =
            int8_t(clamp(round(115.0 * S_hat[r][c] / max_abs), -127.0, 127.0));

    caracal_score_t sc{};
    caracal_score(y_cand, l.backend, &sc);
    if (sc.id < 0)
      continue;

    U wd = word(sc.id);
    int8_t pay[8][8];
    for (int r = 0; r < 8; ++r)
      for (int c = 0; c < 8; ++c)
        pay[r][c] = sign(wd, r * 8 + c) > 0 ? 1 : -1;

    const int max_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) ? 2 : 1;
    const int max_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) ? 2 : 1;
    for (int inv_f = 0; inv_f < max_inv; ++inv_f) {
      if (im.invert && inv_f != 0)
        continue;
      for (int mir_f = 0; mir_f < max_mir; ++mir_f) {
        for (int rot_f = 0; rot_f < 4; ++rot_f) {
          int8_t board24[24][24];
          for (int by = 0; by < 24; ++by) {
            const int cy = (by >> 1) - 6;
            for (int bx = 0; bx < 24; ++bx) {
              const int cx = (bx >> 1) - 6;
              int8_t val = 1;
              if (cx >= -5 && cx < 5 && cy >= -5 && cy < 5) {
                if (cx == -5 || cx == 4 || cy == -5 || cy == 4) {
                  val = -1;
                } else {
                  int pr = cy + 4, pc = cx + 4;
                  if (mir_f)
                    pc = 7 - pc;
                  for (int rr = 0; rr < rot_f; ++rr) {
                    int t = pr;
                    pr = pc;
                    pc = 7 - t;
                  }
                  val = int8_t(pay[pr][pc] * (inv_f ? -1 : 1));
                }
              }
              board24[by][bx] = val;
            }
          }
          const int krad = min(4, max(1, int(ceil(2.0 * R))));
          const double r2_lim = (2.0 * R + 0.35) * (2.0 * R + 0.35);
          double sO = 0, sP = 0, sOO = 0, sPP = 0, sOP = 0;
          for (int sy = 0; sy < 16; ++sy) {
            for (int sx = 0; sx < 16; ++sx) {
              int acc = 0, wcnt = 0;
              for (int dy = -krad; dy <= krad; ++dy) {
                for (int dx = -krad; dx <= krad; ++dx) {
                  if (dx * dx + dy * dy > r2_lim)
                    continue;
                  const int yy = clamp(sy + 4 + dy, 0, 23);
                  const int xx = clamp(sx + 4 + dx, 0, 23);
                  acc += board24[yy][xx];
                  ++wcnt;
                }
              }
              const double pred = double(acc) / max(1, wcnt);
              const double ob = obs16[sy][sx];
              sO += ob;
              sP += pred;
              sOO += ob * ob;
              sPP += pred * pred;
              sOP += ob * pred;
            }
          }
          constexpr double invN = 1.0 / 256.0;
          const double vO = sOO - sO * sO * invN;
          const double vP = sPP - sP * sP * invN;
          const double cOP = sOP - sO * sP * invN;
          if (vO > 16.0 && vP > 0.015 && cOP > 0.0) {
            const double r2 = (cOP * cOP) / (vO * vP);
            if (r2 > best_r2 && r2 >= 0.74) {
              best_r2 = r2;
              for (int r = 0; r < 8; ++r)
                for (int c = 0; c < 8; ++c) {
                  int pr = r, pc = c;
                  if (mir_f)
                    pc = 7 - pc;
                  for (int rr = 0; rr < rot_f; ++rr) {
                    int t = pr;
                    pr = pc;
                    pc = 7 - t;
                  }
                  best_y[r * 8 + c] = int8_t(clamp(
                      round(98.0 * pay[pr][pc] * (inv_f ? -1 : 1) * sqrt(r2)),
                      -120.0, 120.0));
                }
            }
          }
        }
      }
    }
  }
  if (best_r2 >= 0.74) {
    memcpy(out_y, best_y, 64);
    out_norm = 0.0;
    for (int i = 0; i < 64; ++i)
      out_norm += double(out_y[i]) * double(out_y[i]);
    return out_norm >= 65000.0;
  }
  return false;
}

enum class Lighting { Guard, Clusters, DeepShadow };
Hit decode(Image im, Layout l, H h, double bs, bool raw = false, int small = 0,
           bool mlse = false, Lighting light = Lighting::Guard) {
  auto levels = measure(im, l, h);
  if (light == Lighting::DeepShadow && levels.range < 105)
    return {};
  if (light == Lighting::Clusters) {
    // Resolve a foreshortened guard or a local shadow from the centers
    // of the two visible intensity clusters, excluding saturated cells.
    double sample[64];
    int n = 0;
    for (int i = 0; i < 64; i++) {
      double z = im(h(i % 8 - 3.5, i / 8 - 3.5));
      if (z >= 0 && z < 246)
        sample[n++] = z;
    }
    if (n < 24)
      return {};
    sort(sample, sample + n, [](double a, double b) { return a < b; });
    levels.black = sample[n / 6];
    levels.white = sample[5 * n / 6];
    if (levels.white - levels.black < 28)
      return {};
  }
  double farPitch = 1e6;
  int step = 8;
  int8_t y[64]{};
  double norm = 0;
  for (int i = 0; i < 64; i++) {
    double u = i % 8 - 3.5, v = i / 8 - 3.5;
    auto p = h(u, v), a = h(u + .5, v) - h(u - .5, v),
         b = h(u, v + .5) - h(u, v - .5);
    double pitch = abs(a.cross(b)) / max(.01, max(a.len(), b.len()));
    double z = im(p);
    if (z < 0)
      continue;
    if (pitch < farPitch)
      farPitch = pitch, step = a.sq() > b.sq() ? 8 : 1;
    if ((l.grid && !raw) || pitch > 4) {
      double t = 0;
      int cnt = 0;
      double r = l.grid && !raw && light == Lighting::Guard ? .22 : .115;
      for (double j : {-r, r})
        for (double k : {-r, r}) {
          double v_sub = im(p + a * j + b * k);
          if (v_sub >= 0) {
            t += v_sub;
            ++cnt;
          }
        }
      if (cnt > 0)
        z = t / cnt;
    }
    if (z >= 246)
      continue;
    if (!raw && pitch > 3 && p.x >= 5 && p.y >= 5 && p.x < im.w - 6 &&
        p.y < im.h - 6) {
      int xx = int(p.x + .5), yy = int(p.y + .5);
      bool glare = false;
      int radius = light == Lighting::DeepShadow ? 3 : 4;
      for (int j = -radius; j <= radius; j += radius)
        for (int k = -radius; k <= radius; k += radius) {
          int u = xx + j, v = yy + k;
          if (im.at(u, v) < 244)
            continue;
          int count = 0;
          for (int a = -1; a <= 1; a++)
            for (int b = -1; b <= 1; b++)
              count += im.at(u + a, v + b) >= 246;
          if (count >= 6)
            glare = true;
        }
      if (glare)
        continue;
    } else if (!raw && z >= 100 && p.x >= 2 && p.y >= 2 && p.x < im.w - 3 &&
               p.y < im.h - 3) {
      int x = int(p.x + .5), y = int(p.y + .5), sat = 0;
      for (int u = -2; u <= 2; u++)
        for (int v = -2; v <= 2; v++)
          sat += im.at(x + u, y + v) >= 246;
      if (sat >= 6)
        continue;
    }
    double mid = .5 * (levels.black + levels.white);
    double range = max(20., levels.white - levels.black);
    double val = 2 * (z - mid) / range;
    if (!raw && pitch > 3.5 && light != Lighting::Clusters) {
      // The darker guard strip is the local illumination reference.
      // Compress bright outliers around the measured midpoint.
      double pivot = mid;
      if (levels.shade > levels.black && levels.shade < mid * .8)
        pivot = (levels.black + levels.shade) * .5;
      // If no shaded quiet zone was visible, also test a dark
      // white cluster using a fraction of the measured dynamic range.
      if (light == Lighting::DeepShadow)
        pivot = levels.black + .11 * range;
      val = clamp(log((z + 4) / (pivot + 4)) / .72, -1., 1.);
    }
    y[i] = int8_t(clamp(round(120 * val), -127., 127.));
    norm += y[i] * y[i];
  }
  if (!small && !raw && !l.grid && !l.mask) {
    bool try_fwd = (norm < 65000);
    if (!try_fwd) {
      caracal_score_t rp{};
      caracal_score(y, l.backend, &rp);
      if (rp.id < 0 || (rp.best - rp.next) < 0.85 * sqrt(norm) ||
          rp.best < 4.55 * sqrt(norm))
        try_fwd = true;
    }
    if (try_fwd) {
      int8_t y_fb[64];
      double norm_fb = 0.0;
      if (decodeForwardBlurFAR(im, l, h, bs, y_fb, norm_fb)) {
        memcpy(y, y_fb, 64);
        norm = norm_fb;
      }
    }
  }
  if (norm < (small ? 6500 : 65000))
    return {};
  if (mlse) {
    if (!(farPitch < 1.8))
      return {};
    sequence(y, step);
    norm = 0;
    for (int8_t z : y)
      norm += z * z;
  }
  if (small >= 2) {
    double avg = 0;
    for (int8_t v : y)
      avg += v;
    avg /= 64;
    norm = 0;
    int8_t copy[64];
    memcpy(copy, y, 64);
    for (int j = 0; j < 64; j++) {
      double s = copy[j] - avg;
      if (small == 3) {
        double adj = 0;
        for (int k : {j - 1, j + 1, j - 8, j + 8})
          if (k >= 0 && k < 64 && abs(k % 8 - j % 8) <= 1)
            adj += copy[k] - avg;
        s -= .16 * adj;
      }
      y[j] = int8_t(clamp(round(s), -127., 127.));
      norm += y[j] * y[j];
    }
    if (norm < 7500)
      return {};
  }
  bool allow_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  bool allow_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
  int best = -20000, next = -20000, id = -1, rot = 0;
  uint8_t hit_mir = 0, raw_inv = 0;

  if (!l.mask ||
      (rotMask8(l.mask) == l.mask && mirrorMask8(l.mask) == l.mask)) {
    caracal_score_t r{};
    int8_t observed[64];
    if (l.mask) {
      for (int k = 0; k < 64; ++k)
        observed[k] = (l.mask >> k & 1) ? 0 : y[k];
    }
    caracal_score(l.mask ? observed : y, l.backend, &r);
    if (r.id < 0)
      return {};
    if (r.mirrored && !allow_mir)
      return {};
    if (im.invert) {
      // In inverted-border pass, payload must also be inverted in the original
      // image (so r.inverted == 0 in im)
      if (r.inverted)
        return {};
    } else {
      if (r.inverted && !allow_inv)
        return {};
    }
    id = r.id;
    best = r.best;
    next = r.next;
    rot = r.rot;
    hit_mir = r.mirrored;
    raw_inv = r.inverted;
  } else {
    // Asymmetric erasure_mask: score all 8 dihedral orientations x 3,664
    // canonical codewords via the workspace-unpacked 16x4 nibble LUT (+0 B
    // .rodata / .wasm):
    //
    //   kD4Words[id] (64 bits) -> 16 nibble groups g=0..15 in
    //   caracal_workspace_t y_orient[o][4g..4g+3]  -> 16-entry int16 group sum
    //   split into (lut_lo, lut_hi) SIMD byte shuffle      -> exact 16-bit
    //   correlation in [-8192, +8192] (0 spills)
    //
    // All 8 orientations compete for (best, next) before post-winner flag
    // rejection.
    alignas(16) int8_t y_orient[8][64];
    int8_t cur[64];
    memcpy(cur, y, 64);
    for (int j = 0; j < 4; ++j) {
      for (int mir = 0; mir < 2; ++mir) {
        int8_t *yc = y_orient[mir * 4 + j];
        memcpy(yc, cur, 64);
        if (mir) {
          for (int row = 0; row < 8; ++row)
            for (int col = 0; col < 4; ++col)
              swap(yc[row * 8 + col], yc[row * 8 + (7 - col)]);
        }
        for (int k = 0; k < 64; ++k)
          if (l.mask >> k & 1)
            yc[k] = 0;
      }
      int8_t tmp[64];
      for (int k = 0; k < 64; ++k)
        tmp[k] = cur[k % 8 * 8 + 7 - k / 8];
      memcpy(cur, tmp, 64);
    }
    caracal_score_t r = scoreAsymD4(l.asym_lut, y_orient, l.backend);
    id = r.id;
    best = r.best;
    next = r.next;
    rot = r.rot;
    hit_mir = r.mirrored;
    raw_inv = r.inverted;
    if (id < 0 || (hit_mir && !allow_mir))
      return {};
    if (im.invert ? (raw_inv != 0) : (raw_inv && !allow_inv))
      return {};
  }

  for (int j = 0; j < rot; j++) {
    h = h.turn();
    int8_t tmp[64];
    for (int k = 0; k < 64; k++)
      tmp[k] = y[k % 8 * 8 + 7 - k / 8];
    memcpy(y, tmp, 64);
  }
  if (hit_mir) {
    h = h.flipX();
    for (int row = 0; row < 8; ++row)
      for (int col = 0; col < 4; ++col)
        swap(y[row * 8 + col], y[row * 8 + (7 - col)]);
  }
  if (raw_inv) {
    for (int k = 0; k < 64; ++k)
      y[k] = int8_t(-clamp(int(y[k]), -127, 127));
  }
  if (l.mask) {
    norm = 0;
    for (int i = 0; i < 64; ++i) {
      if (l.mask >> i & 1)
        y[i] = 0;
      norm += y[i] * y[i];
    }
    if (norm < (small ? 6500 : 65000))
      return {};
  }
  double margin = (best - next) / sqrt(norm);
  if (id < 0 || margin < (small ? .28 : .85) ||
      best < (small ? 4.6 : 4.55) * sqrt(norm))
    return {};
  U w = word(id);
  double prior_debit = 14.0 + (allow_mir ? 1.0 : 0.0) + (allow_inv ? 1.0 : 0.0);
  double bits = -100;
  for (double b : {.5, 1., 2., 4., 8.}) {
    double s = -prior_debit - log2(5.), scale = b * 8 / sqrt(norm);
    for (int j = 0; j < 64; j++)
      s += logEvidence(y[j] * sign(w, j) * scale);
    bits = max(bits, s);
  }
  if (bits < (small                      ? 1
              : bs > .4 && margin > 1.20 ? 10
                                         : 14) ||
      bs < (small ? .045 : .069))
    return {};
  if (!small) {
    // A barcode can look persuasive after glare erasures. Test the
    // strongest pattern of arbitrary repeated rows or columns against
    // the same samples. Each stripe independently chooses its polarity.
    int horizontal = 0, vertical = 0;
    for (int i = 0; i < 8; ++i) {
      int row = 0, col = 0;
      for (int j = 0; j < 8; ++j) {
        row += y[8 * i + j];
        col += y[8 * j + i];
      }
      horizontal += abs(row);
      vertical += abs(col);
    }
    if (best <= max(horizontal, vertical))
      return {};
    // VTC alone can reward a checkerboard alias. Limit the fraction of
    // contradictory contrast after erasures, especially on weak reads.
    int mass = 0;
    for (int8_t u : y)
      mass += abs(int(u));
    if (best < mass * (margin >= 1 && bits >= 14 ? .74
                       : bits >= 21              ? .80
                                                 : .91))
      return {};
    if (bits < 21 && (bs < .26 || (bits < 16 && abs(h.g) + abs(h.h) > .042)))
      return {};
    auto q = h.corners(l.edge);
    for (int i = 0; i < 4; i++) {
      auto a = (q[(i + 1) % 4] - q[i]).len(),
           b = (q[(i + 3) % 4] - q[(i + 2) % 4]).len();
      if (!(a > (bits >= 16 ? .22 : .38) * b))
        return {};
    }
  }
  Hit ret{h, id, bits, margin};
  ret.mirrored = hit_mir;
  ret.inverted = uint8_t(im.invert ? 1 : raw_inv);
  ret.payload_inverted_only = (!im.invert && raw_inv != 0);
  return ret;
}
Hit tiny(Image im, Layout l, P center, double size);
// A quiet strip can be narrower than a segmentation tile, especially on
// the foreshortened side. Trace individual horizontal dark runs before
// rejecting the frame. Components store only run endpoints for their hull.
struct Run {
  int parent, next, first, count;
  uint16_t x, end, y;
};
template <class Accept>
bool contours(Image im, Run *runs, int capacity, P *points, int threshold,
              Accept accept, const Tile *support = nullptr) {
  // Saturated runs can connect two visible arcs. Only their unsaturated
  // endpoints are allowed to determine the convex outline.
  bool bridge = support != nullptr;
  auto ink = [&](int value, int x, int y) {
    if (value < threshold)
      return true;
    if (!bridge)
      return false;
    int nx = im.w / 4;
    return value >= 246 || (x / 4 < nx && y / 4 < im.h / 4 &&
                            support[(y / 4) * nx + x / 4].energy < 0);
  };
  int first = 0, n = 0;
  auto root = [&](int i) {
    while (runs[i].parent != i) {
      runs[i].parent = runs[runs[i].parent].parent;
      i = runs[i].parent;
    }
    return i;
  };
  bool saturated = false;
  for (int y = 0; y < im.h && !saturated; y++) {
    int prev = first;
    first = n;
#if defined(__aarch64__)
    if (!bridge && !im.hflip && !im.invert) {
      const uint8_t *row = im.data + ptrdiff_t(y) * im.stride;
      const uint8_t th8 = uint8_t(threshold);
      for (int x = 0; x < im.w;) {
        while (x + 16 <= im.w && vminvq_u8(vld1q_u8(row + x)) >= th8)
          x += 16;
        while (x < im.w && row[x] >= th8)
          ++x;
        if (x == im.w)
          break;
        int a = x++;
        while (x + 16 <= im.w && vmaxvq_u8(vld1q_u8(row + x)) < th8)
          x += 16;
        while (x < im.w && row[x] < th8)
          ++x;
        if (n == capacity) {
          saturated = true;
          break;
        }
        runs[n] = {n, -1, -1, x - a, uint16_t(a), uint16_t(x), uint16_t(y)};
        while (prev < first && runs[prev].end < a + (threshold > 100))
          ++prev;
        int r = n++;
        for (int j = prev; j < first && runs[j].x <= x - (threshold > 100);
             j++) {
          int k = root(j);
          if (k == r)
            continue;
          if (runs[r].count < runs[k].count)
            swap(r, k);
          runs[k].parent = r;
          runs[r].count += runs[k].count;
        }
      }
      continue;
    }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
    if (!bridge && !im.hflip) {
      const uint8_t *row = im.data + ptrdiff_t(y) * im.stride;
      const uint8_t th8 = uint8_t(threshold);
      for (int x = 0; x < im.w;) {
        x = wasm_skip_ge_u8(row, x, im.w, th8, im.invert);
        if (x == im.w)
          break;
        int a = x++;
        x = wasm_skip_lt_u8(row, x, im.w, th8, im.invert);
        if (n == capacity) {
          saturated = true;
          break;
        }
        runs[n] = {n, -1, -1, x - a, uint16_t(a), uint16_t(x), uint16_t(y)};
        while (prev < first && runs[prev].end < a + (threshold > 100))
          ++prev;
        int r = n++;
        for (int j = prev; j < first && runs[j].x <= x - (threshold > 100);
             j++) {
          int k = root(j);
          if (k == r)
            continue;
          if (runs[r].count < runs[k].count)
            swap(r, k);
          runs[k].parent = r;
          runs[r].count += runs[k].count;
        }
      }
      continue;
    }
#elif defined(__SSE2__)
    if (!bridge && !im.hflip && !im.invert) {
      const uint8_t *row = im.data + ptrdiff_t(y) * im.stride;
      const __m128i vth = _mm_set1_epi8(char(uint8_t(threshold)));
      const __m128i vthm1 = _mm_set1_epi8(char(uint8_t(threshold - 1)));
      for (int x = 0; x < im.w;) {
        while (x + 16 <= im.w) {
          __m128i v =
              _mm_loadu_si128(reinterpret_cast<const __m128i *>(row + x));
          // Unsigned v >= threshold  <=>  min_epu8(v, threshold) == threshold
          if (_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_min_epu8(v, vth), vth)) !=
              0xFFFF)
            break;
          x += 16;
        }
        while (x < im.w && row[x] >= threshold)
          ++x;
        if (x == im.w)
          break;
        int a = x++;
        while (x + 16 <= im.w) {
          __m128i v =
              _mm_loadu_si128(reinterpret_cast<const __m128i *>(row + x));
          // Unsigned v <= threshold-1  <=>  max_epu8(v, threshold-1) ==
          // threshold-1
          if (_mm_movemask_epi8(
                  _mm_cmpeq_epi8(_mm_max_epu8(v, vthm1), vthm1)) != 0xFFFF)
            break;
          x += 16;
        }
        while (x < im.w && row[x] < threshold)
          ++x;
        if (n == capacity) {
          saturated = true;
          break;
        }
        runs[n] = {n, -1, -1, x - a, uint16_t(a), uint16_t(x), uint16_t(y)};
        while (prev < first && runs[prev].end < a + (threshold > 100))
          ++prev;
        int r = n++;
        for (int j = prev; j < first && runs[j].x <= x - (threshold > 100);
             j++) {
          int k = root(j);
          if (k == r)
            continue;
          if (runs[r].count < runs[k].count)
            swap(r, k);
          runs[k].parent = r;
          runs[r].count += runs[k].count;
        }
      }
      continue;
    }
#endif
    for (int x = 0; x < im.w;) {
      while (x < im.w && !ink(im.at(x, y), x, y))
        ++x;
      if (x == im.w)
        break;
      int a = x++;
      while (x < im.w && ink(im.at(x, y), x, y))
        ++x;
      if (n == capacity) {
        saturated = true;
        break;
      }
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
      if (bridge) {
        while (left <= right && im.at(left, u.y) >= threshold)
          left++;
        while (left <= right && im.at(right, u.y) >= threshold)
          right--;
        if (left > right)
          continue;
      }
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
    if (area < 130 || r.count < .23 * area ||
        (!bridge && r.count > 1.13 * area))
      continue;
    if (accept(q))
      return true;
    if (++tried == 36)
      break;
  }
  return false;
}
struct Peak {
  P p;
  double weight;
};
int peaks(Image im, Tile *t, int nx, int ny, Peak *peaks) {
  // The minimum eigenvalue of a small gradient tensor suppresses isolated
  // lines. The tile extrema have already been computed by segmentation.
  int n = 0;
  for (int y = 1; y < ny - 1; y++)
    for (int x = 1; x < nx - 1; x++) {
      auto &z = t[y * nx + x];
      z.energy = 0;
      if (z.high - z.low < 34 || z.low > 150)
        continue;
      int a = 0, b = 0, c = 0;
#if defined(__aarch64__)
      if (!im.hflip && !im.invert) {
        int32x4_t va = vdupq_n_s32(0), vb = va, vc = va;
        for (int j = y * 4; j < y * 4 + 4; j++) {
          const uint8_t *r0 = im.data + ptrdiff_t(j) * im.stride + x * 4;
          const uint8_t *rm = r0 - im.stride;
          const uint8_t *rp = r0 + im.stride;
          int16x4_t u4 = vget_low_s16(vreinterpretq_s16_u16(
              vsubl_u8(vld1_u8(r0 + 1), vld1_u8(r0 - 1))));
          int16x4_t v4 = vget_low_s16(
              vreinterpretq_s16_u16(vsubl_u8(vld1_u8(rp), vld1_u8(rm))));
          va = vmlal_s16(va, u4, u4);
          vb = vmlal_s16(vb, v4, v4);
          vc = vmlal_s16(vc, u4, v4);
        }
        a = vaddvq_s32(va);
        b = vaddvq_s32(vb);
        c = vaddvq_s32(vc);
      } else
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
      if (!im.hflip && !im.invert) {
        wasm_tile_grad_tensor(im.data + ptrdiff_t(y * 4) * im.stride + x * 4,
                              im.stride, a, b, c);
      } else
#endif
        for (int j = y * 4; j < y * 4 + 4; j++)
          for (int i = x * 4; i < x * 4 + 4; i++) {
            int u = im.at(i + 1, j) - im.at(i - 1, j),
                v = im.at(i, j + 1) - im.at(i, j - 1);
            a += u * u;
            b += v * v;
            c += u * v;
          }
      z.energy = int(double(double(a) * b - double(c) * c) / (a + b + 1));
    }
  for (int y = 2; y < ny - 2; y++)
    for (int x = 2; x < nx - 2; x++) {
      auto p = t + y * nx + x;
      if (p->energy < 4000)
        continue;
      double wt = 0, dx = 0, dy = 0;
      for (int j = -1; j <= 1; j++)
        for (int i = -1; i <= 1; i++) {
          double u = p[j * nx + i].energy;
          wt += u;
          dx += u * i;
          dy += u * j;
        }
      if (wt < 20000)
        continue;
      P q{x * 4 + 1.5 + 4 * dx / wt, y * 4 + 1.5 + 4 * dy / wt};
      int r = 0;
      for (; r < n; r++)
        if ((peaks[r].p - q).sq() < 100)
          break;
      if (r == n && n < 8)
        n++;
      if (r == 8)
        r = min_element(peaks, peaks + 8,
                        [](auto a, auto b) { return a.weight < b.weight; }) -
            peaks;
      if (wt > peaks[r].weight)
        peaks[r] = {q, wt};
    }
  for (int i = 1; i < n; i++)
    for (int j = i; j > 0 && peaks[j].weight > peaks[j - 1].weight; j--)
      swap(peaks[j], peaks[j - 1]);
  return n;
}
} // namespace
} // namespace caracal
size_t frameBytes(int w, int h) {
  using namespace caracal;
  if (w < 16 || h < 16 || w > 32768 || h > 32768)
    return 0;
  const uint64_t tiles = uint64_t(w / 4) * uint64_t(h / 4);
  const uint64_t bytes =
      64 + 131072 + uint64_t(kAsymD4Bytes) + 24576 * uint64_t(sizeof(P)) +
      tiles * uint64_t(sizeof(Tile) + sizeof(Component) + sizeof(Run));
  return bytes > uint64_t(PTRDIFF_MAX) ? 0 : size_t(bytes);
}
// Gray frame -> connected guard or local saddle grid -> soft D4 scores
//            -> evidence and support gates -> refinement -> metric pose
static int detectImpl(const ReaderConfig *cfg, caracal_workspace_t ws,
                      const uint8_t *data, int w, int h, int stride,
                      caracal_detection_t *out, int capacity) {
  using namespace caracal;
  auto need = frameBytes(w, h);
  if (!need || ws.bytes < need || !cfg || !data || !ws.data || !out ||
      capacity < 1 || stride < w || !caracal_print_width(cfg->profile) ||
      uint64_t(stride) * uint64_t(h) > uint64_t(PTRDIFF_MAX))
    return -1;
  if (popcount(cfg->erasure_mask) > 16)
    return -1;
  Layout l = layout(cfg->profile, cfg->print_width);
  l.mask = cfg->erasure_mask;
  l.flags = cfg->detect_flags;
  if (!l.valid() || (l.sheet && l.mask))
    return -1;
  bool allow_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  bool allow_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
  int nx = w / 4, ny = h / 4;
  const uintptr_t aligned_base =
      (reinterpret_cast<uintptr_t>(ws.data) + 63u) & ~uintptr_t(63u);
  auto *asym_buf = reinterpret_cast<uint8_t *>(aligned_base);
  if (l.mask &&
      !(rotMask8(l.mask) == l.mask && mirrorMask8(l.mask) == l.mask)) {
    initAsymD4Lut(asym_buf);
    l.asym_lut = asym_buf;
  }
  l.backend = cfg->backend;
  l.scratch = asym_buf + kAsymD4Bytes;
  auto mem = l.scratch + 131072;
  P *pts = new (mem) P[24576];
  auto t = new (pts + 24576) Tile[nx * ny];
  auto comps = new (t + nx * ny) Component[nx * ny];
  int found = 0;
  auto unflip_hit = [&](Hit &hit) {
    H h0 = hit.h;
    double wm1 = w - 1.0;
    hit.h = {wm1 * h0.g - h0.a,
             wm1 * h0.h - h0.b,
             wm1 - h0.c,
             h0.d,
             h0.e,
             h0.f,
             h0.g,
             h0.h};
    for (int i = 0; i < hit.count; ++i)
      hit.mesh[i].x = wm1 - hit.mesh[i].x;
    hit.mirrored = 1;
  };
  const bool blur_enabled = (l.flags & CARACAL_FLAG_MOTION_BLUR) != 0;
  double blur_theta = 0.0;
  const double blur_len =
      (blur_enabled && !l.sheet)
          ? estimateMotionBlurLength(Image{data, w, h, stride}, blur_theta)
          : 0.0;

  auto project_hit_se3 = [&](Hit &hit) -> bool {
    const bool valid_intrinsics =
        (l.flags & CARACAL_FLAG_POSE) != 0 && isfinite(cfg->fx) &&
        isfinite(cfg->fy) && isfinite(cfg->cx) && isfinite(cfg->cy) &&
        isfinite(cfg->side_m) && cfg->fx > 4.0 && cfg->fy > 4.0 &&
        cfg->side_m > 0.0;
    if (!valid_intrinsics) {
      Quad qc = hit.h.corners(l.width * 0.5);
      double sgn0 = 0.0;
      for (int i = 0; i < 4; ++i) {
        if (!isfinite(qc[i].x) || !isfinite(qc[i].y) ||
            abs(qc[i].x) > 1e6 || abs(qc[i].y) > 1e6)
          return false;
        P e1 = qc[(i + 1) & 3] - qc[i];
        P e2 = qc[(i + 2) & 3] - qc[(i + 1) & 3];
        double cr = e1.cross(e2);
        if (!(abs(cr) > 4.0))
          return false;
        if (i == 0)
          sgn0 = cr;
        else if (cr * sgn0 <= 0.0)
          return false;
      }
      return true;
    }
    const auto *ws_b = static_cast<const uint8_t *>(ws.data);
    const size_t sc_off = size_t(l.scratch - ws_b);
    double R_se3[9]{}, tr_se3[3]{};
    bool have_se3 = false;
    H ph = hit.mirrored ? hit.h.flipX() : hit.h;
    if (sc_off < ws.bytes) {
      auto *pts81 = reinterpret_cast<caracal_point_t *>(l.scratch);
      const size_t pts_bytes = 81 * sizeof(caracal_point_t);
      const size_t rem_ws = ws.bytes - sc_off;
      if (rem_ws > pts_bytes + caracal_calibration_workspace_size(1)) {
        const double cell_step = l.cells() * 0.125;
        const double m_per_cell = cfg->side_m / l.width;
        int np = 0;
        for (int iy = -4; iy <= 4; ++iy) {
          for (int ix = -4; ix <= 4; ++ix) {
            double cu = ix * cell_step, cv = iy * cell_step;
            P ip = ph(cu, cv);
            if (isfinite(ip.x) && isfinite(ip.y))
              pts81[np++] = {cu * m_per_cell, cv * m_per_cell, ip.x, ip.y};
          }
        }
        if (np >= 16) {
          caracal_camera_t cam{};
          caracal_camera_init(&cam);
          cam.fx = cfg->fx;
          cam.fy = cfg->fy;
          cam.cx = cfg->cx;
          cam.cy = cfg->cy;
          caracal_pose_t p_se3{};
          caracal_workspace_t pws{l.scratch + pts_bytes, rem_ws - pts_bytes};
          if (caracal_estimate_pose(&cam, pws, {pts81, np}, nullptr, &p_se3) ==
                  CARACAL_OK &&
              p_se3.pose.translation[2] > 1e-6) {
            memcpy(R_se3, p_se3.pose.rotation, sizeof(R_se3));
            memcpy(tr_se3, p_se3.pose.translation, sizeof(tr_se3));
            have_se3 = true;
          }
        }
      }
    }
    if (!have_se3) {
      ReaderConfig rc_pose = *cfg;
      rc_pose.pose = true;
      caracal_detection_t tmp{};
      pose(rc_pose, l, hit, tmp);
      if (tmp.pose_valid && tmp.translation[2] > 1e-6) {
        memcpy(R_se3, tmp.rotation, sizeof(R_se3));
        memcpy(tr_se3, tmp.translation, sizeof(tr_se3));
        have_se3 = true;
      }
    }
    if (!have_se3)
      return false;
    const double sc = cfg->side_m / (l.width * tr_se3[2]);
    H ph_se3{(cfg->fx * R_se3[0] + cfg->cx * R_se3[6]) * sc,
             (cfg->fx * R_se3[1] + cfg->cx * R_se3[7]) * sc,
             cfg->fx * (tr_se3[0] / tr_se3[2]) + cfg->cx,
             (cfg->fy * R_se3[3] + cfg->cy * R_se3[6]) * sc,
             (cfg->fy * R_se3[4] + cfg->cy * R_se3[7]) * sc,
             cfg->fy * (tr_se3[1] / tr_se3[2]) + cfg->cy,
             R_se3[6] * sc,
             R_se3[7] * sc};
    hit.h = hit.mirrored ? ph_se3.flipX() : ph_se3;
    if (hit.count > 0 && l.sheet) {
      const double hc = 0.5 * l.cells();
      int mc = 0;
      for (int vy = 1; vy < l.cells(); ++vy)
        for (int vx = 1; vx < l.cells(); ++vx)
          hit.mesh[mc++] = hit.h(double(vx) - hc, double(vy) - hc);
    }
    return true;
  };

  auto overlaps_committed = [&](const H &hh) {
    for (int j = 0; j < found; j++) {
      Quad qj;
      P cj{};
      for (int i = 0; i < 4; i++) {
        qj[i] = {out[j].corners[2 * i], out[j].corners[2 * i + 1]};
        cj = cj + qj[i] * .25;
      }
      P uv_in_j = fromQuad(qj, 1).inv()(hh().x, hh().y);
      if (isfinite(uv_in_j.x) && isfinite(uv_in_j.y) &&
          max(abs(uv_in_j.x), abs(uv_in_j.y)) <= 1.05)
        return true;
      P j_in_hit = hh.inv()(cj.x, cj.y);
      if (isfinite(j_in_hit.x) && isfinite(j_in_hit.y) &&
          max(abs(j_in_hit.x), abs(j_in_hit.y)) <= l.width * .525)
        return true;
    }
    return false;
  };

  auto commit_on = [&](Hit &&hit, Image active_im) {
    if (hit.id < 0)
      return false;
    if (found >= capacity)
      return true;
    if (overlaps_committed(hit.h))
      return false;
    if (cfg->refine) {
      const auto *ws_base = static_cast<const uint8_t *>(ws.data);
      const size_t scratch_off = size_t(l.scratch - ws_base);
      bool edge_blurred = (blur_len >= 7.0);
      if (blur_enabled && !l.sheet && !edge_blurred) {
        // Direct 4-side +-2.5 px normal-slope check on hit.h's outer border:
        // sharp 0 px frames jump ~190 DN across 5 px on all 4 sides; >= 8 px blur
        // drops at least two sides below 135 DN even on sparse CARACAL_FAR tags!
        const double er = l.edge;
        const P mids[4] = {{0, -er}, {er, 0}, {0, er}, {-er, 0}};
        const P nrms[4] = {{0, -1}, {1, 0}, {0, 1}, {-1, 0}};
        double min_jump = 255.0;
        int valid_sides = 0;
        for (int s = 0; s < 4; ++s) {
          P pm = hit.h(mids[s].x, mids[s].y);
          P pn = (hit.h(mids[s].x + nrms[s].x * 0.25,
                        mids[s].y + nrms[s].y * 0.25) -
                  pm)
                     .unit();
          double v_out = active_im(pm + pn * 2.5);
          double v_in = active_im(pm - pn * 2.5);
          if (v_out >= 0 && v_in >= 0) {
            min_jump = min(min_jump, abs(v_out - v_in));
            ++valid_sides;
          }
        }
        if (valid_sides >= 3 && min_jump < 135.0)
          edge_blurred = true;
      }
      if (blur_enabled && !l.sheet && edge_blurred &&
          scratch_off < ws.bytes) {
        // Save outer-pass scratch header? Note: l.scratch[0..131072] is unused by Scene/pts/t/comps!
        // Only superResolveHitMotionBlur uses BlurFixedScratch (~240 KiB), so if multiple == false we can use l.scratch directly;
        // even when multiple == true, Scene/t/comps sit AFTER pts (l.scratch + 131072 + 393216 = +524 KiB >> sizeof(BlurFixedScratch))!
        H saved_h = hit.h;
        if (!superResolveHitMotionBlur(active_im, l, l.scratch,
                                       ws.bytes - scratch_off, hit) ||
            !project_hit_se3(hit)) {
          hit.h = saved_h;
          refine(active_im, l, hit);
        }
      } else {
        refine(active_im, l, hit);
      }
    }
    pose(*cfg, l, hit, out[found++]);
    return !cfg->multiple || found >= capacity;
  };
  auto run_mesh_modes = [&](bool inv_mode) {
    for (int mir_mode = 0; mir_mode < (allow_mir ? 2 : 1); ++mir_mode) {
      if (found >= capacity || (found && !cfg->multiple))
        return true;
      Image mim{data, w, h, stride, mir_mode != 0, inv_mode};
      do {
        int before = found;
        Hit mh = mesh(mim, l, cfg->multiple ? out : nullptr, found);
        if (mh.id < 0)
          break;
        if (mir_mode)
          unflip_hit(mh);
        if (inv_mode)
          mh.inverted = 1;
        if (commit_on(std::move(mh),
                      Image{data, w, h, stride, false, inv_mode}) ||
            before == found)
          break;
      } while (cfg->multiple && found < capacity);
    }
    return found > 0 && (!cfg->multiple || found >= capacity);
  };
  auto commit_blur = [&](Hit &&hit) {
    if (hit.id < 0)
      return false;
    if (found >= capacity)
      return true;
    if (overlaps_committed(hit.h) || !project_hit_se3(hit))
      return false;
    pose(*cfg, l, hit, out[found++]);
    return !cfg->multiple || found >= capacity;
  };
  auto run_blur_modes = [&](bool inv_mode) {
    const auto *ws_base = static_cast<const uint8_t *>(ws.data);
    const size_t scratch_off = size_t(l.scratch - ws_base);
    if (scratch_off >= ws.bytes)
      return false;
    uint8_t *blur_mem = l.scratch;
    const size_t blur_bytes = ws.bytes - scratch_off;
    for (int mir_mode = 0; mir_mode < (allow_mir ? 2 : 1); ++mir_mode) {
      if (found >= capacity || (found && !cfg->multiple))
        return true;
      Image mim{data, w, h, stride, mir_mode != 0, inv_mode};
      int pass_iter = 0;
      const double pre_len = (!inv_mode && !l.sheet) ? blur_len : -1.0;
      const double pre_theta =
          (mir_mode && blur_theta > 1e-12) ? (numbers::pi - blur_theta) : blur_theta;
      do {
        int before = found;
        Hit bh = detectMotionBlur(mim, l, blur_mem, blur_bytes,
                                  cfg->multiple ? out : nullptr, found,
                                  pass_iter > 0, pre_len, pre_theta);
        ++pass_iter;
        if (bh.id < 0)
          break;
        if (mir_mode)
          unflip_hit(bh);
        if (inv_mode)
          bh.inverted = 1;
        if (commit_blur(std::move(bh)) || before == found)
          break;
      } while (cfg->multiple && found < capacity);
    }
    return found > 0 && (!cfg->multiple || found >= capacity);
  };
  if (l.sheet) {
    if (run_mesh_modes(false))
      return found;
    if (allow_inv && run_mesh_modes(true))
      return found;
    if (blur_enabled) {
      if (run_blur_modes(false))
        return found;
      if (allow_inv)
        run_blur_modes(true);
    }
    return found;
  }
  auto run_outer_pass = [&](bool inv_mode) -> bool {
    Image im{data, w, h, stride, false, inv_mode};
    caracal::Scene sc{im, l, t, nx, ny};
    auto commit = [&](Hit &&hit) { return commit_on(std::move(hit), im); };
    for (int pass = 0; pass < 4; pass++) {
      int n = sc.segment(comps, pass == 0 ? 0 : 4 - pass);
      struct Spot {
        P p;
        double d;
      };
      Spot spots[32];
      int ns = 0;
      for (int i = 0; i < n; i++) {
        if ((pass == 1 || pass == 2) && i >= 5)
          break;
        int k = sc.points(comps[i].root, pts, pass == 0 ? 0 : 4 - pass);
        if (k < 8)
          continue;
        P *hp = pts + 8192;
        int m = hull(pts, k, hp);
        double x0 = w, x1 = 0, y0 = h, y1 = 0;
        for (int a = 0; a < m; a++)
          x0 = min(x0, hp[a].x), x1 = max(x1, hp[a].x), y0 = min(y0, hp[a].y),
          y1 = max(y1, hp[a].y);
        double span = max(x1 - x0, y1 - y0);
        if (ns < 32 && pass == 3 && span <= 32 &&
            min(x1 - x0, y1 - y0) >= .52 * span && span >= 4)
          spots[ns++] = {{(x1 + x0) * .5, (y1 + y0) * .5}, span};
        if (span < 15 || (pass == 1 && span < 38))
          continue;
        Quad q;
        if (!caracal::quad(hp, m, q) || !align(im, q))
          continue;
        H a = fromQuad(q, l.edge);
        if (!((abs(a.g) + abs(a.h)) * l.edge < .85))
          continue;
        double bs = border(im, l, a);
        if (bs < .069)
          continue;
        auto hit = decode(im, l, a, bs);
        if (hit.id < 0)
          hit = decode(im, l, a, bs, true);
        if (hit.id < 0 && bs > .13)
          hit = decode(im, l, a, bs, false, 0, false, Lighting::Clusters);
        if (hit.id < 0 && bs > .09 && (a(1, 0) - a()).sq() > 12 &&
            (a(0, 1) - a()).sq() > 12)
          hit = decode(im, l, a, bs, false, 0, false, Lighting::DeepShadow);
        if (hit.id < 0 && bs > .15)
          hit = decode(im, l, a, bs, true, 0, true);
        if (commit(std::move(hit)))
          return true;
      }
      for (int i = 0; i < min(ns, 3); i++)
        if (commit(tiny(im, l, spots[i].p, spots[i].d)))
          return true;
    }
    if (l.flags & CARACAL_FLAG_FAST)
      return false;
    auto runs = new (comps + nx * ny) Run[nx * ny];
    auto trace = [&](Quad q) {
      // Try both the gradient-aligned outline and the raw support expanded
      // half a pixel along each normal when very short sides lack votes.
      Quad saved = q;
      for (int j = 0; j < 2; j++) {
        if (!j && !align(im, q))
          continue;
        if (j) {
          for (int k = 0; k < 4; k++) {
            auto a = (saved[k] - saved[(k + 3) % 4]).unit().perp();
            auto b = (saved[(k + 1) % 4] - saved[k]).unit().perp();
            q[k] = saved[k] - (a + b) * (.6 / max(.2, 1 + a.dot(b)));
          }
        }
        H a = fromQuad(q, l.edge);
        if (!((abs(a.g) + abs(a.h)) * l.edge < .78))
          continue;
        double bs = border(im, l, a);
        if (bs < .09)
          continue;
        auto hit = decode(im, l, a, bs, true);
        if (hit.id < 0 && bs > .14)
          hit = decode(im, l, a, bs);
        if (hit.id < 0 && bs > .15)
          hit = decode(im, l, a, bs, false, 0, false, Lighting::Clusters);
        if (hit.id < 0 && bs > .09 && (a(1, 0) - a()).sq() > 12 &&
            (a(0, 1) - a()).sq() > 12)
          hit = decode(im, l, a, bs, false, 0, false, Lighting::DeepShadow);
        if (hit.id < 0 && bs > .16)
          hit = decode(im, l, a, bs, true, 0, true);
        if (hit.id >= 0)
          return commit(std::move(hit));
        // At grazing incidence a subpixel edge error can move the
        // entire thin dimension by half a cell. Recheck the border too.
        if (bs > .17 && !j) {
          auto u = a(1, 0) - a(), v = a(0, 1) - a();
          if (min(u.sq(), v.sq()) < .15 * max(u.sq(), v.sq())) {
            for (double f : {-.35, .35, -.7, .7}) {
              H b = a.shift(u.sq() < v.sq() ? f : 0, u.sq() < v.sq() ? 0 : f);
              auto z = decode(im, l, b, border(im, l, b), true);
              if (z.id >= 0)
                return commit(std::move(z));
            }
          }
        }
        // Blurred compact candidates may have little remaining guard
        // contrast. Defer the decision to a fitted, decoded PSF template.
        if (j && bs > .06 && (a(1, 0) - a()).sq() < 6.25 &&
            (a(0, 1) - a()).sq() < 6.25) {
          auto small = decode(im, l, a, bs, true, 3);
          if (small.id >= 0 && verifySmall(im, l, small))
            return commit(std::move(small));
        }
      }
      return false;
    };
    for (int threshold : {64, 96, 124, 148, 82, 110})
      if (contours(im, runs, nx * ny, pts, threshold, trace))
        return true;
    int saturated = 0;
    for (int i = 0; i < nx * ny; i++)
      saturated += t[i].low >= 240;
    // Connect separated pieces of the frame through the halo of a
    // localized highlight. The scratch map is reused by peaks() below.
    // Skip dilation on generally overexposed images.
    if (saturated >= 3 && saturated <= nx * ny / 10) {
      for (int radius : {1, 2}) {
        for (int i = 0; i < nx * ny; ++i)
          t[i].energy = 0;
        for (int y = radius; y < ny - radius; ++y)
          for (int x = radius; x < nx - radius; ++x) {
            int u = y * nx + x;
            if (t[u].low >= 236 && t[u].high >= 246)
              for (int b = -radius; b <= radius; ++b)
                for (int a = -radius; a <= radius; ++a)
                  if (abs(a) + abs(b) <= radius)
                    t[u + b * nx + a].energy = -1;
          }
        for (int th : {64, 98, 130, 80, 110, 150})
          if (contours(im, runs, nx * ny, pts, th, trace, t))
            return true;
      }
    }
    Peak ps[8]{};
    int np = peaks(im, t, nx, ny, ps);
    for (int j = 0; j < min(np, 4); j++) {
      if (commit(tiny(im, l, ps[j].p, 0)))
        return true;
      if (j < 2 && ps[j].weight > 40000) {
        P center = ps[j].p;
        double best = -1e9;
        P q = center;
        double size = 0;
        P ring[16];
        for (int a = 0; a < 16; a++) {
          double ang = a * pi / 8;
          ring[a] = {cos(ang), sin(ang)};
        }
        // Optimize contrast of a dark square against the surrounding field.
        for (int y = -4; y <= 4; y++)
          for (int x = -4; x <= 4; x++)
            for (int r = 4; r <= 12; r++) {
              P p = center + P{double(x), double(y)};
              double dark = 0, bright = 0;
              bool oob = false;
              for (int a = 0; a < 16; a++) {
                P d = ring[a];
                double vd = im(p + d * (r - .5)), vb = im(p + d * (r + 1.5));
                if (vd < 0 || vb < 0) {
                  oob = true;
                  break;
                }
                dark += vd;
                bright += vb;
              }
              if (oob)
                continue;
              double s = bright - dark;
              if (s > best)
                best = s, q = p, size = 2 * r + 1;
            }
        if (best > 250 && commit(tiny(im, l, q, size)))
          return true;
        if (best > 510 && size <= 23) {
          // Two displaced ring centers can produce the same circular average.
          for (int u : {-1, 1})
            for (int v : {-1, 1})
              if (commit(tiny(im, l, center + P{1.75 * u, 1.75 * v}, size)))
                return true;
        }
      }
    }
    return false;
  };
  for (int pass_inv = 0; pass_inv < (allow_inv ? 2 : 1); ++pass_inv) {
    if (found && (!cfg->multiple || found == capacity))
      break;
    if (run_outer_pass(pass_inv != 0))
      return found;
    if (!l.mask && l.grid && !(blur_enabled && blur_len >= 14.0) && (!found || cfg->multiple)) {
      if (run_mesh_modes(pass_inv != 0))
        return found;
    }
    if (blur_enabled && (!found || cfg->multiple)) {
      if (run_blur_modes(pass_inv != 0))
        return found;
    }
  }
  return found;
}
namespace caracal {
namespace {
Hit tiny(Image im, Layout l, P center, double size) {
  H best{};
  double bs = 0;
  if (!size) {
    // Find the local minimum inside a brighter annulus before fitting rotation.
    double top = -1e9;
    P q = center;
    int radius = 0;
    for (int y = -3; y <= 3; y++)
      for (int x = -3; x <= 3; x++)
        for (int r : {4, 5, 6, 7, 8, 9, 10, 12}) {
          auto p = center + P{double(x), double(y)};
          double e = 0;
          bool oob = false;
          for (int i = 0; i < 20; i++) {
            double a = pi * i / 10;
            P v{cos(a), sin(a)};
            double vo = im(p + v * (r + 1)), vi = im(p + v * (r - 1));
            if (vo < 0 || vi < 0) {
              oob = true;
              break;
            }
            e += vo - vi;
          }
          if (!oob && e > top)
            top = e, q = p, radius = r;
        }
    if (top < 430)
      return {};
    center = q;
    // Optimize the ring center before searching scale so a smaller square
    // around a single dark cell cannot outscore the whole marker.
    size = radius * 2.;
  }
  for (int a = 0; a < 16; a++) {
    double t = a * pi / 32;
    P u{cos(t), sin(t)};
    for (double s = max(8., floor(.8 * size));
         s <= (size ? min(32., 1.35 * size + 4) : 24.); s += 1) {
      P v = u * (s / l.width);
      H h{v.x, -v.y, center.x, v.y, v.x, center.y};
      double b = border(im, l, h);
      if (b > bs)
        bs = b, best = h;
    }
  }
  if (bs < .04)
    return {};
  for (double offset : {1.2, .6}) {
    H seed = best;
    for (int i = -1; i <= 1; i++)
      for (int j = -1; j <= 1; j++)
        for (int k = -1; k <= 1; k++)
          for (int r = -1; r <= 1; r++) {
            H q = seed;
            q.c += i * offset;
            q.f += j * offset;
            P v{seed.a, seed.d};
            v = (v + v.perp() * (k * .13 * offset)) * (1 + r * .105 * offset);
            q.a = q.e = v.x;
            q.d = v.y;
            q.b = -v.y;
            double b = border(im, l, q);
            if (b > bs)
              bs = b, best = q;
          }
  }

  for (double step : {.65, .32, .16, .08}) {
    for (int k = 0; k < 2; k++) {
      auto h = best;
      for (int i = -1; i <= 1; i++)
        for (int j = -1; j <= 1; j++) {
          auto q = h;
          if (!k)
            q.c += i * step, q.f += j * step;
          else {
            double t = .17 * step * i;
            P v = (P{h.a, h.d} * cos(t) + P{-h.d, h.a} * sin(t)) *
                  (1 + .14 * step * j);
            q.a = q.e = v.x;
            q.d = v.y;
            q.b = -v.y;
          }
          double b = border(im, l, q);
          if (b > bs)
            bs = b, best = q;
        }
    }
  }
  auto h = decode(im, l, best, bs, true);
  if (h.id < 0 && l.grid && bs > .12)
    h = decode(im, l, best, bs);
  if (h.id >= 0)
    return h;
  if (best.a * best.a + best.d * best.d > 9)
    return {};
  int prev = -1;
  for (int j : {2, 3, 1}) {
    auto q = decode(im, l, best, bs, true, j);
    if (q.id >= 0 && q.id != prev) {
      if (verifySmall(im, l, q))
        return q;
      prev = q.id;
    }
  }
  if (bs > .065 && bs < .46) {
    for (double s : {.94, 1.06, 1.13, .88}) {
      auto q = decode(im, l, best.scale(s), bs, true, 3);
      if (q.id >= 0 && verifySmall(im, l, q))
        return q;
    }
  }
  return {};
}
} // namespace
} // namespace caracal

int readFrame(const ReaderConfig *cfg, caracal_workspace_t ws,
              const uint8_t *data, int w, int h, int stride,
              caracal_detection_t *out, int capacity) {
  return detectImpl(cfg, ws, data, w, h, stride, out, capacity);
}
