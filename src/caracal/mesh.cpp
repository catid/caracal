#include "internal.hpp"
#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif
namespace caracal {
namespace {
struct Vertex {
  P p;
  int strength;
};
int crossScore(Image im, int x, int y, int s) {
  auto contrast = [](int a, int b, int c, int d) {
    return max(min(a, c) - max(b, d), min(b, d) - max(a, c));
  };
  int r = 2 * s, d = 3 * s;
  if (!im.hflip && !im.invert) [[likely]] {
    const uint8_t *p = im.data + ptrdiff_t(y) * im.stride + x;
    const ptrdiff_t rs = ptrdiff_t(r) * im.stride,
                    ds = ptrdiff_t(d) * im.stride;
    return max(contrast(p[-rs - r], p[-rs + r], p[rs + r], p[rs - r]),
               contrast(p[-d], p[-ds], p[d], p[ds]));
  }
  return max(contrast(im.at(x - r, y - r), im.at(x + r, y - r),
                      im.at(x + r, y + r), im.at(x - r, y + r)),
             contrast(im.at(x - d, y), im.at(x, y - d), im.at(x + d, y),
                      im.at(x, y + d)));
}
int response(Image im, int x, int y, int s) {
  int q = crossScore(im, x, y, s);
  if (q < 64)
    return 0;
  int z = 2 * im.at(x, y), a = im.at(x - s, y) + im.at(x + s, y) - z,
      b = im.at(x, y - s) + im.at(x, y + s) - z;
  int c = im.at(x - s, y - s) + im.at(x + s, y + s) - im.at(x + s, y - s) -
          im.at(x - s, y + s);
  int det = c * c - 16 * a * b;
  if (det > 0)
    return q + int(.16 * sqrt(double(det)));
  // On a binary step the centered finite difference can straddle only
  // one quadrant. The staggered mixed derivative still resolves the X.
  return abs(c) > 380 ? q : 0;
}
P subpixel(Image im, int x, int y, int radius) {
  // Gradient lines intersect at the checkerboard vertex.
  P p{double(x), double(y)};
  for (int k = 0; k < 4; k++) {
    double xx = 0, xy = 0, yy = 0, u = 0, v = 0;
    int x0 = round(p.x), y0 = round(p.y);
    if (min({x0, y0, im.w - 1 - x0, im.h - 1 - y0}) <= radius)
      break;
    for (int j = y0 - radius; j <= y0 + radius; j++)
      for (int i = x0 - radius; i <= x0 + radius; i++) {
        double a = im.at(i + 1, j) - im.at(i - 1, j),
               b = im.at(i, j + 1) - im.at(i, j - 1);
        double dx = i - p.x, dy = j - p.y;
        double w =
            max(0., 1 - (dx * dx + dy * dy) / ((radius + .6) * (radius + .6)));
        double t = w * (a * dx + b * dy);
        xx += w * a * a;
        xy += w * a * b;
        yy += w * b * b;
        u += t * a;
        v += t * b;
      }
    double det = xx * yy - xy * xy;
    if (det < 1)
      break;
    P d{(yy * u - xy * v) / det, (xx * v - xy * u) / det};
    if (d.sq() > 2)
      break;
    p = p + d;
    if (d.sq() < 1e-4)
      break;
  }
  return p;
}
// At two pixels per microcell a wider stencil reaches the next pip.
// Fit a quadratic on the 3x3 sample and solve for its stationary point.
int fine(Image im, Vertex *v, [[maybe_unused]] uint8_t *scratch,
         bool sharpOnly = false, bool reverseY = false) {
  int n = 0;
  const bool direct = !im.hflip && !im.invert;
  auto process_px = [&](int x, int y) {
    int A, B, C, D, E, F, G, H, I, s, t;
    if (direct) [[likely]] {
      const ptrdiff_t st = im.stride;
      const uint8_t *p = im.data + ptrdiff_t(y) * st + x;
      A = p[-st - 1];
      B = p[-st];
      C = p[-st + 1];
      D = p[-1];
      F = p[1];
      G = p[st - 1];
      H = p[st];
      I = p[st + 1];
      s = A + I - G - C;
      t = D + F - B - H;
      if (abs(s) + abs(t) < 154)
        return;
      E = p[0];
    } else {
      A = im.at(x - 1, y - 1);
      C = im.at(x + 1, y - 1);
      G = im.at(x - 1, y + 1);
      I = im.at(x + 1, y + 1);
      B = im.at(x, y - 1);
      D = im.at(x - 1, y);
      F = im.at(x + 1, y);
      H = im.at(x, y + 1);
      s = A + I - G - C;
      t = D + F - B - H;
      if (abs(s) + abs(t) < 154)
        return;
      E = im.at(x, y);
    }
    // A discontinuous (unblurred) crossing has no stationary point on
    // the integer grid. Locate it between four opposite-polarity pixels.
    int step = max(min(A, E) - max(B, D), min(B, D) - max(A, E));
    if (sharpOnly && step <= 140)
      return;
    if (step > 140 && n < 384) {
      v[n++] = {{x - .5, y - .5}, step * 4};
      return;
    }
    double a = (A + D + G + C + F + I - 2 * (B + E + H)) / 3.,
           b = (A + B + C + G + H + I - 2 * (D + E + F)) / 3., c = s * .25;
    double det = c * c - a * b;
    if (det < 780)
      return;
    double gx = (C + F + I - A - D - G) / 6., gy = (G + H + I - A - B - C) / 6.;
    double dx = (gx * b - gy * c) / det, dy = (gy * a - gx * c) / det;
    if (abs(dx) > .88 || abs(dy) > .88)
      return;
    P p{x + dx, y + dy};
    int best = int(sqrt(det) * 2.5 - 30 * (abs(dx) + abs(dy)));
    if (best < 68)
      return;
    int near = n;
    for (int j = n - 1; j >= 0; j--) {
      if (abs(p.y - v[j].p.y) > 5)
        break;
      if ((v[j].p - p).sq() < 5) {
        near = j;
        break;
      }
    }
    if (near == n) {
      if (n >= 384)
        return;
      n++;
    } else if (v[near].strength >= best)
      return;
    v[near] = {p, best};
  };
  // Fix early returns inside process_px lambda above
  for (int yi = 3; yi < im.h - 3; yi++) {
    const int y = reverseY ? (im.h - 1 - yi) : yi;
    int x = 3;
#if defined(__aarch64__)
    if (!im.hflip && !im.invert) {
      const uint8_t *rm1 = im.data + ptrdiff_t(y - 1) * im.stride;
      const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
      const uint8_t *rp1 = im.data + ptrdiff_t(y + 1) * im.stride;
      const uint16x8_t v154 = vdupq_n_u16(154);
      for (; x + 8 <= im.w - 3; x += 8) {
        int16x8_t ai = vreinterpretq_s16_u16(
            vaddl_u8(vld1_u8(rm1 + x - 1), vld1_u8(rp1 + x + 1)));
        int16x8_t gc = vreinterpretq_s16_u16(
            vaddl_u8(vld1_u8(rp1 + x - 1), vld1_u8(rm1 + x + 1)));
        int16x8_t df = vreinterpretq_s16_u16(
            vaddl_u8(vld1_u8(r0 + x - 1), vld1_u8(r0 + x + 1)));
        int16x8_t bh =
            vreinterpretq_s16_u16(vaddl_u8(vld1_u8(rm1 + x), vld1_u8(rp1 + x)));
        uint16x8_t mag = vaddq_u16(vreinterpretq_u16_s16(vabdq_s16(ai, gc)),
                                   vreinterpretq_u16_s16(vabdq_s16(df, bh)));
        uint16x8_t cmp = vcgeq_u16(mag, v154);
        if (vmaxvq_u16(cmp) == 0)
          continue;
        uint64_t mask =
            vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(cmp, 4)), 0);
        while (mask) {
          int lane = __builtin_ctzll(mask) >> 3;
          mask &= ~(0xFFULL << (8 * lane));
          process_px(x + lane, y);
        }
      }
    }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
    if (!im.hflip && !im.invert && im.w <= 32768) {
      const uint8_t *rm1 = im.data + ptrdiff_t(y - 1) * im.stride;
      const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
      const uint8_t *rp1 = im.data + ptrdiff_t(y + 1) * im.stride;
      auto hit_xs = new (scratch) uint16_t[32768];
      const int nhits = wasm_fine_saddle_row(rm1, r0, rp1, x, im.w - 3, hit_xs);
      x += ((im.w - 3 - x) & ~7);
      for (int hi = 0; hi < nhits; ++hi)
        process_px(int(hit_xs[hi]), y);
    }
#elif defined(__SSE2__)
    if (direct) {
      const uint8_t *rm1 = im.data + ptrdiff_t(y - 1) * im.stride;
      const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
      const uint8_t *rp1 = im.data + ptrdiff_t(y + 1) * im.stride;
      const __m128i vz = _mm_setzero_si128();
      const __m128i v153 = _mm_set1_epi16(153);
      auto ld8_s16 = [&](const uint8_t *p) {
        return _mm_unpacklo_epi8(
            _mm_loadl_epi64(reinterpret_cast<const __m128i *>(p)), vz);
      };
      auto abs16_sse2 = [](__m128i v) {
        __m128i m = _mm_srai_epi16(v, 15);
        return _mm_sub_epi16(_mm_xor_si128(v, m), m);
      };
      for (; x + 8 <= im.w - 3; x += 8) {
        // In one 32-DN bin both second differences are bounded by 62,
        // strictly below the joint 154 threshold even at the endpoints.
        if (x + 31 <= im.w) {
          auto load = [](const uint8_t *p) {
            return _mm_loadu_si128(reinterpret_cast<const __m128i *>(p));
          };
          auto ref = _mm_set1_epi8(char(r0[x]));
          auto delta = [&](const uint8_t *row) {
            return _mm_or_si128(_mm_xor_si128(load(row + x - 1), ref),
                                _mm_xor_si128(load(row + x + 15), ref));
          };
          auto range =
              _mm_or_si128(delta(r0), _mm_or_si128(delta(rm1), delta(rp1)));
          if (_mm_movemask_epi8(_mm_cmpeq_epi8(
                  _mm_and_si128(range, _mm_set1_epi8(-32)), vz)) == 65535) {
            x += 22;
            continue;
          }
        }
        __m128i s8 = _mm_sub_epi16(
            _mm_add_epi16(ld8_s16(rm1 + x - 1), ld8_s16(rp1 + x + 1)),
            _mm_add_epi16(ld8_s16(rp1 + x - 1), ld8_s16(rm1 + x + 1)));
        __m128i t8 = _mm_sub_epi16(
            _mm_add_epi16(ld8_s16(r0 + x - 1), ld8_s16(r0 + x + 1)),
            _mm_add_epi16(ld8_s16(rm1 + x), ld8_s16(rp1 + x)));
        __m128i mag = _mm_add_epi16(abs16_sse2(s8), abs16_sse2(t8));
        unsigned mask = unsigned(_mm_movemask_epi8(_mm_cmpgt_epi16(mag, v153)));
        while (mask) {
          int lane = __builtin_ctz(mask) >> 1;
          mask &= ~(3u << (2 * lane));
          process_px(x + lane, y);
        }
      }
    }
#endif
    for (; x < im.w - 3; x++)
      process_px(x, y);
  }
  int k = min(n, 240);
  partial_sort(v, v + k, v + n,
               [](auto a, auto b) { return a.strength > b.strength; });
  if (k >= 4 && v[3].strength > 560) {
    int c = 4;
    while (c < k && v[c].strength > 560)
      c++;
    return c;
  }
  return k;
}

int vertices(Image im, Vertex *v, [[maybe_unused]] uint8_t *scratch) {
  int n = 0;
  // Sample the three octaves directly. Only refine coarse positive tests.
  for (int s : {1, 2, 4}) {
    int pad = 4 * s;
    auto visit_site = [&](int x, int y) {
      if (crossScore(im, x, y, s) < 50)
        return;
      int best = 0, a = x, b = y;
      for (int j = y - s; j <= y + s; j += s)
        for (int i = x - s; i <= x + s; i += s) {
          int q = response(im, i, j, s);
          if (q > best)
            best = q, a = i, b = j;
        }
      if (best < 100)
        return;
      P p{double(a), double(b)};
      int near = n;
      for (int j = n - 1; j >= 0; j--)
        if ((v[j].p - p).sq() < 9 * s * s) {
          near = j;
          break;
        }
      if (near == n) {
        if (n >= 384)
          return;
        n++;
      } else if (v[near].strength >= best)
        return;
      v[near] = {p, best};
    };
    for (int y = pad; y < im.h - pad; y += 2 * s) {
      int x = pad;
#if defined(__aarch64__)
      if (s == 1 && !im.hflip && !im.invert) {
        const uint8_t *rm3 = im.data + ptrdiff_t(y - 3) * im.stride;
        const uint8_t *rm2 = im.data + ptrdiff_t(y - 2) * im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
        const uint8_t *rp2 = im.data + ptrdiff_t(y + 2) * im.stride;
        const uint8_t *rp3 = im.data + ptrdiff_t(y + 3) * im.stride;
        const uint8x8_t v50 = vdup_n_u8(50);
        for (; x + 16 <= im.w - pad; x += 16) {
          // 8 even-column sites: x, x+2, ..., x+14
          uint8x8_t tl = vld2_u8(rm2 + x - 2).val[0];
          uint8x8_t tr = vld2_u8(rm2 + x + 2).val[0];
          uint8x8_t br = vld2_u8(rp2 + x + 2).val[0];
          uint8x8_t bl = vld2_u8(rp2 + x - 2).val[0];
          uint8x8_t d1 = vqsub_u8(vmin_u8(tl, br), vmax_u8(tr, bl));
          uint8x8_t d2 = vqsub_u8(vmin_u8(tr, bl), vmax_u8(tl, br));
          uint8x8_t c_diag = vmax_u8(d1, d2);

          uint8x8_t cl = vld2_u8(r0 + x - 3).val[0];
          uint8x8_t cu = vld2_u8(rm3 + x).val[0];
          uint8x8_t cr = vld2_u8(r0 + x + 3).val[0];
          uint8x8_t cd = vld2_u8(rp3 + x).val[0];
          uint8x8_t e1 = vqsub_u8(vmin_u8(cl, cr), vmax_u8(cu, cd));
          uint8x8_t e2 = vqsub_u8(vmin_u8(cu, cd), vmax_u8(cl, cr));
          uint8x8_t c_card = vmax_u8(e1, e2);

          uint8x8_t ok = vcge_u8(vmax_u8(c_diag, c_card), v50);
          uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(ok), 0);
          if (!mask)
            continue;
          while (mask) {
            int lane = __builtin_ctzll(mask) >> 3;
            mask &= ~(0xFFULL << (8 * lane));
            visit_site(x + 2 * lane, y);
          }
        }
      } else if (s == 2 && !im.hflip && !im.invert) {
        const uint8_t *rm6 = im.data + ptrdiff_t(y - 6) * im.stride;
        const uint8_t *rm4 = im.data + ptrdiff_t(y - 4) * im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
        const uint8_t *rp4 = im.data + ptrdiff_t(y + 4) * im.stride;
        const uint8_t *rp6 = im.data + ptrdiff_t(y + 6) * im.stride;
        const uint8x8_t v50 = vdup_n_u8(50);
        for (; x + 32 <= im.w - pad; x += 32) {
          uint8x8_t tl = vld4_u8(rm4 + x - 4).val[0];
          uint8x8_t tr = vld4_u8(rm4 + x + 4).val[0];
          uint8x8_t br = vld4_u8(rp4 + x + 4).val[0];
          uint8x8_t bl = vld4_u8(rp4 + x - 4).val[0];
          uint8x8_t d1 = vqsub_u8(vmin_u8(tl, br), vmax_u8(tr, bl));
          uint8x8_t d2 = vqsub_u8(vmin_u8(tr, bl), vmax_u8(tl, br));
          uint8x8_t c_diag = vmax_u8(d1, d2);

          uint8x8_t cl = vld4_u8(r0 + x - 6).val[0];
          uint8x8_t cu = vld4_u8(rm6 + x).val[0];
          uint8x8_t cr = vld4_u8(r0 + x + 6).val[0];
          uint8x8_t cd = vld4_u8(rp6 + x).val[0];
          uint8x8_t e1 = vqsub_u8(vmin_u8(cl, cr), vmax_u8(cu, cd));
          uint8x8_t e2 = vqsub_u8(vmin_u8(cu, cd), vmax_u8(cl, cr));
          uint8x8_t c_card = vmax_u8(e1, e2);

          uint8x8_t ok = vcge_u8(vmax_u8(c_diag, c_card), v50);
          uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(ok), 0);
          if (!mask)
            continue;
          while (mask) {
            int lane = __builtin_ctzll(mask) >> 3;
            mask &= ~(0xFFULL << (8 * lane));
            visit_site(x + 4 * lane, y);
          }
        }
      }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
      if (s == 1 && !im.hflip && !im.invert && im.w <= 32768) {
        const uint8_t *rm3 = im.data + ptrdiff_t(y - 3) * im.stride;
        const uint8_t *rm2 = im.data + ptrdiff_t(y - 2) * im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
        const uint8_t *rp2 = im.data + ptrdiff_t(y + 2) * im.stride;
        const uint8_t *rp3 = im.data + ptrdiff_t(y + 3) * im.stride;
        auto hit_xs = new (scratch) uint16_t[32768];
        const int nhits = wasm_coarse_vertex_row_s1(rm3, rm2, r0, rp2, rp3, x,
                                                    im.w - pad, hit_xs);
        x += ((im.w - pad - x) & ~15);
        for (int hi = 0; hi < nhits; ++hi)
          visit_site(int(hit_xs[hi]), y);
      } else if (s == 2 && !im.hflip && !im.invert && im.w <= 32768) {
        const uint8_t *rm6 = im.data + ptrdiff_t(y - 6) * im.stride;
        const uint8_t *rm4 = im.data + ptrdiff_t(y - 4) * im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
        const uint8_t *rp4 = im.data + ptrdiff_t(y + 4) * im.stride;
        const uint8_t *rp6 = im.data + ptrdiff_t(y + 6) * im.stride;
        auto hit_xs = new (scratch) uint16_t[32768];
        const int nhits = wasm_coarse_vertex_row_s2(rm6, rm4, r0, rp4, rp6, x,
                                                    im.w - pad, hit_xs);
        x += ((im.w - pad - x) & ~31);
        for (int hi = 0; hi < nhits; ++hi)
          visit_site(int(hit_xs[hi]), y);
      }
#elif defined(__SSE2__)
      if (s == 1 && !im.hflip && !im.invert) {
        const uint8_t *rm3 = im.data + ptrdiff_t(y - 3) * im.stride;
        const uint8_t *rm2 = im.data + ptrdiff_t(y - 2) * im.stride;
        const uint8_t *r0 = im.data + ptrdiff_t(y) * im.stride;
        const uint8_t *rp2 = im.data + ptrdiff_t(y + 2) * im.stride;
        const uint8_t *rp3 = im.data + ptrdiff_t(y + 3) * im.stride;
        const __m128i vmask_even = _mm_set1_epi16(0x00FF);
        const __m128i v50 = _mm_set1_epi8(50);
        auto even8 = [&](const uint8_t *p) {
          __m128i w = _mm_and_si128(
              _mm_loadu_si128(reinterpret_cast<const __m128i *>(p)),
              vmask_even);
          return _mm_packus_epi16(w, w);
        };
        for (; x + 16 <= im.w - pad; x += 16) {
          __m128i tl = even8(rm2 + x - 2), tr = even8(rm2 + x + 2);
          __m128i br = even8(rp2 + x + 2), bl = even8(rp2 + x - 2);
          __m128i d1 =
              _mm_subs_epu8(_mm_min_epu8(tl, br), _mm_max_epu8(tr, bl));
          __m128i d2 =
              _mm_subs_epu8(_mm_min_epu8(tr, bl), _mm_max_epu8(tl, br));
          __m128i c_diag = _mm_max_epu8(d1, d2);

          __m128i cl = even8(r0 + x - 3), cu = even8(rm3 + x);
          __m128i cr = even8(r0 + x + 3), cd = even8(rp3 + x);
          __m128i e1 =
              _mm_subs_epu8(_mm_min_epu8(cl, cr), _mm_max_epu8(cu, cd));
          __m128i e2 =
              _mm_subs_epu8(_mm_min_epu8(cu, cd), _mm_max_epu8(cl, cr));
          __m128i mx = _mm_max_epu8(c_diag, _mm_max_epu8(e1, e2));

          unsigned mask = unsigned(_mm_movemask_epi8(
                              _mm_cmpeq_epi8(_mm_min_epu8(mx, v50), v50))) &
                          0xFFu;
          while (mask) {
            int lane = __builtin_ctz(mask);
            mask &= mask - 1;
            visit_site(x + 2 * lane, y);
          }
        }
      }
#endif
      for (; x < im.w - pad; x += 2 * s)
        visit_site(x, y);
    }
  }
  int k = min(n, 240);
  partial_sort(v, v + k, v + n,
               [](auto a, auto b) { return a.strength > b.strength; });
  for (int i = 0; i < k; i++)
    v[i].p = subpixel(im, int(v[i].p.x), int(v[i].p.y), 2);
  return k;
}
double polarity(Image im, P p, P a, P b) {
  a = a * .12;
  b = b * .12;
  double s0 = im(p - a - b), s1 = im(p + a + b),
         s2 = im(p - a + b), s3 = im(p + a - b);
  if (s0 < 0 || s1 < 0 || s2 < 0 || s3 < 0)
    return -1.0;
  return min(s0, s1) - max(s2, s3);
}
// ---------------------------------------------------------------------------
// CARACAL_GRID & CARACAL_ARRAY16 Joint 4-Term Pip Walsh Scorer + 5-Axis H0 Gate
//
// Each 4x4 micro-cell contains 4 fixed X-saddle corner subpixels (0, 3, 12,
// 15), 4 interior body subpixels (5, 6, 9, 10), and 8 perimeter pip slots
// kCellEdge:
//
//   z[0](+) --- z[1](e0) --- z[2](e1) --- z[3](-)     Joint template score for
//    |                                       |        body b_i in {+1, -1},
//   z[4](e7)    z[5](b)      z[6](b)      z[7](e2)    sync s in {0, 1}, pip p
//   in 0..3:
//    |                                       |          F_i(s, p) = S_i -
//    2*z_{slot(4s+p)}
//   z[8](e6)    z[9](b)      z[10](b)     z[11](e3)
//    |                                       |        4-term Walsh over p =
//    2*p1 + p2:
//   z[12](-) -- z[13](e5) -- z[14](e4) -- z[15](+)      c0, c0^c2, c0^c1,
//   c0^c1^c2
//
// Why 5-Axis H0 Gating is Mandatory:
//   Because 58,624 > 32,768 legal D4x{+-1} words cover 89.45% of {0,1}^16, any
//   high-contrast pip-less QR/AprilTag/checkerboard crop correlates with a
//   nearby codeword on body polarity S_i alone. Requiring orthogonal perimeter
//   pip dip P_orth = sum_i b_i * (mean_{q != s*}(z_q) - z_{s*}) >= 4.60 and
//   sync-flip separation >= 3.50 rejects many such impostors. Both profiles
//   also check joint support within cells to reject false sublattices.
// ---------------------------------------------------------------------------
constexpr int kCellEdge[8] = {1, 2, 7, 11, 14, 13, 8, 4};
// Each perimeter pip slot kCellEdge[s] sits directly outward from interior body
// subpixel kBodyBehind[s] inside the SAME cell quadrant:
//   s=0(1->5), s=1(2->6), s=2(7->6), s=3(11->10),
//   s=4(14->10), s=5(13->9), s=6(8->9), s=7(4->5).
// On a real Caracal cell, b_i * (z[behind] - z[edge]) == +2.0 and all 4
// interior pixels z[5,6,9,10] share polarity b_i; on a 2x2 super-cell harmonic
// of a pip-less QR/checkerboard grid, both samples fall in the same quadrant
// (~0).
constexpr int kBodyBehindIdx[8] = {0, 1, 1, 3, 3, 2, 2, 0};

struct CellRead {
  int x, y;
  double ez[8];
  double bz[4]; // interior body subpixels {z[5], z[6], z[9], z[10]}
  double S, z2, range, corner, diag;
  int16_t hat[2][4];
  int ub[2];
  bool anti;
};

bool readCell(Image im, H h, int x, int y, CellRead &cell) {
  double z[16], lo = 255.0, hi = 0.0;
#if defined(CARACAL_WASM_SIMD128_ENABLED)
  if (!im.hflip && !im.invert) {
    if (!wasm_read_cell_16(im, h, x, y, z, lo, hi))
      return false;
  } else
#endif
    for (int i = 0; i < 16; ++i) {
      double v = im(h(x + .125 + .25 * (i % 4), y + .125 + .25 * (i / 4)));
      if (v < 0)
        return false;
      z[i] = v;
      lo = min(lo, v);
      hi = max(hi, v);
    }
  const double range = hi - lo;
  // Erase flat / glare-saturated / faint-shadow noise cells (< 16 DN).
  if (range < 16.0)
    return false;
  // Contrast-damped local centering prevents 2-15 DN faint shadows from
  // amplifying to [-1, +1].
  const double denom = max(range, 36.0);
  for (double &v : z)
    v = (2.0 * v - lo - hi) / denom;

  const double corner = 0.25 * ((z[0] + z[15]) - (z[3] + z[12]));
  const double diag = min(z[0], z[15]) - max(z[3], z[12]);
  // Distinguish true 1D quiet-zone/border steps (z[0],z[12]=+1 vs
  // z[3],z[15]=-1) and inverted anti-saddles (corner < -0.20) from noisy
  // payload cells.
  const double step_1d = max(abs((z[0] + z[12]) - (z[3] + z[15])),
                             abs((z[0] + z[3]) - (z[12] + z[15])));
  if (abs(corner) < 0.22 && diag < -1.10 && step_1d > 2.50)
    return false;
  const bool is_anti = (corner < -0.20);
  if (is_anti && range < 55.0)
    return false;
  cell.anti = is_anti;

  cell.x = x;
  cell.y = y;
  cell.range = range;
  cell.corner = corner;
  cell.diag = diag;
  cell.bz[0] = z[5];
  cell.bz[1] = z[6];
  cell.bz[2] = z[9];
  cell.bz[3] = z[10];
  cell.S = z[5] + z[6] + z[9] + z[10];
  cell.z2 = z[5] * z[5] + z[6] * z[6] + z[9] * z[9] + z[10] * z[10];
  for (int s = 0; s < 8; ++s) {
    const double zv = z[kCellEdge[s]];
    cell.ez[s] = zv;
    cell.S += zv;
    cell.z2 += zv * zv;
  }
  return true;
}

struct Mapping {
  int x, y, r;
  int ub;
  int index(const CellRead &c, int side) const {
    int i = c.x + x + side * (c.y + y);
    return r ? side * side - 1 - i : i;
  }
};

// Aligned slab in the frame workspace. Extraction may reuse the first
// 64 KiB, before any CellRead, Mapping or FWHT object becomes live.
template <class T, size_t N, size_t Offset, size_t End>
T *region(uint8_t *scratch) {
  static_assert(alignof(T) <= 64 && Offset % alignof(T) == 0);
  static_assert(Offset + sizeof(T) * N <= End && End <= 131072);
  return new (scratch + Offset) T[N];
}
Hit scoreCells(Layout l, H h, CellRead *cells, int n) {
  if (n < 6)
    return {};
  const int side = l.cells();

  // Deduplicate observations by lattice (x, y) (e.g. overlapping ARRAY16
  // windows), keeping the highest-contrast observation so no physical cell is
  // double-counted.
  if (n > 1) {
    int unique_n = 0;
    for (int i = 0; i < n; ++i) {
      int dup = -1;
      for (int j = 0; j < unique_n; ++j) {
        if (cells[j].x == cells[i].x && cells[j].y == cells[i].y) {
          dup = j;
          break;
        }
      }
      if (dup < 0) {
        cells[unique_n++] = cells[i];
      } else if (cells[i].range > cells[dup].range) {
        cells[dup] = cells[i];
      }
    }
    n = unique_n;
    if (n < 6)
      return {};
  }

  // Anchor the lattice bounding box on strong X-saddle cells (corner >= 0.12 &&
  // diag > 0.05) whenever >= 6 exist so half-gray / quiet-zone outer-perimeter
  // cells (x = -1, x = side) never shift an 8x8 or 16x16 box by 1 cell, while
  // noisy 4x4 crops (< 6 strong anchors) retain all non-anti cells in [0..3]^2.
  int ax0 = 1000, ay0 = 1000, ax1 = -1000, ay1 = -1000, strong_anchors = 0;
  int x0 = 1000, y0 = 1000, x1 = -1000, y1 = -1000, valid_pre = 0;
  for (int i = 0; i < n; ++i) {
    if (cells[i].anti)
      continue;
    ++valid_pre;
    x0 = min(x0, cells[i].x);
    x1 = max(x1, cells[i].x);
    y0 = min(y0, cells[i].y);
    y1 = max(y1, cells[i].y);
    if (cells[i].corner >= 0.12 && cells[i].diag > 0.05) {
      ++strong_anchors;
      ax0 = min(ax0, cells[i].x);
      ax1 = max(ax1, cells[i].x);
      ay0 = min(ay0, cells[i].y);
      ay1 = max(ay1, cells[i].y);
    }
  }
  if (valid_pre < 6)
    return {};
  if (strong_anchors >= 6 && (x1 - x0 > 3 || y1 - y0 > 3)) {
    x0 = ax0;
    x1 = ax1;
    y0 = ay0;
    y1 = ay1;
  }
  if (x1 - x0 >= side || y1 - y0 >= side) {
    int bx = x0, by = y0;
    double best_box = -1.0;
    for (int x = x0; x <= max(x0, x1 - side + 1); ++x)
      for (int y = y0; y <= max(y0, y1 - side + 1); ++y) {
        double sc = 0.0;
        for (int i = 0; i < n; ++i)
          if (unsigned(cells[i].x - x) < unsigned(side) &&
              unsigned(cells[i].y - y) < unsigned(side))
            sc += cells[i].anti ? -1.5 : (1.0 + max(0.0, cells[i].corner));
        if (sc > best_box) {
          best_box = sc;
          bx = x;
          by = y;
        }
      }
    x0 = y0 = 1000;
    x1 = y1 = -1000;
    for (int i = 0; i < n; ++i) {
      if (cells[i].anti)
        continue;
      int x = cells[i].x, y = cells[i].y;
      if (unsigned(x - bx) < unsigned(side) &&
          unsigned(y - by) < unsigned(side)) {
        x0 = min(x0, x);
        x1 = max(x1, x);
        y0 = min(y0, y);
        y1 = max(y1, y);
      }
    }
    if (x0 > x1)
      return {};
  }
  // Count strictly-interior high-contrast anti-saddle contradictions (excludes
  // outer quiet-zone/border ring sitting just outside [x0..x1]x[y0..y1]).
  int anti_in_box = 0, clean_k = 0;
  for (int i = 0; i < n; ++i) {
    int x = cells[i].x, y = cells[i].y;
    if (x < x0 || x > x1 || y < y0 || y > y1)
      continue;
    if (cells[i].anti) {
      // Only count anti-saddles that lie strictly inside the observed span or
      // have strongly inverted X-saddle corners (corner < -0.25), never
      // quiet-zone steps!
      if (cells[i].corner < -0.25 || (x > x0 && x < x1 && y > y0 && y < y1))
        ++anti_in_box;
    } else {
      cells[clean_k++] = cells[i];
    }
  }
  n = clean_k;
  if (n < 6 || anti_in_box * 4 > n)
    return {};

  // Axis 1 (Active Saddle Support): require >= 6 active cells and >= 2.50
  // corner sum.
  int active_cells = 0;
  double corner_sum = 0.0;
  for (int i = 0; i < n; ++i) {
    corner_sum += cells[i].corner;
    if (cells[i].range >= 30.0 && cells[i].corner >= 0.05)
      ++active_cells;
  }
  if (active_cells < 6 || corner_sum < 2.50)
    return {};

  // Quantization scale = 30 on 256-cell ARRAY16 (max L1 per cell <= 122 =>
  // 256 * 122 = 31,232 <= 32,767, zero int16 overflow!) and 90 on 64-cell GRID
  // (64 * 362 = 23,168 <= 32,767). Both divide by phys_div = scale / 3.0 into
  // exact physical units of sum_i b_i * (S_i - 2 * z_{i, slot}).
  const int scale = l.sheet ? 30 : 90;
  const double phys_div = scale / 3.0;

  for (int i = 0; i < n; ++i) {
    auto &c = cells[i];
    for (int sneg = 0; sneg < 2; ++sneg) {
      double Fn[4];
      for (int p = 0; p < 4; ++p)
        Fn[p] = clamp((c.S - 2.0 * c.ez[slot(4 * sneg + p)]) / 12.0, -1.0, 1.0);
      const int16_t h0 =
          int16_t(round(scale * (Fn[0] + Fn[1] + Fn[2] + Fn[3])));
      const int16_t h1 =
          int16_t(round(scale * (Fn[0] - Fn[1] + Fn[2] - Fn[3])));
      const int16_t h2 =
          int16_t(round(scale * (Fn[0] + Fn[1] - Fn[2] - Fn[3])));
      const int16_t h3 =
          int16_t(round(scale * (Fn[0] - Fn[1] - Fn[2] + Fn[3])));
      c.hat[sneg][0] = h0;
      c.hat[sneg][1] = h1;
      c.hat[sneg][2] = h2;
      c.hat[sneg][3] = h3;
      const int coef0 = abs(int(h0) + int(h1) + int(h2) + int(h3));
      const int coef1 = abs(int(h0) - int(h1) + int(h2) - int(h3));
      const int coef2 = abs(int(h0) + int(h1) - int(h2) - int(h3));
      const int coef3 = abs(int(h0) - int(h1) - int(h2) + int(h3));
      c.ub[sneg] = max({coef0, coef1, coef2, coef3});
    }
  }

  auto maps = region<Mapping, 512, 49152, 57344>(l.scratch);
  int count = 0;
  for (int r : {0, 1})
    for (int y = -y0; y <= side - 1 - y1; ++y)
      for (int x = -x0; x <= side - 1 - x1; ++x) {
        Mapping a{x, y, r, 0};
        for (int i = 0; i < n; ++i) {
          const int B = a.index(cells[i], side);
          const int sneg = (carrier_sign(l.sheet, 3, B) < 0) ^ r;
          a.ub += cells[i].ub[sneg];
        }
        maps[count++] = a;
      }
  sort(maps, maps + count,
       [](const Mapping &a, const Mapping &b) { return a.ub > b.ub; });

  int id = -1;
  Mapping win{};
  double best = -1e9, next = -1e9;
  for (int k = 0; k < count; ++k) {
    const auto a = maps[k];
    if (double(a.ub) <= next && double(a.ub) < best)
      break;
    if (l.sheet) {
      auto t = region<int16_t, 4096, 57344, 65536>(l.scratch);
      fill_n(t, 4096, 0);
      for (int i = 0; i < n; ++i) {
        const int B = a.index(cells[i], side);
        const int sneg = (carrier_sign(true, 3, B) < 0) ^ a.r;
        const int c0 = column(true, 0, B);
        const int c1 = column(true, 1, B);
        const int c2 = column(true, 2, B);
        const int s0 = carrier_sign(true, 0, B);
        const int s1 = carrier_sign(true, 1, B) * (a.r ? -1 : 1);
        const int s2 = carrier_sign(true, 2, B) * (a.r ? -1 : 1);
        const auto *ht = cells[i].hat[sneg];
        t[c0] = int16_t(t[c0] + ht[0] * s0);
        t[c0 ^ c2] = int16_t(t[c0 ^ c2] + ht[1] * s0 * s2);
        t[c0 ^ c1] = int16_t(t[c0 ^ c1] + ht[2] * s0 * s1);
        t[c0 ^ c1 ^ c2] = int16_t(t[c0 ^ c1 ^ c2] + ht[3] * s0 * s1 * s2);
      }
      auto top = transform(t, l.backend);
      const double s = double(top.best);
      if (s > best || (s == best && (id < 0 || top.id < id))) {
        next = (id >= 0) ? max(best, double(top.next)) : double(top.next);
        best = s;
        id = top.id;
        win = a;
      } else {
        next = max(next, s);
      }
    } else {
      for (int q = 0; q < 8; ++q) {
        auto t = region<int16_t, 4096, 57344, 65536>(l.scratch);
        fill_n(t, 4096, 0);
        for (int i = 0; i < n; ++i) {
          const int B = a.index(cells[i], side);
          const int sneg = (carrier_sign(false, 3, B) < 0) ^ a.r;
          const int c0 = column(false, 0, B);
          const int c1 = column(false, 1, B);
          const int c2 = column(false, 2, B);
          const int s0 = cosetOffset(q, 0, B);
          const int s1 = cosetOffset(q, 1, B) * (a.r ? -1 : 1);
          const int s2 = cosetOffset(q, 2, B) * (a.r ? -1 : 1);
          const auto *ht = cells[i].hat[sneg];
          t[c0] = int16_t(t[c0] + ht[0] * s0);
          t[c0 ^ c2] = int16_t(t[c0 ^ c2] + ht[1] * s0 * s2);
          t[c0 ^ c1] = int16_t(t[c0 ^ c1] + ht[2] * s0 * s1);
          t[c0 ^ c1 ^ c2] = int16_t(t[c0 ^ c1 ^ c2] + ht[3] * s0 * s1 * s2);
        }
        transformRaw(t, l.backend);
        int16_t cmax = -32768;
#if defined(__aarch64__)
        int16x8_t m0 = vld1q_s16(t), m1 = vld1q_s16(t + 8);
        int16x8_t m2 = vld1q_s16(t + 16), m3 = vld1q_s16(t + 24);
        for (int u = 32; u < 4096; u += 32) {
          m0 = vmaxq_s16(m0, vld1q_s16(t + u));
          m1 = vmaxq_s16(m1, vld1q_s16(t + u + 8));
          m2 = vmaxq_s16(m2, vld1q_s16(t + u + 16));
          m3 = vmaxq_s16(m3, vld1q_s16(t + u + 24));
        }
        cmax = vmaxvq_s16(vmaxq_s16(vmaxq_s16(m0, m1), vmaxq_s16(m2, m3)));
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
        cmax = wasm_max_s16_4096(t);
#elif defined(__SSE2__)
        __m128i m0 = _mm_load_si128(reinterpret_cast<const __m128i *>(t));
        __m128i m1 = _mm_load_si128(reinterpret_cast<const __m128i *>(t + 8));
        __m128i m2 = _mm_load_si128(reinterpret_cast<const __m128i *>(t + 16));
        __m128i m3 = _mm_load_si128(reinterpret_cast<const __m128i *>(t + 24));
        for (int u = 32; u < 4096; u += 32) {
          m0 = _mm_max_epi16(
              m0, _mm_load_si128(reinterpret_cast<const __m128i *>(t + u)));
          m1 = _mm_max_epi16(
              m1, _mm_load_si128(reinterpret_cast<const __m128i *>(t + u + 8)));
          m2 = _mm_max_epi16(
              m2,
              _mm_load_si128(reinterpret_cast<const __m128i *>(t + u + 16)));
          m3 = _mm_max_epi16(
              m3,
              _mm_load_si128(reinterpret_cast<const __m128i *>(t + u + 24)));
        }
        m0 = _mm_max_epi16(_mm_max_epi16(m0, m1), _mm_max_epi16(m2, m3));
        m0 = _mm_max_epi16(m0, _mm_shuffle_epi32(m0, 0x4E));
        m0 = _mm_max_epi16(m0, _mm_shuffle_epi32(m0, 0xB1));
        m0 = _mm_max_epi16(m0, _mm_shufflelo_epi16(m0, 0xB1));
        cmax = int16_t(_mm_cvtsi128_si32(m0));
#else
        for (int u = 0; u < 4096; ++u)
          if (t[u] > cmax)
            cmax = t[u];
#endif
        if (double(cmax) <= next && double(cmax) < best)
          continue;
        for (int u = 0; u < 4096; ++u) {
          const double s = double(t[u]);
          if (s <= next && s < best)
            continue;
          uint16_t packed = kD4Lut[(q << 12) | u];
          if (packed == 0xFFFFu || (packed & 15u) != 0u)
            continue;
          int cid = packed >> 4;
          if (s > best || (s == best && (id < 0 || cid < id))) {
            if (id >= 0)
              next = best;
            best = s;
            id = cid;
            win = a;
          } else if (s > next) {
            next = s;
          }
        }
      }
    }
  }
  if (id < 0)
    return {};

  // Evaluate 5-Axis Hardened H0 Gate + calibrated VTC with MIR|INV seed
  // debits:
  const double best_phys = best / phys_div;
  const double next_phys = next / phys_div;
  double sum_z2 = 0.0, pip_diff_sum = 0.0, sync_gap = 0.0, abs_S = 0.0;
  double radial_pip_sum = 0.0, body4_sum = 0.0;
  double row_S[16]{}, col_S[16]{};

  for (int i = 0; i < n; ++i) {
    const auto &c = cells[i];
    sum_z2 += c.z2;
    abs_S += abs(c.S);
    row_S[c.y - y0] += c.S;
    col_S[c.x - x0] += c.S;

    const int B = win.index(c, side);
    const int b = symbol(l.sheet, id, 0, B);
    const int sneg = (carrier_sign(l.sheet, 3, B) < 0) ^ win.r;
    const int p = 2 * ((symbol(l.sheet, id, 1, B) < 0) ^ win.r) +
                  ((symbol(l.sheet, id, 2, B) < 0) ^ win.r);
    const int st_tr = slot(4 * sneg + p);
    const int st_an = slot(4 * (1 - sneg) + p);
    const double zs = c.ez[st_tr];
    const double za = c.ez[st_an];

    double eo7 = 0.0;
    for (int s = 0; s < 8; ++s)
      if (s != st_tr)
        eo7 += c.ez[s];
    pip_diff_sum += b * (eo7 / 7.0 - zs);
    sync_gap += 2.0 * b * (za - zs);
    radial_pip_sum += b * (c.bz[kBodyBehindIdx[st_tr]] - zs);
    body4_sum += 0.25 * b * (c.bz[0] + c.bz[1] + c.bz[2] + c.bz[3]);
  }

  // Axis 2 (Orthogonal Perimeter Pip-Differential, Radial Same-Quadrant Pip
  // Step, Interior Body Coherence, and Sync-Flip Separation):
  //   - radial_pip_sum & body4_sum defeat 2x2 harmonic super-cells on pip-less
  //     foreign QR/checkerboard grids where edge[s*] and body[behind(s*)] share
  //     the same quadrant and center body[0..3] contains an interior X-saddle.
  if (pip_diff_sum < max(4.60, 0.36 * active_cells) ||
      sync_gap < max(3.50, 0.28 * active_cells) ||
      radial_pip_sum < max(3.20, 0.30 * active_cells) ||
      body4_sum < max(2.20, 0.22 * active_cells))
    return {};

  // Axis 4 (L1 Contradiction Ratio best/ub + L2-Normalized Correlation &
  // Margin):
  const double l2 = sqrt(max(1.0, sum_z2));
  const double margin = (best_phys - next_phys) / l2;
  const double best_over_l2 = best_phys / l2;
  double mean_range = 0.0;
  for (int i = 0; i < n; ++i)
    mean_range += cells[i].range;
  mean_range /= n;
  const double min_boub = (mean_range > 195.0 && corner_sum < 0.70 * n) ? 0.90
                          : (n > 16)                                    ? 0.74
                                                                        : 0.62;
  const double best_over_ub = best / max(1.0, double(win.ub));
  if (best_over_ub < min_boub || margin < 0.72 || best_over_l2 < 6.10)
    return {};

  // Axis 5 (Calibrated VTC Posterior Log-Evidence + ALLOW_MIRRORED/INVERTED
  // debit):
  const bool allow_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  const bool allow_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
  const double prior_debit = (l.sheet ? 19.5 : 17.5) + (allow_mir ? 1.0 : 0.0) +
                             (allow_inv ? 1.0 : 0.0);
  double vtc = -100.0;
  for (double beta : {0.5, 1.0, 1.8, 3.0}) {
    double s = -prior_debit - 2.0; // -log2(4) beta grid union penalty
    for (int i = 0; i < n; ++i) {
      const auto &c = cells[i];
      const int B = win.index(c, side);
      const int b = symbol(l.sheet, id, 0, B);
      const int sneg = (carrier_sign(l.sheet, 3, B) < 0) ^ win.r;
      const int p = 2 * ((symbol(l.sheet, id, 1, B) < 0) ^ win.r) +
                    ((symbol(l.sheet, id, 2, B) < 0) ^ win.r);
      const int st_tr = slot(4 * sneg + p);
      const double zs = c.ez[st_tr];
      const double b11 = (c.S - zs) / 11.0;
      double eo7 = 0.0;
      for (int sp = 0; sp < 8; ++sp)
        if (sp != st_tr)
          eo7 += c.ez[sp];
      s += logEvidence(beta * b * b11) +
           2.0 * logEvidence(0.8 * beta * b * 0.5 * (eo7 / 7.0 - zs));
    }
    vtc = max(vtc, s);
  }
  if (vtc < 6.50)
    return {};

  // Axis 3 (1D Row/Column Rank-1 Stripe Veto):
  double hz = 0.0, vt = 0.0;
  for (int k = 0; k <= y1 - y0; ++k)
    hz += abs(row_S[k]);
  for (int k = 0; k <= x1 - x0; ++k)
    vt += abs(col_S[k]);
  const double stripe_ratio = max(hz, vt) / max(1e-6, abs_S);
  if (stripe_ratio > 0.93 && vtc < 18.0)
    return {};

  // Axis 2, final check. An oblique sublattice of a foreign grid can
  // supply the corner and pip sums from different cells. Require both
  // in at least one quarter of observed cells, with the predicted slot
  // ahead of all seven alternatives by 10% of local contrast.
  constexpr auto enough = [](int k, int total) { return 4 * k >= total; };
  static_assert(enough(3, 12) && !enough(3, 18));
  int supported = 0;
  for (int i = 0; i < n; ++i) {
    const auto &c = cells[i];
    if (c.corner <= 0.30)
      continue;
    const int index = win.index(c, side);
    const int b = symbol(l.sheet, id, 0, index);
    const int sync = (carrier_sign(l.sheet, 3, index) < 0) ^ win.r;
    const int p = 2 * ((symbol(l.sheet, id, 1, index) < 0) ^ win.r) +
                  ((symbol(l.sheet, id, 2, index) < 0) ^ win.r);
    const int pip = slot(4 * sync + p);
    const double z = b * c.ez[pip];
    if (z >= -0.20)
      continue;
    double other = 1.0;
    for (int s = 0; s < 8; ++s)
      if (s != pip)
        other = min(other, b * c.ez[s]);
    if (other - z > 0.20)
      ++supported;
    if (enough(supported, n))
      break;
  }
  if (!enough(supported, n))
    return {};

  H out = h.shift(side / 2 - win.x, side / 2 - win.y);
  if (win.r)
    out = out.turn().turn();
  return {out, id, vtc, margin};
}

Hit local(Image im, Layout l, H h, int xmin, int xmax, int ymin, int ymax) {
  auto cells = region<CellRead, 256, 0, 49152>(l.scratch);
  int n = 0;
  for (int y = ymin - 1; y <= ymax && n < 256; ++y)
    for (int x = xmin - 1; x <= xmax && n < 256; ++x)
      if (readCell(im, h, x, y, cells[n]))
        ++n;
  return scoreCells(l, h, cells, n);
}
struct Grid {
  int n = 0;
  int ids[80], x[80], y[80];
  double score = 0;
  H h{};
};
bool consensus(Image im, const Vertex *v, int n, Grid &g, P a, P b) {
  auto inv = g.h.inv();
  g.n = 0;
  g.score = 0;
  int used[13][13]{};
  for (int j = 0; j < n; j++) {
    auto p = v[j].p, u = inv(p.x, p.y);
    if (!(abs(u.x) < 6.2 && abs(u.y) < 6.2))
      continue;
    int x = round(u.x), y = round(u.y);
    if (used[x + 6][y + 6] || abs(x - u.x) > .128 || abs(y - u.y) > .128)
      continue;
    double s = polarity(im, p, a, b);
    if (s < 31)
      continue;
    used[x + 6][y + 6] = 1;
    g.ids[g.n] = j;
    g.x[g.n] = x;
    g.y[g.n++] = y;
    g.score += .5 + min(s / 160., 1.);
    if (g.n == 80)
      break;
  }
  if (g.n < 4 || (!used[7][7] && g.n < 5))
    return false;
  Normal<8> eq;
  for (int i = 0; i < g.n; i++)
    fitPoint(eq, g.x[i], g.y[i], v[g.ids[i]].p);
  H out;
  if (fitH(eq, out) && abs(out.g) + abs(out.h) < .085)
    g.h = out;
  return true;
}
} // namespace
static Hit linkMesh(Image im, Layout layout, const Vertex *v, int n,
                    bool grazing = false) {
  auto keep = region<Grid, 12, 65536, 81920>(layout.scratch);
  int count = 0;
  auto verifyAndFinalizeFootprint = [&](Hit &hit, int linked_verts) -> bool {
    if (hit.id < 0)
      return false;
    if (layout.sheet)
      return true;
    const double pitch_px = min((hit.h(1, 0) - hit.h(0, 0)).len(),
                                (hit.h(0, 1) - hit.h(0, 0)).len());
    if (linked_verts >= 18 || pitch_px < 14.0)
      return true;
    const int side = layout.cells();
    H cell_h = hit.h.shift(-side / 2, -side / 2);
    int hi_cells = 0, bad_cells = 0;
    for (int sy = 0; sy < side; ++sy) {
      for (int sx = 0; sx < side; ++sx) {
        double z16[16], lo = 255.0, hi = 0.0;
        bool oob = false;
        for (int k = 0; k < 16; ++k) {
          double val =
              im(cell_h(sx + .125 + .25 * (k % 4), sy + .125 + .25 * (k / 4)));
          if (val < 0) {
            oob = true;
            break;
          }
          z16[k] = val;
          lo = min(lo, val);
          hi = max(hi, val);
        }
        if (oob)
          continue;
        const double rng = hi - lo;
        if (rng >= 55.0) {
          const double inv_r = 1.0 / rng;
          const double c0 = (2.0 * z16[0] - lo - hi) * inv_r;
          const double c3 = (2.0 * z16[3] - lo - hi) * inv_r;
          const double c12 = (2.0 * z16[12] - lo - hi) * inv_r;
          const double c15 = (2.0 * z16[15] - lo - hi) * inv_r;
          const double crn = 0.25 * ((c0 + c15) - (c3 + c12));
          double s12 = 0.0;
          for (int k : {1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14})
            s12 += (2.0 * z16[k] - lo - hi) * inv_r;
          const double b_lo = min({z16[5], z16[6], z16[9], z16[10]});
          const double b_hi = max({z16[5], z16[6], z16[9], z16[10]});
          const bool split_body =
              (pitch_px >= 16.0 && rng >= 80.0 && (b_hi - b_lo) > 0.72 * rng);
          const int b = symbol(false, hit.id, 0, sx + side * sy);
          ++hi_cells;
          if (split_body || crn < -0.18 || b * s12 < -2.2)
            ++bad_cells;
        }
      }
    }
    // Veto skewed/knight's-move sub-lattices whose full 8x8 marker footprint
    // contradicts high-contrast cells outside a sparse linked vertex cluster.
    if (hi_cells >= 8 && bad_cells * 4 > hi_cells)
      return false;
    return true;
  };

  // Sample positive-polarity four-neighbor bases. Refit projective inliers.
  for (int i = 0; i < min(n, 96); i++) {
    P p = v[i].p;
    struct Neighbor {
      double sq;
      P d;
    };
    auto list = region<Neighbor, 240, 105472, 131072>(layout.scratch);
    int m = 0;
    for (int j = 0; j < n; j++) {
      P d = v[j].p - p;
      double q = d.sq();
      if (q > 42 && q < 46000)
        list[m++] = {q, d};
    }
    int k = min(18, m);
    partial_sort(list, list + k, list + m,
                 [](auto a, auto b) { return a.sq < b.sq; });
    for (int j = 0; j < k; j++)
      for (int l = 0; l < k; l++) {
        auto [aa, a] = list[j];
        auto [bb, b] = list[l];
        if (bb < (grazing ? .035 : .54) * aa ||
            bb > (grazing ? 28.5 : 1.85) * aa || a.cross(b) <= 0 ||
            abs(a.dot(b)) > (grazing ? .90 * sqrt(aa * bb) : .36 * aa))
          continue;
        if (polarity(im, p, a, b) < 35 || polarity(im, p + a, a, b) < 35 ||
            polarity(im, p + b, a, b) < 35)
          continue;
        Grid g;
        g.h = {a.x, b.x, p.x, a.y, b.y, p.y};
        if (!consensus(im, v, n, g, a, b))
          continue;
        if (g.n > 4 && !consensus(im, v, n, g, a, b))
          continue;
        int r = count;
        for (int z = 0; z < count; z++) {
          int same = 0;
          for (int u = 0; u < g.n && same < 4; u++)
            for (int w = 0; w < keep[z].n; w++)
              if (g.ids[u] == keep[z].ids[w]) {
                same++;
                break;
              }
          if (same >= 4) {
            r = z;
            break;
          }
        }
        if (r == count && count < 12)
          count++;
        if (r == 12)
          r = min_element(keep, keep + 12,
                          [](auto &a, auto &b) { return a.score < b.score; }) -
              keep;
        if (g.score > keep[r].score)
          keep[r] = g;
        if (g.n >= 20 && i < 8 && j < 6 && g.score >= keep[r].score) {
          auto hit =
              local(im, layout, g.h, *min_element(g.x, g.x + g.n),
                    *max_element(g.x, g.x + g.n), *min_element(g.y, g.y + g.n),
                    *max_element(g.y, g.y + g.n));
          if (verifyAndFinalizeFootprint(hit, g.n)) {
            hit.count = min(layout.sheet ? 225 : 49, g.n);
            for (int z = 0; z < hit.count; z++)
              hit.mesh[z] = v[g.ids[z]].p;
            return hit;
          }
        }
      }
  }
  for (int i = 1; i < count; i++)
    for (int j = i; j > 0 && keep[j].score > keep[j - 1].score; j--)
      swap(keep[j], keep[j - 1]);

  // For ARRAY16 sheets with multiple candidate saddle clusters (overlapping
  // partial meshes or separated islands across an occluder), first attempt
  // C4-invariant joint-homography multi-window union with (sheet_col,
  // sheet_row) cell deduplication inside scoreCells() so shared cells are
  // counted once.
  if (layout.sheet && count >= 2) {
    struct IslandXform {
      int idx, rx0, ry0, ux, uy, vx, vy;
    };
    bool consumed[12]{};
    for (int base_i = 0; base_i < min(count, 6); ++base_i) {
      if (consumed[base_i])
        continue;
      const auto &gb = keep[base_i];
      if (gb.n < 4)
        continue;
      IslandXform cluster[12];
      int cn = 0;
      cluster[cn++] = {base_i, 0, 0, 1, 0, 0, 1};
      H cur_h = gb.h;

      auto vx_u = region<int, 675, 98304, 101376>(layout.scratch);
      auto vy_u = vx_u + 225, vid_u = vy_u + 225;
      int mv = min(225, gb.n);
      for (int i = 0; i < mv; ++i) {
        vid_u[i] = gb.ids[i];
        vx_u[i] = gb.x[i];
        vy_u[i] = gb.y[i];
      }

      for (int k = base_i + 1; k < count; ++k) {
        const auto &gk = keep[k];
        if (gk.n < 4)
          continue;
        P ob = cur_h(0, 0);
        P ab = cur_h(1, 0) - ob, bb = cur_h(0, 1) - ob;
        double det_ab = ab.x * bb.y - ab.y * bb.x;
        if (abs(det_ab) < 1e-6)
          continue;
        auto aff = [&](P q) {
          P d = q - ob;
          return P{(d.x * bb.y - d.y * bb.x) / det_ab,
                   (ab.x * d.y - ab.y * d.x) / det_ab};
        };
        P ok = gk.h(0, 0);
        P ak = gk.h(1, 0) - ok, bk = gk.h(0, 1) - ok;
        P c10{(ak.x * bb.y - ak.y * bb.x) / det_ab,
              (ab.x * ak.y - ab.y * ak.x) / det_ab};
        P c01{(bk.x * bb.y - bk.y * bb.x) / det_ab,
              (ab.x * bk.y - ab.y * bk.x) / det_ab};
        const int ux = int(round(c10.x)), uy = int(round(c10.y));
        const int vx = int(round(c01.x)), vy = int(round(c01.y));
        if (abs(c10.x - ux) > 0.25 || abs(c10.y - uy) > 0.25 ||
            abs(c01.x - vx) > 0.25 || abs(c01.y - vy) > 0.25)
          continue;
        if (ux == 0 || ux * vy - uy * vx != 1 || abs(ux) + abs(uy) != 1 ||
            abs(vx) + abs(vy) != 1)
          continue;

        P c00 = aff(ok);
        const int cx0 = int(round(c00.x)), cy0 = int(round(c00.y));
        double best_err = 0.16;
        int best_rx = 0, best_ry = 0;
        H best_h{};
        bool matched = false;

        for (int dy = -1; dy <= 1; ++dy) {
          for (int dx = -1; dx <= 1; ++dx) {
            const int rx0 = cx0 + dx, ry0 = cy0 + dy;
            if (abs(c00.x - rx0) > 1.15 || abs(c00.y - ry0) > 1.15)
              continue;
            int min_x = vx_u[0], max_x = vx_u[0], min_y = vy_u[0],
                max_y = vy_u[0];
            for (int i = 1; i < mv; ++i) {
              min_x = min(min_x, vx_u[i]);
              max_x = max(max_x, vx_u[i]);
              min_y = min(min_y, vy_u[i]);
              max_y = max(max_y, vy_u[i]);
            }
            for (int i = 0; i < gk.n; ++i) {
              int tx = rx0 + ux * gk.x[i] + vx * gk.y[i];
              int ty = ry0 + uy * gk.x[i] + vy * gk.y[i];
              min_x = min(min_x, tx);
              max_x = max(max_x, tx);
              min_y = min(min_y, ty);
              max_y = max(max_y, ty);
            }
            if (max_x - min_x > 15 || max_y - min_y > 15)
              continue;

            Normal<8> eq;
            for (int i = 0; i < mv; ++i)
              fitPoint(eq, vx_u[i], vy_u[i], v[vid_u[i]].p);
            for (int i = 0; i < gk.n; ++i) {
              int tx = rx0 + ux * gk.x[i] + vx * gk.y[i];
              int ty = ry0 + uy * gk.x[i] + vy * gk.y[i];
              fitPoint(eq, tx, ty, v[gk.ids[i]].p);
            }
            H cand_h;
            if (!fitH(eq, cand_h) || abs(cand_h.g) + abs(cand_h.h) >= .085)
              continue;
            auto cand_inv = cand_h.inv();
            double max_e = 0.0;
            for (int i = 0; i < mv && max_e <= best_err; ++i) {
              P u = cand_inv(v[vid_u[i]].p.x, v[vid_u[i]].p.y);
              if (!isfinite(u.x) || !isfinite(u.y)) {
                max_e = 1e9;
                break;
              }
              max_e = max({max_e, abs(u.x - vx_u[i]), abs(u.y - vy_u[i])});
            }
            for (int i = 0; i < gk.n && max_e <= best_err; ++i) {
              int tx = rx0 + ux * gk.x[i] + vx * gk.y[i];
              int ty = ry0 + uy * gk.x[i] + vy * gk.y[i];
              P u = cand_inv(v[gk.ids[i]].p.x, v[gk.ids[i]].p.y);
              if (!isfinite(u.x) || !isfinite(u.y)) {
                max_e = 1e9;
                break;
              }
              max_e = max({max_e, abs(u.x - tx), abs(u.y - ty)});
            }
            if (max_e < best_err) {
              best_err = max_e;
              best_rx = rx0;
              best_ry = ry0;
              best_h = cand_h;
              matched = true;
            }
          }
        }
        if (!matched)
          continue;

        consumed[k] = true;
        cluster[cn++] = {k, best_rx, best_ry, ux, uy, vx, vy};
        cur_h = best_h;
        for (int i = 0; i < gk.n && mv < 225; ++i) {
          bool dup = false;
          for (int j = 0; j < mv; ++j)
            if (vid_u[j] == gk.ids[i]) {
              dup = true;
              break;
            }
          if (!dup) {
            vid_u[mv] = gk.ids[i];
            vx_u[mv] = best_rx + ux * gk.x[i] + vx * gk.y[i];
            vy_u[mv] = best_ry + uy * gk.x[i] + vy * gk.y[i];
            ++mv;
          }
        }
      }

      if (cn >= 2) {
        auto merged = region<CellRead, 256, 0, 49152>(layout.scratch);
        int mn = 0;
        auto seen_cell = region<bool[41], 41, 101376, 105472>(layout.scratch);
        memset(seen_cell, 0,
               41 * 41 *
                   sizeof(bool)); // [-20..20]^2 fast pre-dedup around gb origin
        for (int ci = 0; ci < cn; ++ci) {
          const auto &xf = cluster[ci];
          const auto &gk = keep[xf.idx];
          int kx0 = *min_element(gk.x, gk.x + gk.n),
              kx1 = *max_element(gk.x, gk.x + gk.n);
          int ky0 = *min_element(gk.y, gk.y + gk.n),
              ky1 = *max_element(gk.y, gk.y + gk.n);
          for (int y = ky0 - 1; y <= ky1 && mn < 256; ++y) {
            for (int x = kx0 - 1; x <= kx1 && mn < 256; ++x) {
              const int bx =
                  int(floor(xf.rx0 + xf.ux * (x + 0.5) + xf.vx * (y + 0.5)));
              const int by =
                  int(floor(xf.ry0 + xf.uy * (x + 0.5) + xf.vy * (y + 0.5)));
              if (unsigned(bx + 20) < 41u && unsigned(by + 20) < 41u) {
                if (seen_cell[by + 20][bx + 20])
                  continue;
                seen_cell[by + 20][bx + 20] = true;
              }
              if (readCell(im, cur_h, bx, by, merged[mn]))
                ++mn;
            }
          }
        }
        auto hit = scoreCells(layout, cur_h, merged, mn);
        if (verifyAndFinalizeFootprint(hit, mv)) {
          hit.count = mv;
          for (int i = 0; i < mv; ++i)
            hit.mesh[i] = v[vid_u[i]].p;
          return hit;
        }
      }
    }
  }

  for (int j = 0; j < count; j++) {
    auto &g = keep[j];
    int x0 = *min_element(g.x, g.x + g.n), x1 = *max_element(g.x, g.x + g.n),
        y0 = *min_element(g.y, g.y + g.n), y1 = *max_element(g.y, g.y + g.n);
    if (x1 == x0 || y1 == y0)
      continue;
    auto hit = local(im, layout, g.h, x0, x1, y0, y1);
    if (verifyAndFinalizeFootprint(hit, g.n)) {
      hit.count = min(layout.sheet ? 225 : 49, g.n);
      for (int i = 0; i < hit.count; i++)
        hit.mesh[i] = v[g.ids[i]].p;
      return hit;
    }
  }
  return {};
}
Hit mesh(Image im, Layout l, const caracal_detection_t *known, int count) {
  auto v = region<Vertex, 384, 81920, 98304>(l.scratch);
  // Suppress the support of completed prints before linking another
  // sheet. Use the observed quadrilateral, never an expected position.
  auto remaining = [&](int n) {
    for (int i = 0; i < count; i++) {
      Quad q;
      for (int k = 0; k < 4; k++) {
        double cx = known[i].corners[2 * k];
        if (im.hflip)
          cx = (im.w - 1.0) - cx;
        q[k] = {cx, known[i].corners[2 * k + 1]};
      }
      auto inv = fromQuad(q, 1).inv();
      int keep = 0;
      for (int k = 0; k < n; k++) {
        auto x = inv(v[k].p.x, v[k].p.y);
        if (!isfinite(x.x) || !isfinite(x.y) || max(abs(x.x), abs(x.y)) > 1.01)
          v[keep++] = v[k];
      }
      n = keep;
    }
    return n;
  };
  auto hit = linkMesh(im, l, v, remaining(fine(im, v, l.scratch)));
  if (hit.id >= 0)
    return hit;
  hit = linkMesh(im, l, v, remaining(vertices(im, v, l.scratch)));
  if (hit.id < 0) {
    // Multiple sharply sampled sheets or top-of-frame texture can fill the
    // bounded candidate list in the first few raster rows. Retry sharp
    // crossings first, then scan bottom-up while preserving local contiguity.
    hit = linkMesh(im, l, v, remaining(fine(im, v, l.scratch, true)));
    if (hit.id < 0)
      hit = linkMesh(im, l, v, remaining(fine(im, v, l.scratch, false, true)));
  }
  if (hit.id < 0 && !(l.flags & CARACAL_FLAG_FAST)) {
    hit = linkMesh(im, l, v, remaining(fine(im, v, l.scratch)), true);
    if (hit.id < 0)
      hit = linkMesh(im, l, v, remaining(vertices(im, v, l.scratch)), true);
    // Elongated harmonics of a small square patch can mimic a new ID.
    if (hit.count < (l.sheet ? 16 : 10))
      return {};
  }
  return hit;
}
} // namespace caracal

namespace caracal {
Hit scoreWindow(Image im, H h, uint8_t *scratch, uint32_t flags) {
  auto l = layout(CARACAL_GRID, 0);
  l.scratch = scratch;
  l.flags = flags;
  return local(im, l, h, 1, 3, 1, 3);
}
} // namespace caracal
