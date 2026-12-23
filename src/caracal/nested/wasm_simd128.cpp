#if defined(__wasm_simd128__)
#include "reader.hpp"
#include <wasm_simd128.h>

namespace ms {
namespace {
inline v128_t fwht8_reg(v128_t x) {
  v128_t a4 = wasm_i32x4_shuffle(x, x, 0, 1, 0, 1);
  v128_t b4 = wasm_i32x4_shuffle(x, x, 2, 3, 2, 3);
  v128_t v  = wasm_i32x4_shuffle(wasm_i16x8_add(a4, b4), wasm_i16x8_sub(a4, b4), 0, 1, 4, 5);

  v128_t a2 = wasm_i32x4_shuffle(v, v, 0, 0, 2, 2);
  v128_t b2 = wasm_i32x4_shuffle(v, v, 1, 1, 3, 3);
  v = wasm_i32x4_shuffle(wasm_i16x8_add(a2, b2), wasm_i16x8_sub(a2, b2), 0, 4, 2, 6);

  v128_t a1 = wasm_i16x8_shuffle(v, v, 0, 0, 2, 2, 4, 4, 6, 6);
  v128_t b1 = wasm_i16x8_shuffle(v, v, 1, 1, 3, 3, 5, 5, 7, 7);
  return wasm_i16x8_shuffle(wasm_i16x8_add(a1, b1), wasm_i16x8_sub(a1, b1),
                            0, 8, 2, 10, 4, 12, 6, 14);
}

inline void pairW(v128_t &x, v128_t &y) {
  v128_t a = x;
  x = wasm_i16x8_add(x, y);
  y = wasm_i16x8_sub(a, y);
}
inline void radix4W(v128_t &a, v128_t &b, v128_t &c, v128_t &d) {
  pairW(a, b);
  pairW(c, d);
  pairW(a, c);
  pairW(b, d);
}
inline void radix8W(v128_t (&x)[8]) {
  for (int i = 0; i < 4; ++i)
    pairW(x[i], x[i + 4]);
  radix4W(x[0], x[1], x[2], x[3]);
  radix4W(x[4], x[5], x[6], x[7]);
}
} // namespace

void wasm_simd128(int16_t *t, int n) {
  for (int i = 0; i < n; i += 16) {
    v128_t a = fwht8_reg(wasm_v128_load(t + i));
    v128_t b = fwht8_reg(wasm_v128_load(t + i + 8));
    wasm_v128_store(t + i, wasm_i16x8_add(a, b));
    wasm_v128_store(t + i + 8, wasm_i16x8_sub(a, b));
  }
  int d = 16;
  for (; d * 4 <= n; d *= 4) {
    for (int j = 0; j < n; j += 4 * d) {
      for (int i = j; i < j + d; i += 8) {
        v128_t v0 = wasm_v128_load(t + i);
        v128_t v1 = wasm_v128_load(t + i + d);
        v128_t v2 = wasm_v128_load(t + i + 2 * d);
        v128_t v3 = wasm_v128_load(t + i + 3 * d);
        v128_t a = wasm_i16x8_add(v0, v1), b = wasm_i16x8_sub(v0, v1);
        v128_t c = wasm_i16x8_add(v2, v3), e = wasm_i16x8_sub(v2, v3);
        wasm_v128_store(t + i, wasm_i16x8_add(a, c));
        wasm_v128_store(t + i + d, wasm_i16x8_add(b, e));
        wasm_v128_store(t + i + 2 * d, wasm_i16x8_sub(a, c));
        wasm_v128_store(t + i + 3 * d, wasm_i16x8_sub(b, e));
      }
    }
  }
  for (; d < n; d *= 2) {
    for (int j = 0; j < n; j += 2 * d) {
      for (int i = j; i < j + d; i += 8) {
        v128_t a = wasm_v128_load(t + i);
        v128_t b = wasm_v128_load(t + i + d);
        wasm_v128_store(t + i, wasm_i16x8_add(a, b));
        wasm_v128_store(t + i + d, wasm_i16x8_sub(a, b));
      }
    }
  }
}

__attribute__((noinline)) void broadcast128_wasm(const int8_t *y, int16_t *p) {
  for (int r = 0; r < 64; ++r) {
    wasm_v128_store(p + 8 * r,
                    wasm_i16x8_mul(wasm_v128_load(kMsSigns8[r]),
                                   wasm_i16x8_splat(int16_t(y[kMsPlanIx[r]]))));
  }
}

__attribute__((noinline)) Coset coset128_wasm(const int16_t *pixels, int16_t *work, int q) {
  int16_t *rows_mem = work;
  uint16_t *v = reinterpret_cast<uint16_t *>(work + 64 * 8);
  uint16_t *s = v + 8;
  uint16_t *ix_out = s + 8;

  v128_t top = wasm_i16x8_const_splat(0), next = top, which = top;
  const v128_t sign_bit = wasm_u16x8_const_splat(0x8000u);
  for (int seg = 0; seg < 8; ++seg) {
    uint64_t nmask = kMsNegMask64[(q << 3) | seg];
    for (int j = 0; j < 64; j += 8) {
      v128_t x[8];
      for (int i = 0; i < 8; ++i) {
        v128_t a = wasm_v128_load(pixels + 8 * (i + j));
        x[i] = ((nmask >> (i + j)) & 1ULL) ? wasm_i16x8_neg(a) : a;
      }
      radix8W(x);
      for (int i = 0; i < 8; ++i)
        wasm_v128_store(rows_mem + 8 * (i + j), x[i]);
    }
    for (int j = 0; j < 8; ++j) {
      v128_t x[8];
      for (int i = 0; i < 8; ++i)
        x[i] = wasm_v128_load(rows_mem + 8 * (j + 8 * i));
      radix8W(x);
      for (int i = 0; i < 8; ++i) {
        v128_t val = wasm_i16x8_abs(x[i]);
        v128_t ix = wasm_v128_or(wasm_u16x8_splat(uint16_t(seg * 512 + j + 8 * i)),
                                 wasm_v128_and(x[i], sign_bit));
        v128_t gt = wasm_u16x8_gt(val, top);
        which = wasm_v128_bitselect(ix, which, gt);
        next = wasm_u16x8_max(next, wasm_u16x8_min(val, top));
        top = wasm_u16x8_max(val, top);
      }
    }
  }
  wasm_v128_store(v, top);
  wasm_v128_store(s, next);
  wasm_v128_store(ix_out, which);
  Coset a{-1, -1, -1};
  for (int i = 0; i < 8; ++i) {
    if (int(v[i]) > a.best)
      a = {int(ix_out[i]) + 64 * i, int(v[i]), std::max(int(s[i]), a.best)};
    else
      a.next = std::max(a.next, int(v[i]));
  }
  return a;
}

#if defined(CARACAL_WASM_SIMD128_ENABLED)
void wasm_ms_reduce(Image src, uint8_t *dst) {
  const int hw = src.w / 2, hh = src.h / 2;
  const v128_t v246 = wasm_u8x16_const_splat(246);
  const v128_t v2 = wasm_i16x8_const_splat(2);
  for (int y = 0; y < hh; ++y) {
    const uint8_t *a = src.data + ptrdiff_t(y) * 2 * src.stride;
    const uint8_t *b = a + src.stride;
    int x = 0;
    for (; x + 16 <= hw; x += 16) {
      v128_t a0 = wasm_v128_load(a + 2 * x);
      v128_t a1 = wasm_v128_load(a + 2 * x + 16);
      v128_t b0 = wasm_v128_load(b + 2 * x);
      v128_t b1 = wasm_v128_load(b + 2 * x + 16);
      v128_t mx = wasm_u8x16_max(wasm_u8x16_max(a0, a1), wasm_u8x16_max(b0, b1));
      if (!wasm_v128_any_true(wasm_u8x16_ge(mx, v246))) {
        v128_t s0 = wasm_i16x8_add(wasm_u16x8_extadd_pairwise_u8x16(a0),
                                   wasm_u16x8_extadd_pairwise_u8x16(b0));
        v128_t s1 = wasm_i16x8_add(wasm_u16x8_extadd_pairwise_u8x16(a1),
                                   wasm_u16x8_extadd_pairwise_u8x16(b1));
        s0 = wasm_u16x8_shr(wasm_i16x8_add(s0, v2), 2);
        s1 = wasm_u16x8_shr(wasm_i16x8_add(s1, v2), 2);
        wasm_v128_store(dst + x, wasm_u8x16_narrow_i16x8(s0, s1));
      } else {
        for (int k = 0; k < 16; ++k) {
          int xi = x + k;
          int u = a[2 * xi], v = a[2 * xi + 1], w = b[2 * xi], z = b[2 * xi + 1];
          int n = (u < 246) + (v < 246) + (w < 246) + (z < 246);
          int s = (u < 246 ? u : 0) + (v < 246 ? v : 0) +
                  (w < 246 ? w : 0) + (z < 246 ? z : 0);
          dst[xi] = uint8_t(n == 4   ? (s + 2) >> 2
                            : n == 3 ? (s + 1) / 3
                            : n == 2 ? (s + 1) >> 1
                            : n == 1 ? s
                                     : 255);
        }
      }
    }
    for (; x < hw; ++x) {
      int u = a[2 * x], v = a[2 * x + 1], w = b[2 * x], z = b[2 * x + 1];
      int n = (u < 246) + (v < 246) + (w < 246) + (z < 246);
      int s = (u < 246 ? u : 0) + (v < 246 ? v : 0) +
              (w < 246 ? w : 0) + (z < 246 ? z : 0);
      dst[x] = uint8_t(n == 4   ? (s + 2) >> 2
                       : n == 3 ? (s + 1) / 3
                       : n == 2 ? (s + 1) >> 1
                       : n == 1 ? s
                                : 255);
    }
    dst += hw;
  }
}

void wasm_ms_fft_line128(float *re, float *im) {
  constexpr int N = 128;
  // Stages d = 1 and d = 2 (exact IEEE-754 float32 parity with scalar)
  for (int d = 1; d <= 2; d *= 2) {
    int step = N / (2 * d);
    for (int i = 0; i < N; i += 2 * d) {
      for (int j = 0; j < d; ++j) {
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
  // Stages d = 4, 8, 16, 32, 64: 4 complex butterflies per f32x4 vector!
  for (int d = 4; d < N; d *= 2) {
    int step = N / (2 * d);
    for (int j = 0; j < d; j += 4) {
      v128_t wre = wasm_f32x4_make(kMsFftRootsRe[(j + 0) * step],
                                   kMsFftRootsRe[(j + 1) * step],
                                   kMsFftRootsRe[(j + 2) * step],
                                   kMsFftRootsRe[(j + 3) * step]);
      v128_t wim = wasm_f32x4_make(kMsFftRootsIm[(j + 0) * step],
                                   kMsFftRootsIm[(j + 1) * step],
                                   kMsFftRootsIm[(j + 2) * step],
                                   kMsFftRootsIm[(j + 3) * step]);
      for (int i = 0; i < N; i += 2 * d) {
        v128_t are = wasm_v128_load(re + i + j);
        v128_t aim = wasm_v128_load(im + i + j);
        v128_t ure = wasm_v128_load(re + i + j + d);
        v128_t uim = wasm_v128_load(im + i + j + d);
        v128_t bre = wasm_f32x4_sub(wasm_f32x4_mul(ure, wre), wasm_f32x4_mul(uim, wim));
        v128_t bim = wasm_f32x4_add(wasm_f32x4_mul(ure, wim), wasm_f32x4_mul(uim, wre));
        wasm_v128_store(re + i + j, wasm_f32x4_add(are, bre));
        wasm_v128_store(im + i + j, wasm_f32x4_add(aim, bim));
        wasm_v128_store(re + i + j + d, wasm_f32x4_sub(are, bre));
        wasm_v128_store(im + i + j + d, wasm_f32x4_sub(aim, bim));
      }
    }
  }
}

void wasm_ms_extract_row(const uint8_t *a, uint8_t *out, int width, int threshold, bool inv) {
  const v128_t v246 = wasm_u8x16_const_splat(246);
  const v128_t v1 = wasm_u8x16_const_splat(1);
  int x = 1;
  if (!inv) {
    const v128_t vth = wasm_u8x16_splat(uint8_t(threshold));
    for (; x + 16 <= width - 1; x += 16) {
      v128_t v = wasm_v128_load(a + x);
      v128_t m = wasm_v128_and(wasm_u8x16_lt(v, vth), v1);
      wasm_v128_store(out + x, m);
    }
  } else {
    // a[x] < 246 && (248 - a[x]) < threshold  <=>  a[x] > (248 - threshold) && a[x] < 246
    const v128_t vlo = wasm_u8x16_splat(uint8_t(248 - threshold));
    for (; x + 16 <= width - 1; x += 16) {
      v128_t v = wasm_v128_load(a + x);
      v128_t m = wasm_v128_and(wasm_v128_and(wasm_u8x16_lt(v, v246), wasm_u8x16_gt(v, vlo)), v1);
      wasm_v128_store(out + x, m);
    }
  }
  for (; x < width - 1; ++x)
    out[x] = uint8_t(a[x] < 246 && (inv ? 248 - a[x] : a[x]) < threshold);
}

void wasm_ms_tiny_radial_accum(const uint8_t *a, const uint8_t *b, const uint8_t *c,
                               int16_t *scores, int n) {
  const v128_t v155 = wasm_i16x8_const_splat(155);
  const v128_t v175 = wasm_i16x8_const_splat(175);
  const v128_t v63  = wasm_i16x8_const_splat(63);
  int x = 0;
  for (; x + 8 <= n; x += 8) {
    v128_t va = wasm_i16x8_max(v63, wasm_u16x8_load8x8(a + x));
    v128_t vb = wasm_i16x8_min(v155, wasm_u16x8_load8x8(b + x));
    v128_t vc = wasm_i16x8_min(v175, wasm_u16x8_load8x8(c + x));
    v128_t acc = wasm_v128_load(scores + x);
    acc = wasm_i16x8_add(acc, wasm_i16x8_sub(wasm_i16x8_add(vb, vc), wasm_i16x8_shl(va, 1)));
    wasm_v128_store(scores + x, acc);
  }
  for (; x < n; ++x)
    scores[x] += int16_t(min(int(b[x]), 155) + min(int(c[x]), 175) - 2 * max(63, int(a[x])));
}

int wasm_ms_skip_ge_u8(const uint8_t *row, int x, int w, uint8_t th) {
  const v128_t vth = wasm_u8x16_splat(th);
  while (x + 16 <= w) {
    uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_lt(wasm_v128_load(row + x), vth)));
    if (m != 0)
      return x + __builtin_ctz(m);
    x += 16;
  }
  while (x < w && row[x] >= th)
    ++x;
  return x;
}

int wasm_ms_joint_prefix_hits(const uint8_t *t, int nn, const int *off6,
                              const uint8_t *hard6, uint16_t *out_hits) {
  const v128_t h0 = wasm_u8x16_splat(hard6[0]), h1 = wasm_u8x16_splat(hard6[1]);
  const v128_t h2 = wasm_u8x16_splat(hard6[2]), h3 = wasm_u8x16_splat(hard6[3]);
  const v128_t h4 = wasm_u8x16_splat(hard6[4]), h5 = wasm_u8x16_splat(hard6[5]);
  const v128_t hs[6] = {h0, h1, h2, h3, h4, h5};
  const v128_t v2 = wasm_i8x16_splat(2);
  int out_n = 0;
  int a = 0;
  for (; a + 16 <= nn; a += 16) {
    v128_t votes = wasm_i8x16_splat(0);
    for (int i = 0; i < 6; ++i) {
      const int k = a + off6[i];
      v128_t hit;
      if (k >= 0 && k + 16 <= nn) {
        hit = wasm_i8x16_eq(wasm_v128_load(t + k), hs[i]);
      } else {
        uint8_t edge[16];
        for (int j = 0; j < 16; ++j)
          edge[j] = (unsigned(k + j) < unsigned(nn) && t[k + j] == hard6[i]) ? 0xFFu : 0u;
        hit = wasm_v128_load(edge);
      }
      votes = wasm_i8x16_sub(votes, hit);
    }
    uint32_t mask = uint32_t(wasm_i8x16_bitmask(wasm_i8x16_gt(votes, v2)));
    for (; mask; mask &= mask - 1u)
      out_hits[out_n++] = uint16_t(a + __builtin_ctz(mask));
  }
  for (; a < nn; ++a) {
    int matches = 0;
    for (int i = 0; i < 6; ++i) {
      const int k = a + off6[i];
      matches += (unsigned(k) < unsigned(nn) && t[k] == hard6[i]);
    }
    if (matches >= 3)
      out_hits[out_n++] = uint16_t(a);
  }
  return out_n;
}

int wasm_ms_skip_lt_u8(const uint8_t *row, int x, int w, uint8_t th) {
  const v128_t vth = wasm_u8x16_splat(th);
  while (x + 16 <= w) {
    uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_ge(wasm_v128_load(row + x), vth)));
    if (m != 0)
      return x + __builtin_ctz(m);
    x += 16;
  }
  while (x < w && row[x] < th)
    ++x;
  return x;
}
#endif
} // namespace ms
#endif
