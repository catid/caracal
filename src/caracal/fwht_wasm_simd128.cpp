#if defined(__wasm_simd128__) && !defined(CARACAL_TEST_LANES)
#include "fwht.hpp"
#include "internal.hpp"
#include <cstdlib>
#include <utility>
#include <wasm_simd128.h>

namespace caracal::video {
template <int N> static void packed_luma(const caracal_image_t &v, uint8_t *dst) {
  const bool rgb = v.format == CARACAL_PIXFMT_RGB24 || v.format == CARACAL_PIXFMT_RGBA32;
  const int first = rgb ? 77 : 29, last = rgb ? 29 : 77;
  // End the second load exactly at the end of the group, even for RGB24.
  constexpr int s = 16 - 4 * N;
  for (int y = 0; y < v.height; ++y, dst += v.width) {
    auto *p = v.data + y * v.stride_bytes;
    int x = 0;
    for (; x + 8 <= v.width; x += 8, p += 8 * N) {
      auto a = wasm_v128_load(p), b = wasm_v128_load(p + 8 * N - 16);
      // Collect each channel in the low eight bytes, ignoring alpha.
      auto c0 = wasm_i8x16_shuffle(a,b,0,N,2*N,3*N,16+s,16+s+N,16+s+2*N,32-N, 0,0,0,0,0,0,0,0);
      auto c1 = wasm_i8x16_shuffle(a,b,1,N+1,2*N+1,3*N+1,17+s,17+s+N,17+s+2*N,33-N, 0,0,0,0,0,0,0,0);
      auto c2 = wasm_i8x16_shuffle(a,b,2,N+2,2*N+2,3*N+2,18+s,18+s+N,18+s+2*N,34-N, 0,0,0,0,0,0,0,0);
      auto sum = wasm_i16x8_add(wasm_u16x8_extmul_low_u8x16(c0, wasm_i8x16_splat(first)),
                                wasm_u16x8_extmul_low_u8x16(c2, wasm_i8x16_splat(last)));
      sum = wasm_i16x8_add(sum, wasm_u16x8_extmul_low_u8x16(c1, wasm_u8x16_splat(150)));
      auto gray = wasm_u16x8_shr(wasm_i16x8_add(sum, wasm_i16x8_splat(128)), 8);
      wasm_v128_store64_lane(dst + x, wasm_u8x16_narrow_i16x8(gray, gray), 0);
    }
    for (; x < v.width; ++x, p += N)
      dst[x] = uint8_t((first * p[0] + 150 * p[1] + last * p[2] + 128) >> 8);
  }
}

void luma_wasm_simd128(const caracal_image_t &v, uint8_t *dst) {
  if (v.format == CARACAL_PIXFMT_RGB24 || v.format == CARACAL_PIXFMT_BGR24)
    packed_luma<3>(v, dst);
  else
    packed_luma<4>(v, dst);
}
} // namespace caracal::video

namespace caracal {
namespace {
// 8 precomputed 8-lane Walsh rows (128 B in .rodata; coset signs pre-applied to yq = t + 4032!)
alignas(16) inline constexpr int16_t kWalsh8Row[8][8] = {
    {1,  1,  1,  1,  1,  1,  1,  1}, {1, -1,  1, -1,  1, -1,  1, -1},
    {1,  1, -1, -1,  1,  1, -1, -1}, {1, -1, -1,  1,  1, -1, -1,  1},
    {1,  1,  1,  1, -1, -1, -1, -1}, {1, -1,  1, -1, -1,  1, -1,  1},
    {1,  1, -1, -1, -1, -1,  1,  1}, {1, -1, -1,  1, -1,  1,  1, -1},
};

// In-register 8-lane FWHT (d=4, 2, 1) in 15 pure WebAssembly SIMD128 instructions (zero mask selects!)
inline v128_t fwht8_reg_wasm(v128_t x) {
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

inline int16_t hmax_s16_wasm(v128_t m) {
  m = wasm_i16x8_max(m, wasm_i32x4_shuffle(m, m, 2, 3, 0, 1));
  m = wasm_i16x8_max(m, wasm_i32x4_shuffle(m, m, 1, 0, 3, 2));
  m = wasm_i16x8_max(m, wasm_i16x8_shuffle(m, m, 1, 0, 3, 2, 5, 4, 7, 6));
  return int16_t(wasm_i16x8_extract_lane(m, 0));
}

template <int d> inline void radix4_wasm(int16_t *t) {
  for (int j = 0; j < 4096; j += 4 * d) {
    for (int i = j; i < j + d; i += 8) {
      v128_t lane0 = wasm_v128_load(t + i);
      v128_t lane1 = wasm_v128_load(t + i + d);
      v128_t lane2 = wasm_v128_load(t + i + 2 * d);
      v128_t lane3 = wasm_v128_load(t + i + 3 * d);
      v128_t a = wasm_i16x8_add(lane0, lane1), b = wasm_i16x8_sub(lane0, lane1);
      v128_t c = wasm_i16x8_add(lane2, lane3), e = wasm_i16x8_sub(lane2, lane3);
      wasm_v128_store(t + i, wasm_i16x8_add(a, c));
      wasm_v128_store(t + i + d, wasm_i16x8_add(b, e));
      wasm_v128_store(t + i + 2 * d, wasm_i16x8_sub(a, c));
      wasm_v128_store(t + i + 3 * d, wasm_i16x8_sub(b, e));
    }
  }
}

inline void transform_in_place_wasm(int16_t *t) {
  for (int i = 0; i < 4096; i += 16) {
    v128_t a = fwht8_reg_wasm(wasm_v128_load(t + i));
    v128_t b = fwht8_reg_wasm(wasm_v128_load(t + i + 8));
    wasm_v128_store(t + i, wasm_i16x8_add(a, b));
    wasm_v128_store(t + i + 8, wasm_i16x8_sub(a, b));
  }
  radix4_wasm<16>(t);
  radix4_wasm<64>(t);
  radix4_wasm<256>(t);
  radix4_wasm<1024>(t);
}

// Single L1i-resident fused 64-element Walsh block init (yq lives in t[4032..4095])
template <int blk>
inline void init_d4_block64_0_wasm(int16_t *dst, const int16_t *yq) {
  v128_t r0 = wasm_i16x8_const_splat(0), r1 = r0, r2 = r0, r3 = r0;
  v128_t r4 = r0, r5 = r0, r6 = r0, r7 = r0;
  [&]<size_t... j>(std::index_sequence<j...>) {
    (
        [&] {
          if constexpr ((kD4Col[j] >> 6) == blk) {
            constexpr int lo3 = kD4Col[j] & 7;
            constexpr int mid3 = (kD4Col[j] >> 3) & 7;
            v128_t w = wasm_i16x8_mul(wasm_v128_load(kWalsh8Row[lo3]),
                                      wasm_i16x8_splat(yq[j]));
            if constexpr (__builtin_parity(mid3 & 0)) r0 = wasm_i16x8_sub(r0, w); else r0 = wasm_i16x8_add(r0, w);
            if constexpr (__builtin_parity(mid3 & 1)) r1 = wasm_i16x8_sub(r1, w); else r1 = wasm_i16x8_add(r1, w);
            if constexpr (__builtin_parity(mid3 & 2)) r2 = wasm_i16x8_sub(r2, w); else r2 = wasm_i16x8_add(r2, w);
            if constexpr (__builtin_parity(mid3 & 3)) r3 = wasm_i16x8_sub(r3, w); else r3 = wasm_i16x8_add(r3, w);
            if constexpr (__builtin_parity(mid3 & 4)) r4 = wasm_i16x8_sub(r4, w); else r4 = wasm_i16x8_add(r4, w);
            if constexpr (__builtin_parity(mid3 & 5)) r5 = wasm_i16x8_sub(r5, w); else r5 = wasm_i16x8_add(r5, w);
            if constexpr (__builtin_parity(mid3 & 6)) r6 = wasm_i16x8_sub(r6, w); else r6 = wasm_i16x8_add(r6, w);
            if constexpr (__builtin_parity(mid3 & 7)) r7 = wasm_i16x8_sub(r7, w); else r7 = wasm_i16x8_add(r7, w);
          }
        }(),
        ...);
  }(std::make_index_sequence<64>{});
  wasm_v128_store(dst + 0, r0);  wasm_v128_store(dst + 8, r1);
  wasm_v128_store(dst + 16, r2); wasm_v128_store(dst + 24, r3);
  wasm_v128_store(dst + 32, r4); wasm_v128_store(dst + 40, r5);
  wasm_v128_store(dst + 48, r6); wasm_v128_store(dst + 56, r7);
}

__attribute__((noinline)) void run_d4_coset_wasm_core(int16_t *t,
                                                      const int8_t *y, int q,
                                                      int &best, int &next,
                                                      int &win_id,
                                                      int &win_st) {
  uint64_t cm = kD4Coset[q];
  int16_t *yq = t + 4032;
  for (int j = 0; j < 64; ++j) {
    int lane0 = y[j];
    yq[j] = int16_t(((cm >> j) & 1ULL) ? -lane0 : lane0);
  }
  [&]<size_t... blk>(std::index_sequence<blk...>) {
    (init_d4_block64_0_wasm<int(blk)>(t + 64 * blk, yq), ...);
    init_d4_block64_0_wasm<63>(t + 64 * 63, yq);
  }(std::make_index_sequence<63>{});

  radix4_wasm<64>(t);
  radix4_wasm<256>(t);

  v128_t m0 = wasm_i16x8_const_splat(0), m1 = m0, m2 = m0, m3 = m0;
  for (int i = 0; i < 1024; i += 8) {
    v128_t lane0 = wasm_v128_load(t + i);
    v128_t lane1 = wasm_v128_load(t + i + 1024);
    v128_t lane2 = wasm_v128_load(t + i + 2048);
    v128_t lane3 = wasm_v128_load(t + i + 3072);
    v128_t a = wasm_i16x8_add(lane0, lane1), b = wasm_i16x8_sub(lane0, lane1);
    v128_t c = wasm_i16x8_add(lane2, lane3), e = wasm_i16x8_sub(lane2, lane3);
    v128_t o0 = wasm_i16x8_add(a, c), o1 = wasm_i16x8_add(b, e);
    v128_t o2 = wasm_i16x8_sub(a, c), o3 = wasm_i16x8_sub(b, e);
    wasm_v128_store(t + i, o0);
    wasm_v128_store(t + i + 1024, o1);
    wasm_v128_store(t + i + 2048, o2);
    wasm_v128_store(t + i + 3072, o3);
    m0 = wasm_i16x8_max(m0, wasm_i16x8_abs(o0));
    m1 = wasm_i16x8_max(m1, wasm_i16x8_abs(o1));
    m2 = wasm_i16x8_max(m2, wasm_i16x8_abs(o2));
    m3 = wasm_i16x8_max(m3, wasm_i16x8_abs(o3));
  }
  int cmax = hmax_s16_wasm(wasm_i16x8_max(wasm_i16x8_max(m0, m1),
                                          wasm_i16x8_max(m2, m3)));
  if (cmax <= next && cmax < best)
    return;

  auto scan_range_wasm = [&](int lo_inc, int hi_exc) {
    v128_t vlo = wasm_i16x8_splat(int16_t(lo_inc));
    v128_t vhi = wasm_i16x8_splat(int16_t(hi_exc));
    for (int i = 0; i < 4096; i += 8) {
      v128_t av = wasm_i16x8_abs(wasm_v128_load(t + i));
      v128_t cmp = wasm_v128_and(wasm_i16x8_ge(av, vlo), wasm_i16x8_lt(av, vhi));
      uint32_t mask = uint32_t(wasm_i16x8_bitmask(cmp));
      while (mask) {
        int lane = __builtin_ctz(mask);
        mask &= mask - 1u;
        int idx = i + lane;
        int sc = std::abs(int(t[idx]));
        if (sc > next || sc == best)
          updateD4Top(sc, idx, q, t[idx], best, next, win_id, win_st);
      }
    }
  };
  int thresh = (next < 0) ? 0 : ((best == next) ? best : (next + 1));
  int hi_th = (next < 0 && cmax > 8) ? ((3 * cmax) >> 2) : thresh;
  if (hi_th < thresh)
    hi_th = thresh;
  scan_range_wasm(hi_th, 32767);
  if (hi_th > thresh && (win_id < 0 || next < hi_th)) {
    int rem_lo = (next < 0) ? 0 : ((best == next) ? best : (next + 1));
    if (rem_lo < hi_th)
      scan_range_wasm(rem_lo, hi_th);
  }
}

inline caracal_score_t reduce_signed_wasm(int16_t *t) {
  v128_t m0 = wasm_v128_load(t), m1 = wasm_v128_load(t + 8);
  v128_t m2 = wasm_v128_load(t + 16), m3 = wasm_v128_load(t + 24);
  for (int i = 32; i < 4096; i += 32) {
    m0 = wasm_i16x8_max(m0, wasm_v128_load(t + i));
    m1 = wasm_i16x8_max(m1, wasm_v128_load(t + i + 8));
    m2 = wasm_i16x8_max(m2, wasm_v128_load(t + i + 16));
    m3 = wasm_i16x8_max(m3, wasm_v128_load(t + i + 24));
  }
  int16_t best = hmax_s16_wasm(wasm_i16x8_max(wasm_i16x8_max(m0, m1),
                                              wasm_i16x8_max(m2, m3)));
  v128_t vb = wasm_i16x8_splat(best);
  int id = 0;
  for (int i = 0; i < 4096; i += 8) {
    uint32_t mask = uint32_t(wasm_i16x8_bitmask(wasm_i16x8_eq(wasm_v128_load(t + i), vb)));
    if (mask) {
      id = i + __builtin_ctz(mask);
      break;
    }
  }
  t[id] = -32768;
  m0 = wasm_v128_load(t); m1 = wasm_v128_load(t + 8);
  m2 = wasm_v128_load(t + 16); m3 = wasm_v128_load(t + 24);
  for (int i = 32; i < 4096; i += 32) {
    m0 = wasm_i16x8_max(m0, wasm_v128_load(t + i));
    m1 = wasm_i16x8_max(m1, wasm_v128_load(t + i + 8));
    m2 = wasm_i16x8_max(m2, wasm_v128_load(t + i + 16));
    m3 = wasm_i16x8_max(m3, wasm_v128_load(t + i + 24));
  }
  int16_t next = hmax_s16_wasm(wasm_i16x8_max(wasm_i16x8_max(m0, m1),
                                              wasm_i16x8_max(m2, m3)));
  t[id] = best;
  return {id, best, next, 0, 0, 0};
}
} // namespace

caracal_score_t fwht_wasm_simd128(int16_t *t, const int8_t *y) {
  if (y == kRawTransformTag) {
    transform_in_place_wasm(t);
    return {0, 0, 0, 0, 0, 0};
  }
  if (!y) {
    transform_in_place_wasm(t);
    return reduce_signed_wasm(t);
  }
  int best = -1, next = -1, win_id = -1, win_st = 0;
  for (int q = 0; q < 8; ++q)
    run_d4_coset_wasm_core(t, y, q, best, next, win_id, win_st);
  return {win_id, best, next, win_st & 3, uint8_t((win_st >> 2) & 1),
          uint8_t((win_st >> 3) & 1)};
}

#if defined(CARACAL_WASM_SIMD128_ENABLED)
void wasm_segment_4tiles(const uint8_t *r0, const uint8_t *r1,
                         const uint8_t *r2, const uint8_t *r3,
                         bool invert, uint32_t &lo_pack, uint32_t &hi_pack,
                         uint32_t &sat_mask4) {
  v128_t lane0 = wasm_v128_load(r0);
  v128_t lane1 = wasm_v128_load(r1);
  v128_t lane2 = wasm_v128_load(r2);
  v128_t lane3 = wasm_v128_load(r3);
  if (invert) {
    const v128_t v255 = wasm_u8x16_const_splat(255);
    const v128_t v245 = wasm_u8x16_const_splat(245);
    lane0 = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, lane0));
    lane1 = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, lane1));
    lane2 = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, lane2));
    lane3 = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, lane3));
  }
  v128_t mn = wasm_u8x16_min(wasm_u8x16_min(lane0, lane1), wasm_u8x16_min(lane2, lane3));
  v128_t mx = wasm_u8x16_max(wasm_u8x16_max(lane0, lane1), wasm_u8x16_max(lane2, lane3));

  mn = wasm_u8x16_min(mn, wasm_u32x4_shr(mn, 16));
  mn = wasm_u8x16_min(mn, wasm_u32x4_shr(mn, 8));
  lo_pack = wasm_u32x4_extract_lane(
      wasm_i8x16_shuffle(mn, mn, 0, 4, 8, 12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), 0);

  mx = wasm_u8x16_max(mx, wasm_u32x4_shr(mx, 16));
  mx = wasm_u8x16_max(mx, wasm_u32x4_shr(mx, 8));
  hi_pack = wasm_u32x4_extract_lane(
      wasm_i8x16_shuffle(mx, mx, 0, 4, 8, 12, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), 0);

  const v128_t v246 = wasm_u8x16_splat(246);
  const v128_t vz = wasm_i8x16_const_splat(0);
  v128_t s = wasm_i8x16_sub(wasm_i8x16_sub(vz, wasm_u8x16_ge(lane0, v246)),
                            wasm_u8x16_ge(lane1, v246));
  s = wasm_i8x16_sub(wasm_i8x16_sub(s, wasm_u8x16_ge(lane2, v246)),
                     wasm_u8x16_ge(lane3, v246));
  v128_t sat4 = wasm_u32x4_extadd_pairwise_u16x8(wasm_u16x8_extadd_pairwise_u8x16(s));
  sat_mask4 = uint32_t(wasm_i32x4_bitmask(wasm_u32x4_ge(sat4, wasm_i32x4_const_splat(7))));
}

static inline v128_t load_patch4x4(const uint8_t *p, ptrdiff_t stride) {
  v128_t v = wasm_v128_load32_zero(p);
  v = wasm_v128_load32_lane(p + stride, v, 1);
  v = wasm_v128_load32_lane(p + 2 * stride, v, 2);
  return wasm_v128_load32_lane(p + 3 * stride, v, 3);
}

uint32_t wasm_edges_4x4_mask(const uint8_t *p, ptrdiff_t stride, int th, int pass, int hi) {
  const v128_t z = load_patch4x4(p, stride);
  const v128_t dark = wasm_u8x16_lt(z, wasm_u8x16_splat(uint8_t(th)));
  if (!wasm_v128_any_true(dark))
    return 0u;
  const v128_t h = wasm_u8x16_max(load_patch4x4(p - 2, stride), load_patch4x4(p + 2, stride));
  const v128_t v = wasm_u8x16_max(load_patch4x4(p - 2 * stride, stride),
                                  load_patch4x4(p + 2 * stride, stride));
  const v128_t peak = wasm_u8x16_max(h, v);
  const v128_t valid = wasm_v128_and(dark, wasm_u8x16_lt(peak, wasm_u8x16_splat(246)));
  v128_t keep = wasm_u8x16_ge(peak, wasm_u8x16_splat(uint8_t(pass == 3 ? 210 : pass == 2 ? 157 : 190)));
  if (pass == 1)
    keep = wasm_u8x16_gt(wasm_u8x16_sub_sat(peak, z), wasm_u8x16_splat(35));
  else if (!pass && hi < 145)
    keep = wasm_v128_or(keep,
                        wasm_v128_and(wasm_u8x16_gt(peak, wasm_u8x16_splat(42)),
                                      wasm_u8x16_lt(z, wasm_u8x16_splat(12))));
  return uint32_t(wasm_i8x16_bitmask(wasm_v128_and(valid, keep)));
}

int wasm_skip_ge_u8(const uint8_t *row, int x, int w, uint8_t th, bool invert) {
  const v128_t vth = wasm_u8x16_splat(th);
  if (!invert) {
    while (x + 16 <= w) {
      uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_lt(wasm_v128_load(row + x), vth)));
      if (m != 0)
        return x + __builtin_ctz(m);
      x += 16;
    }
    while (x < w && row[x] >= th)
      ++x;
  } else {
    const v128_t v255 = wasm_u8x16_const_splat(255);
    const v128_t v245 = wasm_u8x16_const_splat(245);
    while (x + 16 <= w) {
      v128_t v = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, wasm_v128_load(row + x)));
      uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_lt(v, vth)));
      if (m != 0)
        return x + __builtin_ctz(m);
      x += 16;
    }
    while (x < w && min(245, 255 - int(row[x])) >= int(th))
      ++x;
  }
  return x;
}

int wasm_skip_lt_u8(const uint8_t *row, int x, int w, uint8_t th, bool invert) {
  const v128_t vth = wasm_u8x16_splat(th);
  if (!invert) {
    while (x + 16 <= w) {
      uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_ge(wasm_v128_load(row + x), vth)));
      if (m != 0)
        return x + __builtin_ctz(m);
      x += 16;
    }
    while (x < w && row[x] < th)
      ++x;
  } else {
    const v128_t v255 = wasm_u8x16_const_splat(255);
    const v128_t v245 = wasm_u8x16_const_splat(245);
    while (x + 16 <= w) {
      v128_t v = wasm_u8x16_min(v245, wasm_i8x16_sub(v255, wasm_v128_load(row + x)));
      uint32_t m = uint32_t(wasm_i8x16_bitmask(wasm_u8x16_ge(v, vth)));
      if (m != 0)
        return x + __builtin_ctz(m);
      x += 16;
    }
    while (x < w && min(245, 255 - int(row[x])) < int(th))
      ++x;
  }
  return x;
}

void wasm_tile_grad_tensor(const uint8_t *r0_base, ptrdiff_t stride, int &a, int &b, int &c) {
  v128_t va = wasm_i32x4_const_splat(0), vb = va, vc = va;
  for (int j = 0; j < 4; ++j) {
    const uint8_t *r0 = r0_base + ptrdiff_t(j) * stride;
    v128_t u4 = wasm_i16x8_sub(wasm_u16x8_load8x8(r0 + 1), wasm_u16x8_load8x8(r0 - 1));
    v128_t v4 = wasm_i16x8_sub(wasm_u16x8_load8x8(r0 + stride), wasm_u16x8_load8x8(r0 - stride));
    const v128_t keep4 = wasm_i32x4_const(-1, -1, 0, 0);
    u4 = wasm_v128_and(u4, keep4);
    v4 = wasm_v128_and(v4, keep4);
    va = wasm_i32x4_add(va, wasm_i32x4_dot_i16x8(u4, u4));
    vb = wasm_i32x4_add(vb, wasm_i32x4_dot_i16x8(v4, v4));
    vc = wasm_i32x4_add(vc, wasm_i32x4_dot_i16x8(u4, v4));
  }
  a = wasm_i32x4_extract_lane(va, 0) + wasm_i32x4_extract_lane(va, 1);
  b = wasm_i32x4_extract_lane(vb, 0) + wasm_i32x4_extract_lane(vb, 1);
  c = wasm_i32x4_extract_lane(vc, 0) + wasm_i32x4_extract_lane(vc, 1);
}

uint32_t wasm_fine_saddle_mask8(const uint8_t *rm1, const uint8_t *r0,
                                const uint8_t *rp1, int x) {
  v128_t s8 = wasm_i16x8_sub(
      wasm_i16x8_add(wasm_u16x8_load8x8(rm1 + x - 1), wasm_u16x8_load8x8(rp1 + x + 1)),
      wasm_i16x8_add(wasm_u16x8_load8x8(rp1 + x - 1), wasm_u16x8_load8x8(rm1 + x + 1)));
  v128_t t8 = wasm_i16x8_sub(
      wasm_i16x8_add(wasm_u16x8_load8x8(r0 + x - 1), wasm_u16x8_load8x8(r0 + x + 1)),
      wasm_i16x8_add(wasm_u16x8_load8x8(rm1 + x), wasm_u16x8_load8x8(rp1 + x)));
  v128_t mag = wasm_i16x8_add(wasm_i16x8_abs(s8), wasm_i16x8_abs(t8));
  return uint32_t(wasm_i16x8_bitmask(wasm_i16x8_gt(mag, wasm_i16x8_const_splat(153))));
}

uint32_t wasm_coarse_vertex_mask8_s1(const uint8_t *rm3, const uint8_t *rm2,
                                     const uint8_t *r0, const uint8_t *rp2,
                                     const uint8_t *rp3, int x) {
  auto even8 = [](const uint8_t *p) {
    v128_t v = wasm_v128_load(p);
    return wasm_i8x16_shuffle(v, v, 0, 2, 4, 6, 8, 10, 12, 14, 0, 2, 4, 6, 8, 10, 12, 14);
  };
  v128_t tl = even8(rm2 + x - 2), tr = even8(rm2 + x + 2);
  v128_t br = even8(rp2 + x + 2), bl = even8(rp2 + x - 2);
  v128_t d1 = wasm_u8x16_sub_sat(wasm_u8x16_min(tl, br), wasm_u8x16_max(tr, bl));
  v128_t d2 = wasm_u8x16_sub_sat(wasm_u8x16_min(tr, bl), wasm_u8x16_max(tl, br));
  v128_t c_diag = wasm_u8x16_max(d1, d2);

  v128_t cl = even8(r0 + x - 3), cu = even8(rm3 + x);
  v128_t cr = even8(r0 + x + 3), cd = even8(rp3 + x);
  v128_t e1 = wasm_u8x16_sub_sat(wasm_u8x16_min(cl, cr), wasm_u8x16_max(cu, cd));
  v128_t e2 = wasm_u8x16_sub_sat(wasm_u8x16_min(cu, cd), wasm_u8x16_max(cl, cr));
  v128_t mx = wasm_u8x16_max(c_diag, wasm_u8x16_max(e1, e2));
  return uint32_t(wasm_i8x16_bitmask(wasm_u8x16_ge(mx, wasm_u8x16_const_splat(50)))) & 0xFFu;
}

uint32_t wasm_coarse_vertex_mask8_s2(const uint8_t *rm6, const uint8_t *rm4,
                                     const uint8_t *r0, const uint8_t *rp4,
                                     const uint8_t *rp6, int x) {
  auto step4 = [](const uint8_t *p) {
    v128_t lo = wasm_v128_load(p), hi = wasm_v128_load(p + 16);
    return wasm_i8x16_shuffle(lo, hi, 0, 4, 8, 12, 16, 20, 24, 28,
                              0, 4, 8, 12, 16, 20, 24, 28);
  };
  v128_t tl = step4(rm4 + x - 4), tr = step4(rm4 + x + 4);
  v128_t br = step4(rp4 + x + 4), bl = step4(rp4 + x - 4);
  v128_t d1 = wasm_u8x16_sub_sat(wasm_u8x16_min(tl, br), wasm_u8x16_max(tr, bl));
  v128_t d2 = wasm_u8x16_sub_sat(wasm_u8x16_min(tr, bl), wasm_u8x16_max(tl, br));
  v128_t c_diag = wasm_u8x16_max(d1, d2);

  v128_t cl = step4(r0 + x - 6), cu = step4(rm6 + x);
  v128_t cr = step4(r0 + x + 6), cd = step4(rp6 + x);
  v128_t e1 = wasm_u8x16_sub_sat(wasm_u8x16_min(cl, cr), wasm_u8x16_max(cu, cd));
  v128_t e2 = wasm_u8x16_sub_sat(wasm_u8x16_min(cu, cd), wasm_u8x16_max(cl, cr));
  v128_t mx = wasm_u8x16_max(c_diag, wasm_u8x16_max(e1, e2));
  return uint32_t(wasm_i8x16_bitmask(wasm_u8x16_ge(mx, wasm_u8x16_const_splat(50)))) & 0xFFu;
}

int wasm_segment_row(const uint8_t *r0, const uint8_t *r1,
                     const uint8_t *r2, const uint8_t *r3,
                     int nx, bool invert,
                     uint8_t *lo_out, uint8_t *hi_out, int8_t *energy_out) {
  int x = 0;
  for (; x + 4 <= nx; x += 4) {
    uint32_t lo_pack = 0, hi_pack = 0, sat_mask4 = 0;
    wasm_segment_4tiles(r0 + 4 * x, r1 + 4 * x, r2 + 4 * x, r3 + 4 * x,
                        invert, lo_pack, hi_pack, sat_mask4);
    for (int k = 0; k < 4; ++k) {
      lo_out[x + k] = uint8_t((lo_pack >> (8 * k)) & 0xFFu);
      hi_out[x + k] = uint8_t((hi_pack >> (8 * k)) & 0xFFu);
      energy_out[x + k] = ((sat_mask4 >> k) & 1u) ? int8_t(-1) : int8_t(0);
    }
  }
  return x;
}

int wasm_fine_saddle_row(const uint8_t *rm1, const uint8_t *r0, const uint8_t *rp1,
                         int x_start, int x_limit, uint16_t *out_xs) {
  int n = 0;
  int x = x_start;
  for (; x + 8 <= x_limit; x += 8) {
    uint32_t mask = wasm_fine_saddle_mask8(rm1, r0, rp1, x);
    while (mask) {
      out_xs[n++] = uint16_t(x + __builtin_ctz(mask));
      mask &= mask - 1u;
    }
  }
  return n;
}

int wasm_coarse_vertex_row_s1(const uint8_t *rm3, const uint8_t *rm2, const uint8_t *r0,
                              const uint8_t *rp2, const uint8_t *rp3,
                              int x_start, int x_limit, uint16_t *out_xs) {
  int n = 0;
  int x = x_start;
  for (; x + 16 <= x_limit; x += 16) {
    uint32_t mask = wasm_coarse_vertex_mask8_s1(rm3, rm2, r0, rp2, rp3, x);
    while (mask) {
      out_xs[n++] = uint16_t(x + 2 * __builtin_ctz(mask));
      mask &= mask - 1u;
    }
  }
  return n;
}

int wasm_coarse_vertex_row_s2(const uint8_t *rm6, const uint8_t *rm4, const uint8_t *r0,
                              const uint8_t *rp4, const uint8_t *rp6,
                              int x_start, int x_limit, uint16_t *out_xs) {
  int n = 0;
  int x = x_start;
  for (; x + 32 <= x_limit; x += 32) {
    uint32_t mask = wasm_coarse_vertex_mask8_s2(rm6, rm4, r0, rp4, rp6, x);
    while (mask) {
      out_xs[n++] = uint16_t(x + 4 * __builtin_ctz(mask));
      mask &= mask - 1u;
    }
  }
  return n;
}

bool wasm_read_cell_16(const Image &im, const H &h, int x, int y,
                       double *z, double &lo_out, double &hi_out) {
  const v128_t one = wasm_f64x2_splat(1.0);
  const v128_t zero = wasm_f64x2_splat(0.0);
  const v128_t wlim = wasm_f64x2_splat(double(im.w - 1));
  const v128_t hlim = wasm_f64x2_splat(double(im.h - 1));
  const v128_t ha = wasm_f64x2_splat(h.a), hc = wasm_f64x2_splat(h.c);
  const v128_t hd = wasm_f64x2_splat(h.d), hf = wasm_f64x2_splat(h.f);
  const v128_t hg = wasm_f64x2_splat(h.g);
  const v128_t vstride = wasm_i32x4_splat(im.stride);
  v128_t vlo = wasm_f64x2_splat(255.0), vhi = wasm_f64x2_splat(0.0);

  for (int row_i = 0; row_i < 4; ++row_i) {
    const double yy = y + 0.125 + 0.25 * row_i;
    const v128_t hby = wasm_f64x2_splat(h.b * yy);
    const v128_t hey = wasm_f64x2_splat(h.e * yy);
    const v128_t hhy = wasm_f64x2_splat(h.h * yy);
    for (int col_pair = 0; col_pair < 2; ++col_pair) {
      const double xx = x + 0.125 + 0.5 * col_pair;
      const v128_t u = wasm_f64x2_make(xx, xx + 0.25);
      const v128_t scale = wasm_f64x2_div(
          one, wasm_f64x2_add(wasm_f64x2_add(one, wasm_f64x2_mul(hg, u)), hhy));
      const v128_t px = wasm_f64x2_mul(wasm_f64x2_add(wasm_f64x2_add(wasm_f64x2_mul(ha, u), hby), hc), scale);
      const v128_t py = wasm_f64x2_mul(wasm_f64x2_add(wasm_f64x2_add(wasm_f64x2_mul(hd, u), hey), hf), scale);
      const v128_t okx = wasm_v128_and(wasm_f64x2_ge(px, zero), wasm_f64x2_lt(px, wlim));
      const v128_t oky = wasm_v128_and(wasm_f64x2_ge(py, zero), wasm_f64x2_lt(py, hlim));
      if (!wasm_i64x2_all_true(wasm_v128_and(okx, oky)))
        return false;
      const v128_t ix = wasm_i32x4_trunc_sat_f64x2_zero(px);
      const v128_t iy = wasm_i32x4_trunc_sat_f64x2_zero(py);
      const v128_t off = wasm_i32x4_add(ix, wasm_i32x4_mul(iy, vstride));
      const uint8_t *a = im.data + wasm_i32x4_extract_lane(off, 0);
      const uint8_t *b = im.data + wasm_i32x4_extract_lane(off, 1);
      const v128_t dx = wasm_f64x2_sub(px, wasm_f64x2_convert_low_i32x4(ix));
      const v128_t dy = wasm_f64x2_sub(py, wasm_f64x2_convert_low_i32x4(iy));
      const v128_t r0 = wasm_f64x2_add(
          wasm_f64x2_make(a[0], b[0]),
          wasm_f64x2_mul(dx, wasm_f64x2_make(int(a[1]) - int(a[0]), int(b[1]) - int(b[0]))));
      const v128_t r1 = wasm_f64x2_add(
          wasm_f64x2_make(a[ptrdiff_t(im.stride)], b[ptrdiff_t(im.stride)]),
          wasm_f64x2_mul(dx, wasm_f64x2_make(int(a[ptrdiff_t(im.stride) + 1]) - int(a[ptrdiff_t(im.stride)]),
                                             int(b[ptrdiff_t(im.stride) + 1]) - int(b[ptrdiff_t(im.stride)]))));
      const v128_t val = wasm_f64x2_add(wasm_f64x2_mul(r0, wasm_f64x2_sub(one, dy)),
                                        wasm_f64x2_mul(dy, r1));
      wasm_v128_store(z + row_i * 4 + col_pair * 2, val);
      vlo = wasm_f64x2_min(vlo, val);
      vhi = wasm_f64x2_max(vhi, val);
    }
  }
  lo_out = min(wasm_f64x2_extract_lane(vlo, 0), wasm_f64x2_extract_lane(vlo, 1));
  hi_out = max(wasm_f64x2_extract_lane(vhi, 0), wasm_f64x2_extract_lane(vhi, 1));
  return true;
}

int16_t wasm_max_s16_4096(const int16_t *t) {
  v128_t m0 = wasm_v128_load(t), m1 = wasm_v128_load(t + 8);
  v128_t m2 = wasm_v128_load(t + 16), m3 = wasm_v128_load(t + 24);
  for (int u = 32; u < 4096; u += 32) {
    m0 = wasm_i16x8_max(m0, wasm_v128_load(t + u));
    m1 = wasm_i16x8_max(m1, wasm_v128_load(t + u + 8));
    m2 = wasm_i16x8_max(m2, wasm_v128_load(t + u + 16));
    m3 = wasm_i16x8_max(m3, wasm_v128_load(t + u + 24));
  }
  return hmax_s16_wasm(wasm_i16x8_max(wasm_i16x8_max(m0, m1),
                                      wasm_i16x8_max(m2, m3)));
}

void data_blur_and_box_wasm_simd128(const uint8_t *gray, int w, int h,
                                    int stride, float *sm_buf,
                                    float *lo_buf) noexcept {
  const v128_t v0625 = wasm_f32x4_const_splat(0.0625f);
  for (int y = 0; y < h; ++y) {
    const uint8_t *r0 = gray + static_cast<ptrdiff_t>(y > 0 ? y - 1 : 0) * stride;
    const uint8_t *r1 = gray + static_cast<ptrdiff_t>(y) * stride;
    const uint8_t *r2 = gray + static_cast<ptrdiff_t>(y + 1 < h ? y + 1 : h - 1) * stride;
    float *dst = sm_buf + static_cast<ptrdiff_t>(y) * w;
    dst[0] = static_cast<float>(r1[0]);
    int x = 1;
    for (; x + 8 <= w - 1; x += 8) {
      const v128_t a0 = wasm_u16x8_load8x8(r0 + x - 1);
      const v128_t b0 = wasm_u16x8_load8x8(r0 + x);
      const v128_t c0 = wasm_u16x8_load8x8(r0 + x + 1);
      const v128_t s0 = wasm_i16x8_add(wasm_i16x8_add(a0, c0), wasm_i16x8_add(b0, b0));

      const v128_t a1 = wasm_u16x8_load8x8(r1 + x - 1);
      const v128_t b1 = wasm_u16x8_load8x8(r1 + x);
      const v128_t c1 = wasm_u16x8_load8x8(r1 + x + 1);
      const v128_t s1 = wasm_i16x8_add(wasm_i16x8_add(a1, c1), wasm_i16x8_add(b1, b1));

      const v128_t a2 = wasm_u16x8_load8x8(r2 + x - 1);
      const v128_t b2 = wasm_u16x8_load8x8(r2 + x);
      const v128_t c2 = wasm_u16x8_load8x8(r2 + x + 1);
      const v128_t s2 = wasm_i16x8_add(wasm_i16x8_add(a2, c2), wasm_i16x8_add(b2, b2));

      const v128_t tot = wasm_i16x8_add(wasm_i16x8_add(s0, s2), wasm_i16x8_add(s1, s1));
      wasm_v128_store(dst + x, wasm_f32x4_mul(wasm_f32x4_convert_i32x4(wasm_u32x4_extend_low_u16x8(tot)), v0625));
      wasm_v128_store(dst + x + 4, wasm_f32x4_mul(wasm_f32x4_convert_i32x4(wasm_u32x4_extend_high_u16x8(tot)), v0625));
    }
    for (; x < w - 1; ++x) {
      const int s0 = int(r0[x - 1]) + 2 * int(r0[x]) + int(r0[x + 1]);
      const int s1 = int(r1[x - 1]) + 2 * int(r1[x]) + int(r1[x + 1]);
      const int s2 = int(r2[x - 1]) + 2 * int(r2[x]) + int(r2[x + 1]);
      dst[x] = static_cast<float>(s0 + 2 * s1 + s2) * 0.0625f;
    }
    dst[w - 1] = static_cast<float>(r1[w - 1]);
  }

  const int lw = w >> 2, lh = h >> 2;
  for (int ly = 0; ly < lh; ++ly) {
    const float *p0 = sm_buf + static_cast<ptrdiff_t>(4 * ly) * w;
    const float *p1 = p0 + w;
    const float *p2 = p1 + w;
    const float *p3 = p2 + w;
    float *lrow = lo_buf + static_cast<ptrdiff_t>(ly) * lw;
    int lx = 0;
    for (; lx + 4 <= lw; lx += 4) {
      auto vsum4 = [&](int off) {
        return wasm_f32x4_add(
            wasm_f32x4_add(wasm_v128_load(p0 + off), wasm_v128_load(p1 + off)),
            wasm_f32x4_add(wasm_v128_load(p2 + off), wasm_v128_load(p3 + off)));
      };
      const v128_t v0 = vsum4(4 * lx + 0);
      const v128_t sum1 = vsum4(4 * lx + 4);
      const v128_t sum2 = vsum4(4 * lx + 8);
      const v128_t v3 = vsum4(4 * lx + 12);
      const v128_t p01 = wasm_f32x4_add(wasm_i32x4_shuffle(v0, sum1, 0, 2, 4, 6),
                                        wasm_i32x4_shuffle(v0, sum1, 1, 3, 5, 7));
      const v128_t p23 = wasm_f32x4_add(wasm_i32x4_shuffle(sum2, v3, 0, 2, 4, 6),
                                        wasm_i32x4_shuffle(sum2, v3, 1, 3, 5, 7));
      const v128_t q = wasm_f32x4_add(wasm_i32x4_shuffle(p01, p23, 0, 2, 4, 6),
                                      wasm_i32x4_shuffle(p01, p23, 1, 3, 5, 7));
      wasm_v128_store(lrow + lx, wasm_f32x4_mul(q, v0625));
    }
    for (; lx < lw; ++lx) {
      const int off = 4 * lx;
      const v128_t s4 = wasm_f32x4_add(
          wasm_f32x4_add(wasm_v128_load(p0 + off), wasm_v128_load(p1 + off)),
          wasm_f32x4_add(wasm_v128_load(p2 + off), wasm_v128_load(p3 + off)));
      const v128_t p4 = wasm_f32x4_add(s4, wasm_i32x4_shuffle(s4, s4, 2, 3, 0, 1));
      const v128_t q4 = wasm_f32x4_add(p4, wasm_i32x4_shuffle(p4, p4, 1, 0, 3, 2));
      lrow[lx] = wasm_f32x4_extract_lane(wasm_f32x4_mul(q4, v0625), 0);
    }
  }
}

void data_strip_extrema_wasm_simd128(const float *lo_row_m2, int lw, int count,
                                     uint32_t ceil_bits, float *vmin,
                                     float *vmax, float *mn5_out,
                                     float *mx5_out) noexcept {
  const float ceil_p = __builtin_bit_cast(float, ceil_bits);
  const v128_t vceil = wasm_f32x4_splat(ceil_p);
  const v128_t v255  = wasm_f32x4_const_splat(255.0f);
  const v128_t vzero = wasm_f32x4_const_splat(0.0f);
  const float *r0 = lo_row_m2;
  const float *r1 = r0 + lw;
  const float *r2 = r1 + lw;
  const float *r3 = r2 + lw;
  const float *r4 = r3 + lw;
  const int n_vert = count + 4;
  int i = 0;
  for (; i + 4 <= n_vert; i += 4) {
    v128_t mn = v255, mx = vzero;
    auto acc_row = [&](const float *rp) {
      const v128_t v = wasm_v128_load(rp + i);
      const v128_t m = wasm_f32x4_lt(v, vceil);
#if defined(__wasm_relaxed_simd__)
      // f32x4.lt sets all bits or none in each 32-bit lane.
      mn = wasm_f32x4_min(mn, wasm_i32x4_relaxed_laneselect(v, v255, m));
      mx = wasm_f32x4_max(mx, wasm_i32x4_relaxed_laneselect(v, vzero, m));
#else
      mn = wasm_f32x4_min(mn, wasm_v128_bitselect(v, v255, m));
      mx = wasm_f32x4_max(mx, wasm_v128_bitselect(v, vzero, m));
#endif
    };
    acc_row(r0); acc_row(r1); acc_row(r2); acc_row(r3); acc_row(r4);
    wasm_v128_store(vmin + i, mn);
    wasm_v128_store(vmax + i, mx);
  }
  for (; i < n_vert; ++i) {
    float mn = 255.0f, mx = 0.0f;
    for (int dy = 0; dy < 5; ++dy) {
      const float v = lo_row_m2[dy * lw + i];
      mn = (v < ceil_p && v < mn) ? v : mn;
      mx = (v < ceil_p && v > mx) ? v : mx;
    }
    vmin[i] = mn;
    vmax[i] = mx;
  }

  i = 0;
  for (; i + 4 <= count; i += 4) {
    const v128_t mn01 = wasm_f32x4_min(wasm_v128_load(vmin + i), wasm_v128_load(vmin + i + 1));
    const v128_t mn23 = wasm_f32x4_min(wasm_v128_load(vmin + i + 2), wasm_v128_load(vmin + i + 3));
    wasm_v128_store(mn5_out + i, wasm_f32x4_min(wasm_f32x4_min(mn01, mn23), wasm_v128_load(vmin + i + 4)));

    const v128_t mx01 = wasm_f32x4_max(wasm_v128_load(vmax + i), wasm_v128_load(vmax + i + 1));
    const v128_t mx23 = wasm_f32x4_max(wasm_v128_load(vmax + i + 2), wasm_v128_load(vmax + i + 3));
    wasm_v128_store(mx5_out + i, wasm_f32x4_max(wasm_f32x4_max(mx01, mx23), wasm_v128_load(vmax + i + 4)));
  }
  for (; i < count; ++i) {
    float mn5 = vmin[i], mx5 = vmax[i];
    for (int j = 1; j < 5; ++j) {
      mn5 = vmin[i + j] < mn5 ? vmin[i + j] : mn5;
      mx5 = vmax[i + j] > mx5 ? vmax[i + j] : mx5;
    }
    mn5_out[i] = mn5;
    mx5_out[i] = mx5;
  }
}
#endif

caracal_score_t fwht_asym_wasm_simd128(uint8_t *asym_lut,
                                       const int8_t y_orient[8][64]) {
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  alignas(16) uint8_t lut_lo[16][16];
  alignas(16) uint8_t lut_hi[16][16];
  alignas(16) int16_t ev[8];
  alignas(16) int16_t od[8];
  const v128_t mask_lo = wasm_u16x8_const_splat(0x00FFu);
  const v128_t mask_hi = wasm_u16x8_const_splat(0xFF00u);

  for (int o = 0; o < 8; ++o) {
    buildAsymGroupLuts(y_orient[o], lut_lo, lut_hi);
    for (int i = 0; i < kD4OrbitCount; i += 16) {
      v128_t acc_hi = wasm_i8x16_const_splat(0);
      v128_t acc_lo_ev = wasm_u16x8_const_splat(0);
      v128_t acc_lo_od = wasm_u16x8_const_splat(0);
      for (int g = 0; g < 16; ++g) {
        v128_t nib = wasm_v128_load(asym_lut + size_t(g) * kAsymD4Stride + i);
#if defined(__wasm_relaxed_simd__)
        // Each asymmetry group encodes four signs as one nibble.
        v128_t lo = wasm_i8x16_relaxed_swizzle(wasm_v128_load(lut_lo[g]), nib);
        v128_t hi = wasm_i8x16_relaxed_swizzle(wasm_v128_load(lut_hi[g]), nib);
#else
        v128_t lo = wasm_i8x16_swizzle(wasm_v128_load(lut_lo[g]), nib);
        v128_t hi = wasm_i8x16_swizzle(wasm_v128_load(lut_hi[g]), nib);
#endif
        acc_hi = wasm_i8x16_add(acc_hi, hi);
        acc_lo_ev = wasm_i16x8_add(acc_lo_ev, wasm_v128_and(lo, mask_lo));
        acc_lo_od = wasm_i16x8_add(acc_lo_od, wasm_u16x8_shr(lo, 8));
      }
      v128_t s_ev = wasm_i16x8_add(acc_lo_ev, wasm_i16x8_shl(acc_hi, 8));
      v128_t s_od = wasm_i16x8_add(acc_lo_od, wasm_v128_and(acc_hi, mask_hi));

      const int thresh = (win_id < 0) ? 0 : ((next < best) ? (next + 1) : best);
      const v128_t mx = wasm_i16x8_max(wasm_i16x8_abs(s_ev), wasm_i16x8_abs(s_od));
      if (wasm_i16x8_bitmask(wasm_i16x8_ge(mx, wasm_i16x8_splat(int16_t(thresh)))) == 0)
        continue;

      wasm_v128_store(ev, s_ev);
      wasm_v128_store(od, s_od);
      for (int m = 0; m < 8; ++m) {
        updateAsymD4Top(i + 2 * m, ev[m], o, best, next, win_id, win_rot,
                        win_mir, win_inv);
        updateAsymD4Top(i + 2 * m + 1, od[m], o, best, next, win_id, win_rot,
                        win_mir, win_inv);
      }
    }
  }
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
#elif defined(__wasm_simd128__) || defined(CARACAL_TEST_LANES)
#define LANES 8
#define KERNEL fwht_wasm_simd128
#include "fwht_simd.hpp"
#endif
