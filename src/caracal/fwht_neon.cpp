#if (defined(__aarch64__) || defined(_M_ARM64)) && !defined(CARACAL_TEST_LANES)
#include "fwht.hpp"
#include <arm_neon.h>
#include <cstdlib>
#include <utility>

namespace caracal {

// Reuse the six source rows of a four-row band. The largest 4x4 sum is
// 65280, so both the smooth pixels and the box samples are exact.
void data_blur_and_box_neon(const uint8_t *gray, int w, int h, int stride, float *sm,
                            float *lo) noexcept {
  for (int y = 0; y < h; y += 4) {
    auto a = gray + ptrdiff_t(y) * stride;
    auto dst = sm + y * w;
    int rows = h - y < 4 ? h - y : 4;
    auto edge = [&](int x) {
      for (int j = 0; j < rows; j++) {
        auto row = a + j * stride;
        int z = row[x] * 16;
        if (x && x + 1 < w) {
          auto tap = [x](const uint8_t *p) { return p[x - 1] + 2 * p[x] + p[x + 1]; };
          z = tap(y + j ? row - stride : row) + 2 * tap(row) +
              tap(y + j + 1 < h ? row + stride : row);
        }
        dst[j * w + x] = z * .0625f;
      }
    };
    if (rows < 4) {
      for (int x = 0; x < w; ++x)
        edge(x);
      break;
    }
    auto box = lo + (y / 4) * (w / 4);
    auto finish = [&](int x) {
      float sum = 0;
      for (int j = 0; j < 4; j++) {
        auto b = dst + j * w + x;
        sum += b[0] + b[1] + b[2] + b[3];
      }
      box[x / 4] = sum * .0625f;
    };
    for (int x = 0; x < 4; x++)
      edge(x);
    finish(0);
    int x = 4;
    for (; x + 8 < w; x += 8) {
      auto tap = [x](const uint8_t *r) {
        auto mid = vld1_u8(r + x);
        return vaddq_u16(vaddl_u8(vld1_u8(r + x - 1), vld1_u8(r + x + 1)), vaddl_u8(mid, mid));
      };
      auto r0 = tap(y ? a - stride : a), r1 = tap(a), r2 = tap(a + stride),
           r3 = tap(a + 2 * stride), r4 = tap(a + 3 * stride),
           r5 = tap(y + 4 < h ? a + 4 * stride : a + 3 * stride);
      auto emit = [&](int k, uint16x8_t l, uint16x8_t m, uint16x8_t r) {
        auto total = vaddq_u16(vaddq_u16(l, r), vshlq_n_u16(m, 1));
        vst1q_f32(dst + k * w + x, vcvtq_n_f32_u32(vmovl_u16(vget_low_u16(total)), 4));
        vst1q_f32(dst + k * w + x + 4, vcvtq_n_f32_u32(vmovl_high_u16(total), 4));
        return total;
      };
      auto b0 = emit(0, r0, r1, r2), b1 = emit(1, r1, r2, r3), b2 = emit(2, r2, r3, r4),
           b3 = emit(3, r3, r4, r5);
      auto pairs = vpaddlq_u16(vaddq_u16(vaddq_u16(b0, b1), vaddq_u16(b2, b3)));
      vst1_f32(box + x / 4,
               vcvt_n_f32_u32(vpadd_u32(vget_low_u32(pairs), vget_high_u32(pairs)), 8));
    }
    for (int j = x; j < w; j++)
      edge(j);
    for (; x + 4 <= w; x += 4)
      finish(x);
  }
}

void data_strip_extrema_neon(const float *src, int stride, int count, uint32_t ceil_bits,
                             float *low, float *high, float *mn, float *mx) noexcept {
  auto limit = vreinterpretq_f32_u32(vdupq_n_u32(ceil_bits));
  auto white = vdupq_n_f32(255), black = vdupq_n_f32(0);
  int i = 0;
  for (; i + 4 <= count + 4; i += 4) {
    auto a = white, b = black;
    for (int k = 0; k < 5; k++) {
      auto z = vld1q_f32(src + k * stride + i);
      auto keep = vcltq_f32(z, limit);
      a = vminq_f32(a, z);
      b = vmaxq_f32(b, vbslq_f32(keep, z, black));
    }
    vst1q_f32(low + i, vbslq_f32(vcltq_f32(a, limit), a, white));
    vst1q_f32(high + i, b);
  }
  for (; i < count + 4; i++) {
    float a = 255, b = 0;
    for (int k = 0; k < 5; k++) {
      auto z = src[k * stride + i];
      if (z < vgetq_lane_f32(limit, 0)) {
        if (z < a)
          a = z;
        if (z > b)
          b = z;
      }
    }
    low[i] = a;
    high[i] = b;
  }
  i = 0;
  for (; i + 4 <= count; i += 4) {
    auto a = vld1q_f32(low + i), b = vld1q_f32(high + i);
    auto c = vld1q_f32(low + i + 4), d = vld1q_f32(high + i + 4);
    auto lo1 = vminq_f32(vextq_f32(a, c, 1), vextq_f32(a, c, 2));
    auto hi1 = vmaxq_f32(vextq_f32(b, d, 1), vextq_f32(b, d, 2));
    a = vminq_f32(vminq_f32(a, c), vminq_f32(lo1, vextq_f32(a, c, 3)));
    b = vmaxq_f32(vmaxq_f32(b, d), vmaxq_f32(hi1, vextq_f32(b, d, 3)));
    vst1q_f32(mn + i, a);
    vst1q_f32(mx + i, b);
  }
  for (; i < count; i++) {
    mn[i]=vminvq_f32(vminq_f32(vld1q_f32(low+i),vdupq_n_f32(low[i+4])));
    mx[i]=vmaxvq_f32(vmaxq_f32(vld1q_f32(high+i),vdupq_n_f32(high[i+4])));
  }
}

namespace {
// 8 precomputed 8-lane Walsh rows (128 B in .rodata; coset signs pre-applied to yq = t + 4032!)
alignas(16) inline constexpr int16_t kWalsh8Row[8][8] = {
    {1,  1,  1,  1,  1,  1,  1,  1}, {1, -1,  1, -1,  1, -1,  1, -1},
    {1,  1, -1, -1,  1,  1, -1, -1}, {1, -1, -1,  1,  1, -1, -1,  1},
    {1,  1,  1,  1, -1, -1, -1, -1}, {1, -1,  1, -1, -1,  1, -1,  1},
    {1,  1, -1, -1, -1, -1,  1,  1}, {1, -1, -1,  1, -1,  1,  1, -1},
};

// In-register 8-lane FWHT (d=1, 2, 4) using pure ARMv8.0-A NEON (zero mask selects, zero spills!)
inline int16x8_t fwht8_reg(int16x8_t x) {
  int16x4_t lo = vget_low_s16(x), hi = vget_high_s16(x);
  int16x8_t v = vcombine_s16(vadd_s16(lo, hi), vsub_s16(lo, hi));
  int32x4_t v32 = vreinterpretq_s32_s16(v);
  int16x8_t a2 = vreinterpretq_s16_s32(vtrn1q_s32(v32, v32));
  int16x8_t b2 = vreinterpretq_s16_s32(vtrn2q_s32(v32, v32));
  v = vreinterpretq_s16_s32(vtrn1q_s32(vreinterpretq_s32_s16(vaddq_s16(a2, b2)),
                                        vreinterpretq_s32_s16(vsubq_s16(a2, b2))));
  int16x8_t e1 = vtrn1q_s16(v, v);
  int16x8_t o1 = vtrn2q_s16(v, v);
  return vtrn1q_s16(vaddq_s16(e1, o1), vsubq_s16(e1, o1));
}

template <int d> inline void radix4_neon(int16_t *t) {
  for (int j = 0; j < 4096; j += 4 * d) {
    for (int i = j; i < j + d; i += 8) {
      int16x8_t lane0 = vld1q_s16(t + i);
      int16x8_t lane1 = vld1q_s16(t + i + d);
      int16x8_t lane2 = vld1q_s16(t + i + 2 * d);
      int16x8_t lane3 = vld1q_s16(t + i + 3 * d);
      int16x8_t a = vaddq_s16(lane0, lane1), b = vsubq_s16(lane0, lane1);
      int16x8_t c = vaddq_s16(lane2, lane3), e = vsubq_s16(lane2, lane3);
      vst1q_s16(t + i, vaddq_s16(a, c));
      vst1q_s16(t + i + d, vaddq_s16(b, e));
      vst1q_s16(t + i + 2 * d, vsubq_s16(a, c));
      vst1q_s16(t + i + 3 * d, vsubq_s16(b, e));
    }
  }
}

inline void transform_in_place_neon(int16_t *t) {
  for (int i = 0; i < 4096; i += 16) {
    int16x8_t a = fwht8_reg(vld1q_s16(t + i));
    int16x8_t b = fwht8_reg(vld1q_s16(t + i + 8));
    vst1q_s16(t + i, vaddq_s16(a, b));
    vst1q_s16(t + i + 8, vsubq_s16(a, b));
  }
  radix4_neon<16>(t);
  radix4_neon<64>(t);
  radix4_neon<256>(t);
  radix4_neon<1024>(t);
}

// Single L1i-resident fused 64-element Walsh block init (0 stack bytes: yq lives in t[4032..4095]!)
template <int blk>
inline void init_d4_block64_0(int16_t *dst, const int16_t *yq) {
  int16x8_t r0 = vdupq_n_s16(0), r1 = r0, r2 = r0, r3 = r0;
  int16x8_t r4 = r0, r5 = r0, r6 = r0, r7 = r0;
  [&]<size_t... j>(std::index_sequence<j...>) {
    (
        [&] {
          if constexpr ((kD4Col[j] >> 6) == blk) {
            constexpr int lo3 = kD4Col[j] & 7;
            constexpr int mid3 = (kD4Col[j] >> 3) & 7;
            int16x8_t w = vmulq_n_s16(vld1q_s16(kWalsh8Row[lo3]), yq[j]);
            if constexpr (__builtin_parity(mid3 & 0)) r0 = vsubq_s16(r0, w); else r0 = vaddq_s16(r0, w);
            if constexpr (__builtin_parity(mid3 & 1)) r1 = vsubq_s16(r1, w); else r1 = vaddq_s16(r1, w);
            if constexpr (__builtin_parity(mid3 & 2)) r2 = vsubq_s16(r2, w); else r2 = vaddq_s16(r2, w);
            if constexpr (__builtin_parity(mid3 & 3)) r3 = vsubq_s16(r3, w); else r3 = vaddq_s16(r3, w);
            if constexpr (__builtin_parity(mid3 & 4)) r4 = vsubq_s16(r4, w); else r4 = vaddq_s16(r4, w);
            if constexpr (__builtin_parity(mid3 & 5)) r5 = vsubq_s16(r5, w); else r5 = vaddq_s16(r5, w);
            if constexpr (__builtin_parity(mid3 & 6)) r6 = vsubq_s16(r6, w); else r6 = vaddq_s16(r6, w);
            if constexpr (__builtin_parity(mid3 & 7)) r7 = vsubq_s16(r7, w); else r7 = vaddq_s16(r7, w);
          }
        }(),
        ...);
  }(std::make_index_sequence<64>{});
  vst1q_s16(dst + 0, r0);  vst1q_s16(dst + 8, r1);
  vst1q_s16(dst + 16, r2); vst1q_s16(dst + 24, r3);
  vst1q_s16(dst + 32, r4); vst1q_s16(dst + 40, r5);
  vst1q_s16(dst + 48, r6); vst1q_s16(dst + 56, r7);
}

__attribute__((noinline)) void run_d4_coset_neon_core(int16_t *t,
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
  // Blocks 0..62 write t[0..4031]; block 63 reads yq=t[4032..4095] into registers before writing t[4032..4095]!
  [&]<size_t... blk>(std::index_sequence<blk...>) {
    (init_d4_block64_0<int(blk)>(t + 64 * blk, yq), ...);
    init_d4_block64_0<63>(t + 64 * 63, yq);
  }(std::make_index_sequence<63>{});

  radix4_neon<64>(t);
  radix4_neon<256>(t);

  int16x8_t m0 = vdupq_n_s16(0), m1 = m0, m2 = m0, m3 = m0;
  for (int i = 0; i < 1024; i += 8) {
    int16x8_t lane0 = vld1q_s16(t + i);
    int16x8_t lane1 = vld1q_s16(t + i + 1024);
    int16x8_t lane2 = vld1q_s16(t + i + 2048);
    int16x8_t lane3 = vld1q_s16(t + i + 3072);
    int16x8_t a = vaddq_s16(lane0, lane1), b = vsubq_s16(lane0, lane1);
    int16x8_t c = vaddq_s16(lane2, lane3), e = vsubq_s16(lane2, lane3);
    int16x8_t o0 = vaddq_s16(a, c), o1 = vaddq_s16(b, e);
    int16x8_t o2 = vsubq_s16(a, c), o3 = vsubq_s16(b, e);
    vst1q_s16(t + i, o0);
    vst1q_s16(t + i + 1024, o1);
    vst1q_s16(t + i + 2048, o2);
    vst1q_s16(t + i + 3072, o3);
    m0 = vmaxq_s16(m0, vabsq_s16(o0));
    m1 = vmaxq_s16(m1, vabsq_s16(o1));
    m2 = vmaxq_s16(m2, vabsq_s16(o2));
    m3 = vmaxq_s16(m3, vabsq_s16(o3));
  }
  int cmax = vmaxvq_s16(vmaxq_s16(vmaxq_s16(m0, m1), vmaxq_s16(m2, m3)));
  if (cmax <= next && cmax < best)
    return;

  auto scan_range_neon = [&](int lo_inc, int hi_exc) {
    int16x8_t vlo = vdupq_n_s16(int16_t(lo_inc));
    int16x8_t vhi = vdupq_n_s16(int16_t(hi_exc));
    for (int i = 0; i < 4096; i += 8) {
      int16x8_t av = vabsq_s16(vld1q_s16(t + i));
      uint16x8_t cmp = vandq_u16(vcgeq_s16(av, vlo), vcltq_s16(av, vhi));
      if (vmaxvq_u16(cmp) == 0)
        continue;
      uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(cmp, 4)), 0);
      while (mask) {
        int lane = __builtin_ctzll(mask) >> 3;
        mask &= ~(0xFFULL << (8 * lane));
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
  scan_range_neon(hi_th, 32767);
  if (hi_th > thresh && (win_id < 0 || next < hi_th)) {
    int rem_lo = (next < 0) ? 0 : ((best == next) ? best : (next + 1));
    if (rem_lo < hi_th)
      scan_range_neon(rem_lo, hi_th);
  }
}

inline caracal_score_t reduce_signed_neon(int16_t *t) {
  int16x8_t m0 = vld1q_s16(t), m1 = vld1q_s16(t + 8);
  int16x8_t m2 = vld1q_s16(t + 16), m3 = vld1q_s16(t + 24);
  for (int i = 32; i < 4096; i += 32) {
    m0 = vmaxq_s16(m0, vld1q_s16(t + i));
    m1 = vmaxq_s16(m1, vld1q_s16(t + i + 8));
    m2 = vmaxq_s16(m2, vld1q_s16(t + i + 16));
    m3 = vmaxq_s16(m3, vld1q_s16(t + i + 24));
  }
  int16_t best = vmaxvq_s16(vmaxq_s16(vmaxq_s16(m0, m1), vmaxq_s16(m2, m3)));
  int16x8_t vb = vdupq_n_s16(best);
  int id = 0;
  for (int i = 0; i < 4096; i += 8) {
    uint16x8_t cmp = vceqq_s16(vld1q_s16(t + i), vb);
    if (vmaxvq_u16(cmp)) {
      uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(cmp, 4)), 0);
      id = i + (__builtin_ctzll(mask) >> 3);
      break;
    }
  }
  t[id] = -32768;
  m0 = vld1q_s16(t); m1 = vld1q_s16(t + 8);
  m2 = vld1q_s16(t + 16); m3 = vld1q_s16(t + 24);
  for (int i = 32; i < 4096; i += 32) {
    m0 = vmaxq_s16(m0, vld1q_s16(t + i));
    m1 = vmaxq_s16(m1, vld1q_s16(t + i + 8));
    m2 = vmaxq_s16(m2, vld1q_s16(t + i + 16));
    m3 = vmaxq_s16(m3, vld1q_s16(t + i + 24));
  }
  int16_t next = vmaxvq_s16(vmaxq_s16(vmaxq_s16(m0, m1), vmaxq_s16(m2, m3)));
  t[id] = best;
  return {id, best, next, 0, 0, 0};
}
} // namespace

caracal_score_t fwht_neon(int16_t *t, const int8_t *y) {
  if (y == kRawTransformTag) {
    transform_in_place_neon(t);
    return {0, 0, 0, 0, 0, 0};
  }
  if (!y) {
    transform_in_place_neon(t);
    return reduce_signed_neon(t);
  }
  int best = -1, next = -1, win_id = -1, win_st = 0;
  for (int q = 0; q < 8; ++q)
    run_d4_coset_neon_core(t, y, q, best, next, win_id, win_st);
  return {win_id, best, next, win_st & 3, uint8_t((win_st >> 2) & 1),
          uint8_t((win_st >> 3) & 1)};
}

__attribute__((noinline)) void run_asym_orient_neon(
    uint8_t *asym_ws, const int8_t *yc, int o, int &best, int &next,
    int &win_id, int &win_rot, uint8_t &win_mir, uint8_t &win_inv) {
  auto *lut_lo = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes);
  auto *lut_hi = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes + 256);
  auto *ev = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 512);
  auto *od = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 576);
  buildAsymGroupLuts(yc, lut_lo, lut_hi);

  const uint16x8_t mask_lo = vdupq_n_u16(0x00FFu);
  const uint16x8_t mask_hi = vdupq_n_u16(0xFF00u);

  for (int i = 0; i < kD4OrbitCount; i += 16) {
    int8x16_t acc_hi = vdupq_n_s8(0);
    uint16x8_t acc_lo_ev = vdupq_n_u16(0);
    uint16x8_t acc_lo_od = vdupq_n_u16(0);
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 2
#elif defined(__clang__)
#pragma clang loop unroll_count(2)
#endif
    for (int g = 0; g < 16; ++g) {
      uint8x16_t nib = vld1q_u8(asym_ws + size_t(g) * kAsymD4Stride + i);
      uint8x16_t lo = vqtbl1q_u8(vld1q_u8(lut_lo[g]), nib);
      int8x16_t hi = vreinterpretq_s8_u8(vqtbl1q_u8(vld1q_u8(lut_hi[g]), nib));
      acc_hi = vaddq_s8(acc_hi, hi);
      uint16x8_t lo16 = vreinterpretq_u16_u8(lo);
      acc_lo_ev = vaddq_u16(acc_lo_ev, vandq_u16(lo16, mask_lo));
      acc_lo_od = vaddq_u16(acc_lo_od, vshrq_n_u16(lo16, 8));
    }
    uint16x8_t hi16 = vreinterpretq_u16_s8(acc_hi);
    int16x8_t s_ev = vreinterpretq_s16_u16(vaddq_u16(acc_lo_ev, vshlq_n_u16(hi16, 8)));
    int16x8_t s_od = vreinterpretq_s16_u16(vaddq_u16(acc_lo_od, vandq_u16(hi16, mask_hi)));

    const int thresh = (win_id < 0) ? 0 : ((next < best) ? (next + 1) : best);
    if (vmaxvq_s16(vmaxq_s16(vabsq_s16(s_ev), vabsq_s16(s_od))) < thresh)
      continue;

    vst1q_s16(ev, s_ev);
    vst1q_s16(od, s_od);
    for (int m = 0; m < 8; ++m) {
      updateAsymD4Top(i + 2 * m, ev[m], o, best, next, win_id, win_rot, win_mir,
                      win_inv);
      updateAsymD4Top(i + 2 * m + 1, od[m], o, best, next, win_id, win_rot,
                      win_mir, win_inv);
    }
  }
}

caracal_score_t fwht_asym_neon(uint8_t *asym_lut,
                               const int8_t y_orient[8][64]) {
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  for (int o = 0; o < 8; ++o)
    run_asym_orient_neon(asym_lut, y_orient[o], o, best, next, win_id, win_rot,
                         win_mir, win_inv);
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
#elif defined(CARACAL_TEST_LANES)
#define LANES 8
#define KERNEL fwht_neon
#include "fwht_simd.hpp"

namespace caracal {
caracal_score_t fwht_asym_neon(uint8_t *asym_lut,
                               const int8_t y_orient[8][64]) {
  // Portable 16-lane two-byte lo/hi split verification path (ARMv7 & CARACAL_TEST_LANES)
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  uint8_t lut_lo[16][16];
  uint8_t lut_hi[16][16];
  for (int o = 0; o < 8; ++o) {
    buildAsymGroupLuts(y_orient[o], lut_lo, lut_hi);
    for (int i = 0; i < kD4OrbitCount; i += 16) {
      int8_t acc_hi[16]{};
      uint16_t acc_lo_ev[8]{}, acc_lo_od[8]{};
      for (int g = 0; g < 16; ++g) {
        const uint8_t *src = asym_lut + size_t(g) * kAsymD4Stride + i;
        for (int m = 0; m < 8; ++m) {
          uint8_t n0 = src[2 * m], n1 = src[2 * m + 1];
          acc_lo_ev[m] = uint16_t(acc_lo_ev[m] + lut_lo[g][n0]);
          acc_lo_od[m] = uint16_t(acc_lo_od[m] + lut_lo[g][n1]);
          acc_hi[2 * m] = int8_t(acc_hi[2 * m] + int8_t(lut_hi[g][n0]));
          acc_hi[2 * m + 1] = int8_t(acc_hi[2 * m + 1] + int8_t(lut_hi[g][n1]));
        }
      }
      for (int m = 0; m < 8; ++m) {
        uint16_t w = uint16_t(uint8_t(acc_hi[2 * m])) |
                     (uint16_t(uint8_t(acc_hi[2 * m + 1])) << 8);
        int16_t s_ev = int16_t(uint16_t(acc_lo_ev[m] + uint16_t(w << 8)));
        int16_t s_od = int16_t(uint16_t(acc_lo_od[m] + uint16_t(w & 0xFF00u)));
        updateAsymD4Top(i + 2 * m, s_ev, o, best, next, win_id, win_rot, win_mir,
                        win_inv);
        updateAsymD4Top(i + 2 * m + 1, s_od, o, best, next, win_id, win_rot,
                        win_mir, win_inv);
      }
    }
  }
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
#endif
