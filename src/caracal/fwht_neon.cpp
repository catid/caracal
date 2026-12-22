#if defined(__aarch64__) && !defined(CARACAL_TEST_LANES)
#include "fwht.hpp"
#include <arm_neon.h>
#include <cstdlib>
#include <utility>

namespace caracal {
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
      int16x8_t v0 = vld1q_s16(t + i);
      int16x8_t v1 = vld1q_s16(t + i + d);
      int16x8_t v2 = vld1q_s16(t + i + 2 * d);
      int16x8_t v3 = vld1q_s16(t + i + 3 * d);
      int16x8_t a = vaddq_s16(v0, v1), b = vsubq_s16(v0, v1);
      int16x8_t c = vaddq_s16(v2, v3), e = vsubq_s16(v2, v3);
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
    int v0 = y[j];
    yq[j] = int16_t(((cm >> j) & 1ULL) ? -v0 : v0);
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
    int16x8_t v0 = vld1q_s16(t + i);
    int16x8_t v1 = vld1q_s16(t + i + 1024);
    int16x8_t v2 = vld1q_s16(t + i + 2048);
    int16x8_t v3 = vld1q_s16(t + i + 3072);
    int16x8_t a = vaddq_s16(v0, v1), b = vsubq_s16(v0, v1);
    int16x8_t c = vaddq_s16(v2, v3), e = vsubq_s16(v2, v3);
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
  if (cmax == best && thresh > best)
    thresh = best;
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
} // namespace caracal
#elif defined(__ARM_NEON) || defined(CARACAL_TEST_LANES)
#define LANES 8
#define KERNEL fwht_neon
#include "fwht_simd.hpp"
#endif
