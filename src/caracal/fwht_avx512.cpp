#if defined(__x86_64__) || defined(_M_X64)
#include "fwht.hpp"
#include <cstdlib>
#include <immintrin.h>
#include <utility>
#if defined(__clang__) && !defined(__AVX512BW__)
#pragma clang attribute push(__attribute__((target("avx512f,avx512bw,avx512vl"))), apply_to = function)
#define CARACAL_POP_AVX512_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX512BW__)
#pragma GCC push_options
#pragma GCC target("avx512f,avx512bw,avx512vl")
#define CARACAL_POP_AVX512_GCC 1
#endif
#define LANES 32
#define KERNEL fwht_avx512
#include "fwht_simd.hpp"

namespace caracal {
namespace {
__attribute__((noinline)) void run_asym_orient_avx512(
    uint8_t *asym_ws, const int8_t *yc, int o, int &best, int &next,
    int &win_id, int &win_rot, uint8_t &win_mir, uint8_t &win_inv) {
  auto *lut_lo = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes);
  auto *lut_hi = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes + 256);
  auto *ev = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 512);
  auto *od = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 576);
  buildAsymGroupLuts(yc, lut_lo, lut_hi);

  const __m512i mask_lo = _mm512_set1_epi16(0x00FF);
  const __m512i mask_hi = _mm512_set1_epi16(int16_t(uint16_t(0xFF00u)));

  for (int i = 0; i < kD4OrbitCount; i += 64) {
    __m512i acc_hi = _mm512_setzero_si512();
    __m512i acc_lo_ev = _mm512_setzero_si512();
    __m512i acc_lo_od = _mm512_setzero_si512();
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 2
#endif
    for (int g = 0; g < 16; ++g) {
      __m512i nib = _mm512_loadu_si512(asym_ws + size_t(g) * kAsymD4Stride + i);
      __m512i t_lo = _mm512_broadcast_i32x4(
          _mm_load_si128(reinterpret_cast<const __m128i *>(lut_lo[g])));
      __m512i t_hi = _mm512_broadcast_i32x4(
          _mm_load_si128(reinterpret_cast<const __m128i *>(lut_hi[g])));
      __m512i lo = _mm512_shuffle_epi8(t_lo, nib);
      __m512i hi = _mm512_shuffle_epi8(t_hi, nib);
      acc_hi = _mm512_add_epi8(acc_hi, hi);
      acc_lo_ev = _mm512_add_epi16(acc_lo_ev, _mm512_and_si512(lo, mask_lo));
      acc_lo_od = _mm512_add_epi16(acc_lo_od, _mm512_srli_epi16(lo, 8));
    }
    __m512i s_ev = _mm512_add_epi16(acc_lo_ev, _mm512_slli_epi16(acc_hi, 8));
    __m512i s_od = _mm512_add_epi16(acc_lo_od, _mm512_and_si512(acc_hi, mask_hi));

    const int thresh = (win_id < 0) ? 0 : ((next < best) ? (next + 1) : best);
    const __m512i vth = _mm512_set1_epi16(int16_t(thresh));
    const uint32_t m_ev = _mm512_cmpge_epi16_mask(_mm512_abs_epi16(s_ev), vth);
    const uint32_t m_od = _mm512_cmpge_epi16_mask(_mm512_abs_epi16(s_od), vth);
    if ((m_ev | m_od) == 0)
      continue;

    _mm512_store_si512(ev, s_ev);
    _mm512_store_si512(od, s_od);
    const int pairs = (kD4OrbitCount - i < 64) ? ((kD4OrbitCount - i) >> 1) : 32;
    for (int m = 0; m < pairs; ++m) {
      updateAsymD4Top(i + 2 * m, ev[m], o, best, next, win_id, win_rot, win_mir,
                      win_inv);
      updateAsymD4Top(i + 2 * m + 1, od[m], o, best, next, win_id, win_rot,
                      win_mir, win_inv);
    }
  }
}
} // namespace

caracal_score_t fwht_asym_avx512(uint8_t *asym_ws,
                                 const int8_t y_orient[8][64]) {
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  for (int o = 0; o < 8; ++o)
    run_asym_orient_avx512(asym_ws, y_orient[o], o, best, next, win_id,
                           win_rot, win_mir, win_inv);
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
#ifdef CARACAL_POP_AVX512_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX512_GCC
#pragma GCC pop_options
#endif
#endif
