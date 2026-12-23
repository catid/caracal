#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
#include "fwht.hpp"
#include <cstdlib>
#include <immintrin.h>
#include <utility>
#if defined(__clang__) && !defined(__AVX2__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#define CARACAL_POP_AVX2_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
#pragma GCC push_options
#pragma GCC target("avx2")
#define CARACAL_POP_AVX2_GCC 1
#endif
#define LANES 16
#define KERNEL fwht_avx2
#include "fwht_simd.hpp"

namespace caracal {
namespace {
__attribute__((noinline)) void run_asym_orient_avx2(
    uint8_t *asym_ws, const int8_t *yc, int o, int &best, int &next,
    int &win_id, int &win_rot, uint8_t &win_mir, uint8_t &win_inv) {
  auto *lut_lo = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes);
  auto *lut_hi = reinterpret_cast<uint8_t(*)[16]>(asym_ws + kAsymD4TableBytes + 256);
  auto *ev = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 512);
  auto *od = reinterpret_cast<int16_t *>(asym_ws + kAsymD4TableBytes + 576);
  buildAsymGroupLuts(yc, lut_lo, lut_hi);

  const __m256i mask_lo = _mm256_set1_epi16(0x00FF);
  const __m256i mask_hi = _mm256_set1_epi16(int16_t(uint16_t(0xFF00u)));
  const uint8_t *volatile p_lo = &lut_lo[0][0];
  const uint8_t *volatile p_hi = &lut_hi[0][0];
  const uint8_t *b_lo = p_lo;
  const uint8_t *b_hi = p_hi;

  for (int i = 0; i < kD4OrbitCount; i += 32) {
    __m256i acc_hi = _mm256_setzero_si256();
    __m256i acc_lo_ev = _mm256_setzero_si256();
    __m256i acc_lo_od = _mm256_setzero_si256();
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 1
#elif defined(__clang__)
#pragma clang loop unroll(disable)
#endif
    for (int g = 0; g < 16; ++g) {
      __m256i nib = _mm256_loadu_si256(
          reinterpret_cast<const __m256i *>(asym_ws + size_t(g) * kAsymD4Stride + i));
      __m256i t_lo = _mm256_broadcastsi128_si256(
          _mm_load_si128(reinterpret_cast<const __m128i *>(b_lo + g * 16)));
      __m256i t_hi = _mm256_broadcastsi128_si256(
          _mm_load_si128(reinterpret_cast<const __m128i *>(b_hi + g * 16)));
      __m256i lo = _mm256_shuffle_epi8(t_lo, nib);
      __m256i hi = _mm256_shuffle_epi8(t_hi, nib);
      acc_hi = _mm256_add_epi8(acc_hi, hi);
      acc_lo_ev = _mm256_add_epi16(acc_lo_ev, _mm256_and_si256(lo, mask_lo));
      acc_lo_od = _mm256_add_epi16(acc_lo_od, _mm256_srli_epi16(lo, 8));
    }
    __m256i s_ev = _mm256_add_epi16(acc_lo_ev, _mm256_slli_epi16(acc_hi, 8));
    __m256i s_od = _mm256_add_epi16(acc_lo_od, _mm256_and_si256(acc_hi, mask_hi));

    const int thresh = (win_id < 0) ? 0 : ((next < best) ? (next + 1) : best);
    const __m256i vthm1 = _mm256_set1_epi16(int16_t(thresh - 1));
    const __m256i mx = _mm256_max_epi16(_mm256_abs_epi16(s_ev), _mm256_abs_epi16(s_od));
    if (_mm256_movemask_epi8(_mm256_cmpgt_epi16(mx, vthm1)) == 0)
      continue;

    _mm256_store_si256(reinterpret_cast<__m256i *>(ev), s_ev);
    _mm256_store_si256(reinterpret_cast<__m256i *>(od), s_od);
    const int pairs = (kD4OrbitCount - i < 32) ? ((kD4OrbitCount - i) >> 1) : 16;
    for (int m = 0; m < pairs; ++m) {
      updateAsymD4Top(i + 2 * m, ev[m], o, best, next, win_id, win_rot, win_mir,
                      win_inv);
      updateAsymD4Top(i + 2 * m + 1, od[m], o, best, next, win_id, win_rot,
                      win_mir, win_inv);
    }
  }
}
} // namespace

caracal_score_t fwht_asym_avx2(uint8_t *asym_ws,
                               const int8_t y_orient[8][64]) {
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  for (int o = 0; o < 8; ++o)
    run_asym_orient_avx2(asym_ws, y_orient[o], o, best, next, win_id, win_rot,
                         win_mir, win_inv);
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
#ifdef CARACAL_POP_AVX2_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX2_GCC
#pragma GCC pop_options
#endif
#endif
