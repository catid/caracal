#if defined(__x86_64__)
#include "parity.hpp"
#include <immintrin.h>
#if defined(__clang__) && !defined(__AVX512BW__)
#pragma clang attribute push(__attribute__((target("avx512f,avx512bw,avx512vl"))), apply_to = function)
#define CARACAL_POP_XR_AVX512_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX512BW__)
#pragma GCC push_options
#pragma GCC target("avx512f,avx512bw,avx512vl")
#define CARACAL_POP_XR_AVX512_GCC 1
#endif

namespace caracal::xr {
namespace {
using V = __m512i;
int forward(const Branch *steps, int k, Gaps &gaps) {
  const V even = _mm512_set_epi16(
      30,28,26,24,22,20,18,16,14,12,10,8,6,4,2,0,
      30,28,26,24,22,20,18,16,14,12,10,8,6,4,2,0);
  const V odd = _mm512_add_epi16(even, _mm512_set1_epi16(1));
  V m = _mm512_setzero_si512();
  for (int t = 0; t < k + 5; ++t) {
    const auto &q = steps[t].q;
    V r = _mm512_setzero_si512();
    for (int j = 0; j < 3; ++j)
      r = _mm512_add_epi16(r, _mm512_and_si512(
          _mm512_set1_epi16(q[j]), _mm512_load_si512(parity.mask[j])));
    V a = _mm512_adds_epi16(_mm512_permutexvar_epi16(even, m), r);
    if (t < 5) {
      m = a;
      continue;
    }
    V total = _mm512_set1_epi16(int16_t(q[0] + q[1] + q[2]));
    V b = _mm512_adds_epi16(_mm512_permutexvar_epi16(odd, m),
                            _mm512_sub_epi16(total, r));
    _mm512_store_si512(gaps.row[t - 5], _mm512_sub_epi16(b, a));
    m = _mm512_min_epi16(a, b);
  }
  return int16_t(_mm_cvtsi128_si32(_mm512_castsi512_si128(m)));
}

void eliminate(Row *rows, int r, int p) {
  V pivot = _mm512_loadu_si512(rows + r);
  for (int i = 0; i < 168; ++i) {
    uint64_t mask = 0 - uint64_t(rows[i].code.bit(p) & unsigned(i != r));
    V row = _mm512_loadu_si512(rows + i);
    _mm512_storeu_si512(rows + i, _mm512_xor_si512(
        row, _mm512_and_si512(pivot, _mm512_set1_epi64(mask))));
  }
}

uint32_t distance(const Bits &v, const Weights &w) {
  V sum = _mm512_setzero_si512(), count = _mm512_setzero_si512();
  for (int i = 0; i < 4; ++i) {
    const __mmask64 bits = v.w[i];
    V weights = _mm512_maskz_loadu_epi8(bits, w.value + i * 64);
    sum = _mm512_add_epi32(sum, _mm512_sad_epu8(weights, _mm512_setzero_si512()));
    count = _mm512_mask_add_epi8(count, bits, count, _mm512_set1_epi8(1));
  }
  V hard = _mm512_sad_epu8(count, _mm512_setzero_si512());
  V mixed = _mm512_add_epi32(sum, _mm512_slli_epi32(hard, 16));
  return uint32_t(_mm512_reduce_add_epi32(mixed));
}
} // namespace
const Kernels avx512{forward, eliminate, distance};
} // namespace caracal::xr
#if defined(CARACAL_POP_XR_AVX512_CLANG)
#pragma clang attribute pop
#undef CARACAL_POP_XR_AVX512_CLANG
#elif defined(CARACAL_POP_XR_AVX512_GCC)
#pragma GCC pop_options
#undef CARACAL_POP_XR_AVX512_GCC
#endif
#endif
