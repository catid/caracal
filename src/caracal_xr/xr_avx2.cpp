#if defined(__x86_64__) || defined(__i386__)
#include "parity.hpp"
#include <immintrin.h>
#if defined(__clang__) && !defined(__AVX2__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#define CARACAL_POP_XR_AVX2_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
#pragma GCC push_options
#pragma GCC target("avx2")
#define CARACAL_POP_XR_AVX2_GCC 1
#endif

namespace caracal::xr {
namespace {
using V = __m256i;
inline V unzip(V a, V b) {
  return _mm256_permute4x64_epi64(_mm256_packs_epi32(a, b), 0xd8);
}

int forward(const Branch *steps, int k, Gaps &gaps) {
  V lo = _mm256_setzero_si256(), hi = lo;
  for (int t = 0; t < k + 5; ++t) {
    const auto &q = steps[t].q;
    V r = _mm256_setzero_si256();
    for (int j = 0; j < 3; ++j)
      r = _mm256_add_epi16(r, _mm256_and_si256(
          _mm256_set1_epi16(q[j]), _mm256_load_si256(
              reinterpret_cast<const V *>(parity.mask[j]))));
    V other = _mm256_sub_epi16(_mm256_set1_epi16(int16_t(q[0]+q[1]+q[2])), r);
    V even = unzip(_mm256_srai_epi32(_mm256_slli_epi32(lo, 16), 16),
                   _mm256_srai_epi32(_mm256_slli_epi32(hi, 16), 16));
    V odd = unzip(_mm256_srai_epi32(lo, 16), _mm256_srai_epi32(hi, 16));
    lo = _mm256_adds_epi16(even, r);
    hi = _mm256_adds_epi16(even, other);
    if (t >= 5) {
      V b0 = _mm256_adds_epi16(odd, other);
      V b1 = _mm256_adds_epi16(odd, r);
      auto *row = reinterpret_cast<V *>(gaps.row[t - 5]);
      _mm256_store_si256(row, _mm256_sub_epi16(b0, lo));
      _mm256_store_si256(row + 1, _mm256_sub_epi16(b1, hi));
      lo = _mm256_min_epi16(lo, b0);
      hi = _mm256_min_epi16(hi, b1);
    }
  }
  return int16_t(_mm256_extract_epi16(lo, 0));
}

inline V load(const Bits &a) {
  return _mm256_loadu_si256(reinterpret_cast<const V *>(&a));
}

void eliminate(Row *rows, int r, int p) {
  V code = load(rows[r].code), msg = load(rows[r].message);
  for (int i = 0; i < 168; ++i) {
    V mask = _mm256_set1_epi32(-int(rows[i].code.bit(p) & unsigned(i != r)));
    _mm256_storeu_si256(reinterpret_cast<V *>(&rows[i].code),
        _mm256_xor_si256(load(rows[i].code), _mm256_and_si256(mask, code)));
    _mm256_storeu_si256(reinterpret_cast<V *>(&rows[i].message),
        _mm256_xor_si256(load(rows[i].message), _mm256_and_si256(mask, msg)));
  }
}

uint32_t distance(const Bits &v, const Weights &w) {
  const V spread = _mm256_setr_epi64x(0, 0x0101010101010101LL,
                                    0x0202020202020202LL,0x0303030303030303LL);
  const V bits = _mm256_set1_epi64x(0x8040201008040201ULL);
  V sum = _mm256_setzero_si256(), count = sum;
  // Full unrolling spans more than sixteen YMM registers.
#if defined(__clang__)
#pragma clang loop unroll_count(2)
#elif defined(__GNUC__)
#pragma GCC unroll 2
#endif
  for (int i = 0; i < 8; ++i) {
    V packed = _mm256_set1_epi32(int(v.w[i / 2] >> (32 * (i % 2))));
    V test = _mm256_and_si256(_mm256_shuffle_epi8(packed, spread), bits);
    V mask = _mm256_cmpeq_epi8(test, bits);
    V weight = _mm256_loadu_si256(reinterpret_cast<const V *>(w.value + i * 32));
    sum = _mm256_add_epi32(sum, _mm256_sad_epu8(_mm256_and_si256(mask, weight),
                                               _mm256_setzero_si256()));
    count = _mm256_sub_epi8(count, mask);
  }
  V hard = _mm256_sad_epu8(count, _mm256_setzero_si256());
  V mixed = _mm256_add_epi32(sum, _mm256_slli_epi32(hard, 16));
  auto pair = _mm_add_epi32(_mm256_castsi256_si128(mixed),
                            _mm256_extracti128_si256(mixed, 1));
  return uint32_t(_mm_cvtsi128_si32(_mm_add_epi32(pair, _mm_srli_si128(pair, 8))));
}
} // namespace
const Kernels avx2{forward, eliminate, distance};
} // namespace caracal::xr
#if defined(CARACAL_POP_XR_AVX2_CLANG)
#pragma clang attribute pop
#undef CARACAL_POP_XR_AVX2_CLANG
#elif defined(CARACAL_POP_XR_AVX2_GCC)
#pragma GCC pop_options
#undef CARACAL_POP_XR_AVX2_GCC
#endif
#endif
