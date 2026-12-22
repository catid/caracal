#if defined(__x86_64__) || defined(_M_X64)
#include "code.hpp"
#include <immintrin.h>
#if defined(__clang__) && !defined(__AVX512BW__)
#pragma clang attribute push(__attribute__((target("avx512f,avx512bw,avx512vl"))), apply_to = function)
#define CMS_POP_AVX512_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX512BW__)
#pragma GCC push_options
#pragma GCC target("avx512f,avx512bw,avx512vl")
#define CMS_POP_AVX512_GCC 1
#endif
#define LANES 32
#define KERNEL avx512
#include "vector.hpp"
namespace ms {
namespace {
using Z = __m512i;
inline void pairZ(Z &x, Z &y) {
  auto a = x;
  x = _mm512_add_epi16(x, y);
  y = _mm512_sub_epi16(a, y);
}
inline void radix4(Z &a, Z &b, Z &c, Z &d) {
  pairZ(a, b);
  pairZ(c, d);
  pairZ(a, c);
  pairZ(b, d);
}
inline void radix8(Z (&x)[8]) {
  for (int i = 0; i < 4; i++)
    pairZ(x[i], x[i + 4]);
  radix4(x[0], x[1], x[2], x[3]);
  radix4(x[4], x[5], x[6], x[7]);
}
} // namespace
__attribute__((noinline)) void broadcast512(const int8_t *y, int16_t *p) {
  for (int i = 0; i < 64; i++)
    _mm512_store_si512(p + 32 * i,
                       _mm512_mullo_epi16(_mm512_set1_epi16(y[kMsPlanIx[i]]),
                                          _mm512_load_si512(kMsPlanSigns32[i])));
}
__attribute__((noinline)) Coset coset512(const int16_t *pixels, int16_t *work, int q) {
  // Store intermediate 64x32 rows and 3x32 reduction vectors in caller-supplied
  // pointer buffer `work` (2144 int16_t) -> 0 ZMM stack (%rsp/%rbp) spills!
  int16_t *rows_mem = work;
  uint16_t *v = reinterpret_cast<uint16_t *>(work + 64 * 32);
  uint16_t *s = v + 32;
  uint16_t *ix_out = s + 32;

  Z top = _mm512_setzero_si512(), next = top, which = top;
  for (int half = 0; half < 2; half++) {
    const int16_t *mask = kMsPlanNeg16[2 * q + half];
    for (int j = 0; j < 64; j += 8) {
      Z x[8];
      for (int i = 0; i < 8; i++) {
        auto a = _mm512_load_si512(pixels + 32 * (i + j));
        auto m = _mm512_set1_epi16(mask[i + j]);
        x[i] = _mm512_sub_epi16(_mm512_xor_si512(a, m), m);
      }
      radix8(x);
      for (int i = 0; i < 8; i++)
        _mm512_store_si512(rows_mem + 32 * (i + j), x[i]);
    }
    for (int j = 0; j < 8; j++) {
      Z x[8];
      for (int i = 0; i < 8; i++)
        x[i] = _mm512_load_si512(rows_mem + 32 * (j + i * 8));
      radix8(x);
      for (int i = 0; i < 8; i++) {
        Z val = _mm512_abs_epi16(x[i]);
        Z ix = _mm512_set1_epi16(int16_t(half * 2048 + j + 8 * i));
        ix = _mm512_or_si512(ix, _mm512_and_si512(x[i], _mm512_set1_epi16(-32768)));
        which = _mm512_mask_mov_epi16(which, _mm512_cmpgt_epi16_mask(val, top), ix);
        next = _mm512_max_epu16(next, _mm512_min_epu16(val, top));
        top = _mm512_max_epu16(val, top);
      }
    }
  }
  _mm512_store_si512(v, top);
  _mm512_store_si512(s, next);
  _mm512_store_si512(ix_out, which);
  Coset a{-1, -1, -1};
  for (int i = 0; i < 32; i++) {
    if (int(v[i]) > a.best)
      a = {int(ix_out[i]) + 64 * i, int(v[i]), std::max(int(s[i]), a.best)};
    else
      a.next = std::max(a.next, int(v[i]));
  }
  return a;
}
} // namespace ms
#ifdef CMS_POP_AVX512_CLANG
#pragma clang attribute pop
#endif
#ifdef CMS_POP_AVX512_GCC
#pragma GCC pop_options
#endif
#endif
