#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#include "code.hpp"
#include <immintrin.h>
#if defined(__clang__) && !defined(__AVX2__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#define CMS_POP_AVX2_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
#pragma GCC push_options
#pragma GCC target("avx2")
#define CMS_POP_AVX2_GCC 1
#endif
#define LANES 16
#define KERNEL avx2
#include "vector.hpp"
#if defined(__x86_64__) || defined(_M_X64)
namespace ms {
namespace {
using Y = __m256i;
inline void pairY(Y &x, Y &y) {
  auto a = x;
  x = _mm256_add_epi16(x, y);
  y = _mm256_sub_epi16(a, y);
}
inline void radix4Y(Y &a, Y &b, Y &c, Y &d) {
  pairY(a, b);
  pairY(c, d);
  pairY(a, c);
  pairY(b, d);
}
inline void radix8Y(Y (&x)[8]) {
  for (int i = 0; i < 4; i++)
    pairY(x[i], x[i + 4]);
  radix4Y(x[0], x[1], x[2], x[3]);
  radix4Y(x[4], x[5], x[6], x[7]);
}
} // namespace
__attribute__((noinline)) void broadcast256(const int8_t *y, int16_t *p) {
  for (int i = 0; i < 64; i++) {
    Y vy = _mm256_set1_epi16(y[kMsPlanIx[i]]);
    _mm256_store_si256(
        reinterpret_cast<Y *>(p + 32 * i),
        _mm256_mullo_epi16(
            vy, _mm256_load_si256(reinterpret_cast<const Y *>(kMsPlanSigns32[i]))));
    _mm256_store_si256(
        reinterpret_cast<Y *>(p + 32 * i + 16),
        _mm256_mullo_epi16(
            vy, _mm256_load_si256(
                    reinterpret_cast<const Y *>(kMsPlanSigns32[i] + 16))));
  }
}
__attribute__((noinline)) Coset coset256(const int16_t *pixels, int16_t *work,
                                         int q) {
  // Stage intermediate rows and 8-vector butterfly outputs through caller-owned
  // work buffer (<= 9 live YMMs at all times -> 0 YMM stack spills!).
  int16_t *rows_mem = work;
  int16_t *col_mem = work + 64 * 16;
  uint16_t *v = reinterpret_cast<uint16_t *>(work + 64 * 32);
  uint16_t *s = v + 32;
  uint16_t *ix_out = s + 32;
  for (int c = 0; c < 2; ++c) {
    const int off = 16 * c;
    const Y zero = _mm256_setzero_si256();
    _mm256_store_si256(reinterpret_cast<Y *>(v + off), zero);
    _mm256_store_si256(reinterpret_cast<Y *>(s + off), zero);
    _mm256_store_si256(reinterpret_cast<Y *>(ix_out + off), zero);
    for (int half = 0; half < 2; half++) {
      const int16_t *mask = kMsPlanNeg16[2 * q + half];
      for (int j = 0; j < 64; j += 8) {
        Y x[8];
        for (int i = 0; i < 8; i++) {
          auto a = _mm256_load_si256(
              reinterpret_cast<const Y *>(pixels + 32 * (i + j) + off));
          auto m = _mm256_set1_epi16(mask[i + j]);
          x[i] = _mm256_sub_epi16(_mm256_xor_si256(a, m), m);
        }
        radix8Y(x);
        for (int i = 0; i < 8; i++)
          _mm256_store_si256(reinterpret_cast<Y *>(rows_mem + 16 * (i + j)),
                             x[i]);
      }
      for (int j = 0; j < 8; j++) {
        {
          Y x[8];
          for (int i = 0; i < 8; i++)
            x[i] = _mm256_load_si256(
                reinterpret_cast<const Y *>(rows_mem + 16 * (j + i * 8)));
          radix8Y(x);
          for (int i = 0; i < 8; i++)
            _mm256_store_si256(reinterpret_cast<Y *>(col_mem + 16 * i), x[i]);
        }
        Y top = _mm256_load_si256(reinterpret_cast<const Y *>(v + off));
        Y next = _mm256_load_si256(reinterpret_cast<const Y *>(s + off));
        Y which = _mm256_load_si256(reinterpret_cast<const Y *>(ix_out + off));
        const Y sign_bit = _mm256_set1_epi16(-32768);
        for (int i = 0; i < 8; i++) {
          Y xi = _mm256_load_si256(reinterpret_cast<const Y *>(col_mem + 16 * i));
          Y val = _mm256_abs_epi16(xi);
          Y ix = _mm256_or_si256(
              _mm256_set1_epi16(int16_t(half * 2048 + j + 8 * i)),
              _mm256_and_si256(xi, sign_bit));
          which = _mm256_blendv_epi8(which, ix, _mm256_cmpgt_epi16(val, top));
          next = _mm256_max_epu16(next, _mm256_min_epu16(val, top));
          top = _mm256_max_epu16(val, top);
        }
        _mm256_store_si256(reinterpret_cast<Y *>(v + off), top);
        _mm256_store_si256(reinterpret_cast<Y *>(s + off), next);
        _mm256_store_si256(reinterpret_cast<Y *>(ix_out + off), which);
      }
    }
  }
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
#endif
#ifdef CMS_POP_AVX2_CLANG
#pragma clang attribute pop
#endif
#ifdef CMS_POP_AVX2_GCC
#pragma GCC pop_options
#endif
#endif
