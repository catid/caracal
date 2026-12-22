#pragma once
#include "fwht.hpp"
#include <utility>
namespace caracal {
namespace {
using V = int16_t __attribute__((vector_size(LANES * 2), may_alias));
template <int d, size_t... i>
inline V pairwise(V v, std::index_sequence<i...>) {
  V other = __builtin_shufflevector(v, v, (i ^ d)...);
  constexpr V mask{int16_t(-(int((i & d) != 0)))...};
  return mask ? other - v : other + v;
}
template <int d> inline V pairwise(V v) {
  return pairwise<d>(v, std::make_index_sequence<LANES>{});
}
template <int d> inline void radix4(V *t) {
  for (int j = 0; j < 4096 / LANES; j += 4 * d)
    for (int i = j; i < j + d; i++) {
      V a = t[i] + t[i + d], b = t[i] - t[i + d];
      V c = t[i + 2 * d] + t[i + 3 * d], e = t[i + 2 * d] - t[i + 3 * d];
      t[i] = a + c;
      t[i + d] = b + e;
      t[i + 2 * d] = a - c;
      t[i + 3 * d] = b - e;
    }
}
inline V maximum(V x, V y) { return x > y ? x : y; }
#if defined(__AVX512BW__)
// Fuse the sparse scatter and three radix-4 stages. Each input broadcasts
// one signed Walsh row, with the low five bits selecting a lane mask and
// bit five selecting the sign of the second half. No 4096-word LUT.
template <int j> inline V contribution(const int8_t *y) {
  constexpr auto mask = [] {
    unsigned m = 0;
    for (int i = 0; i < 32; i++)
      m |= unsigned(__builtin_parity(freq[j] & i) ^
                    ((0xe7c61ad554a79c18ULL >> j) & 1))
           << i;
    return m;
  }();
  auto a = _mm512_set1_epi16(y[j]);
  return (V)_mm512_mask_sub_epi16(a, mask, _mm512_setzero_si512(), a);
}
template <int row, size_t... j>
inline V sparse(const int8_t *y, std::index_sequence<j...>) {
  V v{};
  (
      [&] {
        if constexpr ((freq[j] >> 5) == row)
          v += contribution<j>(y);
      }(),
      ...);
  return v;
}
template <int i> inline void initPair(V *v, const int8_t *y) {
  V a = sparse<2 * i>(y, std::make_index_sequence<64>{});
  V b = sparse<2 * i + 1>(y, std::make_index_sequence<64>{});
  v[2 * i] = a + b;
  v[2 * i + 1] = a - b;
}
template <size_t... i>
inline void init(V *v, const int8_t *y, std::index_sequence<i...>) {
  (initPair<i>(v, y), ...);
}
#endif
inline caracal_score_t reduce(V *v, int16_t *t) {
  // A second pass recovers the lowest winning ID and excludes just that
  // occurrence. Tied scores still contribute to the runner-up.
  V a = v[0], b = v[1], c = v[2], d = v[3];
  for (int i = 4; i < 4096 / LANES; i += 4) {
    a = maximum(a, v[i]);
    b = maximum(b, v[i + 1]);
    c = maximum(c, v[i + 2]);
    d = maximum(d, v[i + 3]);
  }
  a = maximum(maximum(a, b), maximum(c, d));
  int16_t best = a[0];
  for (int k = 1; k < LANES; k++)
    if (a[k] > best)
      best = a[k];
  int id = 0;
#if defined(__AVX512BW__)
  for (int i = 0; i < 128; i++) {
    unsigned mask =
        _mm512_cmpeq_epi16_mask((__m512i)v[i], _mm512_set1_epi16(best));
    if (mask) {
      id = 32 * i + __builtin_ctz(mask);
      break;
    }
  }
#elif defined(__AVX2__)
  for (int i = 0; i < 256; i++) {
    unsigned mask = _mm256_movemask_epi8(
        _mm256_cmpeq_epi16((__m256i)v[i], _mm256_set1_epi16(best)));
    if (mask) {
      id = 16 * i + __builtin_ctz(mask) / 2;
      break;
    }
  }
#else
  while (t[id] != best)
    ++id;
#endif
  t[id] = -32768;
  a = v[0];
  b = v[1];
  c = v[2];
  d = v[3];
  for (int i = 4; i < 4096 / LANES; i += 4) {
    a = maximum(a, v[i]);
    b = maximum(b, v[i + 1]);
    c = maximum(c, v[i + 2]);
    d = maximum(d, v[i + 3]);
  }
  a = maximum(maximum(a, b), maximum(c, d));
  int16_t next = a[0];
  for (int k = 1; k < LANES; k++)
    if (a[k] > next)
      next = a[k];
  return {id, best, next};
}
} // namespace
caracal_score_t KERNEL(int16_t *t, const int8_t *y) {
  auto *v = reinterpret_cast<V *>(t);
#if defined(__AVX512BW__)
  if (y)
    init(v, y, std::make_index_sequence<64>{});
  else
#else
  if (y)
    seed(t, y);
#endif
  {
    for (int i = 0; i < 4096 / LANES; i++) {
      V a = pairwise<2>(pairwise<1>(v[i]));
      a = pairwise<4>(a);
#if LANES >= 16
      a = pairwise<8>(a);
#endif
#if LANES == 32
      a = pairwise<16>(a);
#endif
      v[i] = a;
    }
#if LANES == 8 || LANES == 32
    for (int i = 0; i < 4096 / LANES; i += 2) {
      V a = v[i], b = v[i + 1];
      v[i] = a + b;
      v[i + 1] = a - b;
    }
#endif
#if LANES <= 16
    radix4<16 / LANES>(v);
#endif
  }
  radix4<64 / LANES>(v);
  radix4<256 / LANES>(v);
  radix4<1024 / LANES>(v);
  return reduce(v, t);
}
} // namespace caracal
