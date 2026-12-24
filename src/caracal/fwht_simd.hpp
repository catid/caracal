#pragma once
#include "fwht.hpp"
#include <cstdlib>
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
inline V abs_vec(V x) { return x < 0 ? -x : x; }
inline int16_t hmax_vec(V a);

inline int radix4_last_cmax(V *t) {
  constexpr int d = 1024 / LANES;
  V m0{}, m1{};
  for (int i = 0; i < d; i++) {
    V a = t[i] + t[i + d], b = t[i] - t[i + d];
    V c = t[i + 2 * d] + t[i + 3 * d], e = t[i + 2 * d] - t[i + 3 * d];
    V o0 = a + c, o1 = b + e, o2 = a - c, o3 = b - e;
    t[i] = o0;
    t[i + d] = o1;
    t[i + 2 * d] = o2;
    t[i + 3 * d] = o3;
    m0 = maximum(m0, maximum(abs_vec(o0), abs_vec(o1)));
    m1 = maximum(m1, maximum(abs_vec(o2), abs_vec(o3)));
  }
  return hmax_vec(maximum(m0, m1));
}

template <int d, size_t... i>
inline V shuf_xor(V v, std::index_sequence<i...>) {
  return __builtin_shufflevector(v, v, (i ^ d)...);
}
// Pure in-register horizontal max (zero variable-index vector subscript -> 0
// ZMM/YMM stack spills on GCC & Clang!)
inline int16_t hmax_vec(V a) {
#if LANES == 32
  a = maximum(a, shuf_xor<16>(a, std::make_index_sequence<LANES>{}));
#endif
#if LANES >= 16
  a = maximum(a, shuf_xor<8>(a, std::make_index_sequence<LANES>{}));
#endif
  a = maximum(a, shuf_xor<4>(a, std::make_index_sequence<LANES>{}));
  a = maximum(a, shuf_xor<2>(a, std::make_index_sequence<LANES>{}));
  a = maximum(a, shuf_xor<1>(a, std::make_index_sequence<LANES>{}));
  return a[0];
}

#if LANES == 32
// Single L1i-resident fused sparse scatter + low 6-bit Walsh evaluation (coset
// signs pre-applied to yq = t + 4032!)
template <int j> inline V d4_contribution0(const int16_t *yq) {
  constexpr unsigned mask = [] {
    unsigned m = 0;
    for (int i = 0; i < 32; i++)
      m |= unsigned(__builtin_parity(kD4Col[j] & i)) << i;
    return m;
  }();
  auto a = _mm512_set1_epi16(yq[j]);
  return (V)_mm512_mask_sub_epi16(a, (__mmask32)mask, _mm512_setzero_si512(),
                                  a);
}
template <int row, size_t... j>
inline V d4_sparse0(const int16_t *yq, std::index_sequence<j...>) {
  V v{};
  (
      [&] {
        if constexpr ((kD4Col[j] >> 5) == row)
          v += d4_contribution0<j>(yq);
      }(),
      ...);
  return v;
}
template <int i> inline void d4_initPair0(V *v, const int16_t *yq) {
  V a = d4_sparse0<2 * i>(yq, std::make_index_sequence<64>{});
  V b = d4_sparse0<2 * i + 1>(yq, std::make_index_sequence<64>{});
  v[2 * i] = a + b;
  v[2 * i + 1] = a - b;
}
template <size_t... i>
inline void d4_init_coset0(V *v, const int16_t *yq, std::index_sequence<i...>) {
  // i = 0..62 write v[0..125] (t[0..4031]), then i = 63 reads yq
  // (t[4032..4095]) before writing v[126..127]!
  (d4_initPair0<int(i)>(v, yq), ...);
  d4_initPair0<63>(v, yq);
}
#elif LANES == 16 && (defined(__x86_64__) || defined(_M_X64))
alignas(32) constexpr int16_t kWalsh16Row[16][16] = {
    {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
    {1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1},
    {1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1},
    {1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1},
    {1, 1, 1, 1, -1, -1, -1, -1, 1, 1, 1, 1, -1, -1, -1, -1},
    {1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1},
    {1, 1, -1, -1, -1, -1, 1, 1, 1, 1, -1, -1, -1, -1, 1, 1},
    {1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1, 1, -1},
    {1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1, -1, -1},
    {1, -1, 1, -1, 1, -1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1},
    {1, 1, -1, -1, 1, 1, -1, -1, -1, -1, 1, 1, -1, -1, 1, 1},
    {1, -1, -1, 1, 1, -1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1},
    {1, 1, 1, 1, -1, -1, -1, -1, -1, -1, -1, -1, 1, 1, 1, 1},
    {1, -1, 1, -1, -1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1},
    {1, 1, -1, -1, -1, -1, 1, 1, -1, -1, 1, 1, 1, 1, -1, -1},
    {1, -1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1, 1, -1, -1, 1},
};
template <int blk>
inline void init_d4_block64_avx2(V *dst, const int16_t *yq) {
  __m256i r0 = _mm256_setzero_si256(), r1 = r0, r2 = r0, r3 = r0;
  [&]<size_t... j>(std::index_sequence<j...>) {
    (
        [&] {
          if constexpr ((kD4Col[j] >> 6) == blk) {
            constexpr int lo4 = kD4Col[j] & 15;
            constexpr int mid2 = (kD4Col[j] >> 4) & 3;
            __m256i w = _mm256_mullo_epi16(
                _mm256_load_si256(
                    reinterpret_cast<const __m256i *>(kWalsh16Row[lo4])),
                _mm256_set1_epi16(yq[j]));
            r0 = _mm256_add_epi16(r0, w);
            if constexpr ((mid2 & 1) != 0)
              r1 = _mm256_sub_epi16(r1, w);
            else
              r1 = _mm256_add_epi16(r1, w);
            if constexpr ((mid2 & 2) != 0)
              r2 = _mm256_sub_epi16(r2, w);
            else
              r2 = _mm256_add_epi16(r2, w);
            if constexpr (__builtin_parity(mid2 & 3))
              r3 = _mm256_sub_epi16(r3, w);
            else
              r3 = _mm256_add_epi16(r3, w);
          }
        }(),
        ...);
  }(std::make_index_sequence<64>{});
  dst[0] = (V)r0;
  dst[1] = (V)r1;
  dst[2] = (V)r2;
  dst[3] = (V)r3;
}
template <size_t... blk>
inline void d4_init_coset0_avx2(V *v, const int16_t *yq,
                                std::index_sequence<blk...>) {
  (init_d4_block64_avx2<int(blk)>(v + 4 * blk, yq), ...);
  init_d4_block64_avx2<63>(v + 4 * 63, yq);
}
#endif

inline void transform_in_place(V *v) {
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
  radix4<64 / LANES>(v);
  radix4<256 / LANES>(v);
  radix4<1024 / LANES>(v);
}

inline caracal_score_t reduce_signed(V *v, int16_t *t) {
  V a = v[0], b = v[1], c = v[2], d = v[3];
  for (int i = 4; i < 4096 / LANES; i += 4) {
    a = maximum(a, v[i]);
    b = maximum(b, v[i + 1]);
    c = maximum(c, v[i + 2]);
    d = maximum(d, v[i + 3]);
  }
  int16_t best = hmax_vec(maximum(maximum(a, b), maximum(c, d)));
  int id = 0;
#if LANES == 32
  for (int i = 0; i < 128; i++) {
    unsigned mask =
        _mm512_cmpeq_epi16_mask((__m512i)v[i], _mm512_set1_epi16(best));
    if (mask) {
      id = 32 * i + __builtin_ctz(mask);
      break;
    }
  }
#elif LANES == 16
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
  int16_t next = hmax_vec(maximum(maximum(a, b), maximum(c, d)));
  t[id] = best;
  return {id, best, next, 0, 0, 0};
}

__attribute__((noinline)) void scan_coset_d4(int16_t *t, int q, int cmax, int &best,
                          int &next, int &win_id, int &win_st) {
  auto *v = reinterpret_cast<V *>(t);
  if (cmax <= next && cmax < best)
    return;

  auto scan_range = [&](int lo_inc, int hi_exc) {
#if LANES == 32
    int lo_reg = lo_inc, hi_reg = hi_exc;
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(lo_reg), "+r"(hi_reg));
#endif
    __m512i vlo = _mm512_set1_epi16(int16_t(lo_reg));
    __m512i vhi = _mm512_set1_epi16(int16_t(hi_reg));
    for (int i = 0; i < 128; ++i) {
      __m512i av = _mm512_abs_epi16((__m512i)v[i]);
      unsigned m =
          _mm512_cmpge_epi16_mask(av, vlo) & _mm512_cmplt_epi16_mask(av, vhi);
      while (m) {
        int bit = __builtin_ctz(m);
        m &= m - 1;
        int idx = 32 * i + bit;
        int sc = std::abs(int(t[idx]));
        if (sc > next || sc == best)
          updateD4Top(sc, idx, q, t[idx], best, next, win_id, win_st);
      }
    }
#elif LANES == 16
    int lo_m1 = lo_inc - 1, hi_reg = hi_exc;
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(lo_m1), "+r"(hi_reg));
#endif
    __m256i vlo = _mm256_set1_epi16(int16_t(lo_m1));
    __m256i vhi = _mm256_set1_epi16(int16_t(hi_reg));
    for (int i = 0; i < 256; ++i) {
      __m256i av = _mm256_abs_epi16((__m256i)v[i]);
      __m256i ok = _mm256_and_si256(_mm256_cmpgt_epi16(av, vlo),
                                    _mm256_cmpgt_epi16(vhi, av));
      unsigned m = unsigned(_mm256_movemask_epi8(ok));
      while (m) {
        int bit = __builtin_ctz(m) >> 1;
        m &= ~(3u << (2 * bit));
        int idx = 16 * i + bit;
        int sc = std::abs(int(t[idx]));
        if (sc > next || sc == best)
          updateD4Top(sc, idx, q, t[idx], best, next, win_id, win_st);
      }
    }
#else
    for (int i = 0; i < 4096 / LANES; ++i) {
      V av = abs_vec(v[i]);
      if (hmax_vec(av) < lo_inc)
        continue;
      for (int k = 0; k < LANES; ++k) {
        int idx = LANES * i + k;
        int sc = std::abs(int(t[idx]));
        if (sc >= lo_inc && sc < hi_exc && (sc > next || sc == best))
          updateD4Top(sc, idx, q, t[idx], best, next, win_id, win_st);
      }
    }
#endif
  };

  int thresh = (next < 0) ? 0 : ((best == next) ? best : (next + 1));
  int hi_th = (next < 0 && cmax > 8) ? ((3 * cmax) >> 2) : thresh;
  if (hi_th < thresh)
    hi_th = thresh;
  scan_range(hi_th, 32767);
  if (hi_th > thresh && (win_id < 0 || next < hi_th)) {
    int rem_lo = (next < 0) ? 0 : ((best == next) ? best : (next + 1));
    if (rem_lo < hi_th)
      scan_range(rem_lo, hi_th);
  }
}

struct Winner {
  alignas(8) int best = -1;
  alignas(8) int next = -1;
  alignas(8) int id = -1;
  alignas(8) int state = 0;
};
__attribute__((noinline)) void
run_d4_coset_core(int16_t *t, const int8_t *y, int q, Winner &top) {
  auto *v = reinterpret_cast<V *>(t);
  int cmax = 0;
#if LANES == 32
  uint64_t cm = kD4Coset[q];
  int16_t *yq = t + 4032;
  for (int j = 0; j < 64; ++j) {
    int v0 = y[j];
    yq[j] = int16_t(((cm >> j) & 1ULL) ? -v0 : v0);
  }
  d4_init_coset0(v, yq, std::make_index_sequence<63>{});
  radix4<64 / LANES>(v);
  radix4<256 / LANES>(v);
  cmax = radix4_last_cmax(v);
#elif LANES == 16 && (defined(__x86_64__) || defined(_M_X64))
  uint64_t cm = kD4Coset[q];
  int16_t *yq = t + 4032;
  for (int j = 0; j < 64; ++j) {
    int v0 = y[j];
    yq[j] = int16_t(((cm >> j) & 1ULL) ? -v0 : v0);
  }
  d4_init_coset0_avx2(v, yq, std::make_index_sequence<63>{});
  radix4<64 / LANES>(v);
  radix4<256 / LANES>(v);
  cmax = radix4_last_cmax(v);
#else
  seedD4Coset(t, y, q);
  for (int i = 0; i < 4096 / LANES; i++) {
    V a = pairwise<2>(pairwise<1>(v[i]));
    a = pairwise<4>(a);
#if LANES >= 16
    a = pairwise<8>(a);
#endif
    v[i] = a;
  }
#if LANES == 8
  for (int i = 0; i < 4096 / LANES; i += 2) {
    V a = v[i], b = v[i + 1];
    v[i] = a + b;
    v[i + 1] = a - b;
  }
#endif
  radix4<16 / LANES>(v);
  radix4<64 / LANES>(v);
  radix4<256 / LANES>(v);
  cmax = radix4_last_cmax(v);
#endif
  scan_coset_d4(t, q, cmax, top.best, top.next, top.id, top.state);
}
} // namespace

caracal_score_t KERNEL(int16_t *t, const int8_t *y) {
  auto *v = reinterpret_cast<V *>(t);
  if (y == kRawTransformTag) {
    transform_in_place(v);
    return {0, 0, 0, 0, 0, 0};
  }
  if (!y) {
    transform_in_place(v);
    return reduce_signed(v, t);
  }
  Winner w;
  for (int q = 0; q < 8; ++q)
    run_d4_coset_core(t, y, q, w);
  const auto [best, next, win_id, win_st] = w;
  return {win_id,
          best,
          next,
          win_st & 3,
          uint8_t((win_st >> 2) & 1),
          uint8_t((win_st >> 3) & 1)};
}
} // namespace caracal
