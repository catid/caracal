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

void data_blur_and_box_avx512(const uint8_t *gray, int w, int h, int stride,
                              float *sm_buf, float *lo_buf) noexcept {
  const __m512 v0625_512 = _mm512_castsi512_ps(_mm512_set1_epi32(0x3D800000));
  const __m128 v0625_128 = _mm512_castps512_ps128(v0625_512);
  for (int y = 0; y < h; ++y) {
    const uint8_t *r0 = gray + static_cast<ptrdiff_t>(y > 0 ? y - 1 : 0) * stride;
    const uint8_t *r1 = gray + static_cast<ptrdiff_t>(y) * stride;
    const uint8_t *r2 = gray + static_cast<ptrdiff_t>(y + 1 < h ? y + 1 : h - 1) * stride;
    float *dst = sm_buf + static_cast<ptrdiff_t>(y) * w;
    _mm_store_ss(dst, _mm_cvtsi32_ss(_mm_setzero_ps(), int(r1[0])));
    int x = 1;
    for (; x + 16 <= w - 1; x += 16) {
      const __m256i a0 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r0 + x - 1)));
      const __m256i b0 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r0 + x)));
      const __m256i c0 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r0 + x + 1)));
      const __m256i s0 = _mm256_add_epi16(_mm256_add_epi16(a0, c0), _mm256_add_epi16(b0, b0));

      const __m256i a1 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r1 + x - 1)));
      const __m256i b1 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r1 + x)));
      const __m256i c1 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r1 + x + 1)));
      const __m256i s1 = _mm256_add_epi16(_mm256_add_epi16(a1, c1), _mm256_add_epi16(b1, b1));

      const __m256i a2 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r2 + x - 1)));
      const __m256i b2 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r2 + x)));
      const __m256i c2 = _mm256_cvtepu8_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i *>(r2 + x + 1)));
      const __m256i s2 = _mm256_add_epi16(_mm256_add_epi16(a2, c2), _mm256_add_epi16(b2, b2));

      const __m256i tot = _mm256_add_epi16(_mm256_add_epi16(s0, s2), _mm256_add_epi16(s1, s1));
      _mm512_storeu_ps(dst + x, _mm512_mul_ps(_mm512_cvtepi32_ps(_mm512_cvtepu16_epi32(tot)), v0625_512));
    }
    for (; x < w - 1; ++x) {
      const int s0 = int(r0[x - 1]) + 2 * int(r0[x]) + int(r0[x + 1]);
      const int s1 = int(r1[x - 1]) + 2 * int(r1[x]) + int(r1[x + 1]);
      const int s2 = int(r2[x - 1]) + 2 * int(r2[x]) + int(r2[x + 1]);
      _mm_store_ss(dst + x, _mm_mul_ss(_mm_cvtsi32_ss(_mm_setzero_ps(), s0 + 2 * s1 + s2), v0625_128));
    }
    _mm_store_ss(dst + w - 1, _mm_cvtsi32_ss(_mm_setzero_ps(), int(r1[w - 1])));
  }

  const int lw = w >> 2, lh = h >> 2;
  const __m512i vperm = _mm512_setr_epi32(0, 4, 8, 12, 0, 4, 8, 12, 0, 4, 8, 12, 0, 4, 8, 12);
  for (int ly = 0; ly < lh; ++ly) {
    const float *p0 = sm_buf + static_cast<ptrdiff_t>(4 * ly) * w;
    const float *p1 = p0 + w;
    const float *p2 = p1 + w;
    const float *p3 = p2 + w;
    float *lrow = lo_buf + static_cast<ptrdiff_t>(ly) * lw;
    int lx = 0;
    for (; lx + 4 <= lw; lx += 4) {
      const __m512 s = _mm512_add_ps(
          _mm512_add_ps(_mm512_loadu_ps(p0 + 4 * lx), _mm512_loadu_ps(p1 + 4 * lx)),
          _mm512_add_ps(_mm512_loadu_ps(p2 + 4 * lx), _mm512_loadu_ps(p3 + 4 * lx)));
      const __m512 p = _mm512_add_ps(s, _mm512_shuffle_ps(s, s, 0xB1));
      const __m512 q = _mm512_add_ps(p, _mm512_shuffle_ps(p, p, 0x4E));
      const __m128 out4 = _mm_mul_ps(_mm512_castps512_ps128(_mm512_permutexvar_ps(vperm, q)), v0625_128);
      _mm_storeu_ps(lrow + lx, out4);
    }
    for (; lx < lw; ++lx) {
      const __m128 s4 = _mm_add_ps(
          _mm_add_ps(_mm_loadu_ps(p0 + 4 * lx), _mm_loadu_ps(p1 + 4 * lx)),
          _mm_add_ps(_mm_loadu_ps(p2 + 4 * lx), _mm_loadu_ps(p3 + 4 * lx)));
      const __m128 p4 = _mm_add_ps(s4, _mm_shuffle_ps(s4, s4, 0xB1));
      const __m128 q4 = _mm_add_ss(p4, _mm_shuffle_ps(p4, p4, 0x4E));
      _mm_store_ss(lrow + lx, _mm_mul_ss(q4, v0625_128));
    }
  }
}

void data_strip_extrema_avx512(const float *lo_row_m2, int lw, int count,
                               uint32_t ceil_bits, float *vmin, float *vmax,
                               float *mn5_out, float *mx5_out) noexcept {
  const __m512 vceil = _mm512_castsi512_ps(_mm512_set1_epi32(static_cast<int>(ceil_bits)));
  const __m512 v255  = _mm512_castsi512_ps(_mm512_set1_epi32(0x437F0000));
  const __m512 vzero = _mm512_setzero_ps();
  const float *r0 = lo_row_m2;
  const float *r1 = r0 + lw;
  const float *r2 = r1 + lw;
  const float *r3 = r2 + lw;
  const float *r4 = r3 + lw;
  const int n_vert = count + 4;
  int i = 0;
  for (; i + 16 <= n_vert; i += 16) {
    __m512 mn = v255, mx = vzero;
    const __m512 x0 = _mm512_loadu_ps(r0 + i);
    const __mmask16 m0 = _mm512_cmp_ps_mask(x0, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m0, mn, x0);
    mx = _mm512_mask_max_ps(mx, m0, mx, x0);

    const __m512 x1 = _mm512_loadu_ps(r1 + i);
    const __mmask16 m1 = _mm512_cmp_ps_mask(x1, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m1, mn, x1);
    mx = _mm512_mask_max_ps(mx, m1, mx, x1);

    const __m512 x2 = _mm512_loadu_ps(r2 + i);
    const __mmask16 m2 = _mm512_cmp_ps_mask(x2, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m2, mn, x2);
    mx = _mm512_mask_max_ps(mx, m2, mx, x2);

    const __m512 x3 = _mm512_loadu_ps(r3 + i);
    const __mmask16 m3 = _mm512_cmp_ps_mask(x3, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m3, mn, x3);
    mx = _mm512_mask_max_ps(mx, m3, mx, x3);

    const __m512 x4 = _mm512_loadu_ps(r4 + i);
    const __mmask16 m4 = _mm512_cmp_ps_mask(x4, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m4, mn, x4);
    mx = _mm512_mask_max_ps(mx, m4, mx, x4);

    _mm512_storeu_ps(vmin + i, mn);
    _mm512_storeu_ps(vmax + i, mx);
  }
  if (i < n_vert) {
    const __mmask16 tm = static_cast<__mmask16>((1u << (n_vert - i)) - 1u);
    __m512 mn = v255, mx = vzero;
    const __m512 x0 = _mm512_maskz_loadu_ps(tm, r0 + i);
    const __mmask16 m0 = tm & _mm512_cmp_ps_mask(x0, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m0, mn, x0);
    mx = _mm512_mask_max_ps(mx, m0, mx, x0);

    const __m512 x1 = _mm512_maskz_loadu_ps(tm, r1 + i);
    const __mmask16 m1 = tm & _mm512_cmp_ps_mask(x1, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m1, mn, x1);
    mx = _mm512_mask_max_ps(mx, m1, mx, x1);

    const __m512 x2 = _mm512_maskz_loadu_ps(tm, r2 + i);
    const __mmask16 m2 = tm & _mm512_cmp_ps_mask(x2, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m2, mn, x2);
    mx = _mm512_mask_max_ps(mx, m2, mx, x2);

    const __m512 x3 = _mm512_maskz_loadu_ps(tm, r3 + i);
    const __mmask16 m3 = tm & _mm512_cmp_ps_mask(x3, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m3, mn, x3);
    mx = _mm512_mask_max_ps(mx, m3, mx, x3);

    const __m512 x4 = _mm512_maskz_loadu_ps(tm, r4 + i);
    const __mmask16 m4 = tm & _mm512_cmp_ps_mask(x4, vceil, _CMP_LT_OQ);
    mn = _mm512_mask_min_ps(mn, m4, mn, x4);
    mx = _mm512_mask_max_ps(mx, m4, mx, x4);

    _mm512_mask_storeu_ps(vmin + i, tm, mn);
    _mm512_mask_storeu_ps(vmax + i, tm, mx);
  }

  i = 0;
  for (; i + 16 <= count; i += 16) {
    const __m512 mn01 = _mm512_min_ps(_mm512_loadu_ps(vmin + i), _mm512_loadu_ps(vmin + i + 1));
    const __m512 mn23 = _mm512_min_ps(_mm512_loadu_ps(vmin + i + 2), _mm512_loadu_ps(vmin + i + 3));
    _mm512_storeu_ps(mn5_out + i, _mm512_min_ps(_mm512_min_ps(mn01, mn23), _mm512_loadu_ps(vmin + i + 4)));

    const __m512 mx01 = _mm512_max_ps(_mm512_loadu_ps(vmax + i), _mm512_loadu_ps(vmax + i + 1));
    const __m512 mx23 = _mm512_max_ps(_mm512_loadu_ps(vmax + i + 2), _mm512_loadu_ps(vmax + i + 3));
    _mm512_storeu_ps(mx5_out + i, _mm512_max_ps(_mm512_max_ps(mx01, mx23), _mm512_loadu_ps(vmax + i + 4)));
  }
  if (i < count) {
    const __mmask16 tc = static_cast<__mmask16>((1u << (count - i)) - 1u);
    const __m512 mn01 = _mm512_min_ps(_mm512_maskz_loadu_ps(tc, vmin + i), _mm512_maskz_loadu_ps(tc, vmin + i + 1));
    const __m512 mn23 = _mm512_min_ps(_mm512_maskz_loadu_ps(tc, vmin + i + 2), _mm512_maskz_loadu_ps(tc, vmin + i + 3));
    _mm512_mask_storeu_ps(mn5_out + i, tc, _mm512_min_ps(_mm512_min_ps(mn01, mn23), _mm512_maskz_loadu_ps(tc, vmin + i + 4)));

    const __m512 mx01 = _mm512_max_ps(_mm512_maskz_loadu_ps(tc, vmax + i), _mm512_maskz_loadu_ps(tc, vmax + i + 1));
    const __m512 mx23 = _mm512_max_ps(_mm512_maskz_loadu_ps(tc, vmax + i + 2), _mm512_maskz_loadu_ps(tc, vmax + i + 3));
    _mm512_mask_storeu_ps(mx5_out + i, tc, _mm512_max_ps(_mm512_max_ps(mx01, mx23), _mm512_maskz_loadu_ps(tc, vmax + i + 4)));
  }
}
// Integer shift-and-add. At most 8 x 16 x 255 per lattice element.
void video_add_avx512(int16_t *sum, uint16_t *mass, const int16_t *in, const uint16_t *weight, int n,
                      bool extend) noexcept {
  using V = __m512i;
  int i = 0;
  for (; i + 32 <= n; i += 32) {
    V w = _mm512_loadu_si512(reinterpret_cast<const V *>(weight + i));
    V v = _mm512_mullo_epi16(w, _mm512_loadu_si512(reinterpret_cast<const V *>(in + i)));
    if (extend) {
      v = _mm512_add_epi16(v, _mm512_loadu_si512(reinterpret_cast<const V *>(sum + i)));
      w = _mm512_add_epi16(w, _mm512_loadu_si512(reinterpret_cast<const V *>(mass + i)));
    }
    _mm512_storeu_si512(reinterpret_cast<V *>(sum + i), v);
    _mm512_storeu_si512(reinterpret_cast<V *>(mass + i), w);
  }
  if (i < n) {
    const __mmask32 m = (__mmask32)((1u << (n - i)) - 1);
    V w = _mm512_maskz_loadu_epi16(m, weight + i);
    V v = _mm512_mullo_epi16(w, _mm512_maskz_loadu_epi16(m, in + i));
    if (extend) {
      v = _mm512_add_epi16(v, _mm512_maskz_loadu_epi16(m, sum + i));
      w = _mm512_add_epi16(w, _mm512_maskz_loadu_epi16(m, mass + i));
    }
    _mm512_mask_storeu_epi16(sum + i, m, v);
    _mm512_mask_storeu_epi16(mass + i, m, w);
  }
}

} // namespace caracal
#ifdef CARACAL_POP_AVX512_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX512_GCC
#pragma GCC pop_options
#endif
#endif
