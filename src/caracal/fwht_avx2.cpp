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

namespace caracal::video {
template <int N> static void packed_luma(const caracal_image_t &v, uint8_t *dst) {
  const bool rgb = v.format == CARACAL_PIXFMT_RGB24 || v.format == CARACAL_PIXFMT_RGBA32;
  const int first = rgb ? 77 : 29, last = rgb ? 29 : 77;
  // End the second load exactly at the end of the group, even for RGB24.
  constexpr int s = 16 - 4 * N;
  const auto order = _mm256_setr_epi8(
      0,1,2,1, N,N+1,N+2,N+1, 2*N,2*N+1,2*N+2,2*N+1, 3*N,3*N+1,3*N+2,3*N+1,
      s,s+1,s+2,s+1, s+N,s+N+1,s+N+2,s+N+1, s+2*N,s+2*N+1,s+2*N+2,s+2*N+1, 16-N,17-N,18-N,17-N);
  // Split green between the two pairs. Each dot product is <= 128*255,
  // so maddubs never saturates. The biased sum fits an unsigned word.
  const auto weights = _mm256_set1_epi32(first | ((128 - first) << 8) |
                                         (last << 16) | ((128 - last) << 24));
  for (int y = 0; y < v.height; ++y, dst += v.width) {
    auto *p = v.data + y * v.stride_bytes;
    int x = 0;
    for (; x + 16 <= v.width; x += 16, p += 16 * N) {
      auto pairs = [&](const uint8_t *q) {
        auto lo = _mm_loadu_si128(reinterpret_cast<const __m128i *>(q));
        auto hi = _mm_loadu_si128(reinterpret_cast<const __m128i *>(q + 8 * N - 16));
        auto bytes = _mm256_shuffle_epi8(_mm256_set_m128i(hi, lo), order);
        return _mm256_maddubs_epi16(bytes, weights);
      };
      auto sum = _mm256_hadd_epi16(pairs(p), pairs(p + 8 * N));
      sum = _mm256_permute4x64_epi64(sum, 0xd8);
      auto gray = _mm256_srli_epi16(_mm256_add_epi16(sum, _mm256_set1_epi16(128)), 8);
      auto out = _mm_packus_epi16(_mm256_castsi256_si128(gray), _mm256_extracti128_si256(gray, 1));
      _mm_storeu_si128(reinterpret_cast<__m128i *>(dst + x), out);
    }
    for (; x < v.width; ++x, p += N)
      dst[x] = uint8_t((first * p[0] + 150 * p[1] + last * p[2] + 128) >> 8);
  }
}

void luma_avx2(const caracal_image_t &v, uint8_t *dst) {
  if (v.format == CARACAL_PIXFMT_RGB24 || v.format == CARACAL_PIXFMT_BGR24)
    packed_luma<3>(v, dst);
  else
    packed_luma<4>(v, dst);
}
} // namespace caracal::video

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

void data_blur_and_box_avx2(const uint8_t *gray, int w, int h, int stride,
                            float *sm_buf, float *lo_buf) noexcept {
  const __m256 v0625_256 = _mm256_castsi256_ps(_mm256_set1_epi32(0x3D800000));
  const __m128 v0625_128 = _mm256_castps256_ps128(v0625_256);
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
      const __m256 lo8 = _mm256_cvtepi32_ps(_mm256_cvtepu16_epi32(_mm256_castsi256_si128(tot)));
      const __m256 hi8 = _mm256_cvtepi32_ps(_mm256_cvtepu16_epi32(_mm256_extracti128_si256(tot, 1)));
      _mm256_storeu_ps(dst + x, _mm256_mul_ps(lo8, v0625_256));
      _mm256_storeu_ps(dst + x + 8, _mm256_mul_ps(hi8, v0625_256));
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
  for (int ly = 0; ly < lh; ++ly) {
    const float *p0 = sm_buf + static_cast<ptrdiff_t>(4 * ly) * w;
    const float *p1 = p0 + w;
    const float *p2 = p1 + w;
    const float *p3 = p2 + w;
    float *lrow = lo_buf + static_cast<ptrdiff_t>(ly) * lw;
    int lx = 0;
    for (; lx + 4 <= lw; lx += 4) {
      const __m256 va = _mm256_add_ps(
          _mm256_add_ps(_mm256_loadu_ps(p0 + 4 * lx), _mm256_loadu_ps(p1 + 4 * lx)),
          _mm256_add_ps(_mm256_loadu_ps(p2 + 4 * lx), _mm256_loadu_ps(p3 + 4 * lx)));
      const __m256 vb = _mm256_add_ps(
          _mm256_add_ps(_mm256_loadu_ps(p0 + 4 * lx + 8), _mm256_loadu_ps(p1 + 4 * lx + 8)),
          _mm256_add_ps(_mm256_loadu_ps(p2 + 4 * lx + 8), _mm256_loadu_ps(p3 + 4 * lx + 8)));
      const __m256 vh1 = _mm256_hadd_ps(va, vb);
      const __m256 vh2 = _mm256_hadd_ps(vh1, vh1);
      const __m128 out4 = _mm_mul_ps(
          _mm_unpacklo_ps(_mm256_castps256_ps128(vh2), _mm256_extractf128_ps(vh2, 1)),
          v0625_128);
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

void data_strip_extrema_avx2(const float *lo_row_m2, int lw, int count,
                             uint32_t ceil_bits, float *vmin, float *vmax,
                             float *mn5_out, float *mx5_out) noexcept {
  const __m256 vceil = _mm256_castsi256_ps(_mm256_set1_epi32(static_cast<int>(ceil_bits)));
  const __m256 v255  = _mm256_castsi256_ps(_mm256_set1_epi32(0x437F0000));
  const __m256 vzero = _mm256_setzero_ps();
  const float *r0 = lo_row_m2;
  const float *r1 = r0 + lw;
  const float *r2 = r1 + lw;
  const float *r3 = r2 + lw;
  const float *r4 = r3 + lw;
  const int n_vert = count + 4;
  int i = 0;
  for (; i + 8 <= n_vert; i += 8) {
    __m256 mn = v255, mx = vzero;
    const __m256 x0 = _mm256_loadu_ps(r0 + i);
    const __m256 m0 = _mm256_cmp_ps(x0, vceil, _CMP_LT_OQ);
    mn = _mm256_min_ps(mn, _mm256_blendv_ps(v255, x0, m0));
    mx = _mm256_max_ps(mx, _mm256_blendv_ps(vzero, x0, m0));

    const __m256 x1 = _mm256_loadu_ps(r1 + i);
    const __m256 m1 = _mm256_cmp_ps(x1, vceil, _CMP_LT_OQ);
    mn = _mm256_min_ps(mn, _mm256_blendv_ps(v255, x1, m1));
    mx = _mm256_max_ps(mx, _mm256_blendv_ps(vzero, x1, m1));

    const __m256 x2 = _mm256_loadu_ps(r2 + i);
    const __m256 m2 = _mm256_cmp_ps(x2, vceil, _CMP_LT_OQ);
    mn = _mm256_min_ps(mn, _mm256_blendv_ps(v255, x2, m2));
    mx = _mm256_max_ps(mx, _mm256_blendv_ps(vzero, x2, m2));

    const __m256 x3 = _mm256_loadu_ps(r3 + i);
    const __m256 m3 = _mm256_cmp_ps(x3, vceil, _CMP_LT_OQ);
    mn = _mm256_min_ps(mn, _mm256_blendv_ps(v255, x3, m3));
    mx = _mm256_max_ps(mx, _mm256_blendv_ps(vzero, x3, m3));

    const __m256 x4 = _mm256_loadu_ps(r4 + i);
    const __m256 m4 = _mm256_cmp_ps(x4, vceil, _CMP_LT_OQ);
    mn = _mm256_min_ps(mn, _mm256_blendv_ps(v255, x4, m4));
    mx = _mm256_max_ps(mx, _mm256_blendv_ps(vzero, x4, m4));

    _mm256_storeu_ps(vmin + i, mn);
    _mm256_storeu_ps(vmax + i, mx);
  }
  const __m128 vceil128 = _mm256_castps256_ps128(vceil);
  const __m128 v255_128 = _mm256_castps256_ps128(v255);
  const __m128 vz_128   = _mm256_castps256_ps128(vzero);
  for (; i < n_vert; ++i) {
    __m128 mn = v255_128, mx = vz_128;
    auto step1 = [&](const float *rp) {
      const __m128 x = _mm_load_ss(rp + i);
      const __m128 m = _mm_cmplt_ss(x, vceil128);
      mn = _mm_min_ss(mn, _mm_blendv_ps(v255_128, x, m));
      mx = _mm_max_ss(mx, _mm_blendv_ps(vz_128, x, m));
    };
    step1(r0); step1(r1); step1(r2); step1(r3); step1(r4);
    _mm_store_ss(vmin + i, mn);
    _mm_store_ss(vmax + i, mx);
  }

  i = 0;
  for (; i + 8 <= count; i += 8) {
    const __m256 mn01 = _mm256_min_ps(_mm256_loadu_ps(vmin + i), _mm256_loadu_ps(vmin + i + 1));
    const __m256 mn23 = _mm256_min_ps(_mm256_loadu_ps(vmin + i + 2), _mm256_loadu_ps(vmin + i + 3));
    _mm256_storeu_ps(mn5_out + i, _mm256_min_ps(_mm256_min_ps(mn01, mn23), _mm256_loadu_ps(vmin + i + 4)));

    const __m256 mx01 = _mm256_max_ps(_mm256_loadu_ps(vmax + i), _mm256_loadu_ps(vmax + i + 1));
    const __m256 mx23 = _mm256_max_ps(_mm256_loadu_ps(vmax + i + 2), _mm256_loadu_ps(vmax + i + 3));
    _mm256_storeu_ps(mx5_out + i, _mm256_max_ps(_mm256_max_ps(mx01, mx23), _mm256_loadu_ps(vmax + i + 4)));
  }
  for (; i < count; ++i) {
    const __m128 mn01 = _mm_min_ss(_mm_load_ss(vmin + i), _mm_load_ss(vmin + i + 1));
    const __m128 mn23 = _mm_min_ss(_mm_load_ss(vmin + i + 2), _mm_load_ss(vmin + i + 3));
    _mm_store_ss(mn5_out + i, _mm_min_ss(_mm_min_ss(mn01, mn23), _mm_load_ss(vmin + i + 4)));

    const __m128 mx01 = _mm_max_ss(_mm_load_ss(vmax + i), _mm_load_ss(vmax + i + 1));
    const __m128 mx23 = _mm_max_ss(_mm_load_ss(vmax + i + 2), _mm_load_ss(vmax + i + 3));
    _mm_store_ss(mx5_out + i, _mm_max_ss(_mm_max_ss(mx01, mx23), _mm_load_ss(vmax + i + 4)));
  }
}
// Integer shift-and-add. At most 8 x 16 x 255 per lattice element.
void video_add_avx2(int16_t *sum, uint16_t *mass, const int16_t *in, const uint16_t *weight, int n,
                    bool extend) noexcept {
  using V = __m256i;
  int i = 0;
  for (; i + 16 <= n; i += 16) {
    V w = _mm256_loadu_si256(reinterpret_cast<const V *>(weight + i));
    V v = _mm256_mullo_epi16(w, _mm256_loadu_si256(reinterpret_cast<const V *>(in + i)));
    if (extend) {
      v = _mm256_add_epi16(v, _mm256_loadu_si256(reinterpret_cast<const V *>(sum + i)));
      w = _mm256_add_epi16(w, _mm256_loadu_si256(reinterpret_cast<const V *>(mass + i)));
    }
    _mm256_storeu_si256(reinterpret_cast<V *>(sum + i), v);
    _mm256_storeu_si256(reinterpret_cast<V *>(mass + i), w);
  }
  for (; i < n; i++) {
    sum[i] = int16_t((extend ? sum[i] : 0) + weight[i] * in[i]);
    mass[i] = uint16_t((extend ? mass[i] : 0) + weight[i]);
  }
}

} // namespace caracal
#ifdef CARACAL_POP_AVX2_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX2_GCC
#pragma GCC pop_options
#endif
#endif
