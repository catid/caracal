#pragma once
#include "caracal/caracal.h"
#include "d4_codebook.hpp"
#include <array>
namespace caracal {
// 12-row linear generators for CARACAL_ARRAY16 (4,096 IDs)
inline constexpr uint64_t generator[3][12] = {
    {0xb104a5361d3f0564ULL, 0xb484080f2dc12d11ULL, 0x97a4598e719a25e9ULL,
     0x3c308bbbddd10c3cULL, 0xe1ec976d78c0512eULL, 0xc6970c39e24ed563ULL,
     0x95669473ce2966a9ULL, 0x003c7e7e7e7e3c00ULL, 0x33a5d853ca1ba5ccULL,
     0xe5399b7e7ed99ca7ULL, 0x4eb992c663499d72ULL, 0x5a95509ff90aa95aULL},
    {0xb8f6c7af4aabff19ULL, 0x3eb62046de366edbULL, 0xb83b7c4c60cd9b98ULL,
     0xcfc1f413e795ff6dULL, 0x40e254e29b4ae82bULL, 0x80a855701c4adc32ULL,
     0x65bfe8e3768b5aebULL, 0xceafef8bf20981cfULL, 0x0676fb6812e84569ULL,
     0x9c81e2351a2e4db4ULL, 0x764f3e963e27b1feULL, 0xd115726df35b66d0ULL},
    {0xf1abba46cc43a20bULL, 0x8899aca27de128a1ULL, 0xce180bfdbaf6b6a1ULL,
     0x24cb974689dac1f0ULL, 0xde63d9a977554525ULL, 0x0ba025c24cda7ac9ULL,
     0x6e178f9bfe303cffULL, 0x505507e83a3d1ab6ULL, 0x5540509671ee9000ULL,
     0x6075a47c13378147ULL, 0x22c3eb0ba1042912ULL, 0xa93ab101cb7c2d3aULL},
};

constexpr std::array<uint16_t, 64> frequencies(int plane) {
  std::array<uint16_t, 64> a{};
  for (int j = 0; j < 64; j++)
    for (int b = 0; b < 12; b++)
      a[j] |= ((generator[plane][b] >> j) & 1) << b;
  return a;
}

constexpr std::array<uint16_t, 64> gridFineFrequencies(int plane12) {
  std::array<uint16_t, 64> a{};
  for (int j = 0; j < 64; j++)
    for (int b = 0; b < 12; b++)
      a[j] |= ((kGridFineRows[plane12][b] >> j) & 1) << b;
  return a;
}

constexpr std::array<uint64_t, 8> gridFineCosets(int plane12) {
  std::array<uint64_t, 8> c{};
  for (int q = 0; q < 8; ++q) {
    c[q] = ((q & 1) ? kGridFineRows[plane12][12] : 0ULL) ^
           ((q & 2) ? kGridFineRows[plane12][13] : 0ULL) ^
           ((q & 4) ? kGridFineRows[plane12][14] : 0ULL);
  }
  return c;
}

[[maybe_unused]] static inline void seedD4Coset(int16_t *t, const int8_t *y, int q) {
  for (int i = 0; i < 4096; i++)
    t[i] = 0;
  uint64_t coset = kD4Coset[q];
  for (int j = 0; j < 64; j++)
    t[kD4Col[j]] += ((coset >> j) & 1ULL) ? -int(y[j]) : int(y[j]);
}

[[maybe_unused]] static inline void updateD4Top(int sc, int idx12, int q, int16_t signed_val,
                        int &best, int &next, int &win_id, int &win_st) {
  uint16_t packed = kD4Lut[(q << 12) | idx12];
  if (packed == 0xFFFFu)
    return;
  if (signed_val < 0)
    packed ^= 8u;
  else if (signed_val == 0)
    packed &= ~uint16_t(8u);
  int cid = packed >> 4;
  int cst = packed & 15;
  if (sc > best ||
      (sc == best && (win_id < 0 || cid < win_id || (cid == win_id && cst < win_st)))) {
    if (win_id >= 0)
      next = best;
    best = sc;
    win_id = cid;
    win_st = cst;
  } else if (sc > next) {
    next = sc;
  }
}

// When y == nullptr: in-place 4096-point signed FWHT + top-2 signed scores (rot=0, mir=0, inv=0).
// Otherwise: 8-coset D4 x {+-1} 58,624-state ML scorer over 3,664 IDs (using t[4096] as scratch).
// Additionally, when y == kRawTransformTag, performs raw in-place 4096-point FWHT
// without zeroing the winning lane!
inline const int8_t *const kRawTransformTag = reinterpret_cast<const int8_t *>(uintptr_t(1));

caracal_score_t fwht_scalar(int16_t *, const int8_t *);
caracal_score_t fwht_avx2(int16_t *, const int8_t *);
caracal_score_t fwht_avx512(int16_t *, const int8_t *);
caracal_score_t fwht_neon(int16_t *, const int8_t *);
caracal_score_t fwht_wasm_simd128(int16_t *, const int8_t *);
// Workspace-synthesized 16x4 grouped nibble LUT for asymmetric erasure_mask scoring:
//   - Avoids +58.0 KiB (59,392 B table; 58.625 KiB / 60,032 B kAsymD4Bytes with SIMD scratch)
//     static .rodata / .wasm bloat by unpacking existing kD4Words[3664] once per frame into
//     caracal_workspace_t exclusively when erasure_mask is non-zero and D4-asymmetric.
//   - Each 64-bit canonical codeword is split into 16 4-bit groups g in 0..15:
//       nib(g, id) = (kD4Words[id] >> (4 * g)) & 0xF   (padded to 3712 = 58 * 64 lanes).
//   - Two-byte exact dot-product split (zero quantization of int8_t yc in [-128, +127]):
//       s_g(nib) in [-512, +512]  =>  u_g = uint16_t(int16_t(s_g))
//       lo_g = uint8_t(u_g & 0xFF) in [0, 255],  hi_g = int8_t(s_g >> 8) in [-2, +2].
//     Summing 16 signed hi_g values stays in [-32, +32] (fits in int8_t with 4x headroom!),
//     and recombining (int16_t(sum_hi) << 8) + uint16_t(sum_lo) recovers the exact 16-bit
//     correlation in [-8192, +8192] using only 2 byte-shuffles per group across all SIMD ISAs.
inline constexpr int kAsymD4Stride = 3712; // 58 * 64 (multiple of 64, 32, and 16)
inline constexpr size_t kAsymD4TableBytes = 16 * size_t(kAsymD4Stride);
inline constexpr size_t kAsymD4Bytes = kAsymD4TableBytes + 640; // +640 B aligned SIMD LUT/lane scratch (0 stack vector spills)

[[maybe_unused]] static inline void buildAsymGroupLuts(const int8_t *yc, uint8_t lut_lo[16][16],
                               uint8_t lut_hi[16][16]) {
  for (int g = 0; g < 16; ++g) {
    const int y0 = yc[4 * g + 0], y1 = yc[4 * g + 1],
              y2 = yc[4 * g + 2], y3 = yc[4 * g + 3];
    for (int nib = 0; nib < 16; ++nib) {
      const int s = ((nib & 1) ? -y0 : y0) + ((nib & 2) ? -y1 : y1) +
                    ((nib & 4) ? -y2 : y2) + ((nib & 8) ? -y3 : y3);
      const uint16_t u = uint16_t(int16_t(s));
      lut_lo[g][nib] = uint8_t(u & 0xFFu);
      lut_hi[g][nib] = uint8_t(int8_t(int16_t(s) >> 8));
    }
  }
}

[[maybe_unused]] static inline void updateAsymD4Top(int cid, int16_t val, int orient, int &best,
                            int &next, int &win_id, int &win_rot,
                            uint8_t &win_mir, uint8_t &win_inv) {
  // Widen int16_t -> int BEFORE negation so extreme negative sums never overflow.
  const int sc = int(val) < 0 ? -int(val) : int(val);
  const uint8_t cinv = uint8_t(val < 0);
  if (sc > best ||
      (sc == best &&
       (win_id < 0 || cid < win_id || (cid == win_id && cinv < win_inv)))) {
    if (win_id >= 0)
      next = best;
    best = sc;
    win_id = cid;
    win_rot = orient & 3;
    win_mir = uint8_t((orient >> 2) & 1);
    win_inv = cinv;
  } else if (sc > next) {
    next = sc;
  }
}

void initAsymD4Lut(uint8_t *asym_lut);
caracal_score_t scoreAsymD4(uint8_t *asym_ws,
                            const int8_t y_orient[8][64],
                            caracal_backend_t b = CARACAL_AUTO);

caracal_score_t fwht_asym_scalar(uint8_t *asym_ws, const int8_t y_orient[8][64]);
caracal_score_t fwht_asym_avx2(uint8_t *asym_ws, const int8_t y_orient[8][64]);
caracal_score_t fwht_asym_avx512(uint8_t *asym_ws, const int8_t y_orient[8][64]);
caracal_score_t fwht_asym_neon(uint8_t *asym_ws, const int8_t y_orient[8][64]);
caracal_score_t fwht_asym_wasm_simd128(uint8_t *asym_ws, const int8_t y_orient[8][64]);

void data_blur_and_box_neon(const uint8_t *gray, int w, int h, int stride,
                            float *sm_buf, float *lo_buf) noexcept;
void data_strip_extrema_neon(const float *lo_row_m2, int lw, int count,
                             uint32_t ceil_bits, float *vmin, float *vmax,
                             float *mn5_out, float *mx5_out) noexcept;
void data_blur_and_box_avx2(const uint8_t *gray, int w, int h, int stride,
                            float *sm_buf, float *lo_buf) noexcept;
void data_strip_extrema_avx2(const float *lo_row_m2, int lw, int count,
                             uint32_t ceil_bits, float *vmin, float *vmax,
                             float *mn5_out, float *mx5_out) noexcept;
void data_blur_and_box_avx512(const uint8_t *gray, int w, int h, int stride,
                              float *sm_buf, float *lo_buf) noexcept;
void data_strip_extrema_avx512(const float *lo_row_m2, int lw, int count,
                               uint32_t ceil_bits, float *vmin, float *vmax,
                               float *mn5_out, float *mx5_out) noexcept;
void data_blur_and_box_wasm_simd128(const uint8_t *gray, int w, int h,
                                    int stride, float *sm_buf,
                                    float *lo_buf) noexcept;
void data_strip_extrema_wasm_simd128(const float *lo_row_m2, int lw, int count,
                                     uint32_t ceil_bits, float *vmin,
                                     float *vmax, float *mn5_out,
                                     float *mx5_out) noexcept;
} // namespace caracal
