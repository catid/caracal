#pragma once
#include "caracal/caracal.h"
#include "d4_codebook.hpp"
#include <array>
namespace caracal {
// Legacy 12-row linear generators retained exclusively for CARACAL_ARRAY16 (4,096 IDs)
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

inline void seedD4Coset(int16_t *t, const int8_t *y, int q) {
  for (int i = 0; i < 4096; i++)
    t[i] = 0;
  uint64_t coset = kD4Coset[q];
  for (int j = 0; j < 64; j++)
    t[kD4Col[j]] += ((coset >> j) & 1ULL) ? -int(y[j]) : int(y[j]);
}

inline void updateD4Top(int sc, int idx12, int q, int16_t signed_val,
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
// Additionally, when out_raw_only != 0 (passed via y == reinterpret_cast<const int8_t*>(1)), performs
// raw in-place 4096-point FWHT without zeroing the winning lane!
inline const int8_t *const kRawTransformTag = reinterpret_cast<const int8_t *>(uintptr_t(1));

caracal_score_t fwht_scalar(int16_t *, const int8_t *);
caracal_score_t fwht_avx2(int16_t *, const int8_t *);
caracal_score_t fwht_avx512(int16_t *, const int8_t *);
caracal_score_t fwht_neon(int16_t *, const int8_t *);
caracal_score_t fwht_wasm_simd128(int16_t *, const int8_t *);
} // namespace caracal
