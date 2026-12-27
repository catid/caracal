#if defined(__aarch64__) || defined(_M_ARM64)
#include "parity.hpp"
#include <arm_neon.h>

namespace caracal::xr {
namespace {
using V = int16x8_t;
inline V load(const int16_t *p) { return vld1q_s16(p); }
inline void store(int16_t *p, V x) { vst1q_s16(p, x); }
inline V splat(int16_t x) { return vdupq_n_s16(x); }
inline V masked(V x, V y) { return vandq_s16(x, y); }
inline V add(V x, V y) { return vaddq_s16(x, y); }
inline V sub(V x, V y) { return vsubq_s16(x, y); }
inline V sat(V x, V y) { return vqaddq_s16(x, y); }
inline V minimum(V x, V y) { return vminq_s16(x, y); }
inline V even(V x, V y) { return vuzp1q_s16(x, y); }
inline V odd(V x, V y) { return vuzp2q_s16(x, y); }
inline int first(V x) { return vgetq_lane_s16(x, 0); }
#include "forward128.hpp"

void eliminate(Row *rows, int r, int p) {
  auto *base = reinterpret_cast<const uint8_t *>(rows + r);
  for (int i = 0; i < 168; ++i) {
    auto *dst = reinterpret_cast<uint8_t *>(rows + i);
    auto mask = vdupq_n_u8(uint8_t(0 - (rows[i].code.bit(p) & unsigned(i != r))));
    for (int j = 0; j < 64; j += 16)
      vst1q_u8(dst + j, veorq_u8(vld1q_u8(dst + j),
                                 vandq_u8(mask, vld1q_u8(base + j))));
  }
}

uint32_t distance(const Bits &v, const Weights &w) {
  const uint8_t table[16] = {1,2,4,8,16,32,64,128,1,2,4,8,16,32,64,128};
  auto bits = vld1q_u8(table);
  auto sum = vdupq_n_u16(0);
  for (int i = 0; i < 16; ++i) {
    unsigned x = unsigned(v.w[i / 4] >> (16 * (i % 4)));
    auto mask = vtstq_u8(vcombine_u8(vdup_n_u8(uint8_t(x)),
                                     vdup_n_u8(uint8_t(x >> 8))), bits);
    sum = vpadalq_u8(sum, vandq_u8(mask, vld1q_u8(w.value + i * 16)));
  }
  const auto *p = reinterpret_cast<const uint8_t *>(&v);
  auto count = vaddq_u8(vcntq_u8(vld1q_u8(p)), vcntq_u8(vld1q_u8(p + 16)));
  return (uint32_t(vaddlvq_u8(count)) << 16) + vaddlvq_u16(sum);
}
} // namespace
const Kernels neon{forward, eliminate, distance};
} // namespace caracal::xr
#endif
