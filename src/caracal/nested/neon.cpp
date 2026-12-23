#if defined(__aarch64__) || defined(__ARM_NEON)
#include "code.hpp"
#include <arm_neon.h>
#define LANES 8
#define KERNEL neon
#include "vector.hpp"
namespace ms {
namespace {
inline void pairN(int16x8_t &x, int16x8_t &y) {
  int16x8_t a = x;
  x = vaddq_s16(x, y);
  y = vsubq_s16(a, y);
}
inline void radix4N(int16x8_t &a, int16x8_t &b, int16x8_t &c, int16x8_t &d) {
  pairN(a, b);
  pairN(c, d);
  pairN(a, c);
  pairN(b, d);
}
inline void radix8N(int16x8_t (&x)[8]) {
  for (int i = 0; i < 4; ++i)
    pairN(x[i], x[i + 4]);
  radix4N(x[0], x[1], x[2], x[3]);
  radix4N(x[4], x[5], x[6], x[7]);
}
} // namespace
__attribute__((noinline)) void broadcast128_neon(const int8_t *y, int16_t *p) {
  for (int r = 0; r < 64; ++r) {
    vst1q_s16(p + 8 * r,
              vmulq_n_s16(vld1q_s16(kMsSigns8[r]), int16_t(y[kMsPlanIx[r]])));
  }
}
__attribute__((noinline)) Coset coset128_neon(const int16_t *pixels, int16_t *work, int q) {
  int16_t *rows_mem = work;
  uint16_t *v = reinterpret_cast<uint16_t *>(work + 64 * 8);
  uint16_t *s = v + 8;
  uint16_t *ix_out = s + 8;

  uint16x8_t top = vdupq_n_u16(0), next = top, which = top;
  const uint16x8_t sign_bit = vdupq_n_u16(0x8000u);
  for (int seg = 0; seg < 8; ++seg) {
    uint64_t nmask = kMsNegMask64[(q << 3) | seg];
    for (int j = 0; j < 64; j += 8) {
      int16x8_t x[8];
      for (int i = 0; i < 8; ++i) {
        int16x8_t a = vld1q_s16(pixels + 8 * (i + j));
        x[i] = ((nmask >> (i + j)) & 1ULL) ? vnegq_s16(a) : a;
      }
      radix8N(x);
      for (int i = 0; i < 8; ++i)
        vst1q_s16(rows_mem + 8 * (i + j), x[i]);
    }
    for (int j = 0; j < 8; ++j) {
      int16x8_t x[8];
      for (int i = 0; i < 8; ++i)
        x[i] = vld1q_s16(rows_mem + 8 * (j + 8 * i));
      radix8N(x);
      for (int i = 0; i < 8; ++i) {
        uint16x8_t val = vreinterpretq_u16_s16(vabsq_s16(x[i]));
        uint16x8_t ix = vorrq_u16(vdupq_n_u16(uint16_t(seg * 512 + j + 8 * i)),
                                  vandq_u16(vreinterpretq_u16_s16(x[i]), sign_bit));
        uint16x8_t gt = vcgtq_u16(val, top);
        which = vbslq_u16(gt, ix, which);
        next = vmaxq_u16(next, vminq_u16(val, top));
        top = vmaxq_u16(val, top);
      }
    }
  }
  vst1q_u16(v, top);
  vst1q_u16(s, next);
  vst1q_u16(ix_out, which);
  Coset a{-1, -1, -1};
  for (int i = 0; i < 8; ++i) {
    if (int(v[i]) > a.best)
      a = {int(ix_out[i]) + 64 * i, int(v[i]), std::max(int(s[i]), a.best)};
    else
      a.next = std::max(a.next, int(v[i]));
  }
  return a;
}
} // namespace ms
#endif
