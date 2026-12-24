#include "fwht.hpp"
#include "../caracal_sc2.hpp"
#include "internal.hpp"
#include "nested/types.hpp"
#if defined(__x86_64__) || defined(__i386__)
#include <atomic>
#include <cpuid.h>
#endif
namespace caracal {
constexpr array<array<uint16_t, 64>, 3> columns = {
    frequencies(0), frequencies(1), frequencies(2)};
constexpr array<array<uint16_t, 64>, 2> gridFineColumns = {
    gridFineFrequencies(0), gridFineFrequencies(1)};
constexpr array<array<U, 8>, 2> gridFineCosetWords = {gridFineCosets(0),
                                                      gridFineCosets(1)};

U word(int id, int plane) {
  if (unsigned(id) >= kD4OrbitCount)
    return 0;
  if (plane == 0)
    return kD4Words[id];
  U v = 0;
  unsigned u15 = kD4IdU15[id];
  for (; u15; u15 &= u15 - 1)
    v ^= kGridFineRows[plane - 1][countr_zero(u15)];
  return v;
}

// GRID and ARRAY16 use four alternating corners plus one rim pip.
//   + 0 1 -
//   7 b b 2    b = coarse fill, rim index encodes two data bits and
//   6 b b 3    one sync bit. Only the selected pip inverts the fill.
//   - 5 4 +
int micro(int id, int x, int y, bool sheet) {
  int i = x / 4 + (sheet ? 16 : 8) * (y / 4);
  x %= 4;
  y %= 4;
  if ((x == 0 || x == 3) && (y == 0 || y == 3))
    return x == y;
  constexpr int slots[] = {-1, 0,  1,  -1, 7,  -1, -1, 2,
                           6,  -1, -1, 3,  -1, 5,  4,  -1};
  int p = (symbol(sheet, id, 3, i) < 0) * 4 +
          (symbol(sheet, id, 1, i) < 0) * 2 + (symbol(sheet, id, 2, i) < 0);
  return (symbol(sheet, id, 0, i) > 0) ^ (slots[x + 4 * y] == slot(p));
}

using Kernel = caracal_score_t (*)(int16_t *, const int8_t *);

#if defined(__x86_64__) || defined(__i386__)
namespace {
[[maybe_unused]] inline uint64_t xgetbv0() {
  uint32_t eax = 0, edx = 0;
  __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
  return (uint64_t(edx) << 32) | eax;
}
constexpr unsigned kCapAvx2 = 1u;
constexpr unsigned kCapAvx512 = 2u;
inline unsigned compute_x86_simd_caps() {
#if defined(__GLIBC__) && (defined(__GNUC__) || defined(__clang__))
  unsigned caps = __builtin_cpu_supports("avx2") ? kCapAvx2 : 0u;
#if defined(__x86_64__)
  if ((caps & kCapAvx2) && __builtin_cpu_supports("avx512f") &&
      __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl"))
    caps |= kCapAvx512;
#endif
  return caps;
#else
  unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
  if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx))
    return 0u;
  // OSXSAVE (bit 27) + AVX (bit 28)
  if ((ecx & ((1u << 27) | (1u << 28))) != ((1u << 27) | (1u << 28)))
    return 0u;
  uint64_t xcr0 = xgetbv0();
  if ((xcr0 & 0x6ULL) != 0x6ULL)
    return 0u;
  if (!__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx))
    return 0u;
  unsigned caps = ((ebx & (1u << 5)) != 0) ? kCapAvx2 : 0u;
#if defined(__x86_64__)
  // XCR0 ZMM state bits (5|6|7 = 0xE0) + AVX512F(16) + AVX512BW(30) +
  // AVX512VL(31), requiring AVX2 as well for 256-bit VEX ops inside AVX-512 TUs.
  constexpr unsigned kAvx512Mask = (1u << 16) | (1u << 30) | (1u << 31);
  if ((caps & kCapAvx2) && (xcr0 & 0xE6ULL) == 0xE6ULL &&
      (ebx & kAvx512Mask) == kAvx512Mask)
    caps |= kCapAvx512;
#endif
  return caps;
#endif
}
static_assert(std::atomic<int>::is_always_lock_free,
              "x86 atomic<int> must be lock-free");
constinit std::atomic<int> g_x86_simd_caps{-1};
inline unsigned x86_simd_caps() {
  int c = g_x86_simd_caps.load(std::memory_order_relaxed);
  if (c >= 0)
    return unsigned(c);
  unsigned computed = compute_x86_simd_caps();
  g_x86_simd_caps.store(int(computed), std::memory_order_relaxed);
  return computed;
}
} // namespace
#endif

static Kernel dispatch(caracal_backend_t b) {
#if defined(__x86_64__)
  unsigned caps = (b == CARACAL_SCALAR) ? 0u : x86_simd_caps();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX512BW) && (caps & kCapAvx512))
    return fwht_avx512;
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && (caps & kCapAvx2))
    return fwht_avx2;
#elif defined(__i386__)
  unsigned caps = (b == CARACAL_SCALAR) ? 0u : x86_simd_caps();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && (caps & kCapAvx2))
    return fwht_avx2;
#elif defined(__aarch64__) || defined(_M_ARM64)
  if (b == CARACAL_AUTO || b == CARACAL_NEON)
    return fwht_neon;
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (b == CARACAL_AUTO || b == CARACAL_WASM_SIMD128)
    return fwht_wasm_simd128;
#endif
  return b == CARACAL_AUTO || b == CARACAL_SCALAR ? fwht_scalar : nullptr;
}

caracal_score_t transform(int16_t *t, caracal_backend_t b) {
  auto fn = dispatch(b);
  return fn ? fn(t, nullptr) : caracal_score_t{-1, 0, 0, 0, 0, 0};
}

void transformRaw(int16_t *t, caracal_backend_t b) {
  auto fn = dispatch(b);
  if (fn)
    fn(t, kRawTransformTag);
}

using AsymKernel = caracal_score_t (*)(uint8_t *, const int8_t[8][64]);

static AsymKernel dispatchAsym(caracal_backend_t b) {
#if defined(__x86_64__)
  unsigned caps = (b == CARACAL_SCALAR) ? 0u : x86_simd_caps();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX512BW) && (caps & kCapAvx512))
    return fwht_asym_avx512;
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && (caps & kCapAvx2))
    return fwht_asym_avx2;
#elif defined(__i386__)
  unsigned caps = (b == CARACAL_SCALAR) ? 0u : x86_simd_caps();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && (caps & kCapAvx2))
    return fwht_asym_avx2;
#elif defined(__aarch64__) || defined(_M_ARM64)
  if (b == CARACAL_AUTO || b == CARACAL_NEON)
    return fwht_asym_neon;
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (b == CARACAL_AUTO || b == CARACAL_WASM_SIMD128)
    return fwht_asym_wasm_simd128;
#endif
  return b == CARACAL_AUTO || b == CARACAL_SCALAR ? fwht_asym_scalar : nullptr;
}

void initAsymD4Lut(uint8_t *asym_lut) {
#if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
  static_assert(kD4OrbitCount % 8 == 0,
                "SWAR 8x8 transpose assumes multiple of 8");
  auto transposeHalf = [&](int base_g, int half_shift) {
    uint8_t *d0 = asym_lut + size_t(base_g + 0) * kAsymD4Stride;
    uint8_t *d1 = asym_lut + size_t(base_g + 1) * kAsymD4Stride;
    uint8_t *d2 = asym_lut + size_t(base_g + 2) * kAsymD4Stride;
    uint8_t *d3 = asym_lut + size_t(base_g + 3) * kAsymD4Stride;
    uint8_t *d4 = asym_lut + size_t(base_g + 4) * kAsymD4Stride;
    uint8_t *d5 = asym_lut + size_t(base_g + 5) * kAsymD4Stride;
    uint8_t *d6 = asym_lut + size_t(base_g + 6) * kAsymD4Stride;
    uint8_t *d7 = asym_lut + size_t(base_g + 7) * kAsymD4Stride;

    auto spread8 = [&](uint64_t w) -> uint64_t {
      uint32_t u = uint32_t(w >> half_shift);
      return uint64_t(u & 0x0F0F0F0Fu) |
             (uint64_t((u >> 4) & 0x0F0F0F0Fu) << 32);
    };
    constexpr uint64_t m1 = 0x00FF00FF00FF00FFULL;
    constexpr uint64_t m2 = 0x0000FFFF0000FFFFULL;

    for (int id = 0; id < kD4OrbitCount; id += 8) {
      uint64_t x0 = spread8(kD4Words[id + 0]), x1 = spread8(kD4Words[id + 1]);
      uint64_t x2 = spread8(kD4Words[id + 2]), x3 = spread8(kD4Words[id + 3]);
      uint64_t x4 = spread8(kD4Words[id + 4]), x5 = spread8(kD4Words[id + 5]);
      uint64_t x6 = spread8(kD4Words[id + 6]), x7 = spread8(kD4Words[id + 7]);

      uint64_t t0 = (x0 & m1) | ((x1 & m1) << 8),
               t1 = ((x0 >> 8) & m1) | (x1 & ~m1);
      uint64_t t2 = (x2 & m1) | ((x3 & m1) << 8),
               t3 = ((x2 >> 8) & m1) | (x3 & ~m1);
      uint64_t t4 = (x4 & m1) | ((x5 & m1) << 8),
               t5 = ((x4 >> 8) & m1) | (x5 & ~m1);
      uint64_t t6 = (x6 & m1) | ((x7 & m1) << 8),
               t7 = ((x6 >> 8) & m1) | (x7 & ~m1);

      uint64_t u0 = (t0 & m2) | ((t2 & m2) << 16),
               u2 = ((t0 >> 16) & m2) | (t2 & ~m2);
      uint64_t u1 = (t1 & m2) | ((t3 & m2) << 16),
               u3 = ((t1 >> 16) & m2) | (t3 & ~m2);
      uint64_t u4 = (t4 & m2) | ((t6 & m2) << 16),
               u6 = ((t4 >> 16) & m2) | (t6 & ~m2);
      uint64_t u5 = (t5 & m2) | ((t7 & m2) << 16),
               u7 = ((t5 >> 16) & m2) | (t7 & ~m2);

      uint64_t y0 = (u0 & 0xFFFFFFFFULL) | (u4 << 32),
               y4 = (u0 >> 32) | (u4 & ~0xFFFFFFFFULL);
      uint64_t y1 = (u1 & 0xFFFFFFFFULL) | (u5 << 32),
               y5 = (u1 >> 32) | (u5 & ~0xFFFFFFFFULL);
      uint64_t y2 = (u2 & 0xFFFFFFFFULL) | (u6 << 32),
               y6 = (u2 >> 32) | (u6 & ~0xFFFFFFFFULL);
      uint64_t y3 = (u3 & 0xFFFFFFFFULL) | (u7 << 32),
               y7 = (u3 >> 32) | (u7 & ~0xFFFFFFFFULL);

      // Byte lanes 0..7 map to groups {0, 2, 4, 6, 1, 3, 5, 7}
      __builtin_memcpy(d0 + id, &y0, 8);
      __builtin_memcpy(d2 + id, &y1, 8);
      __builtin_memcpy(d4 + id, &y2, 8);
      __builtin_memcpy(d6 + id, &y3, 8);
      __builtin_memcpy(d1 + id, &y4, 8);
      __builtin_memcpy(d3 + id, &y5, 8);
      __builtin_memcpy(d5 + id, &y6, 8);
      __builtin_memcpy(d7 + id, &y7, 8);
    }
    for (uint8_t *d : {d0, d1, d2, d3, d4, d5, d6, d7})
      __builtin_memset(d + kD4OrbitCount, 0, kAsymD4Stride - kD4OrbitCount);
  };
  transposeHalf(0, 0);
  transposeHalf(8, 32);
#else
  for (int g = 0; g < 16; ++g) {
    uint8_t *dst = asym_lut + size_t(g) * kAsymD4Stride;
    const int shift = 4 * g;
    for (int id = 0; id < kD4OrbitCount; ++id)
      dst[id] = uint8_t((kD4Words[id] >> shift) & 0xFu);
    for (int id = kD4OrbitCount; id < kAsymD4Stride; ++id)
      dst[id] = 0;
  }
#endif
}

caracal_score_t scoreAsymD4(uint8_t *asym_ws, const int8_t y_orient[8][64],
                            caracal_backend_t b) {
  auto fn = dispatchAsym(b);
  return (fn && asym_ws) ? fn(asym_ws, y_orient)
                         : caracal_score_t{-1, -20000, -20000, 0, 0, 0};
}
} // namespace caracal

CARACAL_EXPORT int caracal_available(int b) {
  if (unsigned(b) > CARACAL_WASM_SIMD128)
    return 0;
  return caracal::dispatch(caracal_backend_t(b)) != nullptr;
}

CARACAL_EXPORT int caracal_score(const int8_t *y, int b, caracal_score_t *out) {
  if (unsigned(b) > CARACAL_WASM_SIMD128)
    return -1;
  auto fn = caracal::dispatch(caracal_backend_t(b));
  if (!fn || !out || !y)
    return -1;
  alignas(64) int16_t t[4096];
  *out = fn(t, y);
  return 0;
}

CARACAL_EXPORT double caracal_print_width(int p) {
  if (p == CARACAL_M1 || p == CARACAL_M3)
    return 11;
  if (p == CARACAL_SC2)
    return 16;
  return p == CARACAL_GRID      ? 11
         : p == CARACAL_ARRAY16 ? 16
         : p == CARACAL_FAR     ? 12
                                : 0;
}

CARACAL_EXPORT int caracal_ink(int p, int id, double w, double u, double v) {
  using namespace caracal;
  if (p == CARACAL_SC2)
    return sc2_ink(id, w, u, v);
  if (p == CARACAL_M1 || p == CARACAL_M3)
    return w == 0 || w == 11
               ? cms_ink({p == CARACAL_M1 ? CMS_M1 : CMS_M3, 0}, id, u, v)
               : -1;
  if (unsigned(p) > CARACAL_ARRAY16)
    return -1;
  auto l = layout(caracal_profile_t(p), w);
  if (!caracal_print_width(p) || id < 0 ||
      id >= maxIdCount(caracal_profile_t(p)) ||
      !(l.valid() && abs(u) <= .5 && abs(v) <= .5))
    return -1;
  u *= l.width;
  v *= l.width;
  double r = max(abs(u), abs(v));
  int half = l.cells() / 2;
  if (r > half)
    return r > l.edge;
  if (!l.grid)
    return sign(word(id), min(7, int(4 + u)) + 8 * min(7, int(4 + v))) > 0;
  int last = 8 * half - 1;
  return caracal::micro(id, min(last, int(4 * (half + u))),
                        min(last, int(4 * (half + v))), l.sheet);
}
