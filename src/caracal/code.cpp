#include "fwht.hpp"
#include "internal.hpp"
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
#include <cpuid.h>
#endif
namespace caracal {
constexpr array<array<uint16_t, 64>, 3> columns = {
    frequencies(0), frequencies(1), frequencies(2)};
constexpr array<array<uint16_t, 64>, 2> gridFineColumns = {
    gridFineFrequencies(0), gridFineFrequencies(1)};
constexpr array<array<U, 8>, 2> gridFineCosetWords = {
    gridFineCosets(0), gridFineCosets(1)};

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

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
namespace {
[[maybe_unused]] inline uint64_t xgetbv0() {
  uint32_t eax = 0, edx = 0;
  __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
  return (uint64_t(edx) << 32) | eax;
}
inline int x86_simd_level() {
#if defined(__GLIBC__) && (defined(__GNUC__) || defined(__clang__))
#if defined(__x86_64__) || defined(_M_X64)
  if (__builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl"))
    return 2;
#endif
  return __builtin_cpu_supports("avx2") ? 1 : 0;
#else
  unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
  if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx))
    return 0;
  // OSXSAVE (bit 27) + AVX (bit 28)
  if ((ecx & ((1u << 27) | (1u << 28))) != ((1u << 27) | (1u << 28)))
    return 0;
  uint64_t xcr0 = xgetbv0();
  if ((xcr0 & 0x6ULL) != 0x6ULL)
    return 0;
  if (!__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx))
    return 0;
  bool has_avx2 = (ebx & (1u << 5)) != 0;
#if defined(__x86_64__) || defined(_M_X64)
  // XCR0 ZMM state bits (5|6|7 = 0xE0) + AVX512F(16) + AVX512BW(30) + AVX512VL(31)
  constexpr unsigned kAvx512Mask = (1u << 16) | (1u << 30) | (1u << 31);
  if ((xcr0 & 0xE6ULL) == 0xE6ULL && (ebx & kAvx512Mask) == kAvx512Mask)
    return 2;
#endif
  return has_avx2 ? 1 : 0;
#endif
}
} // namespace
#endif

static Kernel dispatch(caracal_backend_t b) {
#if defined(__x86_64__) || defined(_M_X64)
  int lvl = (b == CARACAL_SCALAR) ? 0 : x86_simd_level();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX512BW) && lvl >= 2)
    return fwht_avx512;
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && lvl >= 1)
    return fwht_avx2;
#elif defined(__i386__)
  int lvl = (b == CARACAL_SCALAR) ? 0 : x86_simd_level();
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) && lvl >= 1)
    return fwht_avx2;
#elif defined(__aarch64__) || defined(__ARM_NEON)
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
} // namespace caracal

CARACAL_EXPORT int caracal_available(caracal_backend_t b) {
  return caracal::dispatch(b) != nullptr;
}

CARACAL_EXPORT int caracal_score(const int8_t *y, caracal_backend_t b,
                             caracal_score_t *out) {
  auto fn = caracal::dispatch(b);
  if (!fn || !out || !y)
    return -1;
  alignas(64) int16_t t[4096];
  *out = fn(t, y);
  return 0;
}

CARACAL_EXPORT double caracal_print_width(caracal_profile_t p) {
  return p == CARACAL_GRID      ? 11
         : p == CARACAL_ARRAY16 ? 16
         : p == CARACAL_FAR     ? 12
                                : 0;
}

CARACAL_EXPORT int caracal_ink(caracal_profile_t p, int id, double w, double u,
                           double v) {
  using namespace caracal;
  auto l = layout(p, w);
  if (!caracal_print_width(p) || id < 0 || id >= maxIdCount(p) ||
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
