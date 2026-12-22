#include "code.hpp"
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#include <cpuid.h>
#endif

namespace ms {
void avx2(int16_t *, int);
void avx512(int16_t *, int);
void neon(int16_t *, int);
void wasm_simd128(int16_t *, int);

void scalar(int16_t *t, int n) {
  for (int d = 1; d < n; d *= 2)
    for (int j = 0; j < n; j += 2 * d)
      for (int i = j; i < j + d; i++) {
        int a = t[i], b = t[i + d];
        t[i] = a + b;
        t[i + d] = a - b;
      }
}

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
namespace {
inline uint64_t ms_xgetbv0() {
  uint32_t eax = 0, edx = 0;
  __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(eax), "=d"(edx) : "c"(0));
  return (uint64_t(edx) << 32) | eax;
}
inline int ms_x86_simd_level() {
  unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
  if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx))
    return 0;
  if ((ecx & ((1u << 27) | (1u << 28))) != ((1u << 27) | (1u << 28)))
    return 0;
  uint64_t xcr0 = ms_xgetbv0();
  if ((xcr0 & 0x6ULL) != 0x6ULL)
    return 0;
  if (!__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx))
    return 0;
  bool has_avx2 = (ebx & (1u << 5)) != 0;
#if defined(__x86_64__) || defined(_M_X64)
  constexpr unsigned kAvx512Mask = (1u << 16) | (1u << 30) | (1u << 31);
  if ((xcr0 & 0xE6ULL) == 0xE6ULL && (ebx & kAvx512Mask) == kAvx512Mask)
    return 2;
#endif
  return has_avx2 ? 1 : 0;
}
} // namespace
#endif

Kernel kernel(cms_backend b) {
#if defined(__x86_64__) || defined(_M_X64)
  int lvl = (b == CMS_SCALAR) ? 0 : ms_x86_simd_level();
  if ((b == CMS_AUTO || b == CMS_AVX512BW) && lvl >= 2)
    return avx512;
  if ((b == CMS_AUTO || b == CMS_AVX2) && lvl >= 1)
    return avx2;
#elif defined(__i386__) || defined(_M_IX86)
  int lvl = (b == CMS_SCALAR) ? 0 : ms_x86_simd_level();
  if ((b == CMS_AUTO || b == CMS_AVX2) && lvl >= 1)
    return avx2;
#elif defined(__aarch64__) || defined(__ARM_NEON)
  if (b == CMS_AUTO || b == CMS_NEON)
    return neon;
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (b == CMS_AUTO || b == CMS_WASM_SIMD128)
    return wasm_simd128;
#endif
  return b == CMS_SCALAR || b == CMS_AUTO ? scalar : nullptr;
}
} // namespace ms

CARACAL_MS_EXPORT int cms_available(cms_backend b) {
  return ms::kernel(b) != nullptr;
}

namespace ms {
static Coset portable(const int8_t *y, int q, Kernel f) {
  alignas(64) int16_t t[4096]{};
  for (int j = 0; j < 64; j++) {
    int col = kMsColumn[j];
    t[col & 4095] = int16_t(__builtin_parity((col >> 12) & q) ? -int(y[j]) : y[j]);
  }
  f(t, 4096);
  Coset best{-1, -1, -1};
  for (int i = 0; i < 4096; i++) {
    int v = std::abs(int(t[i]));
    if (v > best.best)
      best = {i + (t[i] < 0 ? 32768 : 0), v, best.best};
    else
      best.next = std::max(best.next, v);
  }
  return best;
}

cms_score search(const int8_t *y, cms_backend b, unsigned mask, bool early,
                 int *visited) {
  auto f = kernel(b);
  [[maybe_unused]] alignas(64) int16_t buf_all[64 * 32 + 64 * 32 + 96];
#if defined(__x86_64__) || defined(_M_X64)
  if (f == avx512)
    broadcast512(y, buf_all);
#elif defined(__aarch64__) || defined(__ARM_NEON)
  if (f == neon)
    broadcast128_neon(y, buf_all);
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (f == wasm_simd128)
    broadcast128_wasm(y, buf_all);
#endif
  int peak = 0;
  for (int j = 0; j < 64; j++)
    peak = std::max(peak, std::abs(int(y[j])));
  cms_score a{-1, -1, -1};
  if (visited)
    *visited = 0;
  for (; mask; mask &= mask - 1) {
    int q = std::countr_zero(mask);
    if (visited)
      ++*visited;
    Coset t;
#if defined(__x86_64__) || defined(_M_X64)
    if (f == avx512)
      t = coset512(buf_all, buf_all + 64 * 32, q);
    else
#elif defined(__aarch64__) || defined(__ARM_NEON)
    if (f == neon)
      t = coset128_neon(buf_all, buf_all + 64 * 8, q);
    else
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
    if (f == wasm_simd128)
      t = coset128_wasm(buf_all, buf_all + 64 * 8, q);
    else
#endif
      t = portable(y, q, f);

    if (t.best > a.best)
      a = {ms_lut_lookup(t.index + (q << 12)), t.best, std::max(a.best, t.next)};
    else
      a.next = std::max(a.next, t.best);
    if (early && (mask & (mask - 1)) && a.best > 40 * peak) {
      a.next = std::max(a.next, 80 * peak - a.best);
      break;
    }
  }
  if (a.state < 0 || a.next >= a.best)
    a.state = -1;
  return a;
}
} // namespace ms

CARACAL_MS_EXPORT int cms_coarse(const int8_t *y, cms_backend b, cms_score *out) {
  if (!out || !y || !ms::kernel(b))
    return -1;
  *out = ms::search(y, b, 255, true);
  return 0;
}
