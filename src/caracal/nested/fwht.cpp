#include "code.hpp"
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

Kernel kernel(cms_backend b) {
  if (b == CARACAL_AUTO)
    b = caracal_active_backend(CARACAL_AUTO);
  if (!caracal_available(b))
    return nullptr;
#if defined(__x86_64__)
  if (b == CARACAL_AVX512BW)
    return avx512;
#endif
#if defined(__x86_64__) || defined(__i386__)
  if (b == CARACAL_AVX2)
    return avx2;
#elif defined(__aarch64__) || defined(_M_ARM64)
  if (b == CARACAL_AUTO || b == CARACAL_NEON)
    return neon;
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (b == CARACAL_AUTO || b == CARACAL_WASM_SIMD128)
    return wasm_simd128;
#endif
  return b == CARACAL_SCALAR || b == CARACAL_AUTO ? scalar : nullptr;
}
} // namespace ms

int cms_available(cms_backend b) { return ms::kernel(b) != nullptr; }

namespace ms {
static Coset portable(const int8_t *y, int q, Kernel f, int16_t *work) {
  auto t = work;
  std::fill_n(t, 4096, 0);
  for (int j = 0; j < 64; j++) {
    int col = kMsColumn[j];
    t[col & 4095] = int16_t(
        (std::popcount(unsigned((col >> 12) & q)) & 1) ? -int(y[j]) : y[j]);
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
  else if (f == avx2)
    broadcast256(y, buf_all);
#elif defined(__aarch64__) || defined(_M_ARM64)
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
    else if (f == avx2)
      t = coset256(buf_all, buf_all + 64 * 32, q);
    else
#elif defined(__aarch64__) || defined(_M_ARM64)
    if (f == neon)
      t = coset128_neon(buf_all, buf_all + 64 * 8, q);
    else
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
    if (f == wasm_simd128)
      t = coset128_wasm(buf_all, buf_all + 64 * 8, q);
    else
#endif
      t = portable(y, q, f, buf_all);

    if (t.best > a.best)
      a = {ms_lut_lookup(t.index + (q << 12)), t.best,
           std::max(a.best, t.next)};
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

int cms_coarse(const int8_t *y, cms_backend b, cms_score *out) {
  if (!out || !y || !ms::kernel(b))
    return -1;
  *out = ms::search(y, b, 255, true);
  return 0;
}
