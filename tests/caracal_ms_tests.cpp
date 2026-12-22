#include "code.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C" int caracal_ms_abi_probe(void);
static bool watching = false;
static int allocations = 0;
static void countCall() {
  if (watching)
    ++allocations;
}
__attribute__((noinline)) void *operator new(size_t n) {
  countCall();
  if (auto p = std::malloc(n ? n : 1))
    return p;
  std::abort();
}
void *operator new[](size_t n) { return ::operator new(n); }
__attribute__((noinline)) void operator delete(void *p) noexcept { std::free(p); }
__attribute__((noinline)) void operator delete(void *p, size_t) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete[](void *p, size_t) noexcept { std::free(p); }
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) { countCall(); return __real_malloc(n); }
void *__wrap_calloc(size_t n, size_t m) { countCall(); return __real_calloc(n, m); }
void *__wrap_realloc(void *p, size_t n) { countCall(); return __real_realloc(p, n); }
void *__wrap_aligned_alloc(size_t a, size_t n) { countCall(); return __real_aligned_alloc(a, n); }
}
#endif

static void check(bool b, const char *msg) {
  if (!b) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
  }
}

int main() {
  using namespace ms;
  check(caracal_ms_abi_probe() == 1, "caracal_ms_abi_probe");

  // 1. Bit-exact FWHT & coarse oracle across all available backends
  alignas(64) int16_t ref[32768], buf[32768], src[32768];
  const cms_backend backends[] = {CMS_AUTO, CMS_AVX2, CMS_AVX512BW, CMS_NEON, CMS_WASM_SIMD128};
  for (int n : {4096, 32768}) {
    for (int trial = 0; trial < 32; ++trial) {
      std::fill_n(src, n, 0);
      for (int j = 0; j < 240; ++j)
        src[hash(j + trial * 240) % n] += int16_t(int(hash(j + trial * 123) % 255) - 127);
      std::copy_n(src, n, ref);
      kernel(CMS_SCALAR)(ref, n);
      for (cms_backend b : backends) {
        if (cms_available(b)) {
          std::copy_n(src, n, buf);
          kernel(b)(buf, n);
          check(std::memcmp(buf, ref, size_t(n) * 2) == 0, "FWHT bit-exact parity");
        }
      }
    }
  }

  for (int i = 0; i < 128; ++i) {
    int8_t samples[64];
    if (i == 0) {
      std::fill_n(samples, 64, 0);
    } else if (i <= 32) {
      int st = (i * 1799) % (ids * 16);
      U w = action(kMsRep[st / 16], st & 15);
      for (int k = 0; k < 64; ++k)
        samples[k] = (w >> k & 1) ? -110 : 110;
    } else {
      for (int k = 0; k < 64; ++k)
        samples[k] = int8_t(int(hash(i * 64 + k) % 256) - 128);
    }
    cms_score sc_ref{};
    check(cms_coarse(samples, CMS_SCALAR, &sc_ref) == 0, "cms_coarse scalar");
    if (i >= 1 && i <= 32) {
      int st = (i * 1799) % (ids * 16);
      check(sc_ref.state == st && sc_ref.best == 7040, "cms_coarse exact codeword");
    }
    for (cms_backend b : backends) {
      if (cms_available(b)) {
        cms_score sc{};
        watching = true;
        int rc = cms_coarse(samples, b, &sc);
        watching = false;
        check(rc == 0 && sc.state == sc_ref.state &&
              sc.best == sc_ref.best && sc.next == sc_ref.next,
              "cms_coarse SIMD bit-exact parity");
      }
    }
  }

  // 2. Zero-allocation full-frame M1 & M3 detection across far (band 1) and close (band 3) scales
  std::vector<uint8_t> ws(1 + cms_workspace_size(480, 480));
  std::vector<uint8_t> frame(480 * 480);
  for (cms_print pr : {cms_print{CMS_M1, 80}, cms_print{CMS_M2, 0}, cms_print{CMS_M3, 0}}) {
    cms_config cfg{pr, 600.0, 600.0, 239.5, 239.5, 1.0};
    for (int m : {0, 1, 2, 3}) {
      double px = m == 0 ? 0.0 : m == 1 ? 220.0 : m == 2 ? 2700.0 : 515.0;
      for (int y = 0; y < 480; ++y) {
        for (int x = 0; x < 480; ++x) {
          int bit = px ? cms_ink(pr, 195, (x - 239.5) / px, (y - 239.5) / px) : -1;
          frame[y * 480 + x] = uint8_t(bit < 0 ? 128 : bit * 223 + 12);
        }
      }
      cms_detection det{};
      watching = true;
      int n = cms_detect(&cfg, ws.data() + 1, ws.size() - 1, frame.data(), 480, 480, 480, &det);
      watching = false;
      check(n >= 0 && (!n || det.id == 195), "cms_detect id==195");
      if (m == 1)
        check(n == 1 && (triple(pr) ? (det.band == 1 || det.band == 2) : det.band == 1), "cms_detect far band");
      if (m == 2)
        check(n == 1 && det.band == 3, "cms_detect close band==3");
    }
  }
  check(allocations == 0, "zero hot-path heap allocations in caracal_ms");
  std::printf("Verified caracal_ms (M1/M2/M3 multi-scale bands 1&3, bit-exact SIMD, 0 allocations)\n");
  return 0;
}
