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
  watching = true;
  check(verifyMsRowWrapAndAdditiveBound(), "Caracal-MS 2D row-wrap & additive upper-bound rescue");
  watching = false;
  check(allocations == 0, "zero allocations in MS row-wrap & additive-bound test");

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
  // 3. Deterministic mid-to-steep tilt sweep across M1 & M3 (multi-level quadfit regression)
  {
    constexpr int W = 640, H = 480;
    constexpr double fx = 600.0, fy = 600.0, cx = (W - 1) * 0.5, cy = (H - 1) * 0.5;
    constexpr double sideM = 0.30, cardHalf = 0.56;
    constexpr double kPi = 3.14159265358979323846;
    constexpr double psi = 12.0 * kPi / 180.0;
    const double cp = std::cos(psi), sp = std::sin(psi);
    std::vector<uint8_t> ws640(1 + cms_workspace_size(W, H));
    std::vector<uint8_t> bg(W * H), img(W * H);
    uint32_t rng = 0xCA4ACA1u;
    for (int y = 0; y < H; ++y) {
      double gy = double(y) / H;
      for (int x = 0; x < W; ++x) {
        double gx = double(x) / W;
        rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5;
        double vig = 1.0 - 0.24 * ((gx - 0.5) * (gx - 0.5) + (gy - 0.5) * (gy - 0.5)) * 2.2;
        int grain = int(rng & 7u) - 3;
        int base = int(std::lround((122.0 + 16.0 * gx - 10.0 * gy) * vig + grain));
        bg[y * W + x] = uint8_t(std::clamp(base, 24, 215));
      }
    }
    const cms_print designs[] = {{CMS_M1, 0}, {CMS_M3, 0}};
    const int tagPxs[] = {120, 160, 200, 220, 260, 320};
    const int tilts[] = {0, 15, 25, 30, 33, 35, 40, 45, 50, 60, 70};
    for (cms_print pr : designs) {
      cms_config cfg{pr, fx, fy, cx, cy, 1.0};
      for (int tagPx : tagPxs) {
        const double zCam = (fx * sideM) / double(tagPx);
        const double zExpectedCms = 0.5 * fx / double(tagPx);
        for (int tiltDeg : tilts) {
          const double theta = tiltDeg * kPi / 180.0;
          const double ct = std::cos(theta), st = std::sin(theta);
          const double rx0 = cp, rx1 = sp, rx2 = 0.0;
          const double ry0 = -sp * ct, ry1 = cp * ct, ry2 = st;
          const double rz0 = sp * st, rz1 = -cp * st, rz2 = ct;
          const double tDotRz = zCam * rz2;
          std::memcpy(img.data(), bg.data(), img.size());
          double minX = W - 1, maxX = 0, minY = H - 1, maxY = 0;
          const double cands[4][2] = {{-cardHalf, -cardHalf}, {cardHalf, -cardHalf},
                                      {cardHalf, cardHalf}, {-cardHalf, cardHalf}};
          for (auto &c : cands) {
            double X = (c[0] * rx0 + c[1] * ry0) * sideM;
            double Y = (c[0] * rx1 + c[1] * ry1) * sideM;
            double Z = zCam + (c[0] * rx2 + c[1] * ry2) * sideM;
            double sx = cx + fx * (X / Z), sy = cy + fy * (Y / Z);
            minX = std::min(minX, sx); maxX = std::max(maxX, sx);
            minY = std::min(minY, sy); maxY = std::max(maxY, sy);
          }
          int x0 = std::max(0, int(std::floor(minX - 3.0)));
          int x1 = std::min(W - 1, int(std::ceil(maxX + 3.0)));
          int y0 = std::max(0, int(std::floor(minY - 3.0)));
          int y1 = std::min(H - 1, int(std::ceil(maxY + 3.0)));
          for (int py = y0; py <= y1; ++py) {
            for (int px = x0; px <= x1; ++px) {
              int sum = 0, hits = 0;
              for (int sy = 0; sy < 2; ++sy) {
                double dy = (py + (sy ? 0.25 : -0.25) - cy) / fy;
                for (int sx = 0; sx < 2; ++sx) {
                  double dx = (px + (sx ? 0.25 : -0.25) - cx) / fx;
                  double denom = dx * rz0 + dy * rz1 + rz2;
                  if (denom <= 1e-5) continue;
                  double lam = tDotRz / denom;
                  double qx = lam * dx, qy = lam * dy, qz = lam - zCam;
                  double u = (qx * rx0 + qy * rx1 + qz * rx2) / sideM;
                  double v = (qx * ry0 + qy * ry1 + qz * ry2) / sideM;
                  if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
                    int bit = cms_ink(pr, 93, u, v);
                    if (bit < 0) continue;
                    sum += bit ? 232 : 16;
                    ++hits;
                  } else if (std::abs(u) <= cardHalf && std::abs(v) <= cardHalf) {
                    sum += 232;
                    ++hits;
                  }
                }
              }
              if (hits == 4)
                img[py * W + px] = uint8_t((sum + 2) >> 2);
              else if (hits > 0)
                img[py * W + px] = uint8_t((sum + (4 - hits) * img[py * W + px] + 2) >> 2);
            }
          }
          cms_detection det{};
          watching = true;
          int n = cms_detect(&cfg, ws640.data() + 1, ws640.size() - 1, img.data(), W, H, W, &det);
          watching = false;
          if (n != 1 || det.id != 93) {
            std::fprintf(stderr, "FAIL tilt sweep: design=%d tagPx=%d tilt=%d n=%d id=%d\n",
                         int(pr.design), tagPx, tiltDeg, n, det.id);
            std::exit(1);
          }
          double zRelErr = std::abs(det.translation[2] - zExpectedCms) / zExpectedCms;
          if (!std::isfinite(zRelErr) || zRelErr > 0.20) {
            std::fprintf(stderr, "FAIL tilt Z: design=%d tagPx=%d tilt=%d z=%.4f exp=%.4f err=%.3f\n",
                         int(pr.design), tagPx, tiltDeg, det.translation[2], zExpectedCms, zRelErr);
            std::exit(1);
          }
          if (tagPx >= 220 && (tiltDeg == 33 || tiltDeg == 40) && zRelErr > 0.03) {
            std::fprintf(stderr, "FAIL mid-tilt Z precision: design=%d tagPx=%d tilt=%d err=%.4f\n",
                         int(pr.design), tagPx, tiltDeg, zRelErr);
            std::exit(1);
          }
          const double *R = det.rotation;
          double detR = R[0] * (R[4] * R[8] - R[5] * R[7]) -
                        R[1] * (R[3] * R[8] - R[5] * R[6]) +
                        R[2] * (R[3] * R[7] - R[4] * R[6]);
          check(std::abs(detR - 1.0) < 1e-4, "tilt sweep det(R)==+1");
          for (int k = 0; k < 4; ++k) {
            check(std::isfinite(det.corners[2 * k]) && std::isfinite(det.corners[2 * k + 1]),
                  "tilt sweep finite corners");
          }
        }
      }
    }
  }
  check(allocations == 0, "zero hot-path heap allocations in caracal_ms");
  std::printf("Verified caracal_ms (M1/M2/M3 multi-scale bands 1&3, 132/132 tilt sweep, bit-exact SIMD, 0 allocations)\n");
  return 0;
}
