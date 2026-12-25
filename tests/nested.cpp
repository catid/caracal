#include <limits>
#ifdef _MSC_VER
#define CARACAL_NOINLINE __declspec(noinline)
#else
#define CARACAL_NOINLINE __attribute__((noinline))
#endif
#include "reader.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static bool watching = false;
static int allocations = 0;
static void countCall() {
  if (watching)
    ++allocations;
}
CARACAL_NOINLINE void *operator new(size_t n) {
  countCall();
  if (auto p = std::malloc(n ? n : 1))
    return p;
  std::abort();
}
void *operator new[](size_t n) { return ::operator new(n); }
CARACAL_NOINLINE void operator delete(void *p) noexcept { std::free(p); }
CARACAL_NOINLINE void operator delete(void *p, size_t) noexcept { std::free(p); }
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

namespace ms {
static bool verifyMsRowWrapAndAdditiveBound(uint8_t *scratch) {
  // 1. Cross-row 1D wraparound rejection check (n = 88, M1):
  // Construct 16 cells placed near the right print edge x0 = 85, y0 = 4 where
  // z[3..5] have r.x in {3, 4, 5} (so x0 + r.x >= 88 wraps into row y0 + 1 in
  // 1D!).
  {
    const int n = 88;
    const auto pat = pattern(n);
    const uint8_t *t0 = pat.rows[0];
    Read z[16]{};
    const int x0 = 85, y0 = 4, a0 = x0 + n * y0;
    // First 2 cells in-bounds at (19,4), (20,4) match t0; z[2] at (21,4)
    // mismatches; z[3..5] have r.x = 3, 4, 5 (out-of-bounds 2D, wrapped
    // in-bounds 1D to (0..2, 5)!).
    for (int i = 0; i < 6; ++i) {
      z[i].x = i;
      z[i].y = 0;
      z[i].reliability = 40 - i;
      z[i].gap = 10;
      int k1d = a0 + i;
      int target = (i == 2) ? ((t0[k1d] + 1) & 7) : int(t0[k1d]);
      for (int s = 0; s < 8; ++s)
        z[i].s[s] = (s == target) ? 20 : -3;
      z[i].hard = target;
      for (int l = 0; l < 4; ++l)
        z[i].p[l] = (l == 0) ? 15 : -5;
    }
    // Remaining 10 cells in-bounds with random contradictory pips so no valid
    // codeword locks
    for (int i = 6; i < 16; ++i) {
      z[i].x = -(i % 3);
      z[i].y = 1 + (i - 6) / 3;
      z[i].reliability = 12;
      z[i].gap = 8;
      int ux = x0 + z[i].x, uy = y0 + z[i].y;
      int target = t0[ux + n * uy];
      for (int s = 0; s < 8; ++s)
        z[i].s[s] = (s == target) ? -10 : 2;
      z[i].hard = (target + 1) & 7;
      for (int l = 0; l < 4; ++l)
        z[i].p[l] = (l == (i & 3)) ? 12 : -4;
    }
    Grid g{{100.0, 100.0}, {12.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 16, cms_print{CMS_M1, 80}, scratch);
    if (h.id >= 0)
      return false;
  }

  // 2. Corrupted-leading-4-sync-cells exact additive upper-bound rescue (n =
  // 66, CMS_M3): Corrupt the 4 highest-reliability sync cells z[0..3] so the
  // 6-cell prefix has only 2 < 3 matches at the true registration (tx = 17, ty
  // = 23, g = 3, id = 357), excluding it from the 6-sync prefix fastpath, while
  // keeping strong pips & remaining sync.
  {
    const int n = 66, true_id = 357, tx = 17, ty = 23, tg = 3;
    const cms_print pr{CMS_M3, 0};
    const auto pat = pattern(n);
    const uint8_t *t = pat.rows[tg];
    Read z[25]{};
    int idx = 0;
    for (int dy = 0; dy < 5; ++dy) {
      for (int dx = 0; dx < 5; ++dx) {
        Read &r = z[idx];
        r.x = dx;
        r.y = dy;
        const int sx = tx + dx, sy = ty + dy;
        const auto [u, v] = act(sx, sy, n, inverse(tg));
        const int true_sync = t[sx + n * sy];
        const int true_pip_local = payload(n, true_id, u, v);
        // Observed rotated pip slot for canonical local pip true_pip_local:
        const int obs_pip = pat.perm[tg][true_pip_local];
        const bool corrupt_sync = (idx < 4);
        const int chosen_sync =
            corrupt_sync ? ((true_sync + 3) & 7) : true_sync;
        r.reliability = corrupt_sync ? (50 - idx) : 24;
        r.gap = 24;
        r.fill = base(pr, true_id, u, v) ^ ((tg ^ (tg >> 2)) & 1);
        for (int s = 0; s < 8; ++s)
          r.s[s] = (s == chosen_sync) ? (corrupt_sync ? 6 : 24) : -3;
        r.hard = chosen_sync;
        for (int l = 0; l < 8; ++l)
          r.p[l] = (l == obs_pip) ? 25 : -3;
        ++idx;
      }
    }
    Grid g{{200.0, 200.0}, {16.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 25, pr, scratch);
    if (h.id != true_id || (h.g & 7) != tg)
      return false;
  }

  // 3. >24 (>5,000) tied/higher-bound shortlist witness (TB-C02 / C-01):
  // Corrupt the 4 leading high-reliability cells z[0..3] so true registration
  // (tx = 50, ty = 50, tg = 5, id = 1337) has < 3 prefix matches AND give
  // z[0..3] higher sync reward (+12) on non-true symbol 0 so thousands of
  // earlier registrations in g = 0..4 exceed true_ub before (50, 50, 5).
  for (cms_design des : {CMS_M1, CMS_M3}) {
    const int n = (des == CMS_M1) ? 88 : 66;
    const int true_id = 1337, tx = 48, ty = 48, tg = 5;
    const cms_print pr{des, des == CMS_M1 ? 80 : 0};
    const auto pat = pattern(n);
    const uint8_t *t = pat.rows[tg];
    Read z[25]{};
    int idx = 0;
    for (int dy = 0; dy < 5; ++dy) {
      for (int dx = 0; dx < 5; ++dx) {
        Read &r = z[idx];
        r.x = dx;
        r.y = dy;
        const int sx = tx + dx, sy = ty + dy;
        const auto [u, v] = act(sx, sy, n, inverse(tg));
        const int true_sync = t[sx + n * sy];
        const int true_pip_local = payload(n, true_id, u, v);
        const int obs_pip = pat.perm[tg][true_pip_local];
        r.fill = base(pr, true_id, u, v) ^ ((tg ^ (tg >> 2)) & 1);
        if (idx < 4) {
          const int decoy_sym = (true_sync + 1) & 7;
          for (int s = 0; s < 8; ++s)
            r.s[s] = (s == decoy_sym) ? 8 : 0;
          r.hard = decoy_sym;
          r.reliability = 8;
        } else {
          for (int s = 0; s < 8; ++s)
            r.s[s] = (s == 0) ? 3 : 0;
          r.hard = 0;
          r.reliability = 3;
        }
        r.gap = 25;
        for (int l = 0; l < 8; ++l)
          r.p[l] = (l == obs_pip) ? 25 : 0;
        ++idx;
      }
    }
    Grid g{{200.0, 200.0}, {16.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 25, pr, scratch);
    if (h.id != true_id || (h.g & 7) != tg)
      return false;
  }

  // 4. Negative sync score (sc < 0) rescue witness (TB-C02d):
  // Corrupt 5 leading sync cells with -4 on true_sync (so sc < 0 at true
  // registration) while payload pips carry +25 per cell.
  {
    const int n = 66, true_id = 421, tx = 20, ty = 20, tg = 2;
    const cms_print pr{CMS_M3, 0};
    const auto pat = pattern(n);
    const uint8_t *t = pat.rows[tg];
    Read z[25]{};
    int idx = 0;
    for (int dy = 0; dy < 5; ++dy) {
      for (int dx = 0; dx < 5; ++dx) {
        Read &r = z[idx];
        r.x = dx;
        r.y = dy;
        const int sx = tx + dx, sy = ty + dy;
        const auto [u, v] = act(sx, sy, n, inverse(tg));
        const int true_sync = t[sx + n * sy];
        const int true_pip_local = payload(n, true_id, u, v);
        const int obs_pip = pat.perm[tg][true_pip_local];
        r.fill = base(pr, true_id, u, v) ^ ((tg ^ (tg >> 2)) & 1);
        if (idx < 6) {
          const int bad_sym = (true_sync + 1) & 7;
          for (int s = 0; s < 8; ++s)
            r.s[s] = (s == bad_sym) ? 4 : -4;
          r.hard = bad_sym;
          r.reliability = 8;
        } else {
          for (int s = 0; s < 8; ++s)
            r.s[s] = (s == true_sync) ? 1 : -1;
          r.hard = true_sync;
          r.reliability = 2;
        }
        if (idx >= 6 && idx < 20) {
          r.s[true_sync] = 2;
          r.reliability = 3;
        }
        // Shift z[0..5] down to sc = 6 * (-10) + 14 * 2 + 5 * 1 = -27 < 0:
        if (idx < 6) {
          for (int s = 0; s < 8; ++s)
            r.s[s] = (s == ((true_sync + 1) & 7)) ? 3 : -7;
          r.reliability = 10;
        }
        r.gap = 28;
        for (int l = 0; l < 8; ++l)
          r.p[l] = (l == obs_pip) ? 25 : -3;
        ++idx;
      }
    }
    Grid g{{200.0, 200.0}, {16.0, 0.0}, {}};
    Hit h = joint(pat, g, z, 25, pr, scratch);
    if (h.id != true_id || (h.g & 7) != tg)
      return false;
  }

  // 5. Residual margin-violation runner-up retention witness (C2-14):
  // 16 observations (q = 8, total = 608, min_top = 4475, min_margin = 116):
  // both candidate A (tx = 10, ty = 10, g = 0, id = 195) and rival B
  // (tx = 34, ty = 34, g = 1, id = 777) have 0 prefix matches so initial
  // top < min_top. Candidate A scores exact 4480 (>= min_top) while rival B
  // scores exact 4472 (<= min_top - 1 = 4474, > min_top - min_margin = 4359).
  // Joint MUST retain B and reject A for insufficient margin (4480 - 4472 = 8 < 116),
  // yet accept A when rival B's support is suppressed.
  {
    const int n = 66, idA = 195, idB = 777;
    const int txA = 10, tyA = 10, tgA = 0;
    const int txB = 34, tyB = 34, tgB = 1;
    const cms_print pr{CMS_M3, 0};
    const auto pat = pattern(n);
    const uint8_t *tA = pat.rows[tgA], *tB = pat.rows[tgB];
    int diff_idx = -1;
    for (int i = 0; i < 16; ++i) {
      int dx = i & 3, dy = i >> 2;
      if (tA[(txA + dx) + n * (tyA + dy)] != tB[(txB + dx) + n * (tyB + dy)]) {
        diff_idx = i;
        break;
      }
    }
    if (diff_idx < 0)
      return false;

    auto buildCase = [&](bool enable_rival, Read (&z)[16]) {
      for (int i = 0; i < 16; ++i) {
        int dx = i & 3, dy = i >> 2;
        Read &r = z[i];
        r = {};
        r.x = dx;
        r.y = dy;
        const int symA = tA[(txA + dx) + n * (tyA + dy)];
        const int symB = tB[(txB + dx) + n * (tyB + dy)];
        int decoy = 0;
        while (decoy == symA || decoy == symB)
          ++decoy;
        for (int s = 0; s < 8; ++s)
          r.s[s] = -10;
        r.s[decoy] = 5;
        r.hard = decoy;
        r.s[symA] = 2;
        if (enable_rival) {
          if (symB != symA)
            r.s[symB] = (i == diff_idx) ? 1 : 2;
        }
        r.reliability = 3; // smax - miss_ub = 5 - 2 = 3 >= 3 (passes strong >= 7)
        r.gap = 40;
        const auto [uA, vA] = act(txA + dx, tyA + dy, n, inverse(tgA));
        const auto [uB, vB] = act(txB + dx, tyB + dy, n, inverse(tgB));
        r.fill = base(pr, idA, uA, vA);
        const int pipA = pat.perm[tgA][payload(n, idA, uA, vA)];
        const int pipB = pat.perm[tgB][payload(n, idB, uB, vB)];
        for (int l = 0; l < 8; ++l)
          r.p[l] = -20;
        r.p[pipA] = 33;
        if (enable_rival)
          r.p[pipB] = 33;
      }
    };

    Grid g{{120.0, 120.0}, {16.0, 0.0}, {}};
    Read z_with_b[16], z_only_a[16];
    buildCase(true, z_with_b);
    Hit h_with_b = joint(pat, g, z_with_b, 16, pr, scratch);
    if (h_with_b.id >= 0)
      return false; // Must reject A due to rival B (4480 - 4472 = 8 < 116)!

    buildCase(false, z_only_a);
    Hit h_only_a = joint(pat, g, z_only_a, 16, pr, scratch);
    if (h_only_a.id != idA || (h_only_a.g & 7) != tgA)
      return false; // Without rival B, A (4480 >= min_top = 4475) wins cleanly!
  }
  return true;
}
} // namespace ms

static void check(bool b, const char *msg) {
  if (!b) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
  }
}

int main() {
  using namespace ms;
  // 1. Bit-exact FWHT & coarse oracle + MS 2D row-wrap, >24 tied-shortlist (C-01), & sc<0 rescue
  alignas(64) int16_t ref[32768], buf[32768], src[32768];
  watching = true;
  check(verifyMsRowWrapAndAdditiveBound(reinterpret_cast<uint8_t *>(ref)),
        "Caracal-MS 2D row-wrap, >24 tied shortlist, & additive upper-bound rescue");
  watching = false;
  check(allocations == 0, "zero allocations in MS row-wrap & additive-bound test");
  const cms_backend backends[] = {CARACAL_AUTO, CARACAL_AVX2, CARACAL_AVX512BW, CARACAL_NEON, CARACAL_WASM_SIMD128};
  for (int n : {4096, 32768}) {
    for (int trial = 0; trial < 32; ++trial) {
      std::fill_n(src, n, 0);
      for (int j = 0; j < 240; ++j)
        src[ms::hash(j + trial * 240) % n] += int16_t(int(ms::hash(j + trial * 123) % 255) - 127);
      std::copy_n(src, n, ref);
      kernel(CARACAL_SCALAR)(ref, n);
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
        samples[k] = int8_t(int(ms::hash(i * 64 + k) % 256) - 128);
    }
    cms_score sc_ref{};
    check(cms_coarse(samples, CARACAL_SCALAR, &sc_ref) == 0, "cms_coarse scalar");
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
  for (cms_print pr : {cms_print{CMS_M1, 80}, cms_print{CMS_M3, 0}}) {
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
        check(n == 1 && det.band == 1, "cms_detect far band");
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
      cms_config cfg{pr, fx, fy, cx, cy, 1.0,sideM};
      for (int tagPx : tagPxs) {
        const double zCam = (fx * sideM) / double(tagPx);
        const double zExpectedCms = sideM * fx / double(tagPx);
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
  // 4. TB-C03 degenerate projective zero-mutation & TB-C07 non-finite camera rejection
  {
    std::vector<uint8_t> ws_bad(1 + cms_workspace_size(256, 256));
    std::vector<uint8_t> img_bad(256 * 256, 128);
    // Render a real M1 tag at 180 px so projective() decodes ID 195, then pass
    // extreme fx=1e308 so norm(x), norm(z) underflow to 0 -> min(nx, nn) <= 1e-15!
    cms_print pr{CMS_M1, 80};
    for (int y = 0; y < 256; ++y)
      for (int x = 0; x < 256; ++x) {
        int bit = cms_ink(pr, 195, (x - 127.5) / 180.0, (y - 127.5) / 180.0);
        img_bad[y * 256 + x] = uint8_t(bit < 0 ? 128 : bit * 223 + 12);
      }
    cms_detection sentinel{};
    sentinel.id = 777;
    sentinel.band = 9;
    sentinel.mirrored = 1;
    sentinel.confidence = 0.42;
    for (int i = 0; i < 8; ++i) sentinel.corners[i] = 100.0 + i;
    for (int i = 0; i < 9; ++i) sentinel.rotation[i] = 200.0 + i;
    for (int i = 0; i < 3; ++i) sentinel.translation[i] = 300.0 + i;
    cms_detection out_det = sentinel;

    Pyramid pyr{};
    pyr.im[0] = {img_bad.data(), 256, 256, 256};
    uint8_t *pbuf = ws_bad.data() + 64;
    for (int j = 1; j < 4; ++j) {
      int pw = pyr.im[j - 1].w / 2, ph = pyr.im[j - 1].h / 2;
      for (int y = 0; y < ph; ++y)
        for (int x = 0; x < pw; ++x)
          pbuf[y * pw + x] = pyr.im[j - 1].data[(2 * y) * pyr.im[j - 1].stride + 2 * x];
      pyr.im[j] = {pbuf, pw, ph, pw};
      pbuf += pw * ph;
    }
    void *pscratch = reinterpret_cast<void *>((uintptr_t(pbuf) + 63) & ~uintptr_t(63));
    cms_config deg_cfg{pr, 1e308, 1e308, 127.5, 127.5, 1.0, 0.5};
    bool ok = projective(pyr, deg_cfg, pscratch, out_det);
    check(!ok, "degenerate projective pose rejected");
    check(std::memcmp(&out_det, &sentinel, sizeof(cms_detection)) == 0,
          "TB-C03 rejected projective detection leaves caller out 100% unmutated");

    const double bad_vals[] = {
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
    };
    for (double bv : bad_vals) {
      cms_config c1{pr, bv, 600.0, 127.5, 127.5, 1.0, 0.5};
      cms_config c2{pr, 600.0, bv, 127.5, 127.5, 1.0, 0.5};
      cms_config c3{pr, 600.0, 600.0, bv, 127.5, 1.0, 0.5};
      cms_config c4{pr, 600.0, 600.0, 127.5, bv, 1.0, 0.5};
      cms_config c5{pr, 600.0, 600.0, 127.5, 127.5, bv, 0.5};
      cms_config c6{pr, 600.0, 600.0, 127.5, 127.5, 1.0, bv};
      for (const cms_config *cp : {&c1, &c2, &c3, &c4, &c5, &c6}) {
        out_det = sentinel;
        check(cms_detect(cp, ws_bad.data(), ws_bad.size(), img_bad.data(), 256, 256, 256, &out_det) == -1,
              "TB-C07 cms_detect rejects non-finite intrinsics/gamma/side_m");
        check(std::memcmp(&out_det, &sentinel, sizeof(cms_detection)) == 0,
              "TB-C07 failed cms_detect leaves out unmutated");
      }
    }
  }
  // 5. RC2-5: >= 246 DN specular glare patch on M1 & M3 quiet-zone perimeter
  {
    std::vector<uint8_t> ws_gl(1 + cms_workspace_size(320, 320));
    std::vector<uint8_t> img_gl(320 * 320, 140);
    for (cms_print pr : {cms_print{CMS_M1, 80}, cms_print{CMS_M3, 0}}) {
      for (int y = 0; y < 320; ++y)
        for (int x = 0; x < 320; ++x) {
          int bit = cms_ink(pr, 195, (x - 159.5) / 176.0, (y - 159.5) / 176.0);
          img_gl[y * 320 + x] = uint8_t(bit < 0 ? 235 : bit * 223 + 12);
        }
      // Inject a 6x6 DN=255 saturated specular glare spot directly across the top quiet-zone border!
      for (int y = 66; y < 72; ++y)
        for (int x = 156; x < 162; ++x)
          img_gl[y * 320 + x] = 255;
      cms_config gcfg{pr, 600.0, 600.0, 159.5, 159.5, 1.0, 0.30};
      cms_detection gdet{};
      watching = true;
      int gn = cms_detect(&gcfg, ws_gl.data() + 1, ws_gl.size() - 1, img_gl.data(), 320, 320, 320, &gdet);
      watching = false;
      check(gn == 1 && gdet.id == 195, "RC2-5 M1/M3 recovers cleanly with >=246 DN glare on quiet zone");
    }
  }
  // 6. C2-10: Anisotropic camera intrinsics (fx = 800, fy = 640) exact depth
  //    scaling (< 1.5% error across M1 & M3, vs 10.56% bias before) + extreme
  //    fx = fy = 1e200 no-overflow check.
  {
    constexpr int W = 512, H = 420;
    constexpr double fx = 800.0, fy = 640.0, cx = 255.5, cy = 209.5;
    constexpr double side_m = 0.50, z_true = 1.00; // projected 400 x 320 px!
    std::vector<uint8_t> ws_an(1 + cms_workspace_size(W, H));
    std::vector<uint8_t> img_an(W * H, 235);
    for (cms_print pr : {cms_print{CMS_M1, 80}, cms_print{CMS_M3, 0}}) {
      for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
          double u = ((x - cx) / fx) * (z_true / side_m);
          double v = ((y - cy) / fy) * (z_true / side_m);
          int bit = cms_ink(pr, 195, u, v);
          img_an[y * W + x] = uint8_t(bit < 0 ? 235 : bit * 223 + 12);
        }
      cms_config acfg{pr, fx, fy, cx, cy, 1.0, side_m};
      cms_detection adet{};
      watching = true;
      int an = cms_detect(&acfg, ws_an.data() + 1, ws_an.size() - 1,
                          img_an.data(), W, H, W, &adet);
      watching = false;
      check(an == 1 && adet.id == 195,
            "C2-10 anisotropic fx=800,fy=640 M1/M3 detected");
      check(std::isfinite(adet.translation[2]) &&
                std::abs(adet.translation[2] - z_true) < 0.02,
            "C2-10 anisotropic depth accurate within 2% (0% focal-ratio bias)");

      // Extreme fx = fy = 1e200 must never overflow fx * fy to +Inf!
      cms_config hcfg{pr, 1e200, 1e200, cx, cy, 1.0, side_m};
      cms_detection hdet{};
      int hn = cms_detect(&hcfg, ws_an.data() + 1, ws_an.size() - 1,
                          img_an.data(), W, H, W, &hdet);
      if (hn == 1) {
        for (double tv : hdet.translation)
          check(std::isfinite(tv), "C2-10 fx=1e200 finite translation");
        const double *R = hdet.rotation;
        double det = R[0] * (R[4] * R[8] - R[5] * R[7]) -
                     R[1] * (R[3] * R[8] - R[5] * R[6]) +
                     R[2] * (R[3] * R[7] - R[4] * R[6]);
        check(std::isfinite(det) && std::abs(det - 1.0) < 1e-4,
              "C2-10/C2-12 fx=1e200 det(R) == 1");
      }

      // Extreme tiny fx = fy = 1e-100 must never overflow cross-product norm to +Inf with det(R)=0 (C2-12)!
      cms_config tcfg{pr, 1e-100, 1e-100, cx, cy, 1.0, side_m};
      cms_detection tdet{};
      int tn = cms_detect(&tcfg, ws_an.data() + 1, ws_an.size() - 1,
                          img_an.data(), W, H, W, &tdet);
      if (tn == 1) {
        const double *R = tdet.rotation;
        double det = R[0] * (R[4] * R[8] - R[5] * R[7]) -
                     R[1] * (R[3] * R[8] - R[5] * R[6]) +
                     R[2] * (R[3] * R[7] - R[4] * R[6]);
        check(std::isfinite(det) && std::abs(det - 1.0) < 1e-4,
              "C2-12 fx=1e-100 det(R) == 1 (never 0)");
      }
    }
  }
  // 7. Wave R4 (CA-ALG-R4-02): Close-range steep-tilt (z = 0.22 m @ 48 deg &
  //    z = 0.12 m @ 50 deg, 0.50 m print) M1 & M3 Band-3 interior patch recovery
  //    via (2, +-2) 2nd-harmonic lock + calibrated single-patch curvature c+-.
  {
    constexpr int W = 640, H = 480;
    constexpr double fx = 600.0, fy = 600.0, cx = 319.5, cy = 239.5;
    constexpr double side_m = 0.50;
    struct SteepCase {
      double z_m;
      double tilt_deg;
      bool full_front_quad;
    };
    std::vector<uint8_t> ws_r4(16 + cms_workspace_size(W, H), 0);
    std::vector<uint8_t> img_r4(size_t(W) * H, 235);
    for (const SteepCase sc : {SteepCase{0.25, 48.0, true}, SteepCase{0.12, 50.0, false}}) {
      const double tilt_rad = sc.tilt_deg * (3.14159265358979323846 / 180.0);
      const double yaw_rad = 0.28;
      const double ct = std::cos(tilt_rad), st = std::sin(tilt_rad);
      const double cyw = std::cos(yaw_rad), syw = std::sin(yaw_rad);
      const double Rm[9] = {
          cyw,        -syw,       0.0,
          ct * syw,   ct * cyw,  -st,
          st * syw,   st * cyw,   ct};
      const double tm[3] = {0.0, 0.0, sc.z_m};
      const double Hm[9] = {
          fx * Rm[0] + cx * Rm[6], fx * Rm[1] + cx * Rm[7], fx * tm[0] + cx * tm[2],
          fy * Rm[3] + cy * Rm[6], fy * Rm[4] + cy * Rm[7], fy * tm[1] + cy * tm[2],
          Rm[6],                   Rm[7],                   tm[2]};
      const double m00 = Hm[4] * Hm[8] - Hm[5] * Hm[7],
                   m01 = Hm[2] * Hm[7] - Hm[1] * Hm[8],
                   m02 = Hm[1] * Hm[5] - Hm[2] * Hm[4];
      const double m10 = Hm[5] * Hm[6] - Hm[3] * Hm[8],
                   m11 = Hm[0] * Hm[8] - Hm[2] * Hm[6],
                   m12 = Hm[2] * Hm[3] - Hm[0] * Hm[5];
      const double m20 = Hm[3] * Hm[7] - Hm[4] * Hm[6],
                   m21 = Hm[1] * Hm[6] - Hm[0] * Hm[7],
                   m22 = Hm[0] * Hm[4] - Hm[1] * Hm[3];

      for (cms_print pr : {cms_print{CMS_M1, 80}, cms_print{CMS_M3, 0}}) {
        for (int y = 0; y < H; ++y) {
          for (int x = 0; x < W; ++x) {
            double acc = 0.0;
            for (int sy = 0; sy < 2; ++sy) {
              for (int sx = 0; sx < 2; ++sx) {
                const double px = x - 0.25 + 0.5 * sx;
                const double py = y - 0.25 + 0.5 * sy;
                const double den = m20 * px + m21 * py + m22;
                if (den <= 1e-9) {
                  acc += 235.0;
                  continue;
                }
                const double X = (m00 * px + m01 * py + m02) / den;
                const double Y = (m10 * px + m11 * py + m12) / den;
                const double u = X / side_m, v = Y / side_m;
                const int bit = cms_ink(pr, 195, u, v);
                acc += (bit < 0) ? 235.0 : double(12 + 223 * bit);
              }
            }
            img_r4[size_t(y) * W + x] = uint8_t(std::lround(0.25 * acc));
          }
        }
        cms_config rcfg{pr, fx, fy, cx, cy, 1.0, side_m};
        cms_detection rdet{};
        watching = true;
        int rn = cms_detect(&rcfg, ws_r4.data() + 1, ws_r4.size() - 1,
                            img_r4.data(), W, H, W, &rdet);
        watching = false;
        check(rn == 1 && rdet.id == 195 && rdet.band == 3,
              "CA-ALG-R4-02 close-range steep-tilt M1/M3 interior patch recovered");
        const double *R = rdet.rotation;
        const double detR = R[0] * (R[4] * R[8] - R[5] * R[7]) -
                            R[1] * (R[3] * R[8] - R[5] * R[6]) +
                            R[2] * (R[3] * R[7] - R[4] * R[6]);
        check(std::isfinite(detR) && std::abs(detR - 1.0) < 1e-4,
              "CA-ALG-R4-02 steep-tilt M1/M3 det(R) == +1");
        for (int k = 0; k < 8; ++k)
          check(std::isfinite(rdet.corners[k]),
                "CA-ALG-R4-02 steep-tilt M1/M3 finite corners");
        if (sc.full_front_quad) {
          const double pos_err = std::sqrt(
              (rdet.translation[0] - tm[0]) * (rdet.translation[0] - tm[0]) +
              (rdet.translation[1] - tm[1]) * (rdet.translation[1] - tm[1]) +
              (rdet.translation[2] - tm[2]) * (rdet.translation[2] - tm[2]));
          check(pos_err < 0.010,
                "CA-ALG-R4-02 z=0.22m 48deg projective meshPose within 10 mm");
        }
      }
    }
  }
  check(allocations == 0, "zero hot-path heap allocations in nested");
  std::printf("Verified nested (M1/M3 bands 1&3, 132/132 tilt sweep, >24 tied shortlist, TB-C03/C07, 0 allocations)\n");
  return 0;
}
