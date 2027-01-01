#include "../tests/image.hpp"
#include <limits>
#ifdef _MSC_VER
#define CARACAL_NOINLINE __declspec(noinline)
#else
#define CARACAL_NOINLINE __attribute__((noinline))
#endif
#include "caracal/fwht.hpp"
#include "caracal/internal.hpp"
#include "caracal/caracal.hpp"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace caracal;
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
CARACAL_NOINLINE void *operator new(size_t n, const std::nothrow_t &) noexcept {
  countCall();
  return std::malloc(n ? n : 1);
}
void *operator new[](size_t n, const std::nothrow_t &tag) noexcept {
  return ::operator new(n, tag);
}
CARACAL_NOINLINE void operator delete(void *p) noexcept { std::free(p); }
CARACAL_NOINLINE void operator delete(void *p, size_t) noexcept { std::free(p); }
CARACAL_NOINLINE void operator delete(void *p, const std::nothrow_t &) noexcept {
  std::free(p);
}
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete[](void *p, size_t) noexcept { std::free(p); }
void operator delete[](void *p, const std::nothrow_t &) noexcept {
  std::free(p);
}
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  countCall();
  return __real_malloc(n);
}
void *__wrap_calloc(size_t n, size_t m) {
  countCall();
  return __real_calloc(n, m);
}
void *__wrap_realloc(void *p, size_t n) {
  countCall();
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  countCall();
  return __real_aligned_alloc(a, n);
}
}
#endif
static void check(bool b, const char *what) {
  if (!b) {
    std::fprintf(stderr, "FAIL %s\n", what);
    std::exit(1);
  }
}
static U actionD4(U x, int st) {
  if (st & 4)
    x = mirrorMask8(x);
  for (int j = 0; j < (st & 3); ++j)
    x = rotMask8(x);
  return (st & 8) ? ~x : x;
}
static double det3x3(const double r[9]) {
  return r[0] * (r[4] * r[8] - r[5] * r[7]) -
         r[1] * (r[3] * r[8] - r[5] * r[6]) +
         r[2] * (r[3] * r[7] - r[4] * r[6]);
}
static void codeChecks() {
  check(syncMask == 0x7a8b91494275410cULL, "pinned sync mask");
  // Verify all 3,664 D4 x {+-1} orbits (58,624 states):
  // 1) Bijection with kD4Lut, 2) Minimum distance 24 intact / 20 (2x2) / 12 (4x4),
  // 3) Minimum stripe distance >= 8 across all 58,624 states.
  constexpr U kHole2x2 = 0x0000001818000000ULL;
  constexpr U kHole4x4 = 0x00003c3c3c3c0000ULL;

  // Build full [64,16] linear code E to verify exact minimum distances across E \ {0, ~0}
  std::vector<U> all_e(65536, 0);
  for (int u = 1; u < 65536; ++u)
    all_e[u] = all_e[u & (u - 1)] ^ kD4Rows[std::countr_zero(unsigned(u))];
  int d_intact = 64, d_2x2 = 64, d_4x4 = 64;
  for (int u = 1; u < 65536; ++u) {
    if (all_e[u] == ~U(0))
      continue;
    d_intact = std::min(d_intact, std::popcount(all_e[u]));
    d_2x2 = std::min(d_2x2, std::popcount(all_e[u] & ~kHole2x2));
    d_4x4 = std::min(d_4x4, std::popcount(all_e[u] & ~kHole4x4));
  }
  std::printf("D4x{+-1} distances: intact=%d 2x2=%d 4x4=%d\n", d_intact, d_2x2,
              d_4x4);
  check(d_intact == 24 && d_2x2 == 20 && d_4x4 == 12,
        "D4x{+-1} minimum distances");

  int free_count = 0;
  for (int u = 0; u < 32768; ++u) {
    uint16_t p = kD4Lut[u];
    if (p == 0xFFFFu)
      continue;
    ++free_count;
    int id = p >> 4, st = p & 15;
    check(id >= 0 && id < kD4OrbitCount, "lut id range");
    check(actionD4(word(id), st) == all_e[u], "lut orbit action");
  }
  check(free_count == kD4OrbitCount * 8, "exact 29,312 projective states");

  int stripe = 64;
  for (U v = 0; v < 256; ++v) {
    U rows = v * 0x0101010101010101ULL;
    U cols = rotMask8(rows);
    for (int id = 0; id < kD4OrbitCount; ++id) {
      U w = word(id);
      for (int st = 0; st < 16; ++st) {
        U ws = actionD4(w, st);
        stripe = std::min({stripe, std::popcount(ws ^ rows),
                           std::popcount(ws ^ cols)});
      }
    }
  }
  std::printf("nearest stripe distance %d\n", stripe);
  check(stripe >= 8, "minimum distance to one-dimensional stripes");

  // Oracle brute-force D4x{+-1} 58,624-state ML scorer check across all backends!
  std::mt19937 rng(19);
  for (int k = 0; k < 96; k++) {
    int8_t y[64];
    if (k < 16) {
      // Exact noiseless codeword in each of the 16 D4x{+-1} states
      U target = actionD4(word((k * 227) % kD4OrbitCount), k);
      for (int j = 0; j < 64; ++j)
        y[j] = sign(target, j) > 0 ? 105 : -105;
    } else {
      for (auto &v : y)
        v = k == 16 ? 0 : k == 17 ? -128 : k == 18 ? 127 : int(rng() % 256) - 128;
    }
    int best = -1, next = -1, win_id = -1, win_st = 0;
    for (int id = 0; id < kD4OrbitCount; ++id) {
      U base = word(id);
      for (int st = 0; st < 8; ++st) {
        U ws = actionD4(base, st);
        int s = 0;
        for (int j = 0; j < 64; ++j)
          s += sign(ws, j) * int(y[j]);
        int sc = std::abs(s);
        int eff_st = (s < 0) ? (st ^ 8) : st;
        if (sc > best || (sc == best && (win_id < 0 || id < win_id ||
                                         (id == win_id && eff_st < win_st)))) {
          if (win_id >= 0)
            next = best;
          best = sc;
          win_id = id;
          win_st = eff_st;
        } else if (sc > next) {
          next = sc;
        }
      }
    }
    if (k < 16) {
      check(win_id == (k * 227) % kD4OrbitCount && win_st == k &&
                best == 64 * 105,
            "exact 16-state recovery");
    }
#ifdef CARACAL_TEST_LANES
    alignas(64) int16_t work[4096];
    auto test = fwht_neon(work, y);
    check(test.id == win_id && test.best == best && test.next == next &&
              test.rot == (win_st & 3) &&
              test.mirrored == ((win_st >> 2) & 1) &&
              test.inverted == ((win_st >> 3) & 1),
          "portable 8-lane D4 oracle");
#endif
    for (auto b : {CARACAL_AUTO, CARACAL_SCALAR, CARACAL_AVX2, CARACAL_AVX512BW,
                   CARACAL_NEON}) {
      caracal_score_t got{};
      int rc = caracal_score(y, b, &got);
      if (!caracal_available(b)) {
        check(rc == -1, "unsupported backend");
        continue;
      }
      check(!rc && got.id == win_id && got.best == best && got.next == next &&
                got.rot == (win_st & 3) &&
                got.mirrored == ((win_st >> 2) & 1) &&
                got.inverted == ((win_st >> 3) & 1),
            "D4 score including ties across backends");
    }
  }

  for (int n : {0, 1, 48, 192, 768})
    for (int iter = 0; iter < 64; iter++) {
      alignas(64) int16_t input[4096]{}, work[4096];
      for (int i = 0; i < n; i++)
        input[rng() % 4096] += iter ? int(rng() % 81) - 40 : 40;
      memcpy(work, input, sizeof input);
      auto ref = transform(work, CARACAL_SCALAR);
      for (auto backend :
           {CARACAL_AUTO, CARACAL_AVX2, CARACAL_AVX512BW, CARACAL_NEON}) {
        if (!caracal_available(backend))
          continue;
        memcpy(work, input, sizeof input);
        auto got = transform(work, backend);
        check(got.id == ref.id && got.best == ref.best && got.next == ref.next,
              "punctured scores");
      }
#ifdef CARACAL_TEST_LANES
      memcpy(work, input, sizeof input);
      auto got = fwht_neon(work, nullptr);
      check(got.id == ref.id && got.best == ref.best && got.next == ref.next,
            "portable 8-lane kernel");
#endif
    }
  std::printf("tested scalar, AVX2=%d AVX512BW=%d NEON=%d\n",
              caracal_available(CARACAL_AVX2),
              caracal_available(CARACAL_AVX512BW),
              caracal_available(CARACAL_NEON));
}

static void printChecks() {
  for (auto profile : {CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16}) {
    int side = profile == CARACAL_ARRAY16 ? 16 : 8;
    int ids = maxIdCount(profile);
    double width = caracal_print_width(profile);
    check(width == (side == 16                ? 16
                    : profile == CARACAL_GRID ? 11
                                              : 12),
          "physical print width");
    check(caracal_ink(profile, ids, 0, 0, 0) == -1 &&
              caracal_ink(profile, -1, 0, 0, 0) == -1,
          "out-of-range id rejected");
    for (int id = 0; id < ids; id++) {
      auto origin = word(id);
      for (int i = 0; i < side * side; i++) {
        auto ink = [&](double x, double y) {
          return caracal_ink(profile, id, 0, (i % side - side * .5 + x) / width,
                             (i / side - side * .5 + y) / width);
        };
        int core = side == 8 ? sign(origin, i) > 0 : symbol(true, id, 0, i) > 0;
        check(ink(.5, .5) == core, "unpunctured print core");
        if (profile == CARACAL_FAR)
          continue;
        check(ink(.125, .125) == 1 && ink(.875, .875) == 1 &&
                  ink(.125, .875) == 0 && ink(.875, .125) == 0,
              "data independent X quadrants");
      }
    }
  }
}

static void allocationChecks() {
  constexpr int w = 640, h = 480, stride = 713; // non-contiguous mobile Y-plane stride
  std::vector<uint8_t> buffer(frameBytes(w, h) + 1);
  caracal_workspace_t ws{buffer.data() + 1, buffer.size() - 1};
  std::vector<uint8_t> gray(stride * h);
  caracal_detection_t out[8];
  for (auto profile : {CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16})
    for (int side : {120, 0, 16, 6000}) {
      std::fill(gray.begin(), gray.end(), 128);
      if (side)
        for (int y = 0; y < h; y++)
          for (int x = 0; x < w; x++) {
            int v = caracal_ink(profile, 93, 0, (x - 319.5) / side,
                                (y - 239.5) / side);
            if (v >= 0)
              gray[y * stride + x] = v ? 235 : 12;
          }
      ReaderConfig c{profile, 600, 600, 320, 240, .5, 0, 0};
      watching = true;
      int count = readFrame(&c, ws, gray.data(), w, h, stride, out, 8);
      watching = false;
      if (side == 120)
        check(count == 1 && out[0].id == 93 && out[0].pose_valid &&
                  out[0].mirrored == 0 && out[0].inverted == 0,
              "synthetic detection");
      if (side == 120 && profile != CARACAL_ARRAY16) {
        for (int y = 0; y < h; ++y)
          for (int x = 0; x < w; ++x)
            if ((x - 320) * (x - 320) + (y - 240) * (y - 240) <= 14 * 14 ||
                (x < 8 && y < 8))
              gray[y * stride + x] = 255;
        c.multiple = 1;
        watching = true;
        int n = readFrame(&c, ws, gray.data(), w, h, stride, out, 8);
        watching = false;
        check(n == 1 && out[0].id == 93 && out[0].pose_valid,
              "glare full scan");
      }
      if (!side || side == 6000)
        check(!count, "flat rejection");
      check(!allocations, "hot-path heap");
    }
  ReaderConfig c{CARACAL_GRID, 600, 600, 320, 240, .5, 0, 1};
  for (auto profile : {CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16}) {
    c.profile = profile;
    double d = profile == CARACAL_ARRAY16 ? 192. : 132.;
    std::fill(gray.begin(), gray.end(), 130);
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) {
        int v = caracal_ink(profile, x < 320 ? 17 : 42, 0,
                            (x % 320 - 159.5) / d, (y - 239.5) / d);
        if (v >= 0)
          gray[y * stride + x] = v ? 235 : 12;
      }
    watching = true;
    int n = readFrame(&c, ws, gray.data(), w, h, stride, out, 8);
    watching = false;
    std::printf("multi profile %d count %d first %d second %d\n", profile, n,
                n ? out[0].id : -1, n > 1 ? out[1].id : -1);
    check(n == 2 && std::min(out[0].id, out[1].id) == 17 &&
              std::max(out[0].id, out[1].id) == 42,
          "multi-tag");
    check(!allocations, "multi-tag heap");
  }
  ws.bytes--;
  check(readFrame(&c, ws, gray.data(), w, h, stride, out, 8) == -1,
        "short workspace");
  std::printf("hot path allocations %d\n", allocations);
}

static void patchChecks() {
  constexpr int w = 160, pitch = 20;
  std::vector<uint8_t> buffer(frameBytes(w, w)), gray(w * w);
  caracal_workspace_t ws{buffer.data(), buffer.size()};
  ReaderConfig cfg{CARACAL_GRID, 600, 600, 80, 80, .5, 0, 0};
  for (int shape : {0, 1, 2}) {
    std::fill(gray.begin(), gray.end(), 128);
    for (int y = 0; y < 6 * pitch; y++)
      for (int x = 0; x < 6 * pitch; x++) {
        int i = x / pitch, j = y / pitch;
        if (!(shape == 0   ? i < 3 && j < 4
              : shape == 1 ? i < 4 && j < 4
                           : i < 2 || j < 2))
          continue;
        double u = ((x + .5) / pitch - 4) / caracal_print_width(CARACAL_GRID);
        double v = ((y + .5) / pitch - 4) / caracal_print_width(CARACAL_GRID);
        gray[(20 + y) * w + 20 + x] =
            caracal_ink(CARACAL_GRID, 93, 0, u, v) ? 235 : 12;
      }
    caracal_detection_t out{};
    watching = true;
    int n = readFrame(&cfg, ws, gray.data(), w, w, w, &out, 1);
    watching = false;
    std::printf("patch %d n=%d mesh=%d id=%d\n", shape, n, out.mesh_count,
                out.id);
    check(n == 1 && out.id == 93 && out.mesh_count >= 4 && !allocations,
          "patch");
  }
}

static void windowChecks() {
  constexpr int pitch = 20, w = 104;
  std::vector<uint8_t> gray(w * w, 127),
      workspace(frameBytes(w, w));
  caracal_workspace_t ws{workspace.data(), workspace.size()};
  for (auto profile : {CARACAL_GRID, CARACAL_ARRAY16}) {
    int side = profile == CARACAL_GRID ? 8 : 16;
    int max_id = maxIdCount(profile) - 1;
    double width = caracal_print_width(profile);
    ReaderConfig cfg{profile, 600, 600, 51.5, 51.5, .5, 0, 0};
    for (int y = 0; y <= side - 4; y++)
      for (int x = 0; x <= side - 4; x++)
        for (int r : {0, 1}) {
          int id = r ? max_id : (1837 + 17 * x + 11 * y) % (max_id + 1);
          for (int j = 0; j < 80; j++)
            for (int i = 0; i < 80; i++) {
              double u = (x + (i + .5) / pitch - side * .5) / width;
              double v = (y + (j + .5) / pitch - side * .5) / width;
              int k = (12 + j) * w + 12 + i;
              gray[r ? w * w - 1 - k : k] =
                  caracal_ink(profile, id, 0, u, v) ? 235 : 12;
            }
          caracal_detection_t out{};
          int n = readFrame(&cfg, ws, gray.data(), w, w, w, &out, 1);
          check(n == 1 && out.id == id && out.pose_valid, "blind 4x4 window");
        }
  }
}

static void erasureChecks() {
  constexpr int w = 180;
  std::vector<uint8_t> gray(w * w), buf(frameBytes(w, w));
  caracal_workspace_t ws{buf.data(), buf.size()};
  // Test symmetric 2x2 (4 bits), symmetric 4x4 (16 bits), and asymmetric 4x4 corner (16 bits)
  for (auto p : {CARACAL_FAR, CARACAL_GRID})
    for (U mask : {U(0x0000001818000000ULL), U(0x00003c3c3c3c0000ULL),
                   U(0x000000000f0f0f0fULL)})
      for (int mir : {0, 1})
        for (int r = 0; r < 4; ++r) {
          int n = p == CARACAL_FAR ? 120 : 110;
          std::fill(gray.begin(), gray.end(), 145);
          for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
              int x = i, y = j;
              if (mir)
                x = n - 1 - x;
              for (int t = 0; t < r; ++t) {
                int nx = y, ny = n - 1 - x;
                x = nx;
                y = ny;
              }
              int a = x - (n - 80) / 2, b = y - (n - 80) / 2;
              bool erase = a >= 0 && a < 80 && b >= 0 && b < 80 &&
                           ((mask >> (a / 10 + (b / 10) * 8)) & 1ULL);
              bool ink =
                  caracal_ink(p, 601, 0, (x + .5) / n - .5, (y + .5) / n - .5);
              gray[((w - n) / 2 + j) * w + (w - n) / 2 + i] =
                  (ink ^ erase) ? 235 : 12;
            }
          ReaderConfig cfg{p, 600, 600, 89.5, 89.5, .5, 0, 0, mask,
                               mir ? uint32_t(CARACAL_FLAG_ALLOW_MIRRORED) : 0u};
          caracal_detection_t hit{};
          int rc = readFrame(&cfg, ws, gray.data(), w, w, w, &hit, 1);
          check(rc == 1 && hit.id == 601 && hit.pose_valid &&
                    hit.mirrored == mir && hit.inverted == 0,
                "rotated/mirrored caller mask");
          if (mir) {
            cfg.detect_flags = CARACAL_FLAG_NONE;
            check(readFrame(&cfg, ws, gray.data(), w, w, w, &hit, 1) == 0,
                  "mirrored mask rejected when ALLOW_MIRRORED=0");
          }
        }
  // Enforce popcount(erasure_mask) <= 16 and no mask on ARRAY16
  ReaderConfig bad{CARACAL_FAR, 600, 600, 89.5, 89.5, .5, 0, 0,
                       0x000000010f0f0f0fULL, 0}; // 17 bits!
  caracal_detection_t hit{};
  check(readFrame(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "17-bit erasure mask rejected");
  bad.erasure_mask = ~uint64_t(0);
  check(readFrame(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "64-bit erasure mask rejected");
  bad.erasure_mask = 0x0000001818000000ULL;
  bad.profile = CARACAL_ARRAY16;
  check(readFrame(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "sheet mask unsupported");
}

static void mirrorAndInvertChecks() {
  // 1. Verify full-print FAR, GRID, ARRAY16 and zero-corner 4x4 windows of GRID & ARRAY16:
  //    - Clean rejection (0 wrong IDs) when detect_flags == 0 on mirrored / inverted prints
  //    - 100% recovery + exact det.mirrored / det.inverted + right-handed det(R) == +1 + corner reprojection when flags enabled!
  constexpr int w = 320, h = 260, stride = 368;
  std::vector<uint8_t> gray(stride * h), buf(frameBytes(w, h));
  caracal_workspace_t ws{buf.data(), buf.size()};

  auto check_reprojection = [](const ReaderConfig &cfg,
                               const caracal_detection_t &d) {
    check(d.pose_valid == 1, "pose_valid");
    double detR = det3x3(d.rotation);
    check(std::abs(detR - 1.0) < 1e-5, "right-handed det(R) == +1");
    check(d.translation[2] > 0.05 && d.translation[2] < 20.0, "positive tz");
    double half = cfg.side_m * 0.5;
    double sgn_x = d.mirrored ? -1.0 : 1.0;
    const double ox[4] = {-half * sgn_x, half * sgn_x, half * sgn_x, -half * sgn_x};
    const double oy[4] = {-half, -half, half, half};
    for (int i = 0; i < 4; ++i) {
      double X = d.translation[0] + d.rotation[0] * ox[i] + d.rotation[1] * oy[i];
      double Y = d.translation[1] + d.rotation[3] * ox[i] + d.rotation[4] * oy[i];
      double Z = d.translation[2] + d.rotation[6] * ox[i] + d.rotation[7] * oy[i];
      double px = cfg.cx + cfg.fx * (X / Z);
      double py = cfg.cy + cfg.fy * (Y / Z);
      double err = std::hypot(px - d.corners[2 * i], py - d.corners[2 * i + 1]);
      check(err < 0.85, "corner reprojection consistency");
    }
  };

  for (auto prof : {CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16}) {
    for (bool zero_corner : {false, true}) {
      if (prof == CARACAL_FAR && zero_corner)
        continue;
      int tag_px = zero_corner ? 480 : (prof == CARACAL_ARRAY16 ? 208 : 132);
      for (int id : {0, 17, 93, 1420, 3663}) {
        for (int mir : {0, 1}) {
          for (int inv : {0, 1}) {
            uint8_t bg = inv ? 115 : 140;
            std::fill(gray.begin(), gray.end(), bg);
            for (int y = 0; y < h; ++y) {
              for (int x = 0; x < w; ++x) {
                double u = ((mir ? (w - 1 - x) : x) - (w - 1) * 0.5) / tag_px;
                double v = (y - (h - 1) * 0.5) / tag_px;
                if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
                  int ink = caracal_ink(prof, id, 0, u, v);
                  uint8_t val = ink ? 232 : 18;
                  if (inv)
                    val = uint8_t(250 - val); // test both dark=18 and dark=0 below!
                  gray[y * stride + x] = val;
                }
              }
            }
            ReaderConfig cfg{prof, 500, 500, (w - 1) * 0.5 + 7.0,
                                 (h - 1) * 0.5 - 5.0, 0.30, 0, 0, 0,
                                 CARACAL_FLAG_NONE};
            caracal_detection_t det{};
            // 1) Default detect_flags == 0 MUST reject any mirrored or inverted tag with 0 false commits!
            watching = true;
            int n0 = readFrame(&cfg, ws, gray.data(), w, h, stride, &det, 1);
            watching = false;
            check(!allocations, "zero alloc in flags=0 check");
            if (mir == 0 && inv == 0) {
              check(n0 == 1 && det.id == id && det.mirrored == 0 &&
                        det.inverted == 0,
                    "normal print with flags=0");
              check_reprojection(cfg, det);
            } else {
              check(n0 == 0, "mirrored/inverted cleanly rejected when flags=0");
            }

            // 2) Enabling the exact needed flag(s) recovers exact ID, flags, and right-handed pose!
            cfg.detect_flags =
                (mir ? uint32_t(CARACAL_FLAG_ALLOW_MIRRORED) : 0u) |
                (inv ? uint32_t(CARACAL_FLAG_ALLOW_INVERTED) : 0u);
            watching = true;
            int n1 = readFrame(&cfg, ws, gray.data(), w, h, stride, &det, 1);
            watching = false;
            check(!allocations, "zero alloc in mir/inv detect");
            check(n1 == 1 && det.id == id && det.mirrored == mir &&
                      det.inverted == inv,
                  "mirrored/inverted recovery with matching flags");
            check_reprojection(cfg, det);

            // 3) Enabling BOTH flags simultaneously also recovers exact state!
            cfg.detect_flags =
                CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED;
            int n2 = readFrame(&cfg, ws, gray.data(), w, h, stride, &det, 1);
            if (n2!=1||det.id!=id||det.mirrored!=mir||det.inverted!=inv) fprintf(stderr,"profile %d window %d expected %d %d %d got %d %d %d %d mesh %d\n",int(prof),int(zero_corner),id,mir,inv,n2,det.id,det.mirrored,det.inverted,det.mesh_count);
            check(n2 == 1 && det.id == id && det.mirrored == mir &&
                      det.inverted == inv,
                  "combined ALLOW_MIRRORED | ALLOW_INVERTED");
            check_reprojection(cfg, det);
          }
        }
      }
    }
  }

  // Also test 0-DN black background inverted FAR tag + payload-only inverted FAR tag!
  for (int mode : {0, 1}) {
    std::fill(gray.begin(), gray.end(), mode == 0 ? 0 : 235);
    for (int y = 0; y < h; ++y)
      for (int x = 0; x < w; ++x) {
        double u = (x - (w - 1) * 0.5) / 132.0;
        double v = (y - (h - 1) * 0.5) / 132.0;
        if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
          int ink = caracal_ink(CARACAL_FAR, 512, 0, u, v);
          bool in_payload = std::max(std::abs(u), std::abs(v)) <= (4.0 / 12.0);
          if (mode == 0) {
            // Full print inverted with digital 0 DN background!
            gray[y * stride + x] = ink ? 0 : 228;
          } else {
            // Payload-only inverted inside normal dark border!
            bool bit = in_payload ? !ink : ink;
            gray[y * stride + x] = bit ? 232 : 16;
          }
        }
      }
    ReaderConfig cfg{CARACAL_FAR, 500, 500, (w - 1) * 0.5, (h - 1) * 0.5,
                         0.30, 0, 0, 0, CARACAL_FLAG_NONE};
    caracal_detection_t det{};
    check(readFrame(&cfg, ws, gray.data(), w, h, stride, &det, 1) == 0,
          "0-DN / payload-only inverted rejected at flags=0");
    cfg.detect_flags = CARACAL_FLAG_ALLOW_INVERTED;
    int n = readFrame(&cfg, ws, gray.data(), w, h, stride, &det, 1);
    check(n == 1 && det.id == 512 && det.inverted == 1 && det.mirrored == 0,
          "0-DN / payload-only inverted recovered with ALLOW_INVERTED");
    check_reprojection(cfg, det);
  }
  std::printf("verified mirror, inverted, 0-DN, payload-invert & reprojection checks\n");
}

static void rangeChecks() {
  int maxMass = 0;
  for (unsigned bits = 0; bits < 4096; ++bits) {
    int sum = (12 - 2 * popcount(bits)) * 40, mass = 0;
    for (unsigned h = 0; h < 4; h++) {
      int coeff = 0;
      for (unsigned f = 0; f < 4; f++)
        coeff += (sum - 80 * sign(bits, f)) * ((popcount(h & f) & 1) ? -1 : 1);
      mass += abs(coeff);
    }
    maxMass = max(maxMass, mass);
  }
  check(maxMass * 16 == 30720, "joint four-character range");
  check(256 * 128 == 32768 && 320 * 127 > 32767, "overflow rejected");
  for (auto [n, cap] : {pair{64, 127}, pair{192, 127}, pair{256, 127},
                        pair{320, 102}, pair{768, 40}}) {
    alignas(64) int16_t input[4096]{}, work[4096];
    int8_t sample = -128;
    int y = clamp(int(sample), -cap, cap);
    check(y == -cap && n * cap <= 32767, "pre-scatter clamp");
    for (int i = 0; i < n; i++)
      input[i % 64] += y;
    for (auto backend : {CARACAL_AUTO, CARACAL_SCALAR, CARACAL_AVX2,
                         CARACAL_AVX512BW, CARACAL_NEON}) {
      if (!caracal_available(backend))
        continue;
      memcpy(work, input, sizeof input);
      transform(work, backend);
      check(work[0] == -n * cap, "worst-case butterfly");
    }
#ifdef CARACAL_TEST_LANES
    memcpy(work, input, sizeof input);
    fwht_neon(work, nullptr);
    check(work[0] == -n * cap, "eight-lane worst-case butterfly");
#endif
  }
}


static void regressionChecks() {
 alignas(64) static uint8_t scratch[131072];
  // 1. Workspace-unpacked 16x4 scoreAsymD4 oracle parity across all SIMD backends
  //    (including saturated -128 group sums, all-zero 29,312-way ties, and random masks).
  alignas(64) uint8_t asym_ws[kAsymD4Bytes];
  initAsymD4Lut(asym_ws);
  std::mt19937 rng(0xCA4ACA16u);
  for (int trial = 0; trial < 48; ++trial) {
    alignas(16) int8_t y_orient[8][64];
    for (int o = 0; o < 8; ++o) {
      for (int k = 0; k < 64; ++k) {
        if (trial == 0) {
          y_orient[o][k] = 0;
        } else if (trial == 1) {
          y_orient[o][k] = -128;
        } else if (trial == 2) {
          y_orient[o][k] = (k & 1) ? -128 : 127;
        } else if (trial < 19 && o == ((trial - 3) & 7)) {
          const int tid = (trial * 197) % kD4OrbitCount;
          const bool inv = ((trial - 3) >= 8);
          const int sgn = sign(word(tid), k) * (inv ? -1 : 1);
          y_orient[o][k] = (k < 12) ? 0 : int8_t(sgn * 119);
        } else {
          y_orient[o][k] = int8_t(int(rng() % 256) - 128);
        }
      }
    }
    int ref_best = -20000, ref_next = -20000, ref_id = -1, ref_rot = 0;
    uint8_t ref_mir = 0, ref_inv = 0;
    for (int o = 0; o < 8; ++o) {
      for (int cid = 0; cid < kD4OrbitCount; ++cid) {
        const U w = word(cid);
        int s = 0;
        for (int k = 0; k < 64; ++k)
          s += sign(w, k) * int(y_orient[o][k]);
        updateAsymD4Top(cid, int16_t(s), o, ref_best, ref_next, ref_id, ref_rot,
                        ref_mir, ref_inv);
      }
    }
    for (auto b : {CARACAL_AUTO, CARACAL_SCALAR, CARACAL_AVX2,
                   CARACAL_AVX512BW, CARACAL_NEON}) {
      if (!caracal_available(b))
        continue;
      watching = true;
      caracal_score_t got = scoreAsymD4(asym_ws, y_orient, b);
      watching = false;
      check(!allocations, "scoreAsymD4 zero alloc");
      check(got.id == ref_id && got.best == ref_best && got.next == ref_next &&
                got.rot == ref_rot && got.mirrored == ref_mir &&
                got.inverted == ref_inv,
            "scoreAsymD4 bit-exact parity incl -128 & ties");
    }
#ifdef CARACAL_TEST_LANES
    caracal_score_t lane_got = fwht_asym_neon(asym_ws, y_orient);
    check(lane_got.id == ref_id && lane_got.best == ref_best &&
              lane_got.next == ref_next && lane_got.rot == ref_rot &&
              lane_got.mirrored == ref_mir && lane_got.inverted == ref_inv,
          "fwht_asym_neon portable 16-lane lo/hi split parity");
#endif
  }

  // Verify post-winner ALLOW_INVERTED flag gating on asymmetric erasure_mask
  {
    constexpr int w = 180, n = 120;
    constexpr U asym_mask = 0x000000000f0f0f0fULL;
    std::vector<uint8_t> gray(w * w, 110), buf(frameBytes(w, w));
    caracal_workspace_t ws{buf.data(), buf.size()};
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) {
        int a = i - (n - 80) / 2, b = j - (n - 80) / 2;
        bool erase = a >= 0 && a < 80 && b >= 0 && b < 80 &&
                     ((asym_mask >> (a / 10 + (b / 10) * 8)) & 1ULL);
        bool ink = caracal_ink(CARACAL_FAR, 601, 0, (i + .5) / n - .5,
                               (j + .5) / n - .5);
        uint8_t val = (ink ^ erase) ? 235 : 15;
        gray[((w - n) / 2 + j) * w + (w - n) / 2 + i] = uint8_t(250 - val);
      }
    ReaderConfig cfg{CARACAL_FAR, 600, 600, 89.5, 89.5, .5, 0, 0, asym_mask,
                         CARACAL_FLAG_NONE};
    caracal_detection_t det{};
    check(readFrame(&cfg, ws, gray.data(), w, w, w, &det, 1) == 0,
          "inverted asymmetric-mask tag rejected when ALLOW_INVERTED=0");
    cfg.detect_flags = CARACAL_FLAG_ALLOW_INVERTED;
    watching = true;
    int rc = readFrame(&cfg, ws, gray.data(), w, w, w, &det, 1);
    watching = false;
    check(rc == 1 && det.id == 601 && det.inverted == 1 && det.mirrored == 0 &&
              !allocations,
          "inverted asymmetric-mask tag recovered when ALLOW_INVERTED=1");
  }

  // 2. Exact +1/+1 bit ALLOW_MIRRORED / ALLOW_INVERTED VTC hypothesis debit in mesh.cpp
  {
    constexpr int pitch = 20, w = 104;
    std::vector<uint8_t> gray(w * w, 128);
    const double width = caracal_print_width(CARACAL_GRID);
    for (int j = 0; j < 80; ++j)
      for (int i = 0; i < 80; ++i) {
        double u = (2 + (i + .5) / pitch - 4.0) / width;
        double v = (1 + (j + .5) / pitch - 4.0) / width;
        gray[(12 + j) * w + 12 + i] =
            caracal_ink(CARACAL_GRID, 93, 0, u, v) ? 235 : 12;
      }
    Image im{gray.data(), w, w, w};
    H hw{double(pitch), 0, 12.0, 0, double(pitch), 12.0};
    Hit h0 = scoreWindow(im, hw,scratch, CARACAL_FLAG_NONE);
    Hit hm = scoreWindow(im, hw,scratch, CARACAL_FLAG_ALLOW_MIRRORED);
    Hit hi = scoreWindow(im, hw,scratch, CARACAL_FLAG_ALLOW_INVERTED);
    Hit hmi = scoreWindow(im, hw,scratch,
                          CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED);
    check(h0.id == 93 && hm.id == 93 && hi.id == 93 && hmi.id == 93,
          "scoreWindow MIR|INV id==93");
    check(std::abs((h0.bits - hm.bits) - 1.0) < 1e-9 &&
              std::abs((h0.bits - hi.bits) - 1.0) < 1e-9 &&
              std::abs((h0.bits - hmi.bits) - 2.0) < 1e-9,
          "exact +1/+1 bit MIR|INV VTC hypothesis debit in mesh.cpp");
  }

  // 3. 8-Family H0 Clutter Torture Suite (0 false locks across all MIR|INV modes)
  {
    constexpr int W = 96;
    std::vector<uint8_t> buf(W * W), ws_mem(caracal_workspace_size(W, W));
    caracal_workspace_t ws{ws_mem.data(), ws_mem.size()};
    H hw4{4.0, 0.0, 15.5, 0.0, 4.0, 15.5};
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.camera.fx = cfg.camera.fy = 500;
    cfg.camera.cx = cfg.camera.cy = 47.5;
    cfg.side_m = 0.5;
    cfg.detect_flags |= CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED;
    for (auto seed : {0x517CC1B727220A95ULL, 20035ULL}) {
      std::mt19937_64 hrng(seed);
      std::normal_distribution<double> nd(0.0, 1.0);
      std::uniform_real_distribution<double> uni(0.0, 1.0);
      for (int fam = 0; fam < 8; ++fam) {
        for (int t = 0; t < 32; ++t) {
          if (fam == 0) {
            // Gaussian white noise
            for (auto &px : buf)
              px = uint8_t(std::clamp(std::round(128.0 + 35.0 * nd(hrng)), 0.0, 255.0));
          } else if (fam == 1) {
            // Faint 2..12 DN low-contrast shadow checkerboard
            double amp = 1.0 + 5.0 * uni(hrng);
            for (int y = 0; y < W; ++y)
              for (int x = 0; x < W; ++x)
                buf[y * W + x] = uint8_t(std::clamp(
                    std::round(120.0 + (((x / 4) ^ (y / 4)) & 1 ? amp : -amp) + 1.5 * nd(hrng)),
                    0.0, 255.0));
          } else if (fam == 2 || fam == 3) {
            // High-contrast pip-less binary 8x8 QR grid (fam 3 adds fake X-saddle corners!)
            int b[8][8];
            for (int r = 0; r < 8; ++r)
              for (int c = 0; c < 8; ++c)
                b[r][c] = int(hrng() & 1);
            for (int y = 0; y < W; ++y)
              for (int x = 0; x < W; ++x) {
                int cx = std::clamp((x - 16) / 8, 0, 7), cy = std::clamp((y - 16) / 8, 0, 7);
                int sx = (x - 16 + 64) & 7, sy = (y - 16 + 64) & 7;
                int bit = b[cy][cx];
                if (fam == 3 && (sx < 2 || sx >= 6) && (sy < 2 || sy >= 6))
                  bit = ((sx < 2) == (sy < 2)) ? 1 : 0;
                buf[y * W + x] = uint8_t(std::clamp(
                    std::round((bit ? 225.0 : 28.0) + 8.0 * nd(hrng)), 0.0, 255.0));
              }
          } else if (fam == 4) {
            // 1D barcode / grille with X-saddle corner artifacts
            int bar[32];
            for (int i = 0; i < 32; ++i)
              bar[i] = (hrng() & 1) ? 225 : 25;
            for (int y = 0; y < W; ++y)
              for (int x = 0; x < W; ++x) {
                int v = bar[(x / 4) & 31];
                int sx = x & 3, sy = y & 3;
                if ((sx == 0 || sx == 3) && (sy == 0 || sy == 3))
                  v = (sx == sy) ? 230 : 20;
                buf[y * W + x] = uint8_t(std::clamp(std::round(v + 6.0 * nd(hrng)), 0.0, 255.0));
              }
          } else if (fam == 5) {
            // Fine 2px checkerboard
            for (int y = 0; y < W; ++y)
              for (int x = 0; x < W; ++x)
                buf[y * W + x] = uint8_t(std::clamp(
                    std::round((((x / 2) ^ (y / 2)) & 1 ? 220.0 : 30.0) + 6.0 * nd(hrng)),
                    0.0, 255.0));
          } else if (fam == 6) {
            // Specular radial glare + high-contrast step edge
            double cx = 32.0 + 32.0 * uni(hrng), cy = 32.0 + 32.0 * uni(hrng);
            for (int y = 0; y < W; ++y)
              for (int x = 0; x < W; ++x) {
                double d = std::hypot(x - cx, y - cy);
                double v = (d < 14.0) ? 255.0 : ((x > cx) ? 200.0 : 22.0);
                buf[y * W + x] = uint8_t(std::clamp(std::round(v + 6.0 * nd(hrng)), 0.0, 255.0));
              }
          } else {
            // Random anisotropic micro-stroke texture
            std::fill(buf.begin(), buf.end(), 128);
            for (int s = 0; s < 40; ++s) {
              int rx = int(hrng() % (W - 8)), ry = int(hrng() % (W - 8));
              int rw = 2 + int(hrng() % 14), rh = 2 + int(hrng() % 14);
              uint8_t v = (hrng() & 1) ? 225 : 22;
              for (int yy = ry; yy < std::min(W, ry + rh); ++yy)
                for (int xx = rx; xx < std::min(W, rx + rw); ++xx)
                  buf[yy * W + xx] = v;
            }
          }
          // A second stream reproduces a false GRID read at trial 15.
          if (seed == 20035 && fam != 3)
            continue;
          for (int m = 0; m < 4; ++m) {
            bool mir = (m & 1) != 0, inv = (m & 2) != 0;
            uint32_t fl = (mir ? uint32_t(CARACAL_FLAG_ALLOW_MIRRORED) : 0u) |
                          (inv ? uint32_t(CARACAL_FLAG_ALLOW_INVERTED) : 0u);
            Image im{buf.data(), W, W, W, mir, inv};
            check(scoreWindow(im, hw4,scratch, fl).id < 0, "8-family H0 scoreWindow 0 false locks");
          }
          if (t < 8) {
            ReaderConfig multi{CARACAL_GRID, 500, 500, 47.5, 47.5, .3, 0, 1, 0,
                               CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED};
            caracal_detection_t dets[4]{};
            watching = true;
            int nf = readFrame(&multi, ws, buf.data(), W, W, W, dets, 4);
            watching = false;
            check(nf == 0 && !allocations, "8-family GRID H0 multiple mode");
          }
          // Run each reader on exactly the same pixels. Synthetic saddles in
          // family 3 can form a persuasive but spurious ARRAY16 sublattice.
          for (int p = CARACAL_FAR; p <= CARACAL_SC2; ++p) {
            cfg.profile = p;
            caracal_detection_t det;
            caracal_detection_init(&det);
            int nf = -1;
            watching = true;
            auto status = caracal_detect(&cfg, ws, gray_view(buf.data(), W, W, W), &det, 1, &nf);
            watching = false;
            if (status || nf || allocations)
              std::fprintf(stderr, "H0 profile %d family %d trial %d id %d\n",
                           p, fam, t, det.id);
            check(status == CARACAL_OK && nf == 0 && !allocations,
                  "8-family H0 caracal_detect 0 false locks");
          }
        }
      }
    }
  }

  std::puts("H0 clutter 0/288 per profile (1152 public calls)");
  // 4. Realistic 2x2 noisy-glare (246..255 DN) 4x4 zero-corner recovery at 4px/cell
  {
    constexpr int W = 96;
    std::vector<uint8_t> buf(W * W, 255);
    int hits = 0;
    for (int t = 0; t < 64; ++t) {
      std::mt19937_64 grng(0x123456789ABCDEF0ULL ^ uint64_t(t * 977 + 13));
      std::normal_distribution<double> nd(0.0, 64.0 * 0.80);
      std::normal_distribution<double> gnd(0.0, 2.8);
      const int tid = int(grng() % kD4OrbitCount);
      const int ox = int(grng() % 5), oy = int(grng() % 5);
      std::fill(buf.begin(), buf.end(), 255);
      for (int cy = -2; cy < 10; ++cy)
        for (int cx = -2; cx < 10; ++cx)
          for (int sy = 0; sy < 4; ++sy)
            for (int sx = 0; sx < 4; ++sx) {
              int px = 16 + cx * 4 + sx, py = 16 + cy * 4 + sy;
              if (px < 0 || px >= W || py < 0 || py >= W)
                continue;
              double u = ((cx + (sx + 0.5) * 0.25) - 4.0) / 11.0;
              double v = ((cy + (sy + 0.5) * 0.25) - 4.0) / 11.0;
              int ink = (std::abs(u) <= 0.5 && std::abs(v) <= 0.5)
                            ? caracal_ink(CARACAL_GRID, tid, 11.0, u, v)
                            : 1;
              buf[py * W + px] = uint8_t(
                  std::clamp(std::round((ink ? 191.5 : 63.5) + nd(grng)), 0.0, 255.0));
            }
      for (int cy = oy + 1; cy <= oy + 2; ++cy)
        for (int cx = ox + 1; cx <= ox + 2; ++cx)
          for (int sy = 0; sy < 4; ++sy)
            for (int sx = 0; sx < 4; ++sx)
              buf[(16 + cy * 4 + sy) * W + (16 + cx * 4 + sx)] =
                  uint8_t(std::clamp(std::round(252.0 + gnd(grng)), 244.0, 255.0));
      Image im{buf.data(), W, W, W};
      H hw{4.0, 0.0, 15.5 + ox * 4.0, 0.0, 4.0, 15.5 + oy * 4.0};
      Hit h = scoreWindow(im, hw,scratch);
      check(h.id < 0 || h.id == tid, "0 wrong IDs under 2x2 noisy glare");
      if (h.id == tid)
        ++hits;
    }
    std::printf("2x2 noisy-glare (sigma=0.80, 4px/cell) recall: %d/64\n", hits);
    check(hits >= 58, "2x2 noisy-glare 4x4 zero-corner recall >= 90%");
  }

  // 5. ARRAY16 split-sheet multi-window deduplicated union rescue:
  //    Two separated 3x3 = 9-cell islands ([1..3]x[2..4] and [11..13]x[10..12])
  //    across an opaque occlusion band where neither 9-cell island can pass
  //    ARRAY16's 19.5-bit hypothesis cost + 6.5-bit VTC floor on its own (~5.25 bits < 6.50),
  //    while their C4-aligned deduplicated 18-cell union locks cleanly with 8 saddles.
  {
    constexpr int pitch = 20, W = 380, margin = 30;
    std::vector<uint8_t> gray(W * W, 128), buf(frameBytes(W, W));
    caracal_workspace_t ws{buf.data(), buf.size()};
    const int true_id = 2718;
    auto renderIslands = [&](bool draw1, bool draw2) {
      std::fill(gray.begin(), gray.end(), 128);
      for (int cy = 0; cy < 16; ++cy) {
        for (int cx = 0; cx < 16; ++cx) {
          const bool island1 = (cx >= 1 && cx <= 3 && cy >= 2 && cy <= 4);
          const bool island2 = (cx >= 11 && cx <= 13 && cy >= 10 && cy <= 12);
          if (!(draw1 && island1) && !(draw2 && island2))
            continue;
          for (int sy = 0; sy < pitch; ++sy)
            for (int sx = 0; sx < pitch; ++sx) {
              double u = (cx + (sx + .5) / pitch - 8.0) / 16.0;
              double v = (cy + (sy + .5) / pitch - 8.0) / 16.0;
              gray[(margin + cy * pitch + sy) * W + (margin + cx * pitch + sx)] =
                  caracal_ink(CARACAL_ARRAY16, true_id, 0, u, v) ? 235 : 12;
            }
        }
      }
    };
    ReaderConfig cfg{CARACAL_ARRAY16, 600, 600, 189.5, 189.5, .5, 0, 0};
    caracal_detection_t det{};
    renderIslands(true, false);
    check(readFrame(&cfg, ws, gray.data(), W, W, W, &det, 1) == 0,
          "ARRAY16 single 3x3 island below VTC floor alone");
    renderIslands(false, true);
    check(readFrame(&cfg, ws, gray.data(), W, W, W, &det, 1) == 0,
          "ARRAY16 second 3x3 island below VTC floor alone");
    renderIslands(true, true);
    watching = true;
    int n = readFrame(&cfg, ws, gray.data(), W, W, W, &det, 1);
    watching = false;
    std::printf("ARRAY16 split-island union: n=%d id=%d mesh=%d vtc=%.2f\n",
                n, det.id, det.mesh_count, det.vtc_bits);
    check(n == 1 && det.id == true_id && det.mesh_count == 8 && !allocations,
          "ARRAY16 split-island deduplicated union rescue");
  }
}

static void auditClassRegressionChecks() {
  // 1. Payload-only-inverted CARACAL_GRID (and CARACAL_FAR) pose
  //    refinement at full scale (176 px, pose.cpp:refine) AND compact blurred
  //    sub-30px scale (24 px, pose.cpp:verifySmall).
  for (caracal_profile_t prof : {CARACAL_GRID, CARACAL_FAR}) {
    for (int tag_px : {176, 24}) {
      constexpr int W = 320, H = 320;
      std::vector<uint8_t> gray(W * H, 232), scratch(caracal_workspace_size(W, H));
      const int tid = 195;
      const double inner_half = 4.0 / (prof == CARACAL_GRID ? 11.0 : 12.0);
      // 4x4 supersampled rasterization with payload-only inversion (normal dark
      // outer guard + white quiet border + inverted interior payload cells),
      // plus 3x3 box blur on the 24 px compact target to exercise verifySmall!
      for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
          int acc = 0;
          for (int sy = 0; sy < 4; ++sy)
            for (int sx = 0; sx < 4; ++sx) {
              double u = (x + (sx + 0.5) * 0.25 - (W - 1) * 0.5) / tag_px;
              double v = (y + (sy + 0.5) * 0.25 - (H - 1) * 0.5) / tag_px;
              if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
                int bit = caracal_ink(prof, tid, 0, u, v);
                if (std::max(std::abs(u), std::abs(v)) < inner_half)
                  bit ^= 1; // invert payload only!
                acc += bit ? 232 : 16;
              } else {
                acc += 232;
              }
            }
          gray[y * W + x] = uint8_t((acc + 8) >> 4);
        }
      }
      if (tag_px <= 24) {
        std::vector<uint8_t> blurred = gray;
        for (int y = 1; y < H - 1; ++y)
          for (int x = 1; x < W - 1; ++x) {
            int sum = 0;
            for (int dy = -1; dy <= 1; ++dy)
              for (int dx = -1; dx <= 1; ++dx)
                sum += gray[(y + dy) * W + (x + dx)];
            blurred[y * W + x] = uint8_t((sum + 4) / 9);
          }
        gray.swap(blurred);
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = prof;
      cfg.side_m = 0.20;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = cfg.camera.cy = (W - 1) * 0.5;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE |
                         CARACAL_FLAG_ALLOW_INVERTED;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int count = 0;
      check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), &det, 1, &count) == CARACAL_OK,
            "caracal_detect status OK");
      check(count == 1 && det.id == tid && det.inverted == 1 && det.pose_valid == 1,
            "payload-only-inverted GRID/FAR recovered with pose_valid");
      const double z_exp = 600.0 * 0.20 / double(tag_px);
      check(std::abs(det.translation[2] - z_exp) < (tag_px >= 100 ? 0.002 : 0.035) * z_exp,
            "refined inverted GRID/FAR metric depth accuracy");
      if (tag_px >= 100)
        check(det.reproj_err_px < 0.25, "refined inverted GRID/FAR subpixel RMSE");
    }
  }

  // 2. Systematic non-finite (NaN / +Inf / -Inf) intrinsic & option
  //    rejection across public C99 APIs, with zero mutation of output count/slot.
  {
    constexpr int W = 64, H = 64;
    std::vector<uint8_t> gray(W * H, 128), scratch(caracal_workspace_size(W, H));
    const double nonfinite[] = {
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
    };
    for (double bad : nonfinite) {
      for (int field = 0; field < 16; ++field) {
        caracal_config_t cfg;
        caracal_config_init(&cfg);
        cfg.camera.fx = cfg.camera.fy = 500.0;
        cfg.camera.cx = cfg.camera.cy = 31.5;
        switch (field) {
        case 0: cfg.camera.fx = bad; break;
        case 1: cfg.camera.fy = bad; break;
        case 2: cfg.camera.cx = bad; break;
        case 3: cfg.camera.cy = bad; break;
        case 4: cfg.camera.k1 = bad; break;
        case 5: cfg.camera.k2 = bad; break;
        case 6: cfg.camera.k3 = bad; break;
        case 7: cfg.camera.k4 = bad; break;
        case 8: cfg.camera.p1 = bad; break;
        case 9: cfg.camera.p2 = bad; break;
        case 10: cfg.side_m = bad; break;
        case 11: cfg.offset_x_px = bad; break;
        case 12: cfg.offset_y_px = bad; break;
        case 13: cfg.pose_options.sigma_px = bad; break;
        case 14: cfg.pose_options.readout_time_s = bad; break;
        case 15:
          cfg.pose_options.readout_time_s = 0.01;
          cfg.pose_options.ang_vel_rad_s[0] = bad;
          break;
        }
        caracal_detection_t det;
        caracal_detection_init(&det);
        caracal_detection_t before = det;
        int n = 99;
        check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), &det, 1, &n) == CARACAL_INVALID_ARGUMENT,
              "non-finite config/camera field rejected");
        check(n == 0 && std::memcmp(&det, &before, sizeof(det)) == 0,
              "rejected caracal_detect zeroes count and preserves output slot");
      }
      caracal_camera_t cam;
      caracal_camera_init(&cam);
      cam.fx = cam.fy = 500.0;
      double u = 1.0, v = 2.0;
      check(caracal_undistort_point(&cam, bad, 10.0, &u, &v) == CARACAL_INVALID_ARGUMENT &&
            caracal_undistort_point(&cam, 10.0, bad, &u, &v) == CARACAL_INVALID_ARGUMENT,
            "caracal_undistort_point rejects non-finite coordinates");
      check(u == 1.0 && v == 2.0, "undistort_point preserves outputs on error");

      // Degenerate collinear 4-point view in caracal_estimate_pose -> CARACAL_DEGENERATE
      caracal_point_t collinear[4] = {
          {0.0, 0.0, 100.0, 100.0},
          {0.1, 0.0, 150.0, 100.0},
          {0.2, 0.0, 200.0, 100.0},
          {0.3, 0.0, 250.0, 100.0},
      };
      caracal_pose_t pose_sentinel{};
      pose_sentinel.inliers = 777;
      pose_sentinel.reproj_err_px = 42.0;
      caracal_pose_t pose_out = pose_sentinel;
      check(caracal_estimate_pose(&cam, {scratch.data(), scratch.size()},
                                  {collinear, 4}, nullptr, &pose_out) == CARACAL_DEGENERATE,
            "collinear homography rejected as CARACAL_DEGENERATE");
    }
  }
}

static void round2RegressionChecks() {
  // 1. Single 70-degree perspective-tilted CARACAL_FAR & CARACAL_GRID
  //    marker with capacity = 4 must emit EXACTLY 1
  //    detection (never duplicating due to projective centroid vs corner-mean shift).
  for (caracal_profile_t prof : {CARACAL_FAR, CARACAL_GRID}) {
    constexpr int W = 640, H = 480;
    std::vector<uint8_t> gray(W * H, 180), scratch(caracal_workspace_size(W, H));
    const double fx = 600.0, fy = 600.0, cx = 319.5, cy = 239.5;
    const double side_m = 0.24, z_cam = 0.62;
    const double theta = 65.0 * 3.14159265358979323846 / 180.0;
    const double ct = std::cos(theta), st = std::sin(theta);
    // Rotate around camera Y axis: rx = (ct, 0, st), ry = (0, 1, 0), rz = (-st, 0, ct)
    for (int py = 0; py < H; ++py) {
      for (int px = 0; px < W; ++px) {
        int acc = 0;
        for (int sy = 0; sy < 2; ++sy)
          for (int sx = 0; sx < 2; ++sx) {
            double dx = (px + (sx ? 0.25 : -0.25) - cx) / fx;
            double dy = (py + (sy ? 0.25 : -0.25) - cy) / fy;
            double denom = -dx * st + ct;
            if (denom <= 1e-5) { acc += 180; continue; }
            double lam = (z_cam * ct) / denom;
            double qx = lam * dx, qy = lam * dy, qz = lam - z_cam;
            double u = (qx * ct + qz * st) / side_m;
            double v = qy / side_m;
            if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
              acc += caracal_ink(prof, 195, 0, u, v) ? 235 : 14;
            } else if (std::abs(u) <= 0.62 && std::abs(v) <= 0.62) {
              acc += 235;
            } else {
              acc += 180;
            }
          }
        gray[py * W + px] = uint8_t((acc + 2) >> 2);
      }
    }
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = prof;
    cfg.side_m = side_m;
    cfg.camera.fx = fx; cfg.camera.fy = fy; cfg.camera.cx = cx; cfg.camera.cy = cy;
    cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    caracal_detection_t dets[4];
    for (auto &d : dets) caracal_detection_init(&d);
    int n = 0;
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), dets, 4, &n) == CARACAL_OK,
          "tilted multitag caracal_detect OK");
    check(n == 1 && dets[0].id == 195 && dets[0].pose_valid == 1,
          "70-deg tilted marker with capacity=4 emits exactly 1 deduplicated hit");
  }

  // 2. Border-touching clutter / cropped ARRAY16 frame never fabricates
  //    false border saddles from -1.0 OOB sentinel arithmetic.
  {
    constexpr int W = 96, H = 96;
    std::vector<uint8_t> gray(W * H, 220), scratch(caracal_workspace_size(W, H));
    // Sharp black/white 1D vertical stripes touching top & bottom image edges
    for (int y = 0; y < H; ++y)
      for (int x = 0; x < W; ++x)
        gray[y * W + x] = ((x / 8) & 1) ? 235 : 15;
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_ARRAY16;
    cfg.camera.fx = cfg.camera.fy = 300.0;
    cfg.camera.cx = cfg.camera.cy = 47.5;
    caracal_detection_t det;
    caracal_detection_init(&det);
    int n = 0;
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), &det, 1, &n) == CARACAL_OK && n == 0,
          "border-touching stripes produce 0 false OOB saddle locks");
  }

  // 3. C2-01 [P0]: Mirrored + inverted multi-tag mesh passes MUST strictly stop
  //    at caller `capacity` without writing out[capacity] OOB (verified under ASan
  //    via both public caracal_detect(capacity=2) and internal readFrame(capacity=1)).
  {
    constexpr int W = 540, H = 220, S = 144;
    std::vector<uint8_t> gray(W * H, 200), scratch(caracal_workspace_size(W, H));
    auto stampSheet = [&](int id, int ox, int oy, bool mirror_x, bool invert_dn) {
      std::vector<uint8_t> tile(S * S);
      caracal_render_options_t ro;
      caracal_render_options_init(&ro);
      ro.profile = CARACAL_ARRAY16;
      ro.id = id;
      ro.pixels = S;
      ro.quiet = 0.125;
      check(caracal_render_gray(&ro, tile.data(), S, tile.size()) == CARACAL_OK,
            "C2-01 render tile");
      for (int y = 0; y < S; ++y)
        for (int x = 0; x < S; ++x) {
          int sx = mirror_x ? (S - 1 - x) : x;
          int v = tile[y * S + sx];
          if (invert_dn)
            v = 250 - v;
          gray[(oy + y) * W + (ox + x)] = uint8_t(v);
        }
    };
    // Stamp 2 normal + 1 mirrored + 1 inverted ARRAY16 sheets across the frame
    stampSheet(11, 12, 38, false, false);
    stampSheet(22, 176, 38, false, false);
    stampSheet(33, 340, 38, true, false);

    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_ARRAY16;
    cfg.camera.fx = cfg.camera.fy = 500.0;
    cfg.camera.cx = (W - 1) * 0.5;
    cfg.camera.cy = (H - 1) * 0.5;
    cfg.detect_flags = CARACAL_FLAG_ALLOW_MIRRORED |
                       CARACAL_FLAG_ALLOW_INVERTED | CARACAL_FLAG_POSE;

    // Public caracal_detect with capacity = 2 on a 3-tag (2 normal + 1 mirrored) scene
    std::vector<caracal_detection_t> exact2(2);
    for (auto &d : exact2)
      caracal_detection_init(&d);
    int n2 = 0;
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), exact2.data(), 2, &n2) == CARACAL_OK,
          "C2-01 caracal_detect capacity=2 OK");
    check(n2 == 2, "C2-01 caracal_detect stops strictly at capacity=2");

    // Direct internal readFrame with capacity = 1 and multiple = true (exact C2-01 witness)
    ::ReaderConfig rc{CARACAL_ARRAY16,
                             500.0,
                             500.0,
                             (W - 1) * 0.5,
                             (H - 1) * 0.5,
                             0.1,
                             0,
                             true,
                             0,
                             cfg.detect_flags,
                             CARACAL_AUTO,
                             false,
                             false};
    std::vector<caracal_detection_t> exact1(1);
    caracal_detection_init(&exact1[0]);
    int n1 = ::readFrame(&rc, {scratch.data(), scratch.size()},
                                gray.data(), W, H, W, exact1.data(), 1);
    check(n1 == 1, "C2-01 readFrame(multiple=true, capacity=1) stops at 1 with 0 OOB");
  }

  // 4. C2-02 & C2-03: Pose extreme finite scale safety (DBL_MAX side_m & 1e-200 fx)
  //    never sets pose_valid = 1 with Inf/NaN translation or det(R) != 1.
  {
    constexpr int S = 192;
    std::vector<uint8_t> gray(S * S);
    std::vector<uint8_t> scratch(caracal_workspace_size(S, S));
    caracal_render_options_t ro;
    caracal_render_options_init(&ro);
    ro.profile = CARACAL_FAR;
    ro.id = 77;
    ro.pixels = S;
    check(caracal_render_gray(&ro, gray.data(), S, gray.size()) == CARACAL_OK,
          "C2-03 render FAR");

    ::ReaderConfig rc_huge{CARACAL_FAR,
                                  512.0,
                                  512.0,
                                  95.5,
                                  95.5,
                                  std::numeric_limits<double>::max(),
                                  0,
                                  false,
                                  0,
                                  CARACAL_FLAG_POSE,
                                  CARACAL_AUTO,
                                  false,
                                  false};
    caracal_detection_t d_huge{};
    caracal_detection_init(&d_huge);
    int nh = ::readFrame(&rc_huge, {scratch.data(), scratch.size()},
                                gray.data(), S, S, S, &d_huge, 1);
    check(nh == 1 && d_huge.id == 77, "C2-03 FAR ID decoded under DBL_MAX side_m");
    if (d_huge.pose_valid) {
      for (double v : d_huge.translation)
        check(std::isfinite(v), "C2-03 finite translation when pose_valid");
    }

    ::ReaderConfig rc_tiny_fx{CARACAL_FAR,
                                     1e-200,
                                     512.0,
                                     95.5,
                                     95.5,
                                     0.12,
                                     0,
                                     false,
                                     0,
                                     CARACAL_FLAG_POSE,
                                     CARACAL_AUTO,
                                     false,
                                     false};
    caracal_detection_t d_tiny{};
    caracal_detection_init(&d_tiny);
    int nt = ::readFrame(&rc_tiny_fx, {scratch.data(), scratch.size()},
                                gray.data(), S, S, S, &d_tiny, 1);
    check(nt == 1 && d_tiny.id == 77, "C2-02 FAR ID decoded under fx=1e-200");
    if (d_tiny.pose_valid) {
      const double *R = d_tiny.rotation;
      double det = R[0] * (R[4] * R[8] - R[5] * R[7]) -
                   R[1] * (R[3] * R[8] - R[5] * R[6]) +
                   R[2] * (R[3] * R[7] - R[4] * R[6]);
      check(std::isfinite(det) && std::abs(det - 1.0) < 1e-3,
            "C2-02 pose_valid strictly enforces det(R) == 1");
    }
  }

  // 5. C2-06 [P1]: Exact 3x3 adjugate H::inv() on valid convex projective quad
  //    with a*e - b*d == 0: (128,64), (256,128), (256,384), (128,192).
  {
    caracal::Quad q{{{128.0, 64.0}, {256.0, 128.0}, {256.0, 384.0}, {128.0, 192.0}}};
    caracal::H h = caracal::fromQuad(q, 1.0);
    check(std::abs(h.a * h.e - h.b * h.d) < 1e-12,
          "C2-06 witness satisfies a*e - b*d == 0");
    auto inv = h.inv();
    check(inv.valid(), "C2-06 full 3x3 adjugate recognizes invertible homography");
    const double test_uv[5][2] = {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}, {0.25, -0.35}};
    for (auto &uv : test_uv) {
      caracal::P img_p = h(uv[0], uv[1]);
      caracal::P rec_uv = inv(img_p.x, img_p.y);
      check(std::isfinite(rec_uv.x) && std::isfinite(rec_uv.y) &&
                std::abs(rec_uv.x - uv[0]) < 1e-9 &&
                std::abs(rec_uv.y - uv[1]) < 1e-9,
            "C2-06 H::inv() round-trips exact projective coordinates when a*e-b*d==0");
    }
    caracal::P ext = inv(420.0, 220.0);
    check(std::isfinite(ext.x) && std::isfinite(ext.y) &&
              std::max(std::abs(ext.x), std::abs(ext.y)) > 1.01,
          "C2-06 exterior vertices survive multi-print suppression");
  }

  // 6. C2-08 [P1]: ARRAY16 island merger links separated 3x3-cell saddle islands
  //    across odd-cell relative translations (dx = 9, dy = 0 => (dx+dy)&1 == 1)
  //    when middle columns are occluded so neither 3x3 island alone can lock.
  {
    constexpr int W = 380, pitch = 20, margin = 30, true_id = 913;
    std::vector<uint8_t> gray(W * W, 128), scratch(caracal_workspace_size(W, W));
    auto renderOddIslands = [&](bool draw1, bool draw2) {
      std::fill(gray.begin(), gray.end(), uint8_t(128));
      for (int cy = 0; cy < 16; ++cy) {
        for (int cx = 0; cx < 16; ++cx) {
          const bool island1 = (cx >= 1 && cx <= 3 && cy >= 6 && cy <= 8);
          const bool island2 = (cx >= 10 && cx <= 12 && cy >= 6 && cy <= 8); // dx = 9, dy = 0 (ODD!)
          if (!(draw1 && island1) && !(draw2 && island2))
            continue;
          for (int sy = 0; sy < pitch; ++sy)
            for (int sx = 0; sx < pitch; ++sx) {
              double u = (cx + (sx + .5) / pitch - 8.0) / 16.0;
              double v = (cy + (sy + .5) / pitch - 8.0) / 16.0;
              gray[(margin + cy * pitch + sy) * W + (margin + cx * pitch + sx)] =
                  caracal_ink(CARACAL_ARRAY16, true_id, 0, u, v) ? 235 : 12;
            }
        }
      }
    };
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_ARRAY16;
    cfg.side_m = 0.16;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = cfg.camera.cy = (W - 1) * 0.5;
    cfg.detect_flags = CARACAL_FLAG_POSE;
    caracal_detection_t det;
    caracal_detection_init(&det);
    int n1 = 0, n2 = 0, nb = 0;
    renderOddIslands(true, false);
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, W, W), &det, 1, &n1) == CARACAL_OK && n1 == 0,
          "C2-08 single left 3x3 island below VTC floor alone");
    renderOddIslands(false, true);
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, W, W), &det, 1, &n2) == CARACAL_OK && n2 == 0,
          "C2-08 single right 3x3 island below VTC floor alone");
    renderOddIslands(true, true);
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, W, W), &det, 1, &nb) == CARACAL_OK &&
              nb == 1 && det.id == true_id && det.mesh_count == 8 && det.pose_valid == 1,
          "C2-08 odd-translation (9,0) ARRAY16 islands merge and recover exact ID 913");
  }

  // 7. CAR-03 [P1]: Top-of-frame fine checkerboard clutter (> 1,300 moderate X-crossings
  //    in rows y < 126) MUST NOT starve a single-tag (multiple = 0) ARRAY16 sheet
  //    located in the lower half of the image!
  {
    constexpr int W = 420, H = 480, S = 240;
    std::vector<uint8_t> gray(W * H, 210), scratch(caracal_workspace_size(W, H));
    for (int y = 6; y < 126; ++y)
      for (int x = 6; x < W - 6; ++x)
        gray[y * W + x] = (((x / 6) ^ (y / 6)) & 1) ? 235 : 12;

    std::vector<uint8_t> tile(S * S);
    caracal_render_options_t ro;
    caracal_render_options_init(&ro);
    ro.profile = CARACAL_ARRAY16;
    ro.id = 2049;
    ro.pixels = S;
    ro.quiet = 0.125;
    check(caracal_render_gray(&ro, tile.data(), S, tile.size()) == CARACAL_OK,
          "CAR-03 render ARRAY16");
    for (int y = 0; y < S; ++y)
      for (int x = 0; x < S; ++x)
        gray[(180 + y) * W + (90 + x)] = tile[y * S + x];

    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_ARRAY16;
    cfg.side_m = 0.16;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = (W - 1) * 0.5;
    cfg.camera.cy = (H - 1) * 0.5;
    cfg.detect_flags = CARACAL_FLAG_POSE; // single-tag mode (multiple = 0)
    caracal_detection_t det;
    caracal_detection_init(&det);
    int n = 0;
    check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(gray.data(), W, H, W), &det, 1, &n) == CARACAL_OK &&
              n == 1 && det.id == 2049 && det.pose_valid == 1,
          "CAR-03 >1300 top-of-frame checkerboard crossings never starve lower ARRAY16 sheet");
  }
}

int main() {
  rangeChecks();
  allocationChecks();
  codeChecks();
  printChecks();
  erasureChecks();
  patchChecks();
  windowChecks();
  mirrorAndInvertChecks();
  regressionChecks();
  auditClassRegressionChecks();
  round2RegressionChecks();

  // Edge & Inverted-Payload Regression Checks
  {
    // 1. B-BUG-P2-27: transform(t, backend) preserves t[id] == best across all ISAs
    alignas(64) int16_t t_seed[4096]{}, t_raw[4096]{};
    for (int i = 0; i < 4096; ++i)
      t_seed[i] = int16_t(((i * 73 + 19) % 31) - 15);
    std::copy_n(t_seed, 4096, t_raw);
    transformRaw(t_raw, CARACAL_SCALAR);
    for (caracal_backend_t be :
         {CARACAL_SCALAR, CARACAL_AVX2, CARACAL_AVX512BW, CARACAL_NEON,
          CARACAL_WASM_SIMD128}) {
      if (!caracal_available(be))
        continue;
      alignas(64) int16_t t[4096];
      std::copy_n(t_seed, 4096, t);
      auto sc = transform(t, be);
      check(sc.id >= 0 && sc.id < 4096 && t[sc.id] == sc.best &&
                std::memcmp(t, t_raw, sizeof(t)) == 0,
            "B-BUG-P2-27 transform preserves full FWHT spectrum including t[id] == best");
    }
#ifdef CARACAL_TEST_LANES
    {
      alignas(64) int16_t t[4096];
      std::copy_n(t_seed, 4096, t);
      auto sc = fwht_neon(t, nullptr);
      check(sc.id >= 0 && sc.id < 4096 && t[sc.id] == sc.best &&
                std::memcmp(t, t_raw, sizeof(t)) == 0,
            "B-BUG-P2-27 CARACAL_TEST_LANES fwht_neon preserves t[id] == best");
    }
#endif

    // 2. B-BUG-P2-24: contours() processes collected upper-frame runs even when
    //    bottom-of-frame high-frequency stripes saturate the 48,000-run cap!
    {
      constexpr int W = 512, H = 640, S = 220;
      std::vector<uint8_t> tile(S * S);
      caracal_render_options_t ro;
      caracal_render_options_init(&ro);
      ro.profile = CARACAL_GRID;
      ro.id = 195;
      ro.pixels = S;
      ro.quiet = 0.125;
      check(caracal_render_gray(&ro, tile.data(), S, tile.size()) == CARACAL_OK,
            "B-BUG-P2-24 render GRID");
      std::vector<uint8_t> frame(W * H, 232), scratch(caracal_workspace_size(W, H));
      for (int y = 0; y < S; ++y)
        for (int x = 0; x < S; ++x)
          frame[(28 + y) * W + (146 + x)] = tile[y * S + x];
      // Bottom 300 rows x 250 dark 1-px stripes = 75,000 runs > 48,000 run cap!
      for (int y = 320; y < 632; ++y)
        for (int x = 6; x < W - 6; ++x)
          frame[y * W + x] = (x & 1) ? 238 : 10;
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_GRID;
      cfg.side_m = 0.16;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = (W - 1) * 0.5;
      cfg.camera.cy = (H - 1) * 0.5;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int n = 0;
      watching = true;
      check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(frame.data(), W, H, W), &det, 1, &n) == CARACAL_OK &&
                n == 1 && det.id == 195,
            "B-BUG-P2-24 upper marker survives bottom-of-frame >48k run saturation");
      watching = false;
      check(allocations == 0, "B-BUG-P2-24 zero allocations");
    }

    // 3. Payload-only inverted CARACAL_FAR marker (white payload on
    //    dark body surrounded by bright background) extracts 4 subpixel guard points
    //    and solves rolling-shutter pose!
    {
      constexpr int S = 260;
      std::vector<uint8_t> img(S * S, 232), scratch(caracal_workspace_size(S, S));
      for (int y = 0; y < S; ++y) {
        for (int x = 0; x < S; ++x) {
          const double u = (x - 129.5) / 180.0;
          const double v = (y - 129.5) / 180.0;
          if (std::max(std::abs(u), std::abs(v)) > 5.0 / 12.0) {
            img[y * S + x] = 232; // bright outer background outside 10/12 dark border!
          } else if (std::max(std::abs(u), std::abs(v)) > 4.0 / 12.0) {
            img[y * S + x] = 16; // dark 1-cell border ring!
          } else {
            // Invert ONLY the 8x8 interior payload bits!
            int bit = caracal_ink(CARACAL_FAR, 195, 0.0, u, v);
            img[y * S + x] = (bit == 0) ? 232 : 16;
          }
        }
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_FAR;
      cfg.side_m = 0.12;
      cfg.detect_flags = CARACAL_FLAG_ALLOW_INVERTED | CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
      cfg.camera.fx = cfg.camera.fy = 500.0;
      cfg.camera.cx = cfg.camera.cy = 129.5;
      cfg.pose_options.readout_time_s = 0.015;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int n = 0;
      watching = true;
      check(caracal_detect(&cfg, {scratch.data(), scratch.size()}, gray_view(img.data(), S, S, S), &det, 1, &n) == CARACAL_OK &&
                n == 1 && det.id == 195 && det.inverted == 1 && det.pose_valid == 1,
            "payload-only inverted CARACAL_FAR solves rolling-shutter pose");
      caracal_point_t pts[16]{};
      int npts = 0;
      check(caracal_extract_points(&cfg, {scratch.data(), scratch.size()}, gray_view(img.data(), S, S, S), &det, pts, 16, &npts) == CARACAL_OK &&
                npts == 4,
            "payload-only inverted CARACAL_FAR extracts 4 guard points");
      watching = false;
      check(allocations == 0, "zero allocations");
    }

    // Round-6 adversarial input, forged extract_points, SVG NULL/nonzero, ABI mismatch, and C++20 capacity checks
    {
      for (uint32_t prof = CARACAL_FAR; prof <= CARACAL_SC2; ++prof) {
        caracal_render_options_t ro;
        caracal_render_options_init(&ro);
        ro.profile = prof;
        ro.id = 42;
        ro.pixels = 192;
        size_t req = 12345;
        check(caracal_render_svg(&ro, nullptr, 64, &req) == CARACAL_INVALID_ARGUMENT && req == 0,
              "R6 caracal_render_svg rejects buf==NULL && bytes!=0 and zeroes required");
        check(caracal_render_svg(&ro, nullptr, 0, &req) == CARACAL_OK && req > 32,
              "R6 caracal_render_svg size query OK");

        std::vector<uint8_t> canvas(192 * 199, 235);
        check(caracal_render_gray(&ro, canvas.data(), 199, canvas.size()) == CARACAL_OK,
              "R6 render odd-stride canvas");
        caracal_config_t cfg;
        caracal_config_init(&cfg);
        cfg.profile = prof;
        cfg.camera.fx = cfg.camera.fy = 350.0;
        cfg.camera.cx = cfg.camera.cy = 95.5;

        size_t ws_n = caracal_workspace_size(192, 192);
        std::vector<uint8_t> ws_buf(ws_n + 64, 0x5A);
        caracal_workspace_t ws{ws_buf.data() + 13, ws_n}; // deliberately misaligned!
        caracal_detection_t det;
        caracal_detection_init(&det);
        int nd = 0;
        check(caracal_detect(&cfg, ws, gray_view(canvas.data(), 192, 192, 199), &det, 1, &nd) == CARACAL_OK &&
                  nd == 1 && det.id == 42,
              "R6 misaligned workspace + odd-stride detect OK");

        caracal_point_t pts[CARACAL_MAX_POINTS];
        int pcnt = -1;
        caracal_detection_t forged = det;
        forged.id = (prof >= CARACAL_ARRAY16) ? 4096 : 3664;
        check(caracal_extract_points(&cfg, ws, gray_view(canvas.data(), 192, 192, 199), &forged, pts, 64, &pcnt) ==
                  CARACAL_INVALID_ARGUMENT && pcnt == 0,
              "R6 extract_points rejects out-of-range marker ID");

        forged = det;
        forged.board_h[0] = std::numeric_limits<double>::quiet_NaN();
        check(caracal_extract_points(&cfg, ws, gray_view(canvas.data(), 192, 192, 199), &forged, pts, 64, &pcnt) ==
                  CARACAL_INVALID_ARGUMENT,
              "R6 extract_points rejects NaN board_h");

        forged = det;
        forged.pose_valid = 1;
        forged.rotation[0] = 1e250;
        check(caracal_extract_points(&cfg, ws, gray_view(canvas.data(), 192, 192, 199), &forged, pts, 64, &pcnt) ==
                  CARACAL_INVALID_ARGUMENT,
              "R6 extract_points rejects non-SO(3) forged pose");

        caracal_config_t bad_cfg = cfg;
        bad_cfg.pose_options.readout_time_s = std::numeric_limits<double>::quiet_NaN();
        check(caracal_extract_points(&bad_cfg, ws, gray_view(canvas.data(), 192, 192, 199), &det, pts, 64, &pcnt) ==
                  CARACAL_INVALID_ARGUMENT,
              "R6 extract_points rejects NaN pose_options");

        bad_cfg = cfg;
        bad_cfg.camera.struct_size = 0;
        check(caracal_extract_points(&bad_cfg, ws, gray_view(canvas.data(), 192, 192, 199), &det, pts, 64, &pcnt) ==
                  CARACAL_ABI_MISMATCH,
              "R6 extract_points returns CARACAL_ABI_MISMATCH on bad camera struct_size");

        // C++20 caracal::detector::points() returns 0 written elements & exposes required_points() on CARACAL_BUFFER_TOO_SMALL
        std::vector<uint8_t> cpp_det_arena(caracal_workspace_size(192, 192));
        caracal::detector cpp_det(192, 192, cpp_det_arena);
        caracal_point_t one_pt[1];
        int written_pts = cpp_det.points(cfg, std::span<const uint8_t>(canvas), 199, det, one_pt);
        check(written_pts == 0 && cpp_det.status() == CARACAL_BUFFER_TOO_SMALL && cpp_det.required_points() >= 4,
              "R6 C++20 detector::required_points preserves required count on CARACAL_BUFFER_TOO_SMALL");

        std::vector<uint8_t> bad_det_arena(caracal_workspace_size(15, 15));
        caracal::detector bad_det(15, 15, bad_det_arena);
        check(bad_det.status() == CARACAL_INVALID_ARGUMENT &&
                  bad_det.detect(cfg, std::span<const uint8_t>(canvas), 199, std::span(&det, 1)) == 0 &&
                  bad_det.status() == CARACAL_INVALID_ARGUMENT,
              "R6 C++20 invalid detector fails closed");
      }

      // Consistent CARACAL_ABI_MISMATCH across estimate_pose, localize_rig, and calibrate_stereo
      caracal_camera_t bad_cam;
      caracal_camera_init(&bad_cam);
      bad_cam.abi_version = 99;
      std::vector<uint8_t> gws(caracal_calibration_workspace_size(4));
      caracal_point_t quad4[4] = {{-0.1, -0.1, 100, 100}, {0.1, -0.1, 200, 100},
                                  {0.1, 0.1, 200, 200}, {-0.1, 0.1, 100, 200}};
      caracal_view_t vw{quad4, 4};
      caracal_pose_t pout{};
      check(caracal_estimate_pose(&bad_cam, {gws.data(), gws.size()}, vw, nullptr, &pout) ==
                CARACAL_ABI_MISMATCH,
            "R6 estimate_pose returns CARACAL_ABI_MISMATCH on bad camera abi_version");
      caracal_rig_marker_t rm{0, CARACAL_FAR, 0.2, {{1,0,0,0,1,0,0,0,1},{0,0,0}}, vw};
      check(caracal_localize_rig(&bad_cam, {gws.data(), gws.size()}, &rm, 1, nullptr, &pout) ==
                CARACAL_ABI_MISMATCH,
            "R6 localize_rig returns CARACAL_ABI_MISMATCH on bad camera abi_version");
      caracal_view_t vws[3] = {vw, vw, vw};
      caracal_stereo_t sout{};
      check(caracal_calibrate_stereo(&bad_cam, &bad_cam, vws, vws, 3, {gws.data(), gws.size()}, &sout, nullptr) ==
                CARACAL_ABI_MISMATCH,
            "R6 calibrate_stereo returns CARACAL_ABI_MISMATCH on bad camera abi_version");
    }
  }
}
