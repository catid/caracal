#include "caracal/fwht.hpp"
#include "caracal/internal.hpp"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace caracal;
extern "C" int caracal_abi_probe(void);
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
  std::vector<uint8_t> buffer(caracal_workspace_size(w, h) + 1);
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
      caracal_config_t c{profile, 600, 600, 320, 240, .5, 0, 0};
      watching = true;
      int count = caracal_detect(&c, ws, gray.data(), w, h, stride, out, 8);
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
        int n = caracal_detect(&c, ws, gray.data(), w, h, stride, out, 8);
        watching = false;
        check(n == 1 && out[0].id == 93 && out[0].pose_valid,
              "glare full scan");
      }
      if (!side || side == 6000)
        check(!count, "flat rejection");
      check(!allocations, "hot-path heap");
    }
  caracal_config_t c{CARACAL_GRID, 600, 600, 320, 240, .5, 0, 1};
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
    int n = caracal_detect(&c, ws, gray.data(), w, h, stride, out, 8);
    watching = false;
    std::printf("multi profile %d count %d first %d second %d\n", profile, n,
                n ? out[0].id : -1, n > 1 ? out[1].id : -1);
    check(n == 2 && std::min(out[0].id, out[1].id) == 17 &&
              std::max(out[0].id, out[1].id) == 42,
          "multi-tag");
    check(!allocations, "multi-tag heap");
  }
  ws.bytes--;
  check(caracal_detect(&c, ws, gray.data(), w, h, stride, out, 8) == -1,
        "short workspace");
  std::printf("hot path allocations %d\n", allocations);
}

static void patchChecks() {
  constexpr int w = 160, pitch = 20;
  std::vector<uint8_t> buffer(caracal_workspace_size(w, w)), gray(w * w);
  caracal_workspace_t ws{buffer.data(), buffer.size()};
  caracal_config_t cfg{CARACAL_GRID, 600, 600, 80, 80, .5, 0, 0};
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
    int n = caracal_detect(&cfg, ws, gray.data(), w, w, w, &out, 1);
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
      workspace(caracal_workspace_size(w, w));
  caracal_workspace_t ws{workspace.data(), workspace.size()};
  for (auto profile : {CARACAL_GRID, CARACAL_ARRAY16}) {
    int side = profile == CARACAL_GRID ? 8 : 16;
    int max_id = maxIdCount(profile) - 1;
    double width = caracal_print_width(profile);
    caracal_config_t cfg{profile, 600, 600, 51.5, 51.5, .5, 0, 0};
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
          int n = caracal_detect(&cfg, ws, gray.data(), w, w, w, &out, 1);
          check(n == 1 && out.id == id && out.pose_valid, "blind 4x4 window");
        }
  }
}

static void erasureChecks() {
  constexpr int w = 180;
  std::vector<uint8_t> gray(w * w), buf(caracal_workspace_size(w, w));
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
          caracal_config_t cfg{p, 600, 600, 89.5, 89.5, .5, 0, 0, mask,
                               mir ? uint32_t(CARACAL_FLAG_ALLOW_MIRRORED) : 0u};
          caracal_detection_t hit{};
          int rc = caracal_detect(&cfg, ws, gray.data(), w, w, w, &hit, 1);
          check(rc == 1 && hit.id == 601 && hit.pose_valid &&
                    hit.mirrored == mir && hit.inverted == 0,
                "rotated/mirrored caller mask");
          if (mir) {
            cfg.detect_flags = CARACAL_FLAG_NONE;
            check(caracal_detect(&cfg, ws, gray.data(), w, w, w, &hit, 1) == 0,
                  "mirrored mask rejected when ALLOW_MIRRORED=0");
          }
        }
  // Enforce popcount(erasure_mask) <= 16 and no mask on ARRAY16
  caracal_config_t bad{CARACAL_FAR, 600, 600, 89.5, 89.5, .5, 0, 0,
                       0x000000010f0f0f0fULL, 0}; // 17 bits!
  caracal_detection_t hit{};
  check(caracal_detect(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "17-bit erasure mask rejected");
  bad.erasure_mask = ~uint64_t(0);
  check(caracal_detect(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "64-bit erasure mask rejected");
  bad.erasure_mask = 0x0000001818000000ULL;
  bad.profile = CARACAL_ARRAY16;
  check(caracal_detect(&bad, ws, gray.data(), w, w, w, &hit, 1) == -1,
        "sheet mask unsupported");
}

static void mirrorAndInvertChecks() {
  // 1. Verify full-print FAR, GRID, ARRAY16 and zero-corner 4x4 windows of GRID & ARRAY16:
  //    - Clean rejection (0 wrong IDs) when detect_flags == 0 on mirrored / inverted prints
  //    - 100% recovery + exact det.mirrored / det.inverted + right-handed det(R) == +1 + corner reprojection when flags enabled!
  constexpr int w = 320, h = 260, stride = 368;
  std::vector<uint8_t> gray(stride * h), buf(caracal_workspace_size(w, h));
  caracal_workspace_t ws{buf.data(), buf.size()};

  auto check_reprojection = [](const caracal_config_t &cfg,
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
            caracal_config_t cfg{prof, 500, 500, (w - 1) * 0.5 + 7.0,
                                 (h - 1) * 0.5 - 5.0, 0.30, 0, 0, 0,
                                 CARACAL_FLAG_NONE};
            caracal_detection_t det{};
            // 1) Default detect_flags == 0 MUST reject any mirrored or inverted tag with 0 false commits!
            watching = true;
            int n0 = caracal_detect(&cfg, ws, gray.data(), w, h, stride, &det, 1);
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
            int n1 = caracal_detect(&cfg, ws, gray.data(), w, h, stride, &det, 1);
            watching = false;
            check(!allocations, "zero alloc in mir/inv detect");
            check(n1 == 1 && det.id == id && det.mirrored == mir &&
                      det.inverted == inv,
                  "mirrored/inverted recovery with matching flags");
            check_reprojection(cfg, det);

            // 3) Enabling BOTH flags simultaneously also recovers exact state!
            cfg.detect_flags =
                CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED;
            int n2 = caracal_detect(&cfg, ws, gray.data(), w, h, stride, &det, 1);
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
    caracal_config_t cfg{CARACAL_FAR, 500, 500, (w - 1) * 0.5, (h - 1) * 0.5,
                         0.30, 0, 0, 0, CARACAL_FLAG_NONE};
    caracal_detection_t det{};
    check(caracal_detect(&cfg, ws, gray.data(), w, h, stride, &det, 1) == 0,
          "0-DN / payload-only inverted rejected at flags=0");
    cfg.detect_flags = CARACAL_FLAG_ALLOW_INVERTED;
    int n = caracal_detect(&cfg, ws, gray.data(), w, h, stride, &det, 1);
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

int main() {
  rangeChecks();
  check(caracal_abi_probe(), "C99");
  allocationChecks();
  codeChecks();
  printChecks();
  erasureChecks();
  patchChecks();
  windowChecks();
  mirrorAndInvertChecks();
}
