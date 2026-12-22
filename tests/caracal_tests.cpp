#include "caracal/fwht.hpp"
#include "caracal/internal.hpp"
#include <atomic>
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
void *operator new(size_t n) {
  countCall();
  if (auto p = std::malloc(n ? n : 1))
    return p;
  throw std::bad_alloc();
}
void *operator new[](size_t n) { return ::operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete(void *p, size_t) noexcept { std::free(p); }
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
static U rotate(U w) {
  U a = 0;
  for (int i = 0; i < 64; i++)
    if (w >> i & 1)
      a |= U(1) << (i % 8 * 8 + 7 - i / 8);
  return a;
}
static void codeChecks() {
  check(word(0) == 0xe7c61ad554a79c18ULL && syncMask == 0x7a8b91494275410cULL,
        "pinned offsets");
  std::array<U, 4096> words;
  for (int i = 0; i < 4096; i++)
    words[i] = word(i);
  // The null hypothesis of a one-dimensional stripe never ties
  // an intact, noiseless payload. Enumerate all 256 stripe patterns.
  int stripe = 64;
  for (U v = 0; v < 256; ++v) {
    U rows = v * 0x0101010101010101ULL;
    U cols = rotate(rows);
    for (auto w : words)
      stripe = std::min({stripe, popcount(w ^ rows), popcount(w ^ cols)});
  }
  check(stripe == 8, "minimum distance to one-dimensional stripes");
  std::printf("nearest stripe distance %d\n", stripe);
  int all = 64;
  auto turned = words;
  for (int r = 0; r < 4; r++) {
    int d = 64;
    for (int i = 0; i < 4096; i++)
      for (int j = 0; j < 4096; j++) {
        if (!r && i == j)
          continue;
        U diff = words[i] ^ turned[j];
        d = std::min(d, std::popcount(diff));
      }
    std::printf("relative quarter turns %d distance %d\n", r, d);
    check(d == 24, "rotated distance");
    all = std::min(all, d);
    for (auto &w : turned)
      w = rotate(w);
  }
  check(all == 24, "exact distance");
  std::mt19937 rng(19);
  for (int k = 0; k < 160; k++) {
    int8_t y[64];
    for (auto &v : y)
      v = k == 0 ? 0 : k == 1 ? -128 : k == 2 ? 127 : int(rng() % 256) - 128;
    caracal_score_t expected{-1, -10000, -10000};
    for (int i = 0; i < 4096; i++) {
      int s = 0;
      for (int j = 0; j < 64; j++)
        s += sign(words[i], j) * y[j];
      if (s > expected.best)
        expected = {i, s, expected.best};
      else
        expected.next = std::max(expected.next, s);
    }
#ifdef CARACAL_TEST_LANES
    alignas(64) int16_t work[4096];
    auto test = fwht_neon(work, y);
    check(test.id == expected.id && test.best == expected.best &&
              test.next == expected.next,
          "portable 8-lane oracle");
#endif
    for (auto b : {CARACAL_AUTO, CARACAL_SCALAR, CARACAL_AVX2, CARACAL_AVX512BW,
                   CARACAL_NEON}) {
      caracal_score_t got{};
      int rc = caracal_score(y, b, &got);
      if (!caracal_available(b)) {
        check(rc == -1, "unsupported backend");
        continue;
      }
      check(!rc && got.id == expected.id && got.best == expected.best &&
                got.next == expected.next,
            "score including ties");
    }
  }
  // Dense and punctured butterflies can receive repeated frequencies.
  // In particular a full ARRAY16 sheet repeats each column sixteen times.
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
    double width = caracal_print_width(profile);
    check(width == (side == 16                ? 16
                    : profile == CARACAL_GRID ? 11
                                              : 12),
          "physical print width");
    for (int id = 0; id < 4096; id++) {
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
  constexpr int w = 640, h = 480, stride = 653;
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
        check(count == 1 && out[0].id == 93 && out[0].pose_valid,
              "synthetic detection");
      // The full scan traverses the halo dilation and the edge tiles.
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
  // No print boundary in view. Keep either a 3 by 4 patch, a 4 by 4
  // patch spanning the center or the connected arms of an L.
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
  // Actual binary printing and blind recovery at every relative offset
  // and signed orientation, including the highest legal ID.
  constexpr int pitch = 20, w = 104;
  std::vector<uint8_t> gray(w * w, 127),
      workspace(caracal_workspace_size(w, w));
  for (auto profile : {CARACAL_GRID, CARACAL_ARRAY16}) {
    int side = profile == CARACAL_GRID ? 8 : 16;
    double width = caracal_print_width(profile);
    caracal_config_t cfg{profile, 600, 600, 51.5, 51.5, .5, 0, 0};
    for (int y = 0; y <= side - 4; y++)
      for (int x = 0; x <= side - 4; x++)
        for (int r : {0, 1}) {
          int id = r ? 4095 : (2037 + 17 * x + 11 * y);
          for (int j = 0; j < 80; j++)
            for (int i = 0; i < 80; i++) {
              double u = (x + (i + .5) / pitch - side * .5) / width;
              double v = (y + (j + .5) / pitch - side * .5) / width;
              int k = (12 + j) * w + 12 + i;
              gray[r ? w * w - 1 - k : k] =
                  caracal_ink(profile, id, 0, u, v) ? 235 : 12;
            }
          caracal_detection_t out;
          watching = true;
          int n = caracal_detect(&cfg, {workspace.data(), workspace.size()},
                                 gray.data(), w, w, w, &out, 1);
          watching = false;
          check(n == 1 && out.id == id && out.pose_valid &&
                    out.mesh_count >= 4 && !allocations,
                "blind 4x4 ID");
          double sg = r ? -1 : 1;
          double cx = 51.5 + sg * pitch * (side * .5 - 2 - x),
                 cy = 51.5 + sg * pitch * (side * .5 - 2 - y);
          check(std::abs(out.corners[0] + sg * width * pitch * .5 - cx) < .1 &&
                    std::abs(out.corners[1] + sg * width * pitch * .5 - cy) <
                        .1,
                "blind window position and orientation");
        }
  }
}
static void erasureChecks() {
  constexpr int w = 160;
  std::vector<uint8_t> gray(w * w, 140),
      workspace(caracal_workspace_size(w, w));
  caracal_workspace_t ws{workspace.data(), workspace.size()};
  for (auto p : {CARACAL_GRID, CARACAL_FAR})
    for (int r = 0; r < 4; r++) {
      caracal_config_t cfg{
          p, 600, 600, 79.5, 79.5, .5, 0, 0, 0x003c3c3c3c0000ULL | 2};
      int n = int(10 * caracal_print_width(p));
      for (int y = 0; y < n; y++)
        for (int x = 0; x < n; x++) {
          int i = x, j = y;
          for (int k = 0; k < r; k++) {
            int a = i;
            i = n - 1 - j;
            j = a;
          }
          int a = x - (n / 2 - 40), b = y - (n / 2 - 40);
          bool erase = a >= 0 && a < 80 && b >= 0 && b < 80 &&
                       (cfg.erasure_mask >> (a / 10 + b / 10 * 8) & 1);
          bool ink =
              caracal_ink(p, 601, 0, (x + .5) / n - .5, (y + .5) / n - .5);
          gray[((w - n) / 2 + j) * w + (w - n) / 2 + i] =
              (ink ^ erase) ? 235 : 12;
        }
      caracal_detection_t hit{};
      auto run = [&] {
        return caracal_detect(&cfg, ws, gray.data(), w, w, w, &hit, 1);
      };
      check(run() == 1 && hit.id == 601 && hit.pose_valid,
            "rotated caller mask");
      cfg.erasure_mask = ~uint64_t(0);
      check(run() == 0, "fully erased");
      cfg.profile = CARACAL_ARRAY16;
      check(run() == -1, "sheet mask unsupported");
    }
}
static void rangeChecks() {
  // A convex sum of absolute values attains a maximum on the vertices
  // of the 12-dimensional sample box. Four pip slots use y[0..3].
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
}
