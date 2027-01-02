#include "../tests/image.hpp"
#include "caracal/caracal.h"
#include "caracal/geometry.hpp"
#include <array>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

static bool watching = false;
static int allocations = 0;
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  allocations += watching;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m, size_t n) {
  allocations += watching;
  return __real_calloc(m, n);
}
void *__wrap_realloc(void *p, size_t n) {
  allocations += watching;
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  allocations += watching;
  return __real_aligned_alloc(a, n);
}
}
#endif

namespace {

#define REQUIRE(x)                                                             \
  do {                                                                         \
    if (!(x)) {                                                                \
      std::fprintf(stderr, "%s:%d: REQUIRE failed: %s\n", __FILE__, __LINE__,  \
                   #x);                                                        \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

uint64_t splitmix64(uint64_t &x) noexcept {
  x += 0x9E3779B97F4A7C15ULL;
  uint64_t z = x;
  z = (z ^ (z >> 30u)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27u)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31u);
}

double u01_open(uint64_t &rng) noexcept {
  return (static_cast<double>(splitmix64(rng) >> 11u) + 0.5) *
         (1.0 / 9007199254740992.0);
}

double rand_norm(uint64_t &rng) noexcept {
  const double u1 = u01_open(rng);
  const double u2 = u01_open(rng);
  return std::sqrt(-2.0 * std::log(u1)) *
         std::cos((u2 - 0.5) * 6.28318530717958647692);
}

struct SizeInfo {
  uint32_t size;
  size_t payload_bytes;
  int active_side;
  int frame_side;
  int printed_side;
};

constexpr SizeInfo kSizes[3] = {
    {CARACAL_DATA_16B, 16u, 20, 22, 26},
    {CARACAL_DATA_32B, 32u, 26, 28, 32},
    {CARACAL_DATA_64B, 64u, 34, 36, 40},
};

struct DataHarness {
  caracal_data_config_t cfg{};
  caracal_data_detection_t hit{};
  std::vector<uint8_t> image;
  std::vector<uint8_t> scratch;
  caracal_workspace_t ws{};
  int w = 0;
  int h = 0;
  int stride = 0;
  int count = 0;

  DataHarness(int cols = 384, int rows = 384, int pitch = 395)
      : image(static_cast<size_t>(pitch) * static_cast<size_t>(rows), 235u),
        scratch(caracal_data_workspace_size(cols, rows) + 2u, 93u),
        ws{scratch.data() + 1, scratch.size() - 2u},
        w(cols),
        h(rows),
        stride(pitch) {
    REQUIRE(caracal_data_workspace_size(cols, rows) > 0u);
    caracal_data_config_init(&cfg);
    caracal_data_detection_init(&hit);
    cfg.marker.size = CARACAL_DATA_16B;
    cfg.marker.tenant = 0x13579BDFu;
    cfg.marker.side_m = 0.11;
    cfg.camera.fx = 900.0;
    cfg.camera.fy = 900.0;
    cfg.camera.cx = (w - 1) * 0.5;
    cfg.camera.cy = (h - 1) * 0.5;
  }

  caracal_status_t run() {
    count = -7;
    allocations = 0;
    watching = true;
    const caracal_status_t st =
        caracal_data_detect(&cfg, ws, gray_view(image.data(), w, h, stride), &hit, &count);
    watching = false;
    REQUIRE(scratch.front() == 93u && scratch.back() == 93u);
    REQUIRE(allocations == 0);
    return st;
  }

  void expect_reject(caracal_status_t expected) {
    const caracal_data_detection_t snap = hit;
    REQUIRE(run() == expected);
    REQUIRE(count == (stride<w || stride>INT_MAX/h ? -7 : 0));
    REQUIRE(std::memcmp(&hit, &snap, sizeof(snap)) == 0);
  }
};

void check_pose_valid(const caracal_pose_t &pose, double max_reproj = 2.5) {
  REQUIRE(pose.covariance_valid == 1);
  REQUIRE(pose.matched_markers == 1);
  REQUIRE(pose.inliers >= 4 && pose.inliers <= 9);
  REQUIRE(pose.pose.translation[2] > 0.02);
  REQUIRE(std::isfinite(pose.reproj_err_px) && pose.reproj_err_px < max_reproj);
  const double *r = pose.pose.rotation;
  const double det = r[0] * (r[4] * r[8] - r[5] * r[7]) -
                     r[1] * (r[3] * r[8] - r[5] * r[6]) +
                     r[2] * (r[3] * r[7] - r[4] * r[6]);
  REQUIRE(std::abs(det - 1.0) < 1e-9);
  for (int i = 0; i < 6; ++i) {
    REQUIRE(pose.pose_cov[7 * i] > 0.0);
    for (int j = 0; j < 6; ++j) {
      REQUIRE(std::abs(pose.pose_cov[6 * i + j] - pose.pose_cov[6 * j + i]) <
              1e-12);
    }
  }
}

void test_contract_and_abi() {
  watching = true;
  allocations = 0;
  caracal_data_print_init(nullptr);
  caracal_data_config_init(nullptr);
  caracal_data_detection_init(nullptr);
  for (int bad : {INT_MIN, -1, 0, 1, 31, 16385, INT_MAX}) {
    REQUIRE(caracal_data_workspace_size(bad, 384) == 0u);
    REQUIRE(caracal_data_workspace_size(384, bad) == 0u);
  }
  REQUIRE(caracal_data_workspace_size(32, 32) > 0u);
  REQUIRE(caracal_data_workspace_size(16384, 16384) > 0u);
  watching = false;
  REQUIRE(allocations == 0);

  DataHarness t;
  auto &m = t.cfg.marker;
  REQUIRE(t.cfg.abi_version == CARACAL_ABI_VERSION);
  REQUIRE(t.cfg.struct_size == sizeof(t.cfg));
  REQUIRE(t.cfg.backend == CARACAL_AUTO);
  REQUIRE(t.cfg.effort == CARACAL_DATA_DEEP);
  REQUIRE(t.cfg.max_verify_calls == 64u);
  REQUIRE(t.cfg.reserved == 0u);
  REQUIRE(m.abi_version == CARACAL_ABI_VERSION);
  REQUIRE(m.struct_size == sizeof(m));
  REQUIRE(m.key_mode == CARACAL_DATA_PUBLIC);
  REQUIRE(m.reserved == 0u);

  t.hit.payload[5] = 0x5Au; // sentinel to confirm untouched on reject/miss
  for (uint32_t *v :
       {&t.cfg.abi_version, &t.cfg.struct_size, &m.abi_version, &m.struct_size,
        &t.cfg.camera.abi_version, &t.cfg.camera.struct_size,
        &t.hit.abi_version, &t.hit.struct_size}) {
    ++(*v);
    t.expect_reject(CARACAL_ABI_MISMATCH);
    --(*v);
  }

  for (uint32_t *v :
       {&m.reserved, &t.cfg.reserved, &t.cfg.camera.reserved, &t.hit.reserved}) {
    *v = 1u;
    t.expect_reject(CARACAL_INVALID_ARGUMENT);
    *v = 0u;
  }

  for (uint32_t bad_sz : {0u, 4u, 99u, UINT32_MAX}) {
    m.size = bad_sz;
    t.expect_reject(CARACAL_INVALID_ARGUMENT);
  }
  m.size = CARACAL_DATA_16B;

  for (uint32_t bad_km : {0u, 3u, UINT32_MAX}) {
    m.key_mode = bad_km;
    t.expect_reject(CARACAL_INVALID_ARGUMENT);
  }
  m.key_mode = CARACAL_DATA_PUBLIC;
  m.key[7] = 1u;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  m.key[7] = 0u;

  m.key_mode = CARACAL_DATA_SECRET;
  t.expect_reject(CARACAL_INVALID_ARGUMENT); // all-zero secret key forbidden
  std::memcpy(m.key, "CARACAL_DATA_P1!", 16u);
  t.expect_reject(CARACAL_INVALID_ARGUMENT); // public domain constant forbidden
  std::memset(m.key, 0, 16u);
  m.key_mode = CARACAL_DATA_PUBLIC;

  for (double bad_side :
       {-1.0, 0.0, 1e8, std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()}) {
    m.side_m = bad_side;
    t.expect_reject(CARACAL_INVALID_ARGUMENT);
  }
  m.side_m = 0.11;

  t.cfg.effort = 4u;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  t.cfg.effort = CARACAL_DATA_DEEP;

  for (uint32_t bad_vc : {0u, 65u, UINT32_MAX}) {
    t.cfg.max_verify_calls = bad_vc;
    t.expect_reject(CARACAL_INVALID_ARGUMENT);
  }
  t.cfg.max_verify_calls = 64u;

  t.cfg.backend = 6u;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  for (int be = 1; be <= 5; ++be) {
    if (!caracal_available(be)) {
      t.cfg.backend = static_cast<uint32_t>(be);
      t.expect_reject(CARACAL_UNSUPPORTED_BACKEND);
    }
  }
  t.cfg.backend = CARACAL_AUTO;

  t.cfg.camera.fx = 0.0;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  t.cfg.camera.fx = 900.0;

  t.stride = t.w - 1;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  t.stride = INT_MAX;
  t.expect_reject(CARACAL_INVALID_ARGUMENT);
  t.stride = 395;

  --t.ws.bytes;
  t.expect_reject(CARACAL_BUFFER_TOO_SMALL);
  ++t.ws.bytes;

  // Null pointers and overlapping spans
  for (int k = 0; k <= 6; ++k) {
    int cnt = 5;
    const caracal_status_t st = caracal_data_detect(k == 0 ? nullptr : &t.cfg, k == 1 ? caracal_workspace_t{}
               : (k == 5 ? caracal_workspace_t{t.image.data(), t.ws.bytes}
                         : (k == 6 ? caracal_workspace_t{t.ws.data, SIZE_MAX}
                                   : t.ws)), gray_view(k == 2 ? nullptr : t.image.data(), t.w, t.h, t.stride), k == 3 ? nullptr : &t.hit, k == 4 ? nullptr : &cnt);
    REQUIRE(st == CARACAL_INVALID_ARGUMENT);
  }

  // Blank frame -> CARACAL_OK, count == 0, hit untouched
  t.expect_reject(CARACAL_OK);

  // Small valid frame (32x32) -> CARACAL_OK, count == 0, hit untouched
  {
    DataHarness small(32, 32, 32);
    small.hit.payload[0] = 0xCCu;
    small.expect_reject(CARACAL_OK);
  }

  // Print/render API validation
  uint8_t pay[16] = {1, 2, 3};
  uint8_t grid[26 * 26] = {};
  int cells = 0;
  REQUIRE(caracal_data_encode_grid(nullptr, pay, 16u, nullptr, 0u, &cells) ==
          CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_encode_grid(&m, nullptr, 16u, nullptr, 0u, &cells) ==
          CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_encode_grid(&m, pay, 16u, nullptr, 0u, nullptr) ==
          CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_encode_grid(&m, pay, 15u, nullptr, 0u, &cells) ==
          CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_encode_grid(&m, pay, 16u, nullptr, 10u, &cells) ==
          CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_encode_grid(&m, pay, 16u, grid, sizeof(grid) - 1u,
                                   &cells) == CARACAL_BUFFER_TOO_SMALL);
  // Overlapping payload and ink output
  REQUIRE(caracal_data_encode_grid(&m, grid, 16u, grid, sizeof(grid), &cells) ==
          CARACAL_INVALID_ARGUMENT);

  std::vector<uint8_t> gray(260u * 260u, 0u);
  REQUIRE(caracal_data_render_gray(&m, pay, 16u, 26 * 7, gray.data(), 26 * 7,
                                   gray.size()) == CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_render_gray(&m, pay, 16u, 260 + 1, gray.data(), 261,
                                   gray.size()) == CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_data_render_gray(&m, pay, 16u, 260, gray.data(), 260,
                                   260u * 260u - 1u) ==
          CARACAL_BUFFER_TOO_SMALL);

  size_t svg_req = 0u;
  REQUIRE(caracal_data_render_svg(&m, pay, 16u, nullptr, 0u, &svg_req) ==
          CARACAL_OK);
  REQUIRE(svg_req > 64u);
  std::vector<char> svg(svg_req, '\0');
  REQUIRE(caracal_data_render_svg(&m, pay, 16u, svg.data(), svg_req - 1u,
                                  &svg_req) == CARACAL_BUFFER_TOO_SMALL);
  REQUIRE(caracal_data_render_svg(&m, pay, 16u, svg.data(), svg_req,
                                  &svg_req) == CARACAL_OK);
  REQUIRE(std::strlen(svg.data()) + 1u == svg_req);
  REQUIRE(std::strstr(svg.data(), "<svg ") == svg.data());
  REQUIRE(std::strstr(svg.data(), "</svg>\n") != nullptr);
}

void test_digital_roundtrip_and_backends() {
  for (const SizeInfo &si : kSizes) {
    for (int mode = 0; mode < 4; ++mode) {
      const int pixels = si.printed_side * 12;
      const int pitch = pixels + 11;
      DataHarness h(pixels, pixels, pitch);
      h.cfg.marker.size = si.size;
      h.cfg.marker.tenant = 0xA5A50000u + static_cast<uint32_t>(mode);
      h.cfg.marker.side_m = 0.12;
      if (mode == 3) {
        h.cfg.marker.key_mode = CARACAL_DATA_SECRET;
        for (int i = 0; i < 16; ++i) {
          h.cfg.marker.key[i] = static_cast<uint8_t>(0x31u + 17u * i);
        }
      }

      uint8_t payload[64] = {};
      for (size_t i = 0; i < si.payload_bytes; ++i) {
        if (mode == 0) {
          payload[i] = 0x00u;
        } else if (mode == 1) {
          payload[i] = 0xFFu;
        } else {
          payload[i] = static_cast<uint8_t>(0x80u + ((i * 37u + mode * 13u) & 0x7Fu));
        }
      }

      // Verify grid invariants (quiet zone == 0, 1-cell outer frame == 1)
      int side = 0;
      uint8_t grid[40 * 40] = {};
      allocations = 0;
      watching = true;
      REQUIRE(caracal_data_encode_grid(&h.cfg.marker, payload, si.payload_bytes,
                                       grid, static_cast<size_t>(si.printed_side * si.printed_side),
                                       &side) == CARACAL_OK);
      REQUIRE(caracal_data_render_gray(&h.cfg.marker, payload, si.payload_bytes,
                                       pixels, h.image.data(), h.stride,
                                       h.image.size()) == CARACAL_OK);
      watching = false;
      REQUIRE(allocations == 0);
      REQUIRE(side == si.printed_side);

      for (int y = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x) {
          const uint8_t v = grid[y * side + x];
          REQUIRE(v <= 1u);
          if (x < 2 || x >= side - 2 || y < 2 || y >= side - 2) {
            REQUIRE(v == 0u);
          } else if (x == 2 || x == side - 3 || y == 2 || y == side - 3) {
            REQUIRE(v == 1u);
          }
        }
      }

      // Verify all 4 effort tiers decode cleanly
      for (uint32_t eff : {CARACAL_DATA_ULTRA_FAST, CARACAL_DATA_FAST,
                           CARACAL_DATA_BALANCED, CARACAL_DATA_DEEP}) {
        h.cfg.effort = eff;
        h.cfg.backend = CARACAL_SCALAR;
        REQUIRE(h.run() == CARACAL_OK && h.count == 1);
        REQUIRE(h.hit.abi_version == CARACAL_ABI_VERSION);
        REQUIRE(h.hit.struct_size == sizeof(h.hit));
        REQUIRE(h.hit.size == si.size);
        REQUIRE(h.hit.tenant == h.cfg.marker.tenant);
        REQUIRE(h.hit.payload_bytes == si.payload_bytes);
        REQUIRE(h.hit.verify_calls >= 1u && h.hit.verify_calls <= 64u);
        REQUIRE(h.hit.mask_id < 4u);
        REQUIRE(h.hit.reserved == 0u);
        REQUIRE(std::memcmp(h.hit.payload, payload, si.payload_bytes) == 0);
        for (size_t i = si.payload_bytes; i < 64u; ++i) {
          REQUIRE(h.hit.payload[i] == 0u);
        }
        check_pose_valid(h.hit.pose);
      }

      // Bit-exact backend parity across all compiled backends
      h.cfg.effort = CARACAL_DATA_DEEP;
      h.cfg.backend = CARACAL_SCALAR;
      REQUIRE(h.run() == CARACAL_OK && h.count == 1);
      const caracal_data_detection_t ref = h.hit;
      for (int be = CARACAL_AUTO; be <= CARACAL_WASM_SIMD128; ++be) {
        if (be == CARACAL_AUTO || caracal_available(be)) {
          h.cfg.backend = static_cast<uint32_t>(be);
          REQUIRE(h.run() == CARACAL_OK && h.count == 1);
          REQUIRE(std::memcmp(&ref, &h.hit, sizeof(ref)) == 0);
        }
      }
      h.cfg.backend = CARACAL_AUTO;

      // Wrong tenant must reject cleanly with count == 0 and untouched output
      h.hit.payload[0] ^= 0xAAu;
      h.cfg.marker.tenant ^= 1u;
      h.expect_reject(CARACAL_OK);
      h.cfg.marker.tenant ^= 1u;

      // Wrong configured tag size must reject cleanly with count == 0
      h.cfg.marker.size =
          (si.size == CARACAL_DATA_16B) ? CARACAL_DATA_32B : CARACAL_DATA_16B;
      h.expect_reject(CARACAL_OK);
      h.cfg.marker.size = si.size;

      // Wrong secret key must reject cleanly with count == 0
      if (mode == 3) {
        h.cfg.marker.key[0] ^= 0x01u;
        h.expect_reject(CARACAL_OK);
        h.cfg.marker.key[0] ^= 0x01u;
      }
    }
  }
}

void test_distorted_camera() {
  constexpr int W = 384, H = 384;
  DataHarness h(W, H, W + 5);
  h.cfg.marker.size = CARACAL_DATA_32B;
  h.cfg.marker.tenant = 0x42424242u;
  h.cfg.marker.side_m = 0.14;
  h.cfg.camera.model = CARACAL_BROWN_CONRADY;
  h.cfg.camera.fx = 520.0;
  h.cfg.camera.fy = 515.0;
  h.cfg.camera.cx = 191.5;
  h.cfg.camera.cy = 191.5;
  h.cfg.camera.k1 = -0.18;
  h.cfg.camera.k2 = 0.04;

  uint8_t payload[32];
  for (int i = 0; i < 32; ++i) {
    payload[i] = static_cast<uint8_t>(0x10u + 7u * i);
  }
  uint8_t grid[32 * 32] = {};
  int side = 0;
  REQUIRE(caracal_data_encode_grid(&h.cfg.marker, payload, 32u, grid,
                                   sizeof(grid), &side) == CARACAL_OK);
  REQUIRE(side == 32);

  // Render tag on plane Z = 0.30 m in front of distorted Brown-Conrady camera
  const double total_m = h.cfg.marker.side_m * (32.0 / 28.0);
  const double z_m = 0.30;
  for (int py = 0; py < H; ++py) {
    uint8_t *row = h.image.data() + static_cast<size_t>(py) * h.stride;
    for (int px = 0; px < W; ++px) {
      double acc = 0.0;
      for (int sy = 0; sy < 2; ++sy) {
        for (int sx = 0; sx < 2; ++sx) {
          const caracal::P ray = caracal::geo::unproject(
              h.cfg.camera, {px + (sx - 0.5) * 0.5, py + (sy - 0.5) * 0.5});
          if (!(std::isfinite(ray.x) && std::isfinite(ray.y) &&
                std::abs(ray.x) < 1e4 && std::abs(ray.y) < 1e4)) {
            acc += 220.0;
            continue;
          }
          const double X = ray.x * z_m;
          const double Y = ray.y * z_m;
          const double u = X / total_m + 0.5;
          const double v = Y / total_m + 0.5;
          if (u >= 0.0 && u < 1.0 && v >= 0.0 && v < 1.0) {
            const int gx = std::min(side - 1, static_cast<int>(u * side));
            const int gy = std::min(side - 1, static_cast<int>(v * side));
            acc += grid[gy * side + gx] ? 25.0 : 220.0;
          } else {
            acc += 220.0;
          }
        }
      }
      row[px] = static_cast<uint8_t>(acc * 0.25 + 0.5);
    }
  }

  REQUIRE(h.run() == CARACAL_OK && h.count == 1);
  REQUIRE(std::memcmp(h.hit.payload, payload, 32u) == 0);
  check_pose_valid(h.hit.pose);
  REQUIRE(std::abs(h.hit.pose.pose.translation[2] - z_m) < 0.015);
}

enum SceneKind : int {
  kSceneClean = 0,
  kSceneBlur2px = 1,
  kSceneGlare10 = 2,
  kSceneGlare25 = 3,
  kSceneOcc25 = 4,
  kSceneTilt40 = 5,
  kSceneSnr6dB = 6,
  kSceneComb110 = 7,
};

void render_projective_scene(const uint8_t *printed_ink, int P_side,
                             SceneKind sk, uint64_t seed, uint8_t *out_gray,
                             int out_stride) {
  struct ScCfg {
    double tilt_deg, psf_sigma, glare_frac;
    int streaks;
    double occ_frac, noise_sigma;
  };
  static constexpr ScCfg kCfgs[8] = {
      {0.0, 0.45, 0.00, 0, 0.00, 1.50},
      {5.0, 2.00, 0.00, 0, 0.00, 2.00},
      {8.0, 0.65, 0.10, 1, 0.00, 2.00},
      {8.0, 0.65, 0.25, 2, 0.00, 2.00},
      {8.0, 0.65, 0.00, 0, 0.25, 2.00},
      {40.0, 0.65, 0.00, 0, 0.00, 2.00},
      {8.0, 0.65, 0.00, 0, 0.00, 40.10},
      {25.0, 1.60, 0.10, 1, 0.00, 2.00},
  };
  const ScCfg &sc = kCfgs[static_cast<int>(sk)];
  constexpr int kW = 384, kH = 384;
  constexpr double kFocal = 900.0, kCx = 191.5, kCy = 191.5;
  constexpr double kSpanMm = 140.0;
  constexpr double kNomZMm = kFocal * kSpanMm / 256.0;
  constexpr double kPi = 3.14159265358979323846;

  uint64_t rng = seed ? seed : 0x9E3779B97F4A7C15ULL;
  auto unif = [&](double a, double b) { return a + (b - a) * u01_open(rng); };

  const double tilt = sc.tilt_deg * (kPi / 180.0);
  const double azim = unif(-kPi, kPi);
  const double roll = unif(-kPi, kPi);
  const double sa = std::sin(azim), ca = std::cos(azim);
  const double st = std::sin(tilt), ct = std::cos(tilt);
  const double sr = std::sin(roll), cr = std::cos(roll);
  const double M[9] = {ct * ca, -ct * sa, st, sa, ca, 0.0, -st * ca, st * sa, ct};
  const double R[9] = {
      cr * M[0] - sr * M[3], cr * M[1] - sr * M[4], cr * M[2] - sr * M[5],
      sr * M[0] + cr * M[3], sr * M[1] + cr * M[4], sr * M[2] + cr * M[5],
      M[6],                  M[7],                  M[8]};

  const double xy_j = (sc.tilt_deg == 0.0) ? 8.0 : 14.0;
  const double tx = unif(-xy_j, xy_j), ty = unif(-xy_j, xy_j);
  const double tz = kNomZMm + ((sc.tilt_deg == 0.0) ? 0.0 : unif(-10.0, 10.0));

  const int occ_shape = static_cast<int>(splitmix64(rng) & 3ULL);
  const double occ_ang = unif(0.0, 2.0 * kPi);
  const double occ_luma = unif(82.0, 104.0);
  const double soa = std::sin(occ_ang), coa = std::cos(occ_ang);

  struct Streak {
    double cx, cy, nx, ny, hw, amp;
  } streaks[2]{};
  const int n_streaks = (sc.glare_frac > 0.0) ? sc.streaks : 0;
  for (int i = 0; i < n_streaks; ++i) {
    const double ang = unif(0.0, kPi);
    streaks[i].cx = unif(0.24, 0.76);
    streaks[i].cy = unif(0.24, 0.76);
    streaks[i].nx = std::cos(ang);
    streaks[i].ny = std::sin(ang);
    streaks[i].hw = (0.42 * sc.glare_frac) / static_cast<double>(n_streaks);
    streaks[i].amp = unif(200.0, 260.0);
  }
  uint64_t nrng = splitmix64(rng);

  auto is_occ = [&](double up, double vp) -> bool {
    if (sc.occ_frac <= 0.0) return false;
    const double dx = up - 0.5, dy = vp - 0.5;
    const double x = 0.5 + coa * dx - soa * dy;
    const double y = 0.5 + soa * dx + coa * dy;
    if (occ_shape == 0) return x <= sc.occ_frac;
    if (occ_shape == 1) {
      const double lim = std::sqrt(sc.occ_frac);
      return x <= lim && y <= lim;
    }
    if (occ_shape == 2) {
      return ((x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5)) <=
             (sc.occ_frac / kPi);
    }
    return x <= sc.occ_frac;
  };

  const double r0[3] = {R[0] * kSpanMm, R[3] * kSpanMm, R[6] * kSpanMm};
  const double r1[3] = {R[1] * kSpanMm, R[4] * kSpanMm, R[7] * kSpanMm};
  const double t0[3] = {tx - 0.5 * (r0[0] + r1[0]), ty - 0.5 * (r0[1] + r1[1]),
                        tz - 0.5 * (r0[2] + r1[2])};
  double H[9], Hinv[9];
  const double cols[3][3] = {
      {r0[0], r0[1], r0[2]}, {r1[0], r1[1], r1[2]}, {t0[0], t0[1], t0[2]}};
  for (int j = 0; j < 3; ++j) {
    H[j] = kFocal * cols[j][0] + kCx * cols[j][2];
    H[3 + j] = kFocal * cols[j][1] + kCy * cols[j][2];
    H[6 + j] = cols[j][2];
  }
  const double det = H[0] * (H[4] * H[8] - H[5] * H[7]) -
                     H[1] * (H[3] * H[8] - H[5] * H[6]) +
                     H[2] * (H[3] * H[7] - H[4] * H[6]);
  const double inv = 1.0 / det;
  Hinv[0] = (H[4] * H[8] - H[5] * H[7]) * inv;
  Hinv[1] = (H[2] * H[7] - H[1] * H[8]) * inv;
  Hinv[2] = (H[1] * H[5] - H[2] * H[4]) * inv;
  Hinv[3] = (H[5] * H[6] - H[3] * H[8]) * inv;
  Hinv[4] = (H[0] * H[8] - H[2] * H[6]) * inv;
  Hinv[5] = (H[2] * H[3] - H[0] * H[5]) * inv;
  Hinv[6] = (H[3] * H[7] - H[4] * H[6]) * inv;
  Hinv[7] = (H[1] * H[6] - H[0] * H[7]) * inv;
  Hinv[8] = (H[0] * H[4] - H[1] * H[3]) * inv;

  std::vector<float> work_a(kW * kH), work_b(kW * kH);
  for (int py = 0; py < kH; ++py) {
    for (int px = 0; px < kW; ++px) {
      double acc = 0.0;
      for (int sy = 0; sy < 4; ++sy) {
        const double v = py + (sy - 1.5) * 0.25;
        const double X = Hinv[1] * v + Hinv[2];
        const double Y = Hinv[4] * v + Hinv[5];
        const double D = Hinv[7] * v + Hinv[8];
        for (int sx = 0; sx < 4; ++sx) {
          const double u = px + (sx - 1.5) * 0.25;
          const double den = Hinv[6] * u + D;
          if (std::abs(den) < 1e-12) {
            acc += 190.0;
            continue;
          }
          const double up = (X + Hinv[0] * u) / den;
          const double vp = (Y + Hinv[3] * u) / den;
          double lum = 190.0;
          if (is_occ(up, vp)) {
            lum = occ_luma;
          } else if (up >= 0.0 && up < 1.0 && vp >= 0.0 && vp < 1.0) {
            const int mx = std::min(P_side - 1, static_cast<int>(up * P_side));
            const int my = std::min(P_side - 1, static_cast<int>(vp * P_side));
            lum = printed_ink[my * P_side + mx] ? 30.0 : 190.0;
          }
          for (int st_i = 0; st_i < n_streaks; ++st_i) {
            if (up >= -0.10 && up <= 1.10 && vp >= -0.10 && vp <= 1.10) {
              const double dist =
                  std::abs((up - streaks[st_i].cx) * streaks[st_i].nx +
                           (vp - streaks[st_i].cy) * streaks[st_i].ny);
              if (dist <= streaks[st_i].hw) {
                lum += streaks[st_i].amp;
              } else if (dist <= 2.3 * streaks[st_i].hw) {
                const double tb =
                    (dist - streaks[st_i].hw) / (1.3 * streaks[st_i].hw);
                lum += streaks[st_i].amp * std::exp(-2.6 * tb * tb);
              }
            }
          }
          if (lum > 255.0) lum = 255.0;
          acc += lum;
        }
      }
      work_a[py * kW + px] = static_cast<float>(acc * 0.0625);
    }
  }

  const double sig = std::max(0.35, sc.psf_sigma);
  const int rad = std::clamp(static_cast<int>(sig * 3.0 + 0.999), 1, 9);
  double kern[21] = {}, ksum = 0.0;
  for (int k = -rad; k <= rad; ++k) {
    kern[k + rad] = std::exp(-0.5 * (k * k) / (sig * sig));
    ksum += kern[k + rad];
  }
  for (int k = 0; k <= 2 * rad; ++k) kern[k] /= ksum;

  for (int y = 0; y < kH; ++y) {
    for (int x = 0; x < kW; ++x) {
      double s = 0.0;
      for (int k = -rad; k <= rad; ++k) {
        s += work_a[y * kW + std::clamp(x + k, 0, kW - 1)] * kern[k + rad];
      }
      work_b[y * kW + x] = static_cast<float>(s);
    }
  }
  for (int y = 0; y < kH; ++y) {
    for (int x = 0; x < kW; ++x) {
      double s = 0.0;
      for (int k = -rad; k <= rad; ++k) {
        s += work_b[std::clamp(y + k, 0, kH - 1) * kW + x] * kern[k + rad];
      }
      work_a[y * kW + x] = static_cast<float>(s);
    }
  }

  if (sk == kSceneComb110) {
    for (int y = 0; y < kH; ++y) {
      for (int x = 0; x < 110; ++x) {
        work_a[y * kW + x] = 230.0f;
      }
    }
  }

  for (int y = 0; y < kH; ++y) {
    uint8_t *row = out_gray + static_cast<size_t>(y) * out_stride;
    for (int x = 0; x < kW; ++x) {
      const double v = work_a[y * kW + x] + sc.noise_sigma * rand_norm(nrng);
      const int iv = std::clamp(static_cast<int>(std::lround(v)), 1, 255);
      row[x] = static_cast<uint8_t>(iv);
    }
  }
}

// A flat patch leaves a mix of erasures and weak signs at the boundary.
void test_occlusion_boundary() {
  DataHarness h;
  const auto &si = kSizes[2];
  h.cfg.marker.size = CARACAL_DATA_64B;
  h.cfg.marker.side_m = 0.14 * si.frame_side / si.printed_side;
  uint64_t seed = 98032500ULL;
  uint8_t payload[64], grid[40 * 40];
  for (auto &byte : payload) byte = static_cast<uint8_t>(splitmix64(seed));
  int side = 0;
  REQUIRE(caracal_data_encode_grid(&h.cfg.marker, payload, sizeof(payload), grid,
                                   sizeof(grid), &side) == CARACAL_OK);
  render_projective_scene(grid, side, kSceneOcc25, seed, h.image.data(), h.stride);
  REQUIRE(h.run() == CARACAL_OK && h.count == 1);
  REQUIRE(h.hit.verify_calls == 2 && h.hit.payload_bytes == sizeof(payload));
  REQUIRE(std::memcmp(h.hit.payload, payload, sizeof(payload)) == 0);
  check_pose_valid(h.hit.pose);
}

void test_projective_torture_and_noise() {
  DataHarness h(384, 384, 392);
  h.cfg.camera.fx = 900.0;
  h.cfg.camera.fy = 900.0;
  h.cfg.camera.cx = 191.5;
  h.cfg.camera.cy = 191.5;

  // 1. Clean, blur_2px, glare_10pct, occ_25pct, 40-deg tilt, and 6 dB SNR across 16B/32B/64B
  const SceneKind core_scenes[6] = {kSceneClean,  kSceneBlur2px, kSceneGlare10,
                                    kSceneOcc25,  kSceneTilt40,  kSceneSnr6dB};
  for (const SizeInfo &si : kSizes) {
    h.cfg.marker.size = si.size;
    h.cfg.marker.side_m = 0.14 * (static_cast<double>(si.frame_side) /
                                  static_cast<double>(si.printed_side));
    uint64_t rng = 0xD00DFEED0000ULL + si.size * 997ULL;
    for (int s_idx = 0; s_idx < 6; ++s_idx) {
      int passed = 0;
      constexpr int kTrials = 4;
      for (int tr = 0; tr < kTrials; ++tr) {
        uint8_t payload[64] = {};
        for (size_t b = 0; b < si.payload_bytes; ++b) {
          payload[b] = static_cast<uint8_t>(splitmix64(rng));
        }
        uint8_t grid[40 * 40] = {};
        int side = 0;
        REQUIRE(caracal_data_encode_grid(&h.cfg.marker, payload, si.payload_bytes,
                                         grid, sizeof(grid), &side) == CARACAL_OK);
        render_projective_scene(
            grid, side, core_scenes[s_idx],
            98000000ULL + si.size * 10000ULL + s_idx * 500ULL + tr,
            h.image.data(), h.stride);
        REQUIRE(h.run() == CARACAL_OK);
        if (h.count == 1) {
          REQUIRE(std::memcmp(h.hit.payload, payload, si.payload_bytes) == 0);
          check_pose_valid(h.hit.pose);
          ++passed;
        }
      }
      const bool allow_miss = core_scenes[s_idx] == kSceneGlare10 ||
                              (core_scenes[s_idx] == kSceneOcc25 && si.size != CARACAL_DATA_64B);
      if (!allow_miss) {
        REQUIRE(passed == kTrials);
      } else {
        REQUIRE(passed >= 3);
      }
    }
  }

  // 2. Combined 110-col FOV crop + 25 deg tilt + blur + glare torture check
  const bool full_bench = std::getenv("CARACAL_DATA_FULL_BENCH") != nullptr;
  const int comb_trials = full_bench ? 100 : 25;
  const int min_hits[3] = {
      full_bench ? 80 : 16,
      full_bench ? 68 : 13,
      full_bench ? 55 : 10,
  };
  for (int vi = 0; vi < 3; ++vi) {
    const SizeInfo &si = kSizes[vi];
    h.cfg.marker.size = si.size;
    h.cfg.marker.side_m = 0.14 * (static_cast<double>(si.frame_side) /
                                  static_cast<double>(si.printed_side));
    uint64_t rng = 0xC1200000ULL + si.size * 1000ULL + 700ULL;
    int ok = 0;
    for (int tr = 0; tr < comb_trials; ++tr) {
      uint8_t payload[64] = {};
      for (size_t b = 0; b < si.payload_bytes; ++b) {
        payload[b] = static_cast<uint8_t>(splitmix64(rng));
      }
      uint8_t grid[40 * 40] = {};
      int side = 0;
      REQUIRE(caracal_data_encode_grid(&h.cfg.marker, payload, si.payload_bytes,
                                       grid, sizeof(grid), &side) == CARACAL_OK);
      render_projective_scene(grid, side, kSceneComb110,
                              98000000ULL + static_cast<uint64_t>(vi) * 10000ULL + 7000ULL + tr,
                              h.image.data(), h.stride);
      REQUIRE(h.run() == CARACAL_OK);
      if (h.count == 1) {
        REQUIRE(std::memcmp(h.hit.payload, payload, si.payload_bytes) == 0);
        check_pose_valid(h.hit.pose);
        ++ok;
      }
    }
    std::printf("comb_crop110_glare size=%uB hits=%d/%d\n",
                static_cast<unsigned>(si.payload_bytes), ok, comb_trials);
    REQUIRE(ok >= min_hits[vi]);
  }

  // 3. Random noise and high-contrast checkerboard decoys -> 0 false accepts, output untouched
  uint64_t nrng = 0xFA15EACC0000ULL;
  h.hit.payload[3] = 0x77u;
  for (int trial = 0; trial < 16; ++trial) {
    h.cfg.marker.size = kSizes[trial % 3].size;
    for (int y = 0; y < h.h; ++y) {
      uint8_t *row = h.image.data() + static_cast<size_t>(y) * h.stride;
      for (int x = 0; x < h.w; ++x) {
        if (trial < 10) {
          row[x] = static_cast<uint8_t>(splitmix64(nrng));
        } else {
          const bool sq = ((x / 12 + y / 12 + trial) & 1) != 0;
          row[x] = sq ? 20u : 235u;
        }
      }
    }
    h.expect_reject(CARACAL_OK);
  }
}

void test_pilot_contrast() {
  for (const auto &si : kSizes) {
    const int n = si.printed_side * 12;
    DataHarness t(n, n, n + 9);
    t.cfg.marker.size = si.size;
    uint8_t payload[64] = {};
    for (size_t i = 0; i < si.payload_bytes; ++i)
      payload[i] = static_cast<uint8_t>(i);
    for (bool noisy : {false, true}) {
      REQUIRE(caracal_data_render_gray(&t.cfg.marker, payload, si.payload_bytes,
                                       n, t.image.data(), t.stride, t.image.size()) == CARACAL_OK);
      uint64_t rng = 195;
      for (int y = 0; y < n; ++y)
        for (int x = 0; x < n; ++x) {
          auto &pixel = t.image[y * t.stride + x];
          pixel = noisy ? (pixel ? 240 : 12) + int(splitmix64(rng) % 17) - 8
                        : (pixel ? 235 : 0);
        }
      for (int backend : {CARACAL_AUTO, CARACAL_SCALAR}) {
        t.cfg.backend = backend;
        REQUIRE(t.run() == CARACAL_OK && t.count == 1);
        REQUIRE(!std::memcmp(t.hit.payload, payload, si.payload_bytes));
        check_pose_valid(t.hit.pose);
      }
      // Keep the frame and quiet zone, but erase the entire active area.
      for (int y = 36; y < n - 36; ++y)
        std::memset(t.image.data() + y * t.stride + 36, 128, n - 72);
      t.expect_reject(CARACAL_OK);
    }
  }
}

// Exercise the full ray sweep with asymmetric margins, last-row padding,
// both intensity ranges and a saturated patch over the coded cells.
void test_odd_pitched_frame() {
  DataHarness t(413, 325, 432);
  uint8_t payload[16] = {195, 14, 37};
  constexpr int n = 312;
  std::vector<uint8_t> tag(n * n);
  REQUIRE(caracal_data_render_gray(&t.cfg.marker, payload, sizeof payload, n,
                                   tag.data(), n, tag.size()) == CARACAL_OK);
  for (int paper : {235, 255}) {
    for (int y = 0; y < t.h; ++y) {
      for (int x = 0; x < t.w; ++x) {
        const int u = x - 84, v = y - 3;
        bool ink = u >= 0 && u < n && v >= 0 && v < n && !tag[v * n + u];
        bool glare = (u - 142) * (u - 142) + (v - 126) * (v - 126) < 81;
        t.image[y * t.stride + x] = glare ? 255 : ink ? 18 : paper;
      }
    }
    t.cfg.backend = CARACAL_SCALAR;
    REQUIRE(t.run() == CARACAL_OK && t.count == 1);
    REQUIRE(!std::memcmp(t.hit.payload, payload, sizeof payload));
    REQUIRE(std::abs(t.hit.pose.pose.translation[2] - 0.375) < 0.002);
    const auto reference = t.hit;
    t.cfg.backend = CARACAL_AUTO;
    REQUIRE(t.run() == CARACAL_OK && t.count == 1);
    REQUIRE(!std::memcmp(t.hit.payload, payload, sizeof payload));
    REQUIRE(!std::memcmp(t.hit.corners, reference.corners, sizeof t.hit.corners));
  }
}

// The global centroid falls in a quiet zone between differently sized tags.
// The fitted pose and corners must still refer to the original sensor.
void test_separated_prints() {
  DataHarness t(729, 653, 747);
  uint8_t payload[64] = {11, 42, 73};
  const int left[] = {43, 406, 358}, top[] = {31, 8, 317};
  // A different family can give a weak optical match to a Data print.
  caracal_render_options_t pad;
  caracal_render_options_init(&pad);
  pad.profile = CARACAL_SC2;
  pad.id = 195;
  pad.pixels = 275;
  const size_t offset = 330 * t.stride + 24;
  REQUIRE(caracal_render_gray(&pad, t.image.data() + offset, t.stride,
                              t.image.size() - offset) == CARACAL_OK);
  for (int j = 0; j < 3; ++j) {
    const auto &s = kSizes[j];
    t.cfg.marker.size = s.size;
    const int n = 8 * s.printed_side;
    std::vector<uint8_t> tag(n * n);
    REQUIRE(caracal_data_render_gray(&t.cfg.marker, payload, s.payload_bytes, n,
                                     tag.data(), n, tag.size()) == CARACAL_OK);
    for (int y = 0; y < n; ++y)
      std::memcpy(t.image.data() + (top[j] + y) * t.stride + left[j],
                  tag.data() + y * n, n);
  }
  for (int j = 0; j < 3; ++j) {
    const auto &s = kSizes[j];
    t.cfg.marker.size = s.size;
    for (int backend : {CARACAL_SCALAR, CARACAL_AUTO}) {
      t.cfg.backend = backend;
      REQUIRE(t.run() == CARACAL_OK && t.count == 1);
      REQUIRE(t.hit.size == s.size && t.hit.payload_bytes == s.payload_bytes);
      REQUIRE(!std::memcmp(t.hit.payload, payload, s.payload_bytes));
      check_pose_valid(t.hit.pose);
      REQUIRE(std::abs(t.hit.corners[0] - (left[j] + 15.5)) < 1);
      REQUIRE(std::abs(t.hit.corners[1] - (top[j] + 15.5)) < 1);
      const auto &xyz = t.hit.pose.pose.translation;
      REQUIRE(std::abs(xyz[2] - 99.0 / (8 * s.frame_side)) < .003);
      REQUIRE(std::abs(t.cfg.camera.fx * xyz[0] / xyz[2] + t.cfg.camera.cx -
                       (left[j] + 4 * s.printed_side - .5)) < 1);
      REQUIRE(std::abs(t.cfg.camera.fy * xyz[1] / xyz[2] + t.cfg.camera.cy -
                       (top[j] + 4 * s.printed_side - .5)) < 1);
    }
  }
  ++t.cfg.marker.tenant;
  t.expect_reject(CARACAL_OK);
}

// Each 176 px ink frame spans four of the 64 projection bins. Neither
// outer quiet margin may absorb a print as background texture.
void test_narrow_prints() {
  constexpr int length = 2816;
  const uint8_t payload[16] = {11, 42, 73};
  for (bool vertical : {false, true}) {
    const int w = vertical ? 256 : length, h = vertical ? length : 256;
    DataHarness t(w, h, w + 7);
    for (int mid : {length / 8, 7 * length / 8}) {
      const int x = vertical ? 24 : mid - 104;
      const int y = vertical ? mid - 104 : 24;
      const size_t off = y * t.stride + x;
      REQUIRE(caracal_data_render_gray(&t.cfg.marker, payload, sizeof payload, 208,
          t.image.data() + off, t.stride, t.image.size() - off) == CARACAL_OK);
    }
    for (int backend : {CARACAL_SCALAR, CARACAL_AUTO}) {
      t.cfg.backend = backend;
      REQUIRE(t.run() == CARACAL_OK && t.count == 1);
      REQUIRE(t.hit.payload_bytes == sizeof payload);
      REQUIRE(!std::memcmp(t.hit.payload, payload, sizeof payload));
      const double center = t.hit.corners[vertical ? 1 : 0] + 88.5;
      REQUIRE(std::abs(center - length / 8) < 1 || std::abs(center - 7 * length / 8) < 1);
      REQUIRE(std::abs(t.hit.corners[vertical ? 0 : 1] - 39.5) < 1);
    }
  }
}

void test_narrow_4k_bridge_not_bisected() {
  // 4K scene: left SC2 + narrow 3-bin (208 px) Data print at center + right text block.
  // The 64-bin light-gap splitter must not merge a multi-bin print as texture or cut through it.
  constexpr int W = 3840, H = 2160;
  std::vector<uint8_t> img(static_cast<size_t>(W) * H, 235u);
  std::vector<uint8_t> sc(500 * 500);
  caracal_render_options_t ro;
  caracal_render_options_init(&ro);
  ro.profile = CARACAL_SC2;
  ro.pixels = 500;
  ro.id = 11;
  REQUIRE(caracal_render_gray(&ro, sc.data(), 500, sc.size()) == CARACAL_OK);
  for (int y = 0; y < 500; ++y)
    std::memcpy(img.data() + static_cast<size_t>(y + 830) * W + 120, sc.data() + y * 500, 500);
  for (int y = 900; y < 1200; ++y)
    if ((y % 4) == 0)
      for (int x = 3120; x < 3520; ++x)
        if ((x % 2) == 0) img[static_cast<size_t>(y) * W + x] = 40u;

  caracal_data_print_t dp;
  caracal_data_print_init(&dp);
  dp.size = CARACAL_DATA_16B;
  dp.tenant = 1;
  dp.key_mode = CARACAL_DATA_PUBLIC;
  dp.side_m = 0.1;
  uint8_t pay[16];
  for (int i = 0; i < 16; ++i) pay[i] = static_cast<uint8_t>(0x41 + i);
  std::vector<uint8_t> tag(208 * 208);
  REQUIRE(caracal_data_render_gray(&dp, pay, 16, 208, tag.data(), 208, tag.size()) == CARACAL_OK);
  for (int y = 0; y < 208; ++y)
    std::memcpy(img.data() + static_cast<size_t>(y + 976) * W + 1800, tag.data() + y * 208, 208);

  caracal_data_config_t cfg;
  caracal_data_config_init(&cfg);
  cfg.marker = dp;
  cfg.effort = CARACAL_DATA_BALANCED;
  std::vector<uint8_t> ws(caracal_data_workspace_size(W, H) + 64u);
  void *wsp = reinterpret_cast<void *>((reinterpret_cast<uintptr_t>(ws.data()) + 63u) & ~uintptr_t{63u});
  caracal_image_t ci{CARACAL_PIXFMT_GRAY8, W, H, 0, img.data(), W, nullptr, 0, nullptr, 0};
  caracal_data_detection_t det;
  caracal_data_detection_init(&det);
  int cnt = 0;
  REQUIRE(caracal_data_detect(&cfg, {wsp, ws.size() - 64u}, &ci, &det, &cnt) == CARACAL_OK);
  REQUIRE(cnt == 1 && det.payload_bytes == 16 && !std::memcmp(det.payload, pay, 16));
}

} // namespace

int main() {
  test_narrow_4k_bridge_not_bisected();
  test_narrow_prints();
  test_separated_prints();
  test_pilot_contrast();
  test_odd_pitched_frame();
  test_contract_and_abi();
  test_digital_roundtrip_and_backends();
  test_distorted_camera();
  test_occlusion_boundary();
  test_projective_torture_and_noise();
  return 0;
}
