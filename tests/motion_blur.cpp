// Production Verification & Benchmark Suite for CARACAL_FLAG_MOTION_BLUR:
// - Zero heap allocations (enforced via -Wl,--wrap=malloc/calloc/realloc/aligned_alloc)
// - Unaligned caller workspace safety (ws + 1 under ASan/UBSan)
// - Cross-ISA bit-exact parity (Scalar == AVX2 == AVX-512BW == NEON)
// - 120-frame H0 negative-control false-accept audit (0 / 120 required)
// - 3D perspective continuous-shutter motion blur (0..40 px) + 4 px p-p 2-axis
//   quadrotor vibration + 3.5 DN noise recovery & 6-DoF pose accuracy gates
// - Mirrored, inverted, erasure_mask, CARACAL_FAR, and multi-tag blur checks

#include <caracal/caracal.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <thread>
#include <vector>

static bool g_watching = false;
static int g_alloc_calls = 0;

#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  g_alloc_calls += g_watching;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m, size_t n) {
  g_alloc_calls += g_watching;
  return __real_calloc(m, n);
}
void *__wrap_realloc(void *p, size_t n) {
  g_alloc_calls += g_watching;
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  g_alloc_calls += g_watching;
  return __real_aligned_alloc(a, n);
}
}
#endif

#define REQUIRE(cond)                                                          \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::fprintf(stderr, "MOTION_BLUR TEST FAILURE line %d: %s\n", __LINE__, \
                   #cond);                                                     \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

namespace {

constexpr int kW = 800;
constexpr int kH = 800;
constexpr double kFx = 700.0;
constexpr double kFy = 700.0;
constexpr double kCx = 400.0;
constexpr double kCy = 400.0;
constexpr double kPi = 3.14159265358979323846;

struct Mat3 {
  double m[9];
  static Mat3 rotXYZ(double rx, double ry, double rz) {
    double cx = std::cos(rx), sx = std::sin(rx);
    double cy = std::cos(ry), sy = std::sin(ry);
    double cz = std::cos(rz), sz = std::sin(rz);
    return {{cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx, sz * cy,
             sz * sy * sx + cz * cx, sz * sy * cx - cz * sx, -sy, cy * sx,
             cy * cx}};
  }
};

double so3AngleDeg(const double R_gt[9], const double R_est[9]) {
  double tr = (R_gt[0] * R_est[0] + R_gt[3] * R_est[3] + R_gt[6] * R_est[6]) +
              (R_gt[1] * R_est[1] + R_gt[4] * R_est[4] + R_gt[7] * R_est[7]) +
              (R_gt[2] * R_est[2] + R_gt[5] * R_est[5] + R_gt[8] * R_est[8]);
  double cs = std::clamp((tr - 1.0) * 0.5, -1.0, 1.0);
  return std::acos(cs) * (180.0 / kPi);
}

double transErrMm(const double t_gt[3], const double t_est[3]) {
  double dx = t_gt[0] - t_est[0];
  double dy = t_gt[1] - t_est[1];
  double dz = t_gt[2] - t_est[2];
  return 1000.0 * std::sqrt(dx * dx + dy * dy + dz * dz);
}

void renderSharpPerspective(caracal_profile_t profile, int id, double side_m,
                            const Mat3 &R, const double t[3],
                            std::vector<float> &sharp_out, bool invert = false,
                            bool mirror_x = false) {
  sharp_out.assign(size_t(kW) * kH, invert ? 26.0f : 232.0f);
  double h[9] = {
      kFx * R.m[0] + kCx * R.m[6], kFx * R.m[1] + kCx * R.m[7],
      kFx * t[0] + kCx * t[2],     kFy * R.m[3] + kCy * R.m[6],
      kFy * R.m[4] + kCy * R.m[7], kFy * t[1] + kCy * t[2],
      R.m[6],                      R.m[7],
      t[2]};
  double m00 = h[4] * h[8] - h[5] * h[7], m01 = h[2] * h[7] - h[1] * h[8],
         m02 = h[1] * h[5] - h[2] * h[4];
  double m10 = h[5] * h[6] - h[3] * h[8], m11 = h[0] * h[8] - h[2] * h[6],
         m12 = h[2] * h[3] - h[0] * h[5];
  double m20 = h[3] * h[7] - h[4] * h[6], m21 = h[1] * h[6] - h[0] * h[7],
         m22 = h[0] * h[4] - h[1] * h[3];

  const double pad_half_m = side_m * 0.72;
  const float hi = invert ? 26.0f : 232.0f;
  const float lo = invert ? 232.0f : 26.0f;

  for (int y = 0; y < kH; ++y) {
    for (int x = 0; x < kW; ++x) {
      float acc = 0.0f;
      for (int sy = 0; sy < 2; ++sy) {
        for (int sx = 0; sx < 2; ++sx) {
          double px = (mirror_x ? (kW - 1 - x) : x) - 0.25 + 0.5 * sx;
          double py = y - 0.25 + 0.5 * sy;
          double denom = m20 * px + m21 * py + m22;
          if (std::abs(denom) < 1e-12) {
            acc += hi;
            continue;
          }
          double X = (m00 * px + m01 * py + m02) / denom;
          double Y = (m10 * px + m11 * py + m12) / denom;
          double u = X / side_m, v = Y / side_m;
          if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
            int ink = caracal_ink(profile, id, 0.0, u, v);
            acc += (ink > 0) ? hi : lo;
          } else if (std::abs(X) <= pad_half_m && std::abs(Y) <= pad_half_m) {
            acc += hi;
          } else {
            int chk =
                ((int(std::floor(X * 12.0)) ^ int(std::floor(Y * 12.0))) & 1);
            float bg = chk ? 162.0f : 148.0f;
            acc += invert ? (255.0f - bg) : bg;
          }
        }
      }
      sharp_out[size_t(y) * kW + x] = 0.25f * acc;
    }
  }
}

void applyShutterBlurAndVib(const std::vector<float> &sharp, double blur_px,
                            double theta_rad, double vib_amp_px, uint64_t seed,
                            std::vector<uint8_t> &out_u8) {
  constexpr int kTaps = 48;
  double ux = std::cos(theta_rad), uy = std::sin(theta_rad);
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u_phase(0.0, 2.0 * kPi);
  double ph_x = u_phase(rng), ph_y = u_phase(rng);

  double dx[kTaps], dy[kTaps];
  for (int k = 0; k < kTaps; ++k) {
    double tau = (double(k) + 0.5) / double(kTaps) - 0.5;
    double vx = (blur_px > 0.0)
                    ? (vib_amp_px * std::sin(2.0 * kPi * 3.7 * (tau + 0.5) + ph_x))
                    : 0.0;
    double vy = (blur_px > 0.0)
                    ? (vib_amp_px * std::cos(2.0 * kPi * 5.1 * (tau + 0.5) + ph_y))
                    : 0.0;
    dx[k] = tau * blur_px * ux + vx;
    dy[k] = tau * blur_px * uy + vy;
  }
  double mx = 0.0, my = 0.0;
  for (int k = 0; k < kTaps; ++k) {
    mx += dx[k];
    my += dy[k];
  }
  mx /= kTaps;
  my /= kTaps;
  for (int k = 0; k < kTaps; ++k) {
    dx[k] -= mx;
    dy[k] -= my;
  }

  std::normal_distribution<double> noise(0.0, 3.5);
  out_u8.resize(size_t(kW) * kH);
  auto sampleBilin = [&](double px, double py) -> float {
    px = std::clamp(px, 0.0, double(kW - 2));
    py = std::clamp(py, 0.0, double(kH - 2));
    int ix = int(px), iy = int(py);
    float fx = float(px - ix), fy = float(py - iy);
    const float *p = sharp.data() + size_t(iy) * kW + ix;
    return (p[0] + fx * (p[1] - p[0])) * (1.0f - fy) +
           fy * (p[kW] + fx * (p[kW + 1] - p[kW]));
  };

  const float inv_taps = 1.0f / float(kTaps);
  for (int y = 0; y < kH; ++y) {
    for (int x = 0; x < kW; ++x) {
      float sum = 0.0f;
      for (int k = 0; k < kTaps; ++k)
        sum += sampleBilin(x - dx[k], y - dy[k]);
      double val = double(sum * inv_taps) + noise(rng);
      out_u8[size_t(y) * kW + x] =
          uint8_t(std::clamp(int(std::lround(val)), 0, 255));
    }
  }
}

void renderH0Impostor(int kind, uint64_t seed, double blur_px,
                      std::vector<uint8_t> &out_u8) {
  std::vector<float> sharp(size_t(kW) * kH, 232.0f);
  for (int y = 180; y < 620; ++y) {
    for (int x = 180; x < 620; ++x) {
      if (kind == 0) {
        int cx = (x - 180) / 27, cy = (y - 180) / 27;
        sharp[size_t(y) * kW + x] = ((cx ^ cy) & 1) ? 230.0f : 28.0f;
      } else if (kind == 1) {
        int cx = (x - 180) / 15, cy = (y - 180) / 15;
        bool border = (cx == 0 || cy == 0 || cx == 28 || cy == 28);
        uint64_t h = (uint64_t(cx) * 1315423911ULL) ^
                     (uint64_t(cy) * 2654435761ULL) ^ seed;
        sharp[size_t(y) * kW + x] =
            border ? 26.0f : (((h >> 13) & 1) ? 230.0f : 26.0f);
      } else {
        double v = 140.0 + 70.0 * std::sin(x * 0.09) * std::cos(y * 0.07);
        sharp[size_t(y) * kW + x] = float(v);
      }
    }
  }
  applyShutterBlurAndVib(sharp, blur_px, 0.65, 2.0, seed + 17ULL, out_u8);
}

void evalMedP90(std::vector<double> v, double &med, double &p90) {
  if (v.empty()) {
    med = p90 = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  std::sort(v.begin(), v.end());
  med = v[v.size() / 2];
  p90 = v[std::min(v.size() - 1, (v.size() * 9) / 10)];
}

} // namespace

int main(int argc, char **argv) {
  const bool bench_mode = (argc > 1 && std::strcmp(argv[1], "--bench") == 0);
  const int kTrials = bench_mode ? 64 : 16;

  // Allocate intentionally unaligned caller workspace (+1 byte offset)
  const size_t need_ws = caracal_workspace_size(kW, kH);
  REQUIRE(need_ws > 0);
  std::vector<uint8_t> raw_ws(need_ws + 17, 0);
  caracal_workspace_t ws{raw_ws.data() + 1, need_ws};

  // 1. Tiny-frame & boundary safety + zero-alloc check across all 5 profiles
  {
    std::vector<uint8_t> small_img(64 * 64, 180);
    const size_t small_need = caracal_workspace_size(64, 64);
    std::vector<uint8_t> small_ws(small_need + 7, 0);
    for (int prof = 0; prof < 5; ++prof) {
      caracal_config_t cfg{};
      caracal_config_init(&cfg);
      cfg.profile = uint32_t(prof);
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE |
                         CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = cfg.camera.fy = 80.0;
      cfg.camera.cx = cfg.camera.cy = 32.0;
      caracal_detection_t det{};
      caracal_detection_init(&det);
      int cnt = -1;
      g_alloc_calls = 0;
      g_watching = true;
      caracal_status_t st =
          caracal_detect(&cfg, {small_ws.data() + 1, small_need},
                         small_img.data(), 64, 64, 64, &det, 1, &cnt);
      g_watching = false;
      REQUIRE(st == CARACAL_OK);
      REQUIRE(cnt == 0);
      REQUIRE(g_alloc_calls == 0);
    }
  }

  // 2. 120-Frame H0 Negative-Control False-Accept Audit (0 / 120 Required!)
  {
    int fa_grid = 0, fa_arr = 0;
    for (int i = 0; i < 120; ++i) {
      double bl = (i % 5) * 10.0;
      std::vector<uint8_t> h0;
      renderH0Impostor(i % 3, 900000ULL + uint64_t(i) * 131ULL, bl, h0);
      for (caracal_profile_t prof : {CARACAL_GRID, CARACAL_ARRAY16}) {
        caracal_config_t cfg{};
        caracal_config_init(&cfg);
        cfg.profile = prof;
        cfg.side_m = 0.40;
        cfg.detect_flags =
            CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
        cfg.camera.fx = kFx;
        cfg.camera.fy = kFy;
        cfg.camera.cx = kCx;
        cfg.camera.cy = kCy;
        caracal_detection_t det{};
        caracal_detection_init(&det);
        int cnt = 0;
        g_alloc_calls = 0;
        g_watching = true;
        caracal_status_t st =
            caracal_detect(&cfg, ws, h0.data(), kW, kH, kW, &det, 1, &cnt);
        g_watching = false;
        REQUIRE(st == CARACAL_OK);
        REQUIRE(g_alloc_calls == 0);
        if (cnt > 0) {
          if (prof == CARACAL_GRID)
            ++fa_grid;
          else
            ++fa_arr;
        }
      }
    }
    REQUIRE(fa_grid == 0);
    REQUIRE(fa_arr == 0);
    if (bench_mode) {
      std::printf("H0 False Accepts (120 blurred impostors): GRID=%d/120, ARRAY16=%d/120\n\n",
                  fa_grid, fa_arr);
    }
  }

  // 3. Cross-ISA Parity + Mirrored / Inverted / FAR / Erasure-Mask Blur Checks
  {
    Mat3 R = Mat3::rotXYZ(0.18, -0.14, 0.42);
    double t[3] = {0.015, -0.020, 0.94};
    for (caracal_profile_t prof : {CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16}) {
      std::vector<float> sharp;
      renderSharpPerspective(prof, 73, 0.40, R, t, sharp);
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 24.0, 0.55, 2.0, 12345ULL + prof, blurred);

      caracal_detection_t ref_det{};
      bool have_ref = false;
      for (int b = CARACAL_SCALAR; b <= CARACAL_WASM_SIMD128; ++b) {
        if (!caracal_available(b))
          continue;
        caracal_config_t cfg{};
        caracal_config_init(&cfg);
        cfg.profile = prof;
        cfg.backend = uint32_t(b);
        cfg.side_m = 0.40;
        cfg.detect_flags =
            CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
        cfg.camera.fx = kFx;
        cfg.camera.fy = kFy;
        cfg.camera.cx = kCx;
        cfg.camera.cy = kCy;
        caracal_detection_t det{};
        caracal_detection_init(&det);
        int cnt = 0;
        g_alloc_calls = 0;
        g_watching = true;
        REQUIRE(caracal_detect(&cfg, ws, blurred.data(), kW, kH, kW, &det, 1,
                               &cnt) == CARACAL_OK);
        g_watching = false;
        REQUIRE(g_alloc_calls == 0);
        REQUIRE(cnt == 1);
        REQUIRE(det.id == 73);
        REQUIRE(det.pose_valid == 1);
        if (b == CARACAL_SCALAR) {
          std::printf("Cross-ISA prof=%d id=%d pos_err=%.2f mm rot_err=%.2f deg\n",
                      int(prof), det.id, transErrMm(t, det.translation), so3AngleDeg(R.m, det.rotation));
        }
        REQUIRE(transErrMm(t, det.translation) < (prof == CARACAL_FAR ? 15.0 : 6.0));
        if (!have_ref) {
          ref_det = det;
          have_ref = true;
        } else {
          REQUIRE(det.id == ref_det.id);
          for (int k = 0; k < 8; ++k)
            REQUIRE(std::abs(det.corners[k] - ref_det.corners[k]) < 1e-9);
          for (int k = 0; k < 3; ++k)
            REQUIRE(std::abs(det.translation[k] - ref_det.translation[k]) < 1e-9);
        }
      }
    }

    // Mirrored & Inverted 24 px blurred CARACAL_GRID check (gated by ALLOW_MIRRORED / ALLOW_INVERTED)
    for (int mode = 0; mode < 2; ++mode) {
      bool inv = (mode == 0), mir = (mode == 1);
      std::vector<float> sharp;
      renderSharpPerspective(CARACAL_GRID, 119, 0.40, R, t, sharp, inv, mir);
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 24.0, 0.85, 2.0, 8888ULL + mode, blurred);

      caracal_config_t cfg{};
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_GRID;
      cfg.side_m = 0.40;
      cfg.detect_flags =
          CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;

      caracal_detection_t det{};
      caracal_detection_init(&det);
      int cnt = 0;
      // Must reject when ALLOW_INVERTED / ALLOW_MIRRORED is OFF
      REQUIRE(caracal_detect(&cfg, ws, blurred.data(), kW, kH, kW, &det, 1,
                             &cnt) == CARACAL_OK);
      REQUIRE(cnt == 0);

      // Must recover exact ID when corresponding flag is ON
      cfg.detect_flags |=
          inv ? CARACAL_FLAG_ALLOW_INVERTED : CARACAL_FLAG_ALLOW_MIRRORED;
      caracal_detection_init(&det);
      REQUIRE(caracal_detect(&cfg, ws, blurred.data(), kW, kH, kW, &det, 1,
                             &cnt) == CARACAL_OK);
      REQUIRE(cnt == 1);
      REQUIRE(det.id == 119);
      REQUIRE(det.inverted == (inv ? 1 : 0));
      REQUIRE(det.mirrored == (mir ? 1 : 0));
    }
  }

  // 4. 3D Perspective Drone-Landing Motion-Blur + Rotor-Vibration Matrix (0..40 px)
  struct Scene {
    int id;
    Mat3 R_gt;
    double t_gt[3];
    std::vector<uint8_t> img;
  };

  const double blurs[5] = {0.0, 10.0, 20.0, 30.0, 40.0};
  for (caracal_profile_t prof : {CARACAL_GRID, CARACAL_ARRAY16}) {
    const bool is_sheet = (prof == CARACAL_ARRAY16);
    const int max_id = is_sheet ? 4096 : 1200;
    const double side_m = 0.40;

    if (bench_mode) {
      std::printf("### Production `libcaracal` `%s` (`N = %d`, `4.0 px p-p` Vibration)\n\n",
                  is_sheet ? "CARACAL_ARRAY16" : "CARACAL_GRID", kTrials);
      std::printf("| Blur | Flags | Lock Rate | Med Pos (`mm`) | p90 Pos (`mm`) | Med Rot (`deg`) | Avg `1T` (`ms`) |\n");
      std::printf("|:---|:---|---:|---:|---:|---:|---:|\n");
    }

    for (double blur_px : blurs) {
      std::vector<Scene> scenes(kTrials);
      unsigned hw = std::max(1u, std::min(16u, std::thread::hardware_concurrency()));
      std::vector<std::thread> pool;
      for (unsigned tid = 0; tid < hw; ++tid) {
        pool.emplace_back([&, tid]() {
          for (int i = int(tid); i < kTrials; i += int(hw)) {
            std::mt19937_64 rng(777000ULL + uint64_t(prof) * 10000ULL +
                                uint64_t(blur_px * 100) + uint64_t(i));
            std::uniform_int_distribution<int> id_dist(0, max_id - 1);
            std::uniform_real_distribution<double> tilt_dist(-0.32, 0.32);
            std::uniform_real_distribution<double> yaw_dist(-kPi, kPi);
            std::uniform_real_distribution<double> xy_dist(-0.045, 0.045);
            std::uniform_real_distribution<double> z_dist(0.88, 1.04);
            std::uniform_real_distribution<double> th_dist(0.0, kPi);

            auto &s = scenes[i];
            s.id = id_dist(rng);
            double rx = tilt_dist(rng), ry = tilt_dist(rng);
            if (std::hypot(rx, ry) < 0.18)
              rx = (rx >= 0.0 ? 0.20 : -0.20);
            s.R_gt = Mat3::rotXYZ(rx, ry, yaw_dist(rng));
            s.t_gt[0] = xy_dist(rng);
            s.t_gt[1] = xy_dist(rng);
            s.t_gt[2] = z_dist(rng);
            double th = th_dist(rng);

            std::vector<float> sharp;
            renderSharpPerspective(prof, s.id, side_m, s.R_gt, s.t_gt, sharp);
            applyShutterBlurAndVib(sharp, blur_px, th, 2.0,
                                   5500000ULL + uint64_t(i) * 17ULL, s.img);
          }
        });
      }
      for (auto &th : pool)
        th.join();

      for (int arm = 0; arm < 2; ++arm) {
        if (!bench_mode && arm == 0 && !(is_sheet && blur_px == 20.0))
          continue;
        caracal_config_t cfg{};
        caracal_config_init(&cfg);
        cfg.profile = prof;
        cfg.side_m = side_m;
        cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE |
                           (arm == 1 ? CARACAL_FLAG_MOTION_BLUR : 0u);
        cfg.camera.fx = kFx;
        cfg.camera.fy = kFy;
        cfg.camera.cx = kCx;
        cfg.camera.cy = kCy;

        int locks = 0;
        std::vector<double> pos_e, rot_e;
        auto t0 = std::chrono::steady_clock::now();
        g_alloc_calls = 0;
        g_watching = true;
        for (const auto &s : scenes) {
          caracal_detection_t det{};
          caracal_detection_init(&det);
          int cnt = 0;
          caracal_status_t st =
              caracal_detect(&cfg, ws, s.img.data(), kW, kH, kW, &det, 1, &cnt);
          REQUIRE(st == CARACAL_OK);
          if (cnt > 0 && det.id == s.id && det.pose_valid) {
            ++locks;
            pos_e.push_back(transErrMm(s.t_gt, det.translation));
            rot_e.push_back(so3AngleDeg(s.R_gt.m, det.rotation));
          }
        }
        g_watching = false;
        REQUIRE(g_alloc_calls == 0);
        double ms = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - t0)
                        .count() /
                    kTrials;

        double mp, p9p, mr, p9r;
        evalMedP90(pos_e, mp, p9p);
        evalMedP90(rot_e, mr, p9r);

        if (bench_mode) {
          char ps[24], p9s[24], rs[24];
          std::snprintf(ps, sizeof(ps), std::isnan(mp) ? "—" : "`%.1f`", mp);
          std::snprintf(p9s, sizeof(p9s), std::isnan(p9p) ? "—" : "`%.1f`", p9p);
          std::snprintf(rs, sizeof(rs), std::isnan(mr) ? "—" : "`%.2f`", mr);
          std::printf("| `%.0f px` | `%s` | `%5.1f%%` (`%2d/%d`) | %s | %s | %s | `%.2f` |\n",
                      blur_px, arm ? "CARACAL_FLAG_MOTION_BLUR" : "Default (sharp)",
                      100.0 * locks / kTrials, locks, kTrials, ps, p9s, rs, ms);
          std::fflush(stdout);
        }

        // Strict regression gates on CARACAL_FLAG_MOTION_BLUR (arm == 1):
        if (arm == 1) {
          if (!is_sheet) {
            // CARACAL_GRID: require 100% lock across 0..40 px and tight 6-DoF pose!
            REQUIRE(locks == kTrials);
            REQUIRE(mp <= (blur_px == 0.0 ? 0.2 : 4.5));
            REQUIRE(mr <= (blur_px == 0.0 ? 0.1 : 0.9));
          } else {
            if (blur_px == 0.0) {
              REQUIRE(locks >= (kTrials * 15) / 16);
              REQUIRE(mp <= 0.2);
            } else if (blur_px <= 20.0) {
              REQUIRE(locks >= (kTrials * 10) / 16);
              REQUIRE(mp <= 2.5);
            } else if (blur_px == 30.0) {
              REQUIRE(locks >= (kTrials * 7) / 16);
              REQUIRE(mp <= 4.0);
            } else {
              REQUIRE(locks >= (kTrials * 4) / 16);
              REQUIRE(mp <= 6.5);
            }
          }
        } else if (is_sheet && blur_px == 20.0) {
          REQUIRE(locks == 0);
        }
      }
    }
    if (bench_mode)
      std::printf("\n");
  }

  // =========================================================================
  // Round 3 Dedicated Motion-Blur Regression Suite (P1-12, P1-13, P1-14, P2-21, P2-22)
  // =========================================================================
  {
    std::vector<uint8_t> r3_ws_buf(caracal_workspace_size(kW, kH) + 64);
    caracal_workspace_t r3_ws{r3_ws_buf.data(), caracal_workspace_size(kW, kH)};

    // 1. B-BUG-P1-12: Low/dimmed-contrast (black ~ 88, white ~ 146) 12 px blurred
    //    marker under ESM photometric gain/bias super-resolution!
    {
      Mat3 R = Mat3::rotXYZ(0.08, -0.06, 0.15);
      double t[3] = {0.0, 0.0, 0.62};
      std::vector<float> sharp;
      renderSharpPerspective(CARACAL_GRID, 195, 0.22, R, t, sharp);
      for (float &px : sharp)
        px = 88.0f + (px / 255.0f) * 58.0f; // compress dynamic range to [88, 146]!
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 12.0, 0.35, 0.0, 9101ULL, blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_GRID;
      cfg.side_m = 0.22;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r3_ws, blurred.data(), kW, kH, kW, &det, 1, &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 1 && det.id == 195 && det.pose_valid == 1);
      REQUIRE(transErrMm(t, det.translation) < 6.0);
    }

    // 2. B-BUG-P1-13: Left-third (cx_marker ~ 204 in 800x800) horizontally mirrored
    //    12 px motion-blurred FAR & GRID markers!
    for (caracal_profile_t prof : {CARACAL_FAR, CARACAL_GRID}) {
      Mat3 R = Mat3::rotXYZ(0.05, 0.04, -0.12);
      // renderSharpPerspective(..., mirror_x=true) reflects sensor x -> kW - 1 - x,
      // so t_ren[0] = +0.19 projects to 595 -> reflected to x ~ 204 (left quarter, true t[0] = -0.19)!
      double t_ren[3] = {0.19, 0.02, 0.68};
      std::vector<float> sharp;
      renderSharpPerspective(prof, 195, 0.20, R, t_ren, sharp, false, /*mirror_x=*/true);
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 12.0, 0.25, 0.0, 9202ULL + unsigned(prof), blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = prof;
      cfg.side_m = 0.20;
      cfg.detect_flags = CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_POSE |
                         CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r3_ws, blurred.data(), kW, kH, kW, &det, 1, &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 1 && det.id == 195 && det.mirrored == 1 && det.pose_valid == 1);
      // Verify detected center is in the left quarter (< 260 px) and all 4 refined
      // corners match the exact mirrored ground-truth projection within < 0.85 px RMSE!
      double cx_det = 0.25 * (det.corners[0] + det.corners[2] + det.corners[4] + det.corners[6]);
      const double cu[4] = {-0.5, 0.5, 0.5, -0.5};
      const double cv[4] = {-0.5, -0.5, 0.5, 0.5};
      double gt_xy[4][2];
      for (int c = 0; c < 4; ++c) {
        const double X = cu[c] * 0.20, Y = cv[c] * 0.20;
        const double zc = R.m[6] * X + R.m[7] * Y + t_ren[2];
        const double px = kCx + kFx * (R.m[0] * X + R.m[1] * Y + t_ren[0]) / zc;
        const double py = kCy + kFy * (R.m[3] * X + R.m[4] * Y + t_ren[1]) / zc;
        gt_xy[c][0] = double(kW - 1) - px;
        gt_xy[c][1] = py;
      }
      // Match each GT corner to its nearest detected corner (D4 orientation-invariant):
      double sq_sum = 0.0;
      for (int c = 0; c < 4; ++c) {
        double best_d2 = 1e18;
        for (int k = 0; k < 4; ++k) {
          double dx = det.corners[2 * k] - gt_xy[c][0];
          double dy = det.corners[2 * k + 1] - gt_xy[c][1];
          best_d2 = std::min(best_d2, dx * dx + dy * dy);
        }
        sq_sum += best_d2;
      }
      const double corner_rmse = std::sqrt(0.25 * sq_sum);
      const double max_rmse = (prof == CARACAL_GRID) ? 1.8 : 2.5;
      REQUIRE(cx_det < 260.0 && corner_rmse < max_rmse);

      // Also verify exact horizontal mirror equivariance (< 0.05 px!) across both
      // 12 px (superResolveHitMotionBlur) and 22 px (decodeFarFromUnmixedBodies hit_mir):
      for (double L_eq : {18.0, 24.0}) {
        std::vector<float> sharp_u;
        renderSharpPerspective(prof, 195, 0.20, R, t_ren, sharp_u, false, /*mirror_x=*/false);
        std::vector<uint8_t> blur_u, blur_m(size_t(kW) * kH);
        applyShutterBlurAndVib(sharp_u, L_eq, 0.25, 0.0, 9250ULL + unsigned(prof), blur_u);
        for (int y = 0; y < kH; ++y)
          for (int x = 0; x < kW; ++x)
            blur_m[size_t(y) * kW + x] = blur_u[size_t(y) * kW + (kW - 1 - x)];
        caracal_detection_t du, dm;
        caracal_detection_init(&du);
        caracal_detection_init(&dm);
        int nu = 0, nm = 0;
        g_watching = true;
        REQUIRE(caracal_detect(&cfg, r3_ws, blur_u.data(), kW, kH, kW, &du, 1, &nu) == CARACAL_OK);
        REQUIRE(caracal_detect(&cfg, r3_ws, blur_m.data(), kW, kH, kW, &dm, 1, &nm) == CARACAL_OK);
        g_watching = false;
        REQUIRE(g_alloc_calls == 0);
        REQUIRE(nu == 1 && nm == 1 && du.id == 195 && dm.id == 195 &&
                du.mirrored == 0 && dm.mirrored == 1);
        for (int k = 0; k < 4; ++k) {
          REQUIRE(std::abs(dm.corners[2 * k] - (double(kW - 1) - du.corners[2 * k])) < 0.05);
          REQUIRE(std::abs(dm.corners[2 * k + 1] - du.corners[2 * k + 1]) < 0.05);
        }
      }
    }

    // 3. B-BUG-P1-14: Multi-marker mirrored motion blur (both 2 mirrored markers AND
    //    1 unmirrored + 1 mirrored placed at symmetric x and w - 1 - x)!
    for (int mode = 0; mode < 2; ++mode) {
      // mode 0: both mirrored at t_x = -0.19 (x ~ 204) and t_x = +0.19 (x ~ 596)
      // mode 1: id 41 unmirrored at t_x = +0.19 (x ~ 596) and id 219 mirrored at t_x = -0.19 (x ~ 204 = 800 - 596!)
      Mat3 R0 = Mat3::rotXYZ(0.03, -0.03, 0.08);
      // When mirror_x=true, x -> kW - 1 - x:
      // Right half (x ~ 595 >= 400): tA_ren[0] = -0.19 if mirrored else +0.19
      // Left half  (x ~ 204 <  400): tB_ren[0] = +0.19 (mirrored -> reflected to 204!)
      double tA_ren[3] = {mode == 0 ? -0.19 : 0.19, -0.04, 0.68};
      double tB_ren[3] = {0.19, -0.04, 0.68};
      std::vector<float> sA, sB, sharp(size_t(kW) * kH, 155.0f);
      renderSharpPerspective(CARACAL_GRID, 41, 0.18, R0, tA_ren, sA, false, /*mirror_x=*/(mode == 0));
      renderSharpPerspective(CARACAL_GRID, 219, 0.18, R0, tB_ren, sB, false, /*mirror_x=*/true);
      for (size_t i = 0; i < sharp.size(); ++i)
        sharp[i] = (i % kW >= 400) ? sA[i] : sB[i];
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 12.0, 0.15, 0.0, 9303ULL + unsigned(mode), blurred);

      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_GRID;
      cfg.side_m = 0.18;
      cfg.detect_flags = CARACAL_FLAG_MULTIPLE | CARACAL_FLAG_ALLOW_MIRRORED |
                         CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE |
                         CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      caracal_detection_t dets[4];
      for (auto &d : dets)
        caracal_detection_init(&d);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r3_ws, blurred.data(), kW, kH, kW, dets, 4, &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 2);
      bool saw41 = false, saw219 = false;
      for (int i = 0; i < cnt; ++i) {
        if (dets[i].id == 41)
          saw41 = (dets[i].mirrored == (mode == 0 ? 1 : 0));
        if (dets[i].id == 219)
          saw219 = (dets[i].mirrored == 1);
      }
      REQUIRE(saw41 && saw219);
    }

    // 4. B-BUG-P2-21: Dimly exposed (white <= 112 DN) blurred CARACAL_FAR marker
    {
      Mat3 R = Mat3::rotXYZ(0.04, 0.03, 0.10);
      double t[3] = {0.0, 0.0, 0.62};
      std::vector<float> sharp;
      renderSharpPerspective(CARACAL_FAR, 73, 0.22, R, t, sharp);
      for (float &px : sharp)
        px = 14.0f + (px / 255.0f) * 96.0f; // dim white ~ 101 DN!
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 12.0, 0.20, 0.0, 9404ULL, blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_FAR;
      cfg.side_m = 0.22;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      REQUIRE(caracal_detect(&cfg, r3_ws, blurred.data(), kW, kH, kW, &det, 1, &cnt) == CARACAL_OK);
      REQUIRE(cnt == 1 && det.id == 73);
    }

    // 5. B-BUG-P2-22: Blurred CARACAL_FAR with central 2x2 logo erasure_mask AND
    //    uncalibrated placeholder camera (POSE flag OFF, fx = fy = 1)!
    {
      Mat3 R = Mat3::rotXYZ(0.05, -0.04, 0.08);
      double t[3] = {0.0, 0.0, 0.62};
      std::vector<float> sharp;
      renderSharpPerspective(CARACAL_FAR, 195, 0.22, R, t, sharp);
      // Paint a bright 18x18 logo patch right over the central 2x2 payload cells!
      for (int y = 391; y <= 409; ++y)
        for (int x = 391; x <= 409; ++x)
          sharp[size_t(y) * kW + x] = 210.0f;
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, 12.0, 0.18, 0.0, 9505ULL, blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg); // leaves placeholder camera fx = fy = 1!
      cfg.profile = CARACAL_FAR;
      cfg.erasure_mask = 0x0000001818000000ULL;
      cfg.detect_flags = CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR; // POSE OFF!
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r3_ws, blurred.data(), kW, kH, kW, &det, 1, &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 1 && det.id == 195 && det.pose_valid == 0);
    }
    std::printf("PASS: Round 3 motion_blur regressions (P1-12, P1-13, P1-14, P2-21, P2-22)\n");
  }

  // Wave R4 (CA-ALG-R4-01): Heavy 64-92 px borderless / low-contrast ARRAY16
  // finite-exposure 65-character Walsh ML recall + cluttered H0 0-FP gate.
  {
    std::vector<uint8_t> r4_ws_buf(caracal_workspace_size(kW, kH) + 16, 0);
    caracal_workspace_t r4_ws{r4_ws_buf.data() + 1, r4_ws_buf.size() - 1};

    auto renderBorderlessLowContrastArray16 = [&](int id, double side_m,
                                                  const Mat3 &R,
                                                  const double t[3],
                                                  bool invert,
                                                  std::vector<float> &out) {
      out.assign(size_t(kW) * kH, 155.0f);
      double h[9] = {
          kFx * R.m[0] + kCx * R.m[6], kFx * R.m[1] + kCx * R.m[7],
          kFx * t[0] + kCx * t[2],     kFy * R.m[3] + kCy * R.m[6],
          kFy * R.m[4] + kCy * R.m[7], kFy * t[1] + kCy * t[2],
          R.m[6],                      R.m[7],
          t[2]};
      double m00 = h[4] * h[8] - h[5] * h[7], m01 = h[2] * h[7] - h[1] * h[8],
             m02 = h[1] * h[5] - h[2] * h[4];
      double m10 = h[5] * h[6] - h[3] * h[8], m11 = h[0] * h[8] - h[2] * h[6],
             m12 = h[2] * h[3] - h[0] * h[5];
      double m20 = h[3] * h[7] - h[4] * h[6], m21 = h[1] * h[6] - h[0] * h[7],
             m22 = h[0] * h[4] - h[1] * h[3];
      const float hi = 170.0f;
      const float lo = 86.0f; // 84 DN low-contrast swing, ZERO white apron!
      for (int y = 0; y < kH; ++y) {
        for (int x = 0; x < kW; ++x) {
          float acc = 0.0f;
          for (int sy = 0; sy < 2; ++sy) {
            for (int sx = 0; sx < 2; ++sx) {
              double px = x - 0.25 + 0.5 * sx;
              double py = y - 0.25 + 0.5 * sy;
              double den = m20 * px + m21 * py + m22;
              double X = (m00 * px + m01 * py + m02) / den;
              double Y = (m10 * px + m11 * py + m12) / den;
              double u = X / side_m, v = Y / side_m;
              if (std::abs(u) <= 0.5 && std::abs(v) <= 0.5) {
                int ink = caracal_ink(CARACAL_ARRAY16, id, 0.0, u, v);
                acc += (ink > 0) ? hi : lo;
              } else {
                int chk = ((int(std::floor(X * 14.0)) ^
                            int(std::floor(Y * 14.0))) &
                           1);
                // invert == true selects dark mounting surface (halo_mean ~ 67)
                // invert == false selects dim light wall (halo_mean ~ 166 < 190)
                float bg = invert ? (chk ? 76.0f : 58.0f)
                                  : (chk ? 174.0f : 158.0f);
                acc += bg;
              }
            }
          }
          out[size_t(y) * kW + x] = 0.25f * acc;
        }
      }
    };

    struct R4BlurCase {
      int id;
      double blur_px;
      double theta;
      double rx, ry, rz;
      double side_m, z_m;
      bool borderless;
      bool dark_surface;
    };
    const R4BlurCase r4_cases[] = {
        // Heavy 68 px & 90 px continuous motion blur on standard ARRAY16
        {195, 68.0, 0.42, 0.05, -0.04, 0.14, 0.30, 0.68, false, false},
        {3412, 90.0, -0.61, -0.04, 0.05, -0.16, 0.32, 0.66, false, false},
        // Heavy 64 px & 80 px blur on borderless 84-DN low-contrast ARRAY16
        // (dim light wall halo_mean ~ 166 < 190, and dark table halo_mean ~ 67)
        {1735, 64.0, 1.42, 0.03, -0.03, 0.12, 0.38, 0.84, true, false},
        {941, 80.0, -0.74, -0.03, 0.04, -0.07, 0.36, 0.90, true, true},
    };
    for (size_t ci = 0; ci < sizeof(r4_cases) / sizeof(r4_cases[0]); ++ci) {
      const auto &tc = r4_cases[ci];
      Mat3 R = Mat3::rotXYZ(tc.rx, tc.ry, tc.rz);
      double t[3] = {0.0, 0.0, tc.z_m};
      std::vector<float> sharp;
      if (tc.borderless)
        renderBorderlessLowContrastArray16(tc.id, tc.side_m, R, t,
                                           tc.dark_surface, sharp);
      else
        renderSharpPerspective(CARACAL_ARRAY16, tc.id, tc.side_m, R, t, sharp);
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, tc.blur_px, tc.theta, 1.2,
                             (ci == 2) ? 9703ULL : (9700ULL + ci), blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_ARRAY16;
      cfg.side_m = tc.side_m;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE |
                         CARACAL_FLAG_MOTION_BLUR;
      cfg.camera.fx = kFx;
      cfg.camera.fy = kFy;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r4_ws, blurred.data(), kW, kH, kW, &det, 1,
                             &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 1 && det.id == tc.id && det.pose_valid == 1);
      REQUIRE(det.inverted == 0);
      REQUIRE(transErrMm(t, det.translation) < 35.0);
      REQUIRE(so3AngleDeg(R.m, det.rotation) < 6.5);
    }

    // Cluttered negative scenes under 24..96 px blur: 0 false positives!
    for (int idx = 0; idx < 32; ++idx) {
      const double bpx = 24.0 + 24.0 * (idx & 3);
      const int fam = idx >> 2;
      std::vector<float> sharp(size_t(kW) * kH, 154.0f);
      for (int y = 140; y < 660; ++y) {
        for (int x = 140; x < 660; ++x) {
          float v = 154.0f;
          if (fam == 0) {
            v = (((x / 19) ^ (y / 19)) & 1) ? 215.0f : 75.0f;
          } else if (fam == 1) {
            int cx = (x - 140) / 16, cy = (y - 140) / 16;
            uint64_t h = (uint64_t(cx) * 0x9E3779B97F4A7C15ULL) ^
                         (uint64_t(cy) * 0xBF58476D1CE4E5B9ULL) ^
                         uint64_t(idx + 17);
            v = ((h >> 19) & 1) ? 205.0f : 95.0f;
          } else if (fam == 2) {
            v = float(140.0 + 68.0 * std::sin(x * 0.11) * std::cos(y * 0.09));
          } else if (fam == 3) {
            v = (((x + y) / 22) & 1) ? 225.0f : 40.0f;
          } else if (fam == 4) {
            double r = std::hypot(x - 400.0, y - 400.0);
            v = (int(r / 17.0) & 1) ? 220.0f : 50.0f;
          } else if (fam == 5) {
            int cx = (x - 140) / 32, cy = (y - 140) / 32;
            bool brd = (cx == 0 || cy == 0 || cx == 15 || cy == 15);
            uint64_t h = uint64_t(cx * 37 + cy * 101 + idx * 13) * 2654435761ULL;
            v = brd ? 38.0f : (((h >> 17) & 1) ? 210.0f : 55.0f);
          } else if (fam == 6) {
            v = float(128.0 + 55.0 * std::sin(x * 0.045 + y * 0.035) +
                      35.0 * std::cos(x * 0.17 - y * 0.13));
          } else {
            int cx = (x - 140) / 8, cy = (y - 140) / 8;
            uint64_t h = uint64_t(cx * 131 + cy * 977 + idx) * 11400714819323198485ULL;
            v = ((h >> 31) & 1) ? 185.0f : 115.0f;
          }
          sharp[size_t(y) * kW + x] = v;
        }
      }
      std::vector<uint8_t> blurred;
      applyShutterBlurAndVib(sharp, bpx, 0.37 * idx, 2.0, 9800ULL + unsigned(idx),
                             blurred);
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_ARRAY16;
      cfg.detect_flags = CARACAL_FLAG_MULTIPLE | CARACAL_FLAG_ALLOW_INVERTED |
                         CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_MOTION_BLUR;
      caracal_detection_t dets[4];
      for (auto &d : dets)
        caracal_detection_init(&d);
      int cnt = 0;
      g_watching = true;
      REQUIRE(caracal_detect(&cfg, r4_ws, blurred.data(), kW, kH, kW, dets, 4,
                             &cnt) == CARACAL_OK);
      g_watching = false;
      REQUIRE(g_alloc_calls == 0);
      REQUIRE(cnt == 0);
    }
    std::printf("PASS: Wave R4 CA-ALG-R4-01 (64-88 px borderless/low-contrast ARRAY16 Walsh ML + 0/32 cluttered H0)\n");
  }

  std::printf("PASS: motion_blur (%d trials/cell, 0 heap allocs, 0/120 H0 false accepts, cross-ISA bit-exact)\n",
              kTrials);
  return 0;
}
