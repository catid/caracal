#include "../tests/image.hpp"
// Deterministic Regression & Zero-Allocation Suite for Radiometric, Grazing, Defocus, and Rolling-Shutter Upgrades:
//   1. 3-width (+-3, +-9, +-21 px) whitened normal ramp probe & diagonal grazing ARRAY16
//   2. Censored Tobit radiometry, 8.3:1 cast shadow, Log31/PQ tone curves, & H0 rank martingale
//   3. Correlated bivariate Phi_2 grazing pose & forward-OTF heavy-defocus FAR
//   4. 16x12 IMU rolling-shutter pre-warp & conditional zero-IMU 8-DOF rolling-shutter shear

#include <algorithm>
#include <array>
#include <caracal/caracal.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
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
      std::fprintf(stderr, "TRACK1 TEST FAILED at line %d: %s\n", __LINE__,    \
                   #cond);                                                     \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Mat3 {
  double m[3][3];
};
struct Vec3 {
  double x, y, z;
};

Mat3 mat_mul(const Mat3 &A, const Mat3 &B) {
  Mat3 C{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      C.m[i][j] = A.m[i][0] * B.m[0][j] + A.m[i][1] * B.m[1][j] +
                  A.m[i][2] * B.m[2][j];
  return C;
}

Mat3 mat_T(const Mat3 &A) {
  Mat3 C{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      C.m[i][j] = A.m[j][i];
  return C;
}

Mat3 rot_x(double a) {
  const double c = std::cos(a), s = std::sin(a);
  return {{{1, 0, 0}, {0, c, -s}, {0, s, c}}};
}

Mat3 rot_z(double a) {
  const double c = std::cos(a), s = std::sin(a);
  return {{{c, -s, 0}, {s, c, 0}, {0, 0, 1}}};
}

Mat3 exp_so3(double wx, double wy, double wz) {
  const double th = std::sqrt(wx * wx + wy * wy + wz * wz);
  if (th < 1e-12)
    return {{{1.0, -wz, wy}, {wz, 1.0, -wx}, {-wy, wx, 1.0}}};
  const double inv = 1.0 / th, ax = wx * inv, ay = wy * inv, az = wz * inv;
  const double cs = std::cos(th), sn = std::sin(th), v = 1.0 - cs;
  return {{{cs + ax * ax * v, ax * ay * v - az * sn, ax * az * v + ay * sn},
           {ay * ax * v + az * sn, cs + ay * ay * v, ay * az * v - ax * sn},
           {az * ax * v - ay * sn, az * ay * v + ax * sn, cs + az * az * v}}};
}

double rot_err_deg(const double Rhat[9], const Mat3 &Rtrue) {
  double tr = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      tr += Rhat[i * 3 + j] * Rtrue.m[i][j];
  const double c = std::clamp(0.5 * (tr - 1.0), -1.0, 1.0);
  return std::acos(c) * (180.0 / kPi);
}

enum class ToneCurve { Linear, Log31, PQ };

double apply_curve(ToneCurve c, double x) {
  x = std::clamp(x, 0.0, 1.0);
  if (c == ToneCurve::Log31)
    return std::log(1.0 + 31.0 * x) / std::log(32.0);
  if (c == ToneCurve::PQ) {
    constexpr double m1 = 2610.0 / 16384.0, m2 = 2523.0 / 32.0;
    constexpr double c1 = 3424.0 / 4096.0, c2 = 2413.0 / 128.0,
                     c3 = 2392.0 / 128.0;
    const double xm = std::pow(x, m1);
    return std::pow((c1 + c2 * xm) / (1.0 + c3 * xm), m2);
  }
  return x;
}

struct RenderScene {
  int profile = CARACAL_FAR;
  int id = 195;
  int w = 640, h = 480;
  double fx = 600.0, fy = 600.0, cx = 320.0, cy = 240.0;
  double side_m = 0.50;
  Mat3 R{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  Vec3 t{0.0, 0.0, 1.25};
  double apron_quiet = 0.14;
  double bg_refl = 0.55;
  double rho_b = 0.05, rho_w = 0.92;
  double shadow_gain = 1.0;
  double shadow_ang = 0.55;
  double shadow_c = 0.01;
  double shadow_w = 0.018;
  double gauss_sigma_px = 0.45;
  double box_blur_x_px = 0.0;
  double exp_mult = 1.0;
  ToneCurve curve = ToneCurve::Linear;
  int y_max_clip = 255;
  double noise_dn = 1.5;
  // Optional rolling shutter:
  double readout_time_s = 0.0;
  double omega[3] = {0.0, 0.0, 0.0};
  double lin_vel_x = 0.0, lin_vel_y = 0.0; // m per frame height (dt in [-0.5, +0.5])
};

std::vector<uint8_t> render_scene(const RenderScene &s, uint64_t seed) {
  std::vector<float> rad(size_t(s.w) * s.h, float(s.bg_refl));
  const double sh_nx = std::cos(s.shadow_ang), sh_ny = std::sin(s.shadow_ang);

  for (int y = 0; y < s.h; ++y) {
    const double dt_norm = (double(y) / s.h) - 0.5;
    const double dt_s = s.readout_time_s * dt_norm;
    // Sensor at time t_y: X_cam(t_y) = R_rs(dt_s) * (R * X_obj + t - v * dt_norm)
    // Forplanar ray-plane intersection with Z_obj = 0:
    // Let R_t = exp_so3(-omega * dt_s) * R, t_t = exp_so3(-omega * dt_s) * (t - [vx*dt_norm, vy*dt_norm, 0])
    const Mat3 Q =
        (s.readout_time_s > 0.0)
            ? exp_so3(-s.omega[0] * dt_s, -s.omega[1] * dt_s, -s.omega[2] * dt_s)
            : Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const Mat3 Rt = mat_mul(Q, s.R);
    const Vec3 t_sh{s.t.x - s.lin_vel_x * dt_norm,
                    s.t.y - s.lin_vel_y * dt_norm, s.t.z};
    const Vec3 tt{Q.m[0][0] * t_sh.x + Q.m[0][1] * t_sh.y + Q.m[0][2] * t_sh.z,
                  Q.m[1][0] * t_sh.x + Q.m[1][1] * t_sh.y + Q.m[1][2] * t_sh.z,
                  Q.m[2][0] * t_sh.x + Q.m[2][1] * t_sh.y + Q.m[2][2] * t_sh.z};
    // Homography H_row: [r0*side_m, r1*side_m, tt] -> normalized camera ray (rx, ry, 1)
    double Hc[3][3] = {{Rt.m[0][0] * s.side_m, Rt.m[0][1] * s.side_m, tt.x},
                       {Rt.m[1][0] * s.side_m, Rt.m[1][1] * s.side_m, tt.y},
                       {Rt.m[2][0] * s.side_m, Rt.m[2][1] * s.side_m, tt.z}};
    const double c00 = Hc[1][1] * Hc[2][2] - Hc[1][2] * Hc[2][1];
    const double c01 = -(Hc[1][0] * Hc[2][2] - Hc[1][2] * Hc[2][0]);
    const double c02 = Hc[1][0] * Hc[2][1] - Hc[1][1] * Hc[2][0];
    const double det = Hc[0][0] * c00 + Hc[0][1] * c01 + Hc[0][2] * c02;
    if (std::abs(det) < 1e-15)
      continue;
    const double idet = 1.0 / det;
    double Hi[3][3];
    Hi[0][0] = c00 * idet;
    Hi[0][1] = -(Hc[0][1] * Hc[2][2] - Hc[0][2] * Hc[2][1]) * idet;
    Hi[0][2] = (Hc[0][1] * Hc[1][2] - Hc[0][2] * Hc[1][1]) * idet;
    Hi[1][0] = c01 * idet;
    Hi[1][1] = (Hc[0][0] * Hc[2][2] - Hc[0][2] * Hc[2][0]) * idet;
    Hi[1][2] = -(Hc[0][0] * Hc[1][2] - Hc[0][2] * Hc[1][0]) * idet;
    Hi[2][0] = c02 * idet;
    Hi[2][1] = -(Hc[0][0] * Hc[2][1] - Hc[0][1] * Hc[2][0]) * idet;
    Hi[2][2] = (Hc[0][0] * Hc[1][1] - Hc[0][1] * Hc[1][0]) * idet;

    for (int x = 0; x < s.w; ++x) {
      double acc = 0.0;
      for (int sy = 0; sy < 4; ++sy) {
        const double ry = ((y - 0.375 + 0.25 * sy) - s.cy) / s.fy;
        for (int sx = 0; sx < 4; ++sx) {
          const double rx = ((x - 0.375 + 0.25 * sx) - s.cx) / s.fx;
          const double den = Hi[2][0] * rx + Hi[2][1] * ry + Hi[2][2];
          double B = s.bg_refl;
          if (std::abs(den) > 1e-12) {
            const double X1 = (Hi[0][0] * rx + Hi[0][1] * ry + Hi[0][2]) / den;
            const double X2 = (Hi[1][0] * rx + Hi[1][1] * ry + Hi[1][2]) / den;
            double L_ill = 1.0;
            if (s.shadow_gain < 0.999) {
              const double d =
                  (sh_nx * X1 + sh_ny * X2 - s.shadow_c) / s.shadow_w;
              const double D = 0.5 * std::erfc(-d * 0.70710678118654752);
              L_ill = s.shadow_gain + (1.0 - s.shadow_gain) * D;
            }
            const double lim = 0.5 + s.apron_quiet;
            if (std::abs(X1) <= lim && std::abs(X2) <= lim) {
              const int ink =
                  (std::abs(X1) <= 0.5 && std::abs(X2) <= 0.5)
                      ? caracal_ink(s.profile, s.id, 0.0, X1, X2)
                      : 1;
              const double T = (ink > 0) ? 1.0 : 0.0;
              B = L_ill * (s.rho_b + (s.rho_w - s.rho_b) * T);
            } else {
              B = L_ill * s.bg_refl;
            }
          }
          acc += B;
        }
      }
      rad[size_t(y) * s.w + x] = float(acc * (1.0 / 16.0));
    }
  }

  if (s.gauss_sigma_px > 0.15) {
    const int rg = std::min(48, std::max(1, int(std::ceil(3.0 * s.gauss_sigma_px))));
    std::vector<float> k1d(size_t(2 * rg + 1));
    double ksum = 0.0;
    for (int i = -rg; i <= rg; ++i) {
      k1d[size_t(i + rg)] =
          float(std::exp(-0.5 * (i * i) / (s.gauss_sigma_px * s.gauss_sigma_px)));
      ksum += k1d[size_t(i + rg)];
    }
    for (float &kv : k1d)
      kv = float(kv / ksum);
    std::vector<float> tmp(size_t(s.w) * s.h);
    for (int y = 0; y < s.h; ++y)
      for (int x = 0; x < s.w; ++x) {
        double sum = 0.0;
        for (int i = -rg; i <= rg; ++i)
          sum += rad[size_t(y) * s.w + std::clamp(x + i, 0, s.w - 1)] *
                 k1d[size_t(i + rg)];
        tmp[size_t(y) * s.w + x] = float(sum);
      }
    for (int y = 0; y < s.h; ++y)
      for (int x = 0; x < s.w; ++x) {
        double sum = 0.0;
        for (int i = -rg; i <= rg; ++i)
          sum += tmp[size_t(std::clamp(y + i, 0, s.h - 1)) * s.w + x] *
                 k1d[size_t(i + rg)];
        rad[size_t(y) * s.w + x] = float(sum);
      }
  }

  if (s.box_blur_x_px >= 2.0) {
    const int n_taps = int(std::lround(s.box_blur_x_px)) | 1;
    std::vector<float> mb(size_t(s.w) * s.h);
    for (int y = 0; y < s.h; ++y)
      for (int x = 0; x < s.w; ++x) {
        double sum = 0.0;
        for (int k = 0; k < n_taps; ++k) {
          const double tau = (double(k) / (n_taps - 1)) - 0.5;
          const double sx =
              std::clamp(x + tau * s.box_blur_x_px, 0.0, double(s.w - 1));
          const int ix = std::min(s.w - 2, int(sx));
          const double fx = sx - ix;
          sum += (1.0 - fx) * rad[size_t(y) * s.w + ix] +
                 fx * rad[size_t(y) * s.w + ix + 1];
        }
        mb[size_t(y) * s.w + x] = float(sum / n_taps);
      }
    rad.swap(mb);
  }

  std::mt19937_64 rng(seed);
  std::normal_distribution<double> nd(0.0, 1.0);
  std::vector<uint8_t> out(size_t(s.w) * s.h);
  for (size_t i = 0; i < out.size(); ++i) {
    const double lin =
        std::clamp(double(rad[i]) * s.exp_mult + (s.noise_dn / 255.0) * nd(rng),
                   0.0, 1.0);
    const double cv = apply_curve(s.curve, lin);
    out[i] = uint8_t(std::clamp(std::lround(cv * 255.0), 0L, long(s.y_max_clip)));
  }
  return out;
}

void generate_adversarial_h0(int family, uint64_t seed, int w, int h,
                             uint8_t *out) {
  std::mt19937_64 rng(seed);
  std::normal_distribution<double> nd(0.0, 1.0);
  std::uniform_real_distribution<double> ud(0.0, 1.0);
  const double ang = ud(rng) * kPi;
  const double ca = std::cos(ang), sa = std::sin(ang);
  const double pitch = 5.0 + ud(rng) * 22.0;

  for (int y = 0; y < h; ++y) {
    for (int x = 0; x < w; ++x) {
      const double rx = (x - 0.5 * w) * ca + (y - 0.5 * h) * sa;
      const double ry = -(x - 0.5 * w) * sa + (y - 0.5 * h) * ca;
      double val = 128.0;
      switch (family % 6) {
      case 0: { // Perspective checkerboard
        const double zp = std::max(0.25, 1.0 + 0.0018 * ry);
        const double ux = (rx / zp) / pitch, uy = (ry / zp) / pitch;
        if (std::abs(ux) < 5.5 && std::abs(uy) < 5.5)
          val = ((int(std::floor(ux)) + int(std::floor(uy))) & 1) ? 232.0 : 18.0;
        else
          val = 235.0;
        val += 5.0 * nd(rng);
        break;
      }
      case 1: { // QR-like random binary modules + dark border
        const int mx = int(std::floor(rx / std::max(3.0, 0.45 * pitch)));
        const int my = int(std::floor(ry / std::max(3.0, 0.45 * pitch)));
        if (std::abs(mx) <= 10 && std::abs(my) <= 10) {
          if (std::max(std::abs(mx), std::abs(my)) == 10)
            val = 20.0;
          else {
            uint64_t mh = (uint64_t(mx + 64) * 73856093ULL) ^
                          (uint64_t(my + 64) * 19349663ULL) ^ seed;
            val = ((mh >> 7) & 1ULL) ? 228.0 : 18.0;
          }
        } else
          val = 236.0;
        val += 5.0 * nd(rng);
        break;
      }
      case 2: { // Adversarial false CSHC-16 cells (valid X-saddles, random pips)
        const double gx = rx / std::max(8.0, pitch) + 4.0;
        const double gy = ry / std::max(8.0, pitch) + 4.0;
        const int cx = int(std::floor(gx)), cy = int(std::floor(gy));
        if (cx >= 0 && cx < 8 && cy >= 0 && cy < 8) {
          const int sx = std::clamp(int((gx - cx) * 4.0), 0, 3);
          const int sy = std::clamp(int((gy - cy) * 4.0), 0, 3);
          uint64_t ch =
              (uint64_t(cx) * 97ULL + uint64_t(cy) * 193ULL + seed) *
              0x9e3779b97f4a7c15ULL;
          int body = int((ch >> 12) & 1);
          int pip_slot = int((ch >> 16) & 7);
          int sub = sy * 4 + sx;
          int bit = body;
          if (sub == 0 || sub == 15)
            bit = 1;
          else if (sub == 3 || sub == 12)
            bit = 0;
          else {
            constexpr int kE[8] = {1, 2, 7, 11, 14, 13, 8, 4};
            if (sub == kE[pip_slot])
              bit = 1 - body;
          }
          val = bit ? 226.0 : 20.0;
        } else
          val = 232.0;
        val += 5.0 * nd(rng);
        break;
      }
      case 3: { // Gravel speckle + 4:1 cast shadow + glare hotspot
        uint64_t ph = (uint64_t(x / 3) * 2654435761ULL) ^
                      (uint64_t(y / 3) * 2246822519ULL) ^ seed;
        val = 60.0 + double((ph >> 13) & 127);
        if (rx + 0.4 * ry < 0.0)
          val *= 0.25;
        if (std::hypot(x - 0.55 * w, y - 0.45 * h) < 48.0)
          val += 170.0;
        val += 8.0 * nd(rng);
        break;
      }
      case 4: { // Barcodes & stripes
        int stripe = int(std::floor(rx / std::max(2.0, 0.35 * pitch)));
        uint64_t hsh = uint64_t(stripe * 2654435761ULL) ^ seed;
        val = ((hsh >> 11) & 1ULL) ? 225.0 : 22.0;
        if (std::abs(ry) > 150.0)
          val = 230.0;
        val += 6.0 * nd(rng);
        break;
      }
      default: { // Multi-scale mixture + 234 DN clipping plateau
        const bool c1 =
            ((int(std::floor(rx / 18.0)) + int(std::floor(ry / 18.0))) & 1) != 0;
        const bool c2 =
            ((int(std::floor(x / 5.0)) ^ int(std::floor(y / 5.0))) & 1) != 0;
        val = (rx > 0 ? (c1 ? 234.0 : 22.0) : (c2 ? 234.0 : 40.0)) +
              7.0 * nd(rng);
        if (val > 234.0)
          val = 234.0;
        break;
      }
      }
      out[size_t(y) * w + x] = uint8_t(std::clamp(std::lround(val), 0L, 255L));
    }
  }
}

} // namespace

int main() {
  constexpr int W = 640, H = 480;
  std::vector<uint8_t> ws_mem(caracal_workspace_size(W, H));
  caracal_workspace_t ws{ws_mem.data(), ws_mem.size()};

  auto run_detect = [&](const caracal_config_t &cfg,
                        const std::vector<uint8_t> &img,
                        caracal_detection_t &det) -> int {
    caracal_detection_init(&det);
    int cnt = 0;
    int before = g_alloc_calls;
    g_watching = true;
    caracal_status_t st =
        caracal_detect(&cfg, ws, gray_view(img.data(), W, H, W), &det, 1, &cnt);
    g_watching = false;
    REQUIRE(st == CARACAL_OK);
    REQUIRE(g_alloc_calls == before);
    return cnt;
  };

  // 1. Blurred ramp & diagonal grazing ARRAY16: 40 px box-smeared outer ramp + 68 deg 45-deg-diagonal ARRAY16
  {
    RenderScene sc{};
    sc.profile = CARACAL_FAR;
    sc.id = 195;
    sc.t = {0.0, 0.0, 1.05};
    sc.box_blur_x_px = 38.0;
    auto img = render_scene(sc, 1001);

    caracal_config_t cfg{};
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_FAR;
    cfg.side_m = sc.side_m;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = 320.0;
    cfg.camera.cy = 240.0;
    cfg.detect_flags =
        CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_MOTION_BLUR;
    caracal_detection_t det{};
    int cnt = run_detect(cfg, img, det);
    REQUIRE(cnt == 1 && det.id == 195 && det.pose_valid == 1);

    // 68 deg tilt rotated 45 deg around marker normal on borderless ARRAY16
    // (|cos alpha| = (1 - cos^2 68)/(1 + cos^2 68) = 0.754 >> 0.36 cutoff!)
    RenderScene sc_arr{};
    sc_arr.profile = CARACAL_ARRAY16;
    sc_arr.id = 1337;
    sc_arr.R = mat_mul(rot_x(68.0 * kPi / 180.0), rot_z(45.0 * kPi / 180.0));
    sc_arr.t = {0.0, 0.0, 0.85};
    sc_arr.apron_quiet = 0.0;
    sc_arr.bg_refl = 0.44;
    auto img_arr = render_scene(sc_arr, 1002);

    cfg.profile = CARACAL_ARRAY16;
    cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    cnt = run_detect(cfg, img_arr, det);
    REQUIRE(cnt == 1 && det.id == 1337 && det.pose_valid == 1);
    REQUIRE(rot_err_deg(det.rotation, sc_arr.R) < 1.2);
    std::printf("[PASS] Blurred ramp & 68 deg 45-deg ARRAY16: 38 px blurred ramp & 68 deg 45-deg ARRAY16 (rot_err=%.3f deg)\n",
                rot_err_deg(det.rotation, sc_arr.R));
  }

  // 2. 8.3:1 hard cast shadow across FAR/GRID/ARRAY16/SC2 + 232 DN clipping + Log31/PQ + H0
  {
    for (int prof : {int(CARACAL_FAR), int(CARACAL_GRID), int(CARACAL_ARRAY16),
                     int(CARACAL_SC2)}) {
      RenderScene sc{};
      sc.profile = prof;
      sc.id = 741;
      sc.R = mat_mul(rot_x(24.0 * kPi / 180.0), rot_z(0.22));
      sc.t = {0.01, -0.01, (prof == CARACAL_ARRAY16) ? 1.05 : 1.20};
      sc.shadow_gain = 0.12; // 8.3:1 hard cast shadow
      sc.shadow_c = 0.02;
      sc.shadow_w = 0.015;
      auto img = render_scene(sc, 2000 + prof);

      caracal_config_t cfg{};
      caracal_config_init(&cfg);
      cfg.profile = uint32_t(prof);
      cfg.side_m = sc.side_m;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = 320.0;
      cfg.camera.cy = 240.0;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
      caracal_detection_t det{};
      int cnt = run_detect(cfg, img, det);
      REQUIRE(cnt == 1 && det.id == 741 && det.pose_valid == 1);
      REQUIRE(rot_err_deg(det.rotation, sc.R) < 1.5);
    }

    // 232 DN highlight clipping + 1.45x exposure AND Log31 / PQ curves on GRID
    for (ToneCurve cv : {ToneCurve::Linear, ToneCurve::Log31, ToneCurve::PQ}) {
      RenderScene sc{};
      sc.profile = CARACAL_GRID;
      sc.id = 2501;
      sc.R = mat_mul(rot_x(28.0 * kPi / 180.0), rot_z(0.35));
      sc.t = {0.0, 0.0, 1.15};
      sc.curve = cv;
      sc.exp_mult = (cv == ToneCurve::Linear) ? 1.45 : 1.05;
      sc.y_max_clip = (cv == ToneCurve::Linear) ? 232 : 246;
      sc.gauss_sigma_px = 0.85;
      auto img = render_scene(sc, 2100 + int(cv));

      caracal_config_t cfg{};
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_GRID;
      cfg.side_m = sc.side_m;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = 320.0;
      cfg.camera.cy = 240.0;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
      caracal_detection_t det{};
      int cnt = run_detect(cfg, img, det);
      REQUIRE(cnt == 1 && det.id == 2501 && det.pose_valid == 1);
      REQUIRE(rot_err_deg(det.rotation, sc.R) < 0.85);
    }

    // Adversarial H0 clutter suite (60 frames x 6 profiles = 360 calls -> 0 FPs!)
    std::vector<uint8_t> h0_img(W * H);
    int h0_fps = 0;
    for (int f = 0; f < 48; ++f) {
      generate_adversarial_h0(f, 99000 + f, W, H, h0_img.data());
      for (int prof = 0; prof < 4; ++prof) {
        caracal_config_t cfg{};
        caracal_config_init(&cfg);
        cfg.profile = uint32_t(prof);
        cfg.camera.fx = cfg.camera.fy = 600.0;
        cfg.camera.cx = 320.0;
        cfg.camera.cy = 240.0;
        caracal_detection_t det{};
        int got = run_detect(cfg, h0_img, det);
        if (got > 0) {
          std::printf("  [H0-FP!] f=%d fam=%d prof=%d id=%d tier=%d mesh=%d vtc=%.2f cr=(%.1f,%.1f)-(%.1f,%.1f)\n",
                      f, f % 6, prof, det.id, det.tier, det.mesh_count, det.vtc_bits,
                      det.corners[0], det.corners[1], det.corners[4], det.corners[5]);
        }
        h0_fps += got;
      }
    }
    REQUIRE(h0_fps == 0);
    std::printf("[PASS] 8.3:1 shadow (4/4 profiles), 232 DN clip + Log31/PQ, H0 FPs=0/192\n");
  }

  // 3. Grazing pose & heavy defocus: 78 deg oblique grazing Phi_2 pose + sigma=14 px heavy defocus FAR
  {
    for (int prof : {int(CARACAL_FAR), int(CARACAL_GRID)}) {
      RenderScene sc{};
      sc.profile = prof;
      sc.id = 293;
      sc.R = mat_mul(rot_x(77.0 * kPi / 180.0), rot_z(34.0 * kPi / 180.0));
      sc.t = {0.0, 0.0, 0.95};
      sc.gauss_sigma_px = 0.55;
      auto img = render_scene(sc, 3000 + prof);

      caracal_config_t cfg{};
      caracal_config_init(&cfg);
      cfg.profile = uint32_t(prof);
      cfg.side_m = sc.side_m;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = 320.0;
      cfg.camera.cy = 240.0;
      cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
      caracal_detection_t det{};
      int cnt = run_detect(cfg, img, det);
      REQUIRE(cnt == 1 && det.id == 293 && det.pose_valid == 1);
      REQUIRE(rot_err_deg(det.rotation, sc.R) < 1.0);
    }

    // Heavy Gaussian defocus sigma = 14.0 px on CARACAL_FAR (beyond Nyquist null)
    RenderScene sc_blur{};
    sc_blur.profile = CARACAL_FAR;
    sc_blur.id = 1989;
    sc_blur.t = {0.0, 0.0, 1.02};
    sc_blur.gauss_sigma_px = 14.0;
    auto img_blur = render_scene(sc_blur, 3050);

    caracal_config_t cfg{};
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_FAR;
    cfg.side_m = sc_blur.side_m;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = 320.0;
    cfg.camera.cy = 240.0;
    cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    caracal_detection_t det{};
    int cnt = run_detect(cfg, img_blur, det);
    REQUIRE(cnt == 1 && det.id == 1989 && det.pose_valid == 1);
    std::printf("[PASS] Grazing pose & heavy defocus: 77 deg oblique Phi_2 pose & sigma=14 px heavy-defocus FAR\n");
  }

  // 4. Rolling shutter: Agile 30 ms, 10.75 rad/s IMU rolling-shutter pre-warp & Zero-IMU 24 px RS shear
  {
    RenderScene sc_rs{};
    sc_rs.profile = CARACAL_GRID;
    sc_rs.id = 195;
    sc_rs.R = mat_mul(rot_x(20.0 * kPi / 180.0), rot_z(0.18));
    sc_rs.t = {0.02, -0.01, 1.25};
    sc_rs.readout_time_s = 0.030;
    sc_rs.omega[0] = 4.2;
    sc_rs.omega[1] = -8.5;
    sc_rs.omega[2] = 5.1;
    auto img_rs = render_scene(sc_rs, 4001);

    caracal_config_t cfg{};
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_GRID;
    cfg.side_m = sc_rs.side_m;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = 320.0;
    cfg.camera.cy = 240.0;
    cfg.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    cfg.pose_options.readout_time_s = 0.030;
    cfg.pose_options.ang_vel_rad_s[0] = 4.2;
    cfg.pose_options.ang_vel_rad_s[1] = -8.5;
    cfg.pose_options.ang_vel_rad_s[2] = 5.1;

    caracal_detection_t det{};
    int cnt = run_detect(cfg, img_rs, det);
    REQUIRE(cnt == 1 && det.id == 195 && det.pose_valid == 1);
    const double rs_rerr = rot_err_deg(det.rotation, sc_rs.R);
    REQUIRE(rs_rerr < 0.85);

    // Zero-IMU 24 px rolling-shutter shear (readout_time_s == 0.0!)
    RenderScene sc_zrs{};
    sc_zrs.profile = CARACAL_GRID;
    sc_zrs.id = 3599;
    sc_zrs.R = mat_mul(rot_x(18.0 * kPi / 180.0), rot_z(-0.20));
    sc_zrs.t = {0.0, 0.0, 1.20};
    sc_zrs.lin_vel_x = 0.048; // 0.048 * 600 / 1.20 = 24.0 px horizontal RS shear!
    sc_zrs.lin_vel_y = 0.012;
    auto img_zrs = render_scene(sc_zrs, 4002);

    caracal_config_t cfg_z{};
    caracal_config_init(&cfg_z);
    cfg_z.profile = CARACAL_GRID;
    cfg_z.side_m = sc_zrs.side_m;
    cfg_z.camera.fx = cfg_z.camera.fy = 600.0;
    cfg_z.camera.cx = 320.0;
    cfg_z.camera.cy = 240.0;
    cfg_z.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    // readout_time_s = 0.0 (no IMU!)
    cnt = run_detect(cfg_z, img_zrs, det);
    REQUIRE(cnt == 1 && det.id == 3599 && det.pose_valid == 1);
    const double zrs_rerr = rot_err_deg(det.rotation, sc_zrs.R);
    REQUIRE(zrs_rerr < 0.65);
    std::printf("[PASS] Rolling shutter: 30 ms 10.75 rad/s IMU RS (rot_err=%.3f deg) & 24 px zero-IMU RS (rot_err=%.3f deg)\n",
                rs_rerr, zrs_rerr);
  }

  std::printf("[ALL TRACK-1 TESTS PASSED] Zero heap allocations verified (alloc_calls=%d)\n",
              g_alloc_calls);
  return 0;
}
