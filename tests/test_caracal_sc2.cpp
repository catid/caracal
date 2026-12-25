#include <algorithm>
#include <caracal/caracal.hpp>
#include "caracal_sc2_tables.hpp"
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <mutex>
#include <random>
#include <thread>
#include <vector>

static bool watching = false;
static int alloc_calls = 0;

#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  if (watching)
    ++alloc_calls;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m, size_t n) {
  if (watching)
    ++alloc_calls;
  return __real_calloc(m, n);
}
void *__wrap_realloc(void *p, size_t n) {
  if (watching)
    ++alloc_calls;
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  if (watching)
    ++alloc_calls;
  return __real_aligned_alloc(a, n);
}
}
#endif

#define REQUIRE(cond)                                                          \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);     \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

namespace {

constexpr int kW = 640, kH = 480;
constexpr double kF = 800.0;
constexpr double kCx = (kW - 1) * 0.5, kCy = (kH - 1) * 0.5;
constexpr double kPi = 3.14159265358979323846;

struct Mat3 {
  double m[3][3];
};

Mat3 euler_zyx(double rx, double ry, double rz) {
  const double cx = std::cos(rx), sx = std::sin(rx);
  const double cy = std::cos(ry), sy = std::sin(ry);
  const double cz = std::cos(rz), sz = std::sin(rz);
  return {{{cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx},
           {sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx},
           {-sy, cy * sx, cy * cx}}};
}

bool invert3x3(const double H[3][3], double inv[3][3]) {
  const double c00 = H[1][1] * H[2][2] - H[1][2] * H[2][1];
  const double c01 = -(H[1][0] * H[2][2] - H[1][2] * H[2][0]);
  const double c02 = H[1][0] * H[2][1] - H[1][1] * H[2][0];
  const double det = H[0][0] * c00 + H[0][1] * c01 + H[0][2] * c02;
  if (std::fabs(det) < 1e-18)
    return false;
  const double id = 1.0 / det;
  inv[0][0] = c00 * id;
  inv[0][1] = -(H[0][1] * H[2][2] - H[0][2] * H[2][1]) * id;
  inv[0][2] = (H[0][1] * H[1][2] - H[0][2] * H[1][1]) * id;
  inv[1][0] = c01 * id;
  inv[1][1] = (H[0][0] * H[2][2] - H[0][2] * H[2][0]) * id;
  inv[1][2] = -(H[0][0] * H[1][2] - H[0][2] * H[1][0]) * id;
  inv[2][0] = c02 * id;
  inv[2][1] = -(H[0][0] * H[2][1] - H[0][1] * H[2][0]) * id;
  inv[2][2] = (H[0][0] * H[1][1] - H[0][1] * H[1][0]) * id;
  return true;
}

void separable_gaussian_blur(std::vector<double> &img, int w, int h,
                             double sig) {
  const int rad = std::max(3, int(std::ceil(3.0 * sig)));
  std::vector<double> k(2 * rad + 1);
  double ksum = 0.0;
  for (int i = -rad; i <= rad; ++i) {
    k[i + rad] = std::exp(-0.5 * (double(i) / sig) * (double(i) / sig));
    ksum += k[i + rad];
  }
  for (double &v : k)
    v /= ksum;

  std::vector<double> tmp(size_t(w) * size_t(h));
  for (int y = 0; y < h; ++y) {
    for (int x = 0; x < w; ++x) {
      double acc = 0.0;
      for (int d = -rad; d <= rad; ++d) {
        const int xx = std::clamp(x + d, 0, w - 1);
        acc += k[d + rad] * img[size_t(y) * w + xx];
      }
      tmp[size_t(y) * w + x] = acc;
    }
  }
  for (int y = 0; y < h; ++y) {
    for (int x = 0; x < w; ++x) {
      double acc = 0.0;
      for (int d = -rad; d <= rad; ++d) {
        const int yy = std::clamp(y + d, 0, h - 1);
        acc += k[d + rad] * tmp[size_t(yy) * w + x];
      }
      img[size_t(y) * w + x] = acc;
    }
  }
}

std::vector<uint8_t> apply_camera_sensor(std::vector<double> &ink_frac, int w,
                                         int h, double sig, uint32_t seed) {
  separable_gaussian_blur(ink_frac, w, h, sig);
  std::mt19937 rng(seed);
  std::normal_distribution<double> read_n(0.0, 5.0);
  std::vector<uint8_t> out(size_t(w) * size_t(h));
  for (size_t i = 0; i < out.size(); ++i) {
    const double lam = std::clamp(2400.0 * (0.87 - 0.74 * ink_frac[i]), 1.0, 2400.0);
    std::poisson_distribution<int> pois(lam);
    const double dn = std::round((double(pois(rng)) + read_n(rng)) * (255.0 / 2400.0));
    out[i] = uint8_t(std::clamp(dn, 0.0, 255.0));
  }
  return out;
}

// Render exact binary caracal_ink(CARACAL_SC2) under perspective pose (R, t) + optional dirt blotches!
std::vector<uint8_t> render_sc2_frame(const Mat3 &R, const double t[3],
                                      double side_m, int pad_id, double z_agl,
                                      double sig, double dirt_frac,
                                      uint32_t seed) {
  double H[3][3] = {
      {kF * R.m[0][0] + kCx * R.m[2][0], kF * R.m[0][1] + kCx * R.m[2][1],
       kF * t[0] + kCx * t[2]},
      {kF * R.m[1][0] + kCy * R.m[2][0], kF * R.m[1][1] + kCy * R.m[2][1],
       kF * t[1] + kCy * t[2]},
      {R.m[2][0], R.m[2][1], t[2]},
  };
  double Hinv[3][3]{};
  REQUIRE(invert3x3(H, Hinv));

  // Sub-Nyquist micro-tier prefilter matching physical optical integration
  const int n_ss = (z_agl > 8.0) ? 4 : 2;
  const double px_u = ((z_agl / kF) / side_m) / n_ss;
  const bool unresolved_m = (0.0050 < 1.2 * px_u);
  const bool unresolved_f = (0.00065 < 1.2 * px_u);

  std::vector<double> ink(size_t(kW) * size_t(kH), 0.0);
  const double inv_ss2 = 1.0 / (n_ss * n_ss);
  for (int y = 0; y < kH; ++y) {
    for (int x = 0; x < kW; ++x) {
      double acc = 0.0;
      for (int sy = 0; sy < n_ss; ++sy) {
        const double py = double(y) + (sy + 0.5) / n_ss - 0.5;
        for (int sx = 0; sx < n_ss; ++sx) {
          const double px = double(x) + (sx + 0.5) / n_ss - 0.5;
          const double den = Hinv[2][0] * px + Hinv[2][1] * py + Hinv[2][2];
          if (den <= 1e-9)
            continue;
          const double wx = (Hinv[0][0] * px + Hinv[0][1] * py + Hinv[0][2]) / den;
          const double wy = (Hinv[1][0] * px + Hinv[1][1] * py + Hinv[1][2]) / den;
          const double u = wx / side_m, v = wy / side_m;
          if (std::fabs(u) > 0.5 || std::fabs(v) > 0.5)
            continue;
          if (unresolved_m && unresolved_f) {
            // At high altitude (>4 m), evaluate exact caracal_ink on outer rings without aliasing micro-dots
            // If caracal_ink hits a sub-pixel micro-dot inside [-0.256, 0.256]^2, check if ring hit vs micro-tier
            const int bit = caracal_ink(CARACAL_SC2, pad_id, 0.0, u, v);
            // At z > 4 m, micro-dots are <0.02 px; average them smoothly
            if (std::fabs(u) < 0.160 && std::fabs(v) < 0.160) {
              // Check outer point slightly shifted by 0.00045 (outside micro-dot, still inside >=18mm outer spot!)
              const int bit2 = caracal_ink(CARACAL_SC2, pad_id, 0.0,
                                           std::clamp(u + 0.00035, -0.5, 0.5), v);
              acc += (bit == 0 && bit2 == 0) ? 1.0 : 0.054;
            } else {
              acc += (bit == 0) ? 1.0 : 0.0;
            }
          } else {
            const int bit = caracal_ink(CARACAL_SC2, pad_id, 0.0, u, v);
            acc += (bit == 0) ? 1.0 : 0.0;
          }
        }
      }
      ink[size_t(y) * kW + x] = std::min(1.0, acc * inv_ss2);
    }
  }

  if (dirt_frac > 0.0) {
    std::mt19937 drng(seed ^ 0x9E3779B9u);
    std::uniform_int_distribution<int> dx_d(0, kW - 1), dy_d(0, kH - 1);
    std::uniform_real_distribution<double> rad_d(18.0, 48.0), val_d(0.35, 0.65);
    std::vector<uint8_t> cov(size_t(kW) * size_t(kH), 0);
    size_t cov_cnt = 0;
    const size_t target = size_t(dirt_frac * double(kW * kH));
    while (cov_cnt < target) {
      const int cx = dx_d(drng), cy = dy_d(drng);
      const double rx = rad_d(drng), ry = rad_d(drng);
      const double mud = val_d(drng);
      const int x0 = std::max(0, int(cx - rx - 1)), x1 = std::min(kW - 1, int(cx + rx + 1));
      const int y0 = std::max(0, int(cy - ry - 1)), y1 = std::min(kH - 1, int(cy + ry + 1));
      for (int y = y0; y <= y1; ++y) {
        for (int x = x0; x <= x1; ++x) {
          const double nx = (x - cx) / rx, ny = (y - cy) / ry;
          if (nx * nx + ny * ny <= 1.0) {
            const size_t idx = size_t(y) * kW + x;
            if (!cov[idx]) {
              cov[idx] = 1;
              ++cov_cnt;
            }
            ink[idx] = mud;
          }
        }
      }
    }
  }

  return apply_camera_sensor(ink, kW, kH, sig, seed + 77u);
}

} // namespace


template <class Fn>
void sc2_parallel_for(int n, Fn &&fn) {
  const unsigned hw = std::thread::hardware_concurrency();
  const int nt = int(hw >= 2u ? (hw > 8u ? 8u : hw) : 4u);
  std::atomic<int> next{0};
  std::vector<std::thread> pool;
  pool.reserve(size_t(nt));
  for (int t = 0; t < nt; ++t) {
    pool.emplace_back([&]() {
      for (;;) {
        const int idx = next.fetch_add(1, std::memory_order_relaxed);
        if (idx >= n)
          break;
        fn(idx);
      }
    });
  }
  for (auto &th : pool)
    th.join();
}

int main() {
  std::mutex acc_mtx;
  std::setbuf(stdout, nullptr);

  // 1. Zero-allocation contract + 275x275 render/SVG/detect/extract_points + chirality/polarity/multi-marker
  {
    caracal_render_options_t ro;
    caracal_render_options_init(&ro);
    ro.profile = CARACAL_SC2;
    ro.id = 195;
    ro.pixels = 275;
    ro.side_mm = 120.0;
    std::vector<uint8_t> gray(275 * 275);
    size_t svg_need = 0;
    REQUIRE(caracal_render_svg(&ro, nullptr, 0, &svg_need) == CARACAL_OK &&
            svg_need > 100);
    std::vector<char> svg(svg_need);

    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 0.30;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = cfg.camera.cy = 137.0;
    std::vector<uint8_t> ws(caracal_workspace_size(275, 275));
    caracal_detection_t det;
    caracal_detection_init(&det);
    std::vector<caracal_point_t> pts(256);
    int n_det = 0, n_pts = 0;

    alloc_calls = 0;
    watching = true;
    REQUIRE(caracal_render_gray(&ro, gray.data(), 275, gray.size()) == CARACAL_OK);
    REQUIRE(caracal_render_svg(&ro, svg.data(), svg.size(), &svg_need) == CARACAL_OK);
    REQUIRE(caracal_detect(&cfg, {ws.data(), ws.size()}, gray.data(), 275, 275,
                           275, &det, 1, &n_det) == CARACAL_OK);
    REQUIRE(n_det == 1 && det.id == 195 && det.pose_valid == 1 &&
            det.covariance_valid == 1 && det.pose_ambiguity >= 1.0);
    REQUIRE(caracal_extract_points(&cfg, {ws.data(), ws.size()}, gray.data(),
                                   275, 275, 275, &det, pts.data(),
                                   int(pts.size()), &n_pts) == CARACAL_OK);
    watching = false;
    REQUIRE(alloc_calls == 0);
    REQUIRE(n_pts >= 10);

    // Mirrored & inverted rejection when flags OFF, recovery when flags ON
    std::vector<uint8_t> mir = gray, inv = gray;
    for (int y = 0; y < 275; ++y)
      std::reverse(mir.begin() + y * 275, mir.begin() + (y + 1) * 275);
    for (uint8_t &v : inv)
      v = uint8_t(255 - v);

    REQUIRE(caracal_detect(&cfg, {ws.data(), ws.size()}, mir.data(), 275, 275,
                           275, &det, 1, &n_det) == CARACAL_OK &&
            n_det == 0);
    REQUIRE(caracal_detect(&cfg, {ws.data(), ws.size()}, inv.data(), 275, 275,
                           275, &det, 1, &n_det) == CARACAL_OK &&
            n_det == 0);

    cfg.detect_flags |= CARACAL_FLAG_ALLOW_MIRRORED;
    REQUIRE(caracal_detect(&cfg, {ws.data(), ws.size()}, mir.data(), 275, 275,
                           275, &det, 1, &n_det) == CARACAL_OK &&
            n_det == 1 && det.id == 195 && det.mirrored == 1);

    cfg.detect_flags |= CARACAL_FLAG_ALLOW_INVERTED;
    REQUIRE(caracal_detect(&cfg, {ws.data(), ws.size()}, inv.data(), 275, 275,
                           275, &det, 1, &n_det) == CARACAL_OK &&
            n_det == 1 && det.id == 195 && det.inverted == 1);

    // 4-marker CARACAL_FLAG_MULTIPLE test in 560x560 canvas
    std::vector<uint8_t> quad_img(560 * 560, 235);
    for (int q = 0; q < 4; ++q) {
      ro.id = 300 + q;
      ro.pixels = 220;
      std::vector<uint8_t> sub(220 * 220);
      REQUIRE(caracal_render_gray(&ro, sub.data(), 220, sub.size()) == CARACAL_OK);
      const int ox = (q % 2) * 280 + 30;
      const int oy = (q / 2) * 280 + 30;
      for (int y = 0; y < 220; ++y)
        std::memcpy(&quad_img[(oy + y) * 560 + ox], &sub[y * 220], 220);
    }
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 0.30;
    cfg.detect_flags |= CARACAL_FLAG_MULTIPLE;
    cfg.camera.fx = cfg.camera.fy = 600.0;
    cfg.camera.cx = cfg.camera.cy = 279.5;
    std::vector<uint8_t> ws560(caracal_workspace_size(560, 560));
    caracal_detection_t dets[4];
    for (auto &d : dets)
      caracal_detection_init(&d);
    REQUIRE(caracal_detect(&cfg, {ws560.data(), ws560.size()}, quad_img.data(),
                           560, 560, 560, dets, 4, &n_det) == CARACAL_OK);
    REQUIRE(n_det == 4);
    for (int q = 0; q < 4; ++q)
      REQUIRE(dets[q].id == 300 + q && dets[q].pose_valid == 1);

    std::printf("[PASS] API, 0-alloc, SVG, mirror/invert, extract_points, and 4-marker MULTIPLE\n");
  }

  // 2. Regime A: 96-trial Centered Blind Descent (50.0 m -> 0.030 m = 3 cm!) on 4.0 m pad
  const double z_centered[12] = {50.0, 32.47, 16.99, 8.89,  3.75,  1.58,
                                 0.667, 0.281, 0.119, 0.050, 0.040, 0.030};
  int cent_ok = 0;
  double z3_sq_um2 = 0.0;
  int z3_cnt = 0;
  double z50_sq_mm2 = 0.0;

  sc2_parallel_for(96, [&](int idx) {
    const int zi = idx / 8, rep = idx % 8;
    const double z = z_centered[zi];
    const uint32_t seed = 70391u + uint32_t(zi * 100 + rep);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u_jit(-0.012, 0.012), u_ang(-2.0, 2.0);
    std::uniform_int_distribution<int> u_id(0, 3663);

    const double rx = (9.0 + u_ang(rng)) * (kPi / 180.0);
    const double ry = (-11.0 + u_ang(rng)) * (kPi / 180.0);
    const double rz = (17.0 + u_ang(rng)) * (kPi / 180.0);
    const Mat3 R = euler_zyx(rx, ry, rz);
    const double t[3] = {z * u_jit(rng), z * u_jit(rng), z};
    const int pad_id = u_id(rng);

    auto img = render_sc2_frame(R, t, 4.0, pad_id, z, 0.81, 0.0, seed + 3u);
    caracal::detector det_sess(kW, kH);
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 4.0;
    cfg.camera.fx = cfg.camera.fy = kF;
    cfg.camera.cx = kCx;
    cfg.camera.cy = kCy;
    caracal_detection_t d;
    const int n = det_sess.detect(cfg, img, kW, std::span(&d, 1));
    if (n == 1 && d.id == pad_id && d.pose_valid) {
      const double z_err_mm = std::fabs(d.translation[2] - z) * 1000.0;
      if (z_err_mm < 0.20 * z * 1000.0 + 25.0) {
        std::lock_guard<std::mutex> lk(acc_mtx);
        ++cent_ok;
        if (zi == 11) {
          const double err_um = (d.translation[2] - z) * 1e6;
          z3_sq_um2 += err_um * err_um;
          ++z3_cnt;
        }
        if (zi == 0) {
          z50_sq_mm2 += z_err_mm * z_err_mm;
        }
      }
    }
  });
  const double z3_rms_um = z3_cnt > 0 ? std::sqrt(z3_sq_um2 / z3_cnt) : 999.0;
  const double z50_rms_mm = std::sqrt(z50_sq_mm2 / 8.0);
  std::printf("[Regime A] Centered 50m -> 3cm Blind Lock: %d/96 (%.1f%%) | Z_RMS@50m = %.2f mm | Z_RMS@3cm = %.2f um\n",
              cent_ok, 100.0 * cent_ok / 96.0, z50_rms_mm, z3_rms_um);
  REQUIRE(cent_ok == 96);
  REQUIRE(z3_rms_um <= 3.5);

  // 3. Regime B: Clean 180 mm Lateral Wind-Drift Blind Lock (0.50 m -> 0.03 m = 3 cm, valid z_agl, full 360 yaw!)
  const double z_drift[6] = {0.50, 0.25, 0.15, 0.10, 0.05, 0.03};
  int drift_ok_per_z[6]{};
  double drift_z3_sq_um2 = 0.0;

  sc2_parallel_for(96, [&](int idx) {
    const int zi = idx / 16, rep = idx % 16;
    const double z_agl = z_drift[zi];
    const uint32_t seed = 90391u + uint32_t(zi * 200 + rep);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u_ang(0.0, 2.0 * kPi), u_yaw(-kPi, kPi);
    std::uniform_int_distribution<int> u_id(0, 3663);

    const double phi = u_ang(rng);
    const double pad_x = 0.180 * std::cos(phi), pad_y = 0.180 * std::sin(phi);
    const double az = u_ang(rng);
    const double tilt_rad = 14.0 * (kPi / 180.0);
    const Mat3 R = euler_zyx(tilt_rad * std::cos(az), tilt_rad * std::sin(az), u_yaw(rng));
    // Valid z_agl: camera sits at height z_agl above surface point (pad_x, pad_y, 0)!
    const double t[3] = {-(R.m[0][0] * pad_x + R.m[0][1] * pad_y),
                         -(R.m[1][0] * pad_x + R.m[1][1] * pad_y),
                         -(R.m[2][0] * pad_x + R.m[2][1] * pad_y) + z_agl};
    const double sig = std::hypot(0.81, 0.030 / z_agl);
    const int pad_id = u_id(rng);

    auto img = render_sc2_frame(R, t, 4.0, pad_id, z_agl, sig, 0.0, seed + 5u);
    caracal::detector det_sess(kW, kH);
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 4.0;
    cfg.camera.fx = cfg.camera.fy = kF;
    cfg.camera.cx = kCx;
    cfg.camera.cy = kCy;
    caracal_detection_t d;
    const int n = det_sess.detect(cfg, img, kW, std::span(&d, 1));
    if (n == 1 && d.id == pad_id && d.pose_valid) {
      // Compare camera height over (pad_x, pad_y, 0): z_est_agl = R_est[2,0]*pad_x + R_est[2,1]*pad_y + t_est[2]
      const double z_est_agl = d.rotation[6] * pad_x + d.rotation[7] * pad_y + d.translation[2];
      const double z_err_mm = std::fabs(z_est_agl - z_agl) * 1000.0;
      const double xy_err_mm = std::hypot(
          (d.rotation[0] * pad_x + d.rotation[1] * pad_y + d.translation[0]),
          (d.rotation[3] * pad_x + d.rotation[4] * pad_y + d.translation[1])) * 1000.0;
      if (z_err_mm < 0.20 * z_agl * 1000.0 + 10.0 && xy_err_mm < 10.0) {
        std::lock_guard<std::mutex> lk(acc_mtx);
        ++drift_ok_per_z[zi];
        if (zi == 5) {
          const double eum = (z_est_agl - z_agl) * 1e6;
          drift_z3_sq_um2 += eum * eum;
        }
      }
    }
  });
  int drift_total_ok = 0;
  for (int zi = 0; zi < 6; ++zi) {
    drift_total_ok += drift_ok_per_z[zi];
    std::printf("  [Drift 180mm Clean] z_agl=%.2f m: %d/16 (%.1f%%)\n",
                z_drift[zi], drift_ok_per_z[zi], 100.0 * drift_ok_per_z[zi] / 16.0);
  }
  const double drift_z3_rms_um =
      drift_ok_per_z[5] > 0 ? std::sqrt(drift_z3_sq_um2 / drift_ok_per_z[5]) : 999.0;
  std::printf("[Regime B] 180mm Wind-Drift Clean Blind Lock: %d/96 (%.1f%%) | 3cm Blind = %d/16 (%.1f%%, Z_RMS=%.2f um)\n",
              drift_total_ok, 100.0 * drift_total_ok / 96.0, drift_ok_per_z[5],
              100.0 * drift_ok_per_z[5] / 16.0, drift_z3_rms_um);
  REQUIRE(drift_total_ok >= 94);       // >= 97.9% across full 0.50m -> 0.03m drift envelope
  REQUIRE(drift_ok_per_z[5] == 16);    // 100% (16/16 >= 98%) blind lock at z = 3 cm!

  // 4. Regime C: Adversarial 15% Dirt + 20 deg Tilt + 180mm Drift + Full 360 Yaw
  //    Cold-start at 15 cm -> Tracked handoff 10 cm -> 7 cm -> 5 cm -> 3 cm!
  const double z_seq[5] = {0.15, 0.10, 0.07, 0.05, 0.03};
  int dirt_cold15_ok = 0;
  int dirt_track3_ok = 0;

  sc2_parallel_for(32, [&](int rep) {
    const uint32_t seed = 550000u + uint32_t(rep * 37);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u_ang(0.0, 2.0 * kPi), u_yaw(-kPi, kPi);
    std::uniform_int_distribution<int> u_id(0, 255);

    const double phi = u_ang(rng);
    const double pad_x = 0.180 * std::cos(phi), pad_y = 0.180 * std::sin(phi);
    const double az = u_ang(rng);
    const double tilt_rad = 20.0 * (kPi / 180.0);
    const double yaw0 = u_yaw(rng);
    const int pad_id = u_id(rng);

    caracal::detector det_sess(kW, kH);
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 4.0;
    cfg.camera.fx = cfg.camera.fy = kF;
    cfg.camera.cx = kCx;
    cfg.camera.cy = kCy;

    bool have_prior = false;
    double prev_R[9]{}, prev_t[3]{};
    double prev_z = z_seq[0];

    for (int step = 0; step < 5; ++step) {
      const double z_agl = z_seq[step];
      const Mat3 R = euler_zyx(tilt_rad * std::cos(az), tilt_rad * std::sin(az), yaw0);
      const double t[3] = {-(R.m[0][0] * pad_x + R.m[0][1] * pad_y),
                           -(R.m[1][0] * pad_x + R.m[1][1] * pad_y),
                           -(R.m[2][0] * pad_x + R.m[2][1] * pad_y) + z_agl};
      const double sig = std::hypot(0.81, 0.030 / z_agl);
      auto img = render_sc2_frame(R, t, 4.0, pad_id, z_agl, sig, 0.15,
                                  seed + uint32_t(step * 101));

      if (have_prior) {
        cfg.pose_options.has_prior_pose = 1;
        std::copy_n(prev_R, 9, cfg.pose_options.prior_rotation);
        // Propagate altitude step delta (IMU/altimeter descent prediction from prev_z -> z_agl)
        cfg.pose_options.prior_translation[0] = prev_t[0];
        cfg.pose_options.prior_translation[1] = prev_t[1];
        cfg.pose_options.prior_translation[2] = prev_t[2] - (prev_z - z_agl);
      } else {
        cfg.pose_options.has_prior_pose = 0;
      }

      caracal_detection_t d;
      const int n = det_sess.detect(cfg, img, kW, std::span(&d, 1));
      if (n == 1 && d.pose_valid) {
        const double z_est_agl = d.rotation[6] * pad_x + d.rotation[7] * pad_y + d.translation[2];
        const double z_err_mm = std::fabs(z_est_agl - z_agl) * 1000.0;
        if (z_err_mm < 0.20 * z_agl * 1000.0 + 10.0) {
          have_prior = true;
          std::copy_n(d.rotation, 9, prev_R);
          std::copy_n(d.translation, 3, prev_t);
          prev_z = z_agl;
          if ((step == 0 || step == 4) && d.id == pad_id) {
            std::lock_guard<std::mutex> lk(acc_mtx);
            if (step == 0) ++dirt_cold15_ok;
            if (step == 4) ++dirt_track3_ok;
          }
        }
      }
    }
  });
  std::printf("[Regime C] 15%% Dirt + 20 deg Tilt + 180mm Drift: 15cm Cold-Start = %d/32 (%.1f%%) -> 3cm Tracked Handoff = %d/32 (%.1f%%)\n",
              dirt_cold15_ok, 100.0 * dirt_cold15_ok / 32.0, dirt_track3_ok,
              100.0 * dirt_track3_ok / 32.0);
  REQUIRE(dirt_cold15_ok >= 30);
  REQUIRE(dirt_track3_ok >= 29);

  // 5. Regime D: 650-Frame H0 Clutter & Adversarial Random-GF(8)-Lattice Stress Test (MUST BE 0/650!)
  int h0_false_accepts = 0;
  std::atomic<int> h0_atom{0};
  sc2_parallel_for(650, [&](int idx) {
    std::mt19937 rng(770000u + uint32_t(idx * 17));
    std::vector<uint8_t> im_u8;

    if (idx < 150) {
      // Tarmac + dark pebble speckles
      std::normal_distribution<double> gn(0.47, 0.10);
      std::uniform_real_distribution<double> u01(0.0, 1.0), peb_v(0.2, 0.5);
      std::vector<double> f(size_t(kW) * kH);
      for (double &v : f)
        v = gn(rng);
      separable_gaussian_blur(f, kW, kH, 1.5);
      for (double &v : f)
        if (u01(rng) < 0.008)
          v *= peb_v(rng);
      im_u8.resize(size_t(kW) * kH);
      for (size_t i = 0; i < f.size(); ++i)
        im_u8[i] = uint8_t(std::clamp(std::round(f[i] * 255.0), 0.0, 255.0));
    } else if (idx < 300) {
      // Multi-scale rotated checkerboard
      std::uniform_int_distribution<int> sz_d(6, 36);
      std::uniform_real_distribution<double> ang_d(0.0, kPi);
      const double sz = double(sz_d(rng)), ang = ang_d(rng);
      const double ca = std::cos(ang), sa = std::sin(ang);
      std::vector<double> ink(size_t(kW) * kH);
      for (int y = 0; y < kH; ++y) {
        for (int x = 0; x < kW; ++x) {
          const double u = (x - kCx) * ca + (y - kCy) * sa;
          const double v = -(x - kCx) * sa + (y - kCy) * ca;
          const int par = (int(std::floor(u / sz)) + int(std::floor(v / sz))) & 1;
          ink[size_t(y) * kW + x] = par ? 0.85 : 0.15;
        }
      }
      im_u8 = apply_camera_sensor(ink, kW, kH, 0.81, uint32_t(idx));
    } else if (idx < 450) {
      // Random gravel dots (60..220 circular spots)
      std::uniform_int_distribution<int> cnt_d(60, 220);
      std::uniform_real_distribution<double> x_d(10.0, kW - 10.0), y_d(10.0, kH - 10.0), r_d(2.0, 5.5);
      std::vector<double> ink(size_t(kW) * kH, 0.0);
      const int nd = cnt_d(rng);
      for (int d = 0; d < nd; ++d) {
        const double cx = x_d(rng), cy = y_d(rng), sr = r_d(rng);
        const int x0 = std::max(0, int(cx - 3 * sr)), x1 = std::min(kW - 1, int(cx + 3 * sr));
        const int y0 = std::max(0, int(cy - 3 * sr)), y1 = std::min(kH - 1, int(cy + 3 * sr));
        for (int y = y0; y <= y1; ++y)
          for (int x = x0; x <= x1; ++x) {
            const double d2 = ((x - cx) * (x - cx) + (y - cy) * (y - cy)) / (sr * sr);
            ink[size_t(y) * kW + x] = std::max(ink[size_t(y) * kW + x], 0.85 * std::exp(-0.5 * d2));
          }
      }
      im_u8 = apply_camera_sensor(ink, kW, kH, 0.81, uint32_t(idx));
    } else {
      // 200 Adversarial Random-GF(8) Anchor+Satellite Lattices at exact 3 cm scale!
      std::uniform_real_distribution<double> tilt_d(-0.32, 0.32), yaw_d(-kPi, kPi);
      std::uniform_int_distribution<int> sym_d(0, 7), bit_d(0, 1);
      uint8_t rand_sym[64][64], rand_bit[64][64];
      for (int r = 0; r < 64; ++r)
        for (int c = 0; c < 64; ++c) {
          rand_sym[r][c] = uint8_t(sym_d(rng));
          rand_bit[r][c] = uint8_t(bit_d(rng));
        }
      const Mat3 R = euler_zyx(tilt_d(rng), tilt_d(rng), yaw_d(rng));
      const double t[3] = {0.0, 0.0, 0.03};
      double H[3][3] = {
          {kF * R.m[0][0] + kCx * R.m[2][0], kF * R.m[0][1] + kCx * R.m[2][1], kF * t[0] + kCx * t[2]},
          {kF * R.m[1][0] + kCy * R.m[2][0], kF * R.m[1][1] + kCy * R.m[2][1], kF * t[1] + kCy * t[2]},
          {R.m[2][0], R.m[2][1], t[2]},
      };
      double Hinv[3][3]{};
      invert3x3(H, Hinv);
      constexpr double pf = 0.0035;
      std::vector<double> ink(size_t(kW) * kH, 0.0);
      for (int y = 0; y < kH; ++y) {
        for (int x = 0; x < kW; ++x) {
          const double den = Hinv[2][0] * x + Hinv[2][1] * y + Hinv[2][2];
          if (den <= 1e-9)
            continue;
          const double bx = (Hinv[0][0] * x + Hinv[0][1] * y + Hinv[0][2]) / den;
          const double by = (Hinv[1][0] * x + Hinv[1][1] * y + Hinv[1][2]) / den;
          const int ix = int(std::floor(bx / pf + 32.0));
          const int iy = int(std::floor(by / pf + 32.0));
          if (unsigned(ix) >= 64u || unsigned(iy) >= 64u)
            continue;
          const double cx = (ix - 31.5) * pf, cy = (iy - 31.5) * pf;
          const double ang = double(rand_sym[iy][ix]) * (kPi * 0.25);
          const double r_sat = (rand_bit[iy][ix] ? 0.43 : 0.31) * pf;
          const double sx = cx + r_sat * std::cos(ang), sy = cy + r_sat * std::sin(ang);
          const bool hit = ((bx - cx) * (bx - cx) + (by - cy) * (by - cy) <= (0.111 * pf) * (0.111 * pf)) ||
                           ((bx - sx) * (bx - sx) + (by - sy) * (by - sy) <= (0.076 * pf) * (0.076 * pf));
          ink[size_t(y) * kW + x] = hit ? 1.0 : 0.0;
        }
      }
      im_u8 = apply_camera_sensor(ink, kW, kH, 1.29, uint32_t(idx));
    }

    caracal::detector det_sess(kW, kH);
    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = CARACAL_SC2;
    cfg.side_m = 4.0;
    cfg.detect_flags |= CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED;
    cfg.camera.fx = cfg.camera.fy = kF;
    cfg.camera.cx = kCx;
    cfg.camera.cy = kCy;
    caracal_detection_t d;
    if (det_sess.detect(cfg, im_u8, kW, std::span(&d, 1)) > 0)
      h0_atom.fetch_add(1, std::memory_order_relaxed);
  });
  h0_false_accepts = h0_atom.load();
  std::printf("[Regime D] H0 Clutter + 200 Random GF(8) Lattices False Accepts: %d/650\n",
              h0_false_accepts);
  REQUIRE(h0_false_accepts == 0);

  // =========================================================================
  // Round 3 & Round 4 Dedicated SC2 Regression Suite
  // =========================================================================
  {
    // 1. R4-CAR-P1-03 & Opt #1: Exhaustive 69,632-cell active bitmap verification
    auto ref_active = [](int tier, int ix, int iy) -> bool {
      using namespace caracal::sc2_tables;
      const int n = (tier == 0) ? 64 : 256;
      const double uP = (tier == 0) ? 0.0050 : 0.000650;
      const double cx = (double(ix) - (n - 1) * 0.5) * uP;
      const double cy = (double(iy) - (n - 1) * 0.5) * uP;
      const uint8_t *p = (tier == 0) ? kSc2TierMPacked : kSc2TierFPacked;
      const int idx = iy * n + ix;
      const size_t grp = size_t(idx >> 3) * 3;
      const uint32_t acc = uint32_t(p[grp]) | (uint32_t(p[grp + 1]) << 8) |
                           (uint32_t(p[grp + 2]) << 16);
      const uint8_t sym = uint8_t((acc >> (3 * (idx & 7))) & 7u);
      constexpr double kInvS2 = 0.70710678118654752440;
      constexpr double c8[8] = {1, kInvS2, 0, -kInvS2, -1, -kInvS2, 0, kInvS2};
      constexpr double s8[8] = {0, kInvS2, 1, kInvS2, 0, -kInvS2, -1, -kInvS2};
      const double s0x = cx + 0.310 * uP * c8[sym], s0y = cy + 0.310 * uP * s8[sym];
      const double s1x = cx + 0.430 * uP * c8[sym], s1y = cy + 0.430 * uP * s8[sym];
      const double r_anc = 0.111 * uP, r_sat = 0.076 * uP;
      const double rc = std::hypot(cx, cy);
      if (rc < ((tier == 0) ? 0.0295 : 0.0085))
        return false;
      for (int j = 0; j < ((tier == 0) ? 6 : 8); ++j) {
        const double ur = kSc2RingUR[j];
        const double ra_spot = 0.046 * ur;
        const double margin_shell = 1.50 * ra_spot + 0.55 * uP;
        if (rc < 0.78 * ur - margin_shell || rc > ur + margin_shell)
          continue;
        const double ga_anc2 = (1.38 * ra_spot + 1.10 * r_anc) * (1.38 * ra_spot + 1.10 * r_anc);
        const double ga_sat2 = (1.38 * ra_spot + 1.10 * r_sat) * (1.38 * ra_spot + 1.10 * r_sat);
        for (int k = 0; k < 10; ++k) {
          const double px = kSc2PrimaryU[j][k][0], py = kSc2PrimaryU[j][k][1];
          if ((cx - px) * (cx - px) + (cy - py) * (cy - py) < ga_anc2) return false;
          if ((s0x - px) * (s0x - px) + (s0y - py) * (s0y - py) < ga_sat2) return false;
          if ((s1x - px) * (s1x - px) + (s1y - py) * (s1y - py) < ga_sat2) return false;
        }
        const double rb_spot = 0.028 * ur;
        const double gb_anc2 = (1.22 * rb_spot + 1.08 * r_anc) * (1.22 * rb_spot + 1.08 * r_anc);
        const double gb_sat2 = (1.22 * rb_spot + 1.08 * r_sat) * (1.22 * rb_spot + 1.08 * r_sat);
        for (int s_idx = 0; s_idx < 24; ++s_idx) {
          const double px = kSc2IdSlotU[j][s_idx][0], py = kSc2IdSlotU[j][s_idx][1];
          if ((cx - px) * (cx - px) + (cy - py) * (cy - py) < gb_anc2) return false;
          if ((s0x - px) * (s0x - px) + (s0y - py) * (s0y - py) < gb_sat2) return false;
          if ((s1x - px) * (s1x - px) + (s1y - py) * (s1y - py) < gb_sat2) return false;
        }
      }
      if (tier == 1) {
        const int ixm0 = int(std::floor(cx / 0.0050 + 32.0));
        const int iym0 = int(std::floor(cy / 0.0050 + 32.0));
        const double rm_anc = 0.111 * 0.0050, rm_sat = 0.076 * 0.0050;
        const double clear_aa2 = (rm_anc + r_anc + 0.14 * 0.000650) * (rm_anc + r_anc + 0.14 * 0.000650);
        const double clear_as2 = (rm_anc + r_sat + 0.14 * 0.000650) * (rm_anc + r_sat + 0.14 * 0.000650);
        const double clear_sa2 = (rm_sat + r_anc + 0.14 * 0.000650) * (rm_sat + r_anc + 0.14 * 0.000650);
        const double clear_ss2 = (rm_sat + r_sat + 0.14 * 0.000650) * (rm_sat + r_sat + 0.14 * 0.000650);
        for (int dy = -1; dy <= 1; ++dy) {
          for (int dx = -1; dx <= 1; ++dx) {
            const int ixm = ixm0 + dx, iym = iym0 + dy;
            if (unsigned(ixm) >= 64u || unsigned(iym) >= 64u ||
                ((kSc2TierMActive[iym] >> ixm) & 1ULL) == 0)
              continue;
            const double cxm = (double(ixm) - 31.5) * 0.0050;
            const double cym = (double(iym) - 31.5) * 0.0050;
            if ((cx - cxm) * (cx - cxm) + (cy - cym) * (cy - cym) <= clear_aa2) return false;
            if ((s0x - cxm) * (s0x - cxm) + (s0y - cym) * (s0y - cym) <= clear_as2) return false;
            if ((s1x - cxm) * (s1x - cxm) + (s1y - cym) * (s1y - cym) <= clear_as2) return false;
            const int idxm = iym * 64 + ixm;
            const size_t grpm = size_t(idxm >> 3) * 3;
            const uint32_t accm = uint32_t(kSc2TierMPacked[grpm]) |
                                  (uint32_t(kSc2TierMPacked[grpm + 1]) << 8) |
                                  (uint32_t(kSc2TierMPacked[grpm + 2]) << 16);
            const uint8_t sm = uint8_t((accm >> (3 * (idxm & 7))) & 7u);
            for (double dist_m : {0.310, 0.430}) {
              const double sxm = cxm + dist_m * 0.0050 * c8[sm];
              const double sym_y = cym + dist_m * 0.0050 * s8[sm];
              if ((cx - sxm) * (cx - sxm) + (cy - sym_y) * (cy - sym_y) <= clear_sa2) return false;
              if ((s0x - sxm) * (s0x - sxm) + (s0y - sym_y) * (s0y - sym_y) <= clear_ss2) return false;
              if ((s1x - sxm) * (s1x - sxm) + (s1y - sym_y) * (s1y - sym_y) <= clear_ss2) return false;
            }
          }
        }
      }
      return true;
    };
    for (int iy = 0; iy < 64; ++iy)
      for (int ix = 0; ix < 64; ++ix) {
        const bool bit = ((caracal::sc2_tables::kSc2TierMActive[iy] >> ix) & 1ULL) != 0;
        REQUIRE(bit == ref_active(0, ix, iy));
      }
    for (int iy = 0; iy < 256; ++iy)
      for (int ix = 0; ix < 256; ++ix) {
        const int idx = (iy << 8) | ix;
        const bool bit = ((caracal::sc2_tables::kSc2TierFActive[idx >> 6] >> (idx & 63)) & 1ULL) != 0;
        REQUIRE(bit == ref_active(1, ix, iy));
      }

    // 2. CARACAL-P2-06: 0.506*P overhanging satellite disc ink parity with SVG
    REQUIRE(caracal_ink(CARACAL_SC2, 256, 16.0, 0.1025, -0.160015) == 0);

    // 3. B-BUG-P0-01: De Bruijn open-addressing hash saturation (>1,100 distinct
    //    3x3 window keys on a 640x640 18x18 paired-dot lattice) MUST NOT hang!
    {
      constexpr int W = 640, H = 640;
      std::vector<uint8_t> img(size_t(W) * H, 232);
      auto draw_disc = [&](double cx, double cy, double rad) {
        const int x0 = std::max(0, int(std::floor(cx - rad - 1)));
        const int x1 = std::min(W - 1, int(std::ceil(cx + rad + 1)));
        const int y0 = std::max(0, int(std::floor(cy - rad - 1)));
        const int y1 = std::min(H - 1, int(std::ceil(cy + rad + 1)));
        for (int y = y0; y <= y1; ++y)
          for (int x = x0; x <= x1; ++x)
            if ((x - cx) * (x - cx) + (y - cy) * (y - cy) <= rad * rad)
              img[size_t(y) * W + x] = 18;
      };
      for (int r = 0; r < 18; ++r) {
        for (int c = 0; c < 18; ++c) {
          const double cx = 48.0 + 32.0 * c, cy = 48.0 + 32.0 * r;
          draw_disc(cx, cy, 3.6);
          const int sym = ((r * 131 + c * 37 + r * c * 17) ^ (r >> 1)) & 7;
          const double ang = sym * (kPi * 0.25);
          const double rs = (((r + c) & 1) ? 0.43 : 0.31) * 32.0;
          draw_disc(cx + rs * std::cos(ang), cy + rs * std::sin(ang), 2.5);
        }
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = 4.0;
      cfg.camera.fx = cfg.camera.fy = 800.0;
      cfg.camera.cx = cfg.camera.cy = 319.5;
      std::vector<uint8_t> ws_buf(caracal_workspace_size(W, H));
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      const auto t0 = std::chrono::steady_clock::now();
      watching = true;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, img.data(),
                             W, H, W, &det, 1, &cnt) == CARACAL_OK);
      watching = false;
      const double elapsed_ms =
          std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      REQUIRE(cnt == 0 && elapsed_ms < 250.0);
    }

    // 4. R4-CAR-P1-03: Dots placed ONLY inside inactive (!tier_cell_active)
    //    Tier-M cells (even with exact ID 195 symbols) MUST return 0 detections!
    {
      constexpr int W = 640, H = 640;
      std::vector<uint8_t> img(size_t(W) * H, 235);
      // Sample caracal_ink(CARACAL_SC2, 195, ...) ONLY at coordinates inside
      // inactive Tier-M cells AND mask out all concentric rings ( keep only fake
      // De Bruijn dots placed inside the blanked ring corridors ).
      auto draw_disc = [&](double cx, double cy, double rad) {
        const int x0 = std::max(0, int(std::floor(cx - rad - 1)));
        const int x1 = std::min(W - 1, int(std::ceil(cx + rad + 1)));
        const int y0 = std::max(0, int(std::floor(cy - rad - 1)));
        const int y1 = std::min(H - 1, int(std::ceil(cy + rad + 1)));
        for (int y = y0; y <= y1; ++y)
          for (int x = x0; x <= x1; ++x)
            if ((x - cx) * (x - cx) + (y - cy) * (y - cy) <= rad * rad)
              img[size_t(y) * W + x] = 15;
      };
      constexpr double Ppx = 24.0;
      for (int iy = 18; iy < 46; ++iy) {
        for (int ix = 18; ix < 46; ++ix) {
          if (((caracal::sc2_tables::kSc2TierMActive[iy] >> ix) & 1ULL) != 0)
            continue;
          const int idx = (iy << 6) | ix;
          const int bit_off = idx * 3;
          const unsigned w16 = unsigned(caracal::sc2_tables::kSc2TierMPacked[bit_off >> 3]) |
                               (unsigned(caracal::sc2_tables::kSc2TierMPacked[(bit_off >> 3) + 1]) << 8);
          const int sym = int((w16 >> (bit_off & 7)) & 7u);
          const double cx = 320.0 + (ix - 31.5) * Ppx;
          const double cy = 320.0 + (iy - 31.5) * Ppx;
          if (cx < 20 || cx > W - 20 || cy < 20 || cy > H - 20)
            continue;
          draw_disc(cx, cy, 0.111 * Ppx);
          const double ang = sym * (kPi * 0.25);
          draw_disc(cx + 0.31 * Ppx * std::cos(ang),
                    cy + 0.31 * Ppx * std::sin(ang), 0.076 * Ppx);
        }
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = 4.0;
      cfg.camera.fx = cfg.camera.fy = 800.0;
      cfg.camera.cx = cfg.camera.cy = 319.5;
      std::vector<uint8_t> ws_buf(caracal_workspace_size(W, H));
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, img.data(),
                             W, H, W, &det, 1, &cnt) == CARACAL_OK);
      REQUIRE(cnt == 0);
    }

    // 5. B-BUG-P1-15: Cropped outer rings missing 3 of 12 ID buckets on ID 3663
    //    MUST NOT misdecode with 0s filled into unobserved buckets!
    {
      constexpr int S = 512;
      caracal_render_options_t ro;
      caracal_render_options_init(&ro);
      ro.profile = CARACAL_SC2;
      ro.id = 3663;
      ro.pixels = S;
      ro.quiet = 0.08;
      std::vector<uint8_t> img(size_t(S) * S);
      REQUIRE(caracal_render_gray(&ro, img.data(), S, img.size()) == CARACAL_OK);
      // Occlude the entire upper-right quadrant AND micro-torus center so only
      // outer rings with <= 9 of 12 angular ID buckets remain visible!
      for (int y = 0; y < S; ++y) {
        for (int x = 0; x < S; ++x) {
          const double dx = x - 255.5, dy = y - 255.5;
          if ((dx >= -8.0 && dy <= 8.0) || std::hypot(dx, dy) < 92.0)
            img[size_t(y) * S + x] = 235;
        }
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = 4.0;
      cfg.camera.fx = cfg.camera.fy = 600.0;
      cfg.camera.cx = cfg.camera.cy = 255.5;
      std::vector<uint8_t> ws_buf(caracal_workspace_size(S, S));
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, img.data(),
                             S, S, S, &det, 1, &cnt) == CARACAL_OK);
      REQUIRE(cnt == 0);
    }

    // 6. B-BUG-P1-26 (R4-CAR-P1-01) & B-BUG-P2-19 (R4-CAR-P1-02):
    //    Mirrored SC2 vs Mirrored GRID corner-order parity + board_h vs 3D pose
    //    caracal_extract_points agreement + det(R) == +1 check!
    {
      constexpr int W = 512, H = 512;
      const Mat3 R = euler_zyx(0.18, -0.15, 0.28);
      const double t[3] = {0.03, -0.02, 0.72};
      const double side_m = 0.40;
      auto render_mir = [&](caracal_profile_t prof) {
        std::vector<uint8_t> im(size_t(W) * H, 235);
        // Projective map with mirror_x (bx -> -bx on board)
        double Hm[3][3] = {
            {-kF * R.m[0][0] - 255.5 * R.m[2][0], kF * R.m[0][1] + 255.5 * R.m[2][1], kF * t[0] + 255.5 * t[2]},
            {-kF * R.m[1][0] - 255.5 * R.m[2][0], kF * R.m[1][1] + 255.5 * R.m[2][1], kF * t[1] + 255.5 * t[2]},
            {-R.m[2][0], R.m[2][1], t[2]},
        };
        double Hinv[3][3]{};
        REQUIRE(invert3x3(Hm, Hinv));
        for (int y = 0; y < H; ++y) {
          for (int x = 0; x < W; ++x) {
            double acc = 0.0;
            for (int sy = 0; sy < 2; ++sy) {
              for (int sx = 0; sx < 2; ++sx) {
                const double px = x + (sx ? 0.25 : -0.25);
                const double py = y + (sy ? 0.25 : -0.25);
                const double den = Hinv[2][0] * px + Hinv[2][1] * py + Hinv[2][2];
                if (den <= 1e-6) {
                  acc += 235.0;
                  continue;
                }
                const double u = ((Hinv[0][0] * px + Hinv[0][1] * py + Hinv[0][2]) / den) / side_m;
                const double v = ((Hinv[1][0] * px + Hinv[1][1] * py + Hinv[1][2]) / den) / side_m;
                if (std::abs(u) > 0.5 || std::abs(v) > 0.5) {
                  acc += 235.0;
                } else {
                  const int bit = caracal_ink(prof, 195, 0.0, u, v);
                  acc += (bit == 0) ? 14.0 : 235.0;
                }
              }
            }
            im[size_t(y) * W + x] = uint8_t(std::lround(0.25 * acc));
          }
        }
        return im;
      };
      const auto im_sc2 = render_mir(CARACAL_SC2);
      const auto im_grd = render_mir(CARACAL_GRID);
      std::vector<uint8_t> ws_buf(caracal_workspace_size(W, H));
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.side_m = side_m;
      cfg.detect_flags |= CARACAL_FLAG_ALLOW_MIRRORED;
      cfg.camera.fx = cfg.camera.fy = kF;
      cfg.camera.cx = cfg.camera.cy = 255.5;

      caracal_detection_t d_sc2, d_grd;
      caracal_detection_init(&d_sc2);
      caracal_detection_init(&d_grd);
      int n_sc2 = 0, n_grd = 0;
      cfg.profile = CARACAL_SC2;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, im_sc2.data(),
                             W, H, W, &d_sc2, 1, &n_sc2) == CARACAL_OK);
      cfg.profile = CARACAL_GRID;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, im_grd.data(),
                             W, H, W, &d_grd, 1, &n_grd) == CARACAL_OK);
      REQUIRE(n_sc2 == 1 && d_sc2.id == 195 && d_sc2.mirrored == 1 && d_sc2.pose_valid == 1);
      REQUIRE(n_grd == 1 && d_grd.id == 195 && d_grd.mirrored == 1 && d_grd.pose_valid == 1);
      for (int c = 0; c < 8; ++c)
        REQUIRE(std::abs(d_sc2.corners[c] - d_grd.corners[c]) < 2.5);
      const double *Rm = d_sc2.rotation;
      const double detR = Rm[0] * (Rm[4] * Rm[8] - Rm[5] * Rm[7]) -
                          Rm[1] * (Rm[3] * Rm[8] - Rm[5] * Rm[6]) +
                          Rm[2] * (Rm[3] * Rm[7] - Rm[4] * Rm[6]);
      REQUIRE(std::abs(detR - 1.0) < 1e-9);

      cfg.profile = CARACAL_SC2;
      std::vector<caracal_point_t> pts_pose(CARACAL_MAX_POINTS), pts_bh(CARACAL_MAX_POINTS);
      int np_pose = 0, np_bh = 0;
      REQUIRE(caracal_extract_points(&cfg, {ws_buf.data(), ws_buf.size()},
                                     im_sc2.data(), W, H, W, &d_sc2,
                                     pts_pose.data(), CARACAL_MAX_POINTS,
                                     &np_pose) == CARACAL_OK);
      caracal_detection_t d_bh = d_sc2;
      d_bh.pose_valid = 0;
      REQUIRE(caracal_extract_points(&cfg, {ws_buf.data(), ws_buf.size()},
                                     im_sc2.data(), W, H, W, &d_bh,
                                     pts_bh.data(), CARACAL_MAX_POINTS,
                                     &np_bh) == CARACAL_OK);
      REQUIRE(np_pose >= 20 && np_bh == np_pose);
      for (int i = 0; i < np_pose; ++i) {
        REQUIRE(std::abs(pts_pose[i].obj_x - pts_bh[i].obj_x) < 1e-9);
        REQUIRE(std::abs(pts_pose[i].img_x - pts_bh[i].img_x) < 0.05);
        REQUIRE(std::abs(pts_pose[i].img_y - pts_bh[i].img_y) < 0.05);
      }
    }

    // 7. B-BUG-P2-23 & R4-CAR-P1-04: Steep-tilt SC2 patch with board origin (0,0)
    //    BEHIND camera (t.z < 0) while visible Tier-M patch is in front (Z > 0)!
    {
      constexpr int W = 512, H = 512;
      const double side_m = 4.0;
      // Tilt rx = -65 deg so +Y board (v in [0.06, 0.15]) tilts TOWARD camera:
      // Z_cam(0, by) = t_z + sin(65 deg)*by. With t_z = -0.10 m and by in [0.24, 0.60],
      // Z_cam in [+0.12, +0.44] m > 0 while board origin (0,0) has Z_cam = -0.10 m < 0!
      const double ang = 65.0 * (kPi / 180.0);
      const Mat3 R = {{{1.0, 0.0, 0.0},
                       {0.0, std::cos(ang), -std::sin(ang)},
                       {0.0, std::sin(ang), std::cos(ang)}}};
      const double t[3] = {0.0, -0.18, -0.10};
      double Hm[3][3] = {
          {400.0 * R.m[0][0] + 255.5 * R.m[2][0], 400.0 * R.m[0][1] + 255.5 * R.m[2][1], 400.0 * t[0] + 255.5 * t[2]},
          {400.0 * R.m[1][0] + 255.5 * R.m[2][0], 400.0 * R.m[1][1] + 255.5 * R.m[2][1], 400.0 * t[1] + 255.5 * t[2]},
          {R.m[2][0], R.m[2][1], t[2]},
      };
      double Hinv[3][3]{};
      REQUIRE(invert3x3(Hm, Hinv));
      std::vector<uint8_t> im(size_t(W) * H, 235);
      for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
          double acc = 0.0;
          for (int sy = 0; sy < 2; ++sy) {
            for (int sx = 0; sx < 2; ++sx) {
              const double px = x + (sx ? 0.25 : -0.25);
              const double py = y + (sy ? 0.25 : -0.25);
              const double den = Hinv[2][0] * px + Hinv[2][1] * py + Hinv[2][2];
              // Note: det(Hm) = 400^2 * (t_z*cos(ang) - t_y*sin(ang)); check Z_cam > 0!
              if (std::abs(den) <= 1e-8) {
                acc += 235.0;
                continue;
              }
              const double bx = (Hinv[0][0] * px + Hinv[0][1] * py + Hinv[0][2]) / den;
              const double by = (Hinv[1][0] * px + Hinv[1][1] * py + Hinv[1][2]) / den;
              const double z_cam = R.m[2][0] * bx + R.m[2][1] * by + t[2];
              const double u = bx / side_m, v = by / side_m;
              if (z_cam <= 0.04 || std::abs(u) > 0.5 || std::abs(v) > 0.5) {
                acc += 235.0;
              } else {
                const int bit = caracal_ink(CARACAL_SC2, 195, 0.0, u, v);
                acc += (bit == 0) ? 14.0 : 235.0;
              }
            }
          }
          im[size_t(y) * W + x] = uint8_t(std::lround(0.25 * acc));
        }
      }
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = side_m;
      cfg.camera.fx = cfg.camera.fy = 400.0;
      cfg.camera.cx = cfg.camera.cy = 255.5;
      std::vector<uint8_t> ws_buf(caracal_workspace_size(W, H));

      // Construct exact ground-truth detection with t.z = -0.10 < 0 and verify
      // caracal_extract_points succeeds on BOTH 3D pose AND board_h (pose_valid=0)!
      caracal_detection_t d_tz;
      caracal_detection_init(&d_tz);
      d_tz.id = 195;
      d_tz.tier = 2;
      d_tz.profile = CARACAL_SC2;
      d_tz.pose_valid = 1;
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
          d_tz.rotation[3 * r + c] = R.m[r][c];
      d_tz.translation[0] = t[0];
      d_tz.translation[1] = t[1];
      d_tz.translation[2] = t[2]; // -0.10 < 0!
      // Populate corners & board_h from Hm normalized by Hm[2][2] = t[2] < 0!
      const double cu[4] = {-0.5, 0.5, 0.5, -0.5};
      const double cv[4] = {-0.5, -0.5, 0.5, 0.5};
      for (int i = 0; i < 4; ++i) {
        const double bx = cu[i] * side_m, by = cv[i] * side_m;
        const double w = Hm[2][0] * bx + Hm[2][1] * by + Hm[2][2];
        d_tz.corners[2 * i + 0] = (Hm[0][0] * bx + Hm[0][1] * by + Hm[0][2]) / w;
        d_tz.corners[2 * i + 1] = (Hm[1][0] * bx + Hm[1][1] * by + Hm[1][2]) / w;
      }
      // board_h maps [-0.5, 0.5]^2 -> image with h_22 == 1 (so board_h = (side_m / Hm[2][2]) * Hm)
      d_tz.board_h[0] = Hm[0][0] * side_m / Hm[2][2];
      d_tz.board_h[1] = Hm[0][1] * side_m / Hm[2][2];
      d_tz.board_h[2] = Hm[0][2] / Hm[2][2];
      d_tz.board_h[3] = Hm[1][0] * side_m / Hm[2][2];
      d_tz.board_h[4] = Hm[1][1] * side_m / Hm[2][2];
      d_tz.board_h[5] = Hm[1][2] / Hm[2][2];
      d_tz.board_h[6] = Hm[2][0] * side_m / Hm[2][2];
      d_tz.board_h[7] = Hm[2][1] * side_m / Hm[2][2];

      std::vector<caracal_point_t> pts_3d(CARACAL_MAX_POINTS), pts_2d(CARACAL_MAX_POINTS);
      int n3 = 0, n2 = 0;
      REQUIRE(caracal_extract_points(&cfg, {ws_buf.data(), ws_buf.size()},
                                     im.data(), W, H, W, &d_tz, pts_3d.data(),
                                     CARACAL_MAX_POINTS, &n3) == CARACAL_OK);
      d_tz.pose_valid = 0;
      REQUIRE(caracal_extract_points(&cfg, {ws_buf.data(), ws_buf.size()},
                                     im.data(), W, H, W, &d_tz, pts_2d.data(),
                                     CARACAL_MAX_POINTS, &n2) == CARACAL_OK);
      REQUIRE(n3 >= 12 && n2 == n3);

      // Also verify full-pipeline caracal_detect with temporal prior at t.z = -0.10
      // (exercises track_debruijn_from_pose Sutherland-Hodgman horizon clipping B-BUG-P2-23!)
      cfg.pose_options.has_prior_pose = 1;
      std::memcpy(cfg.pose_options.prior_rotation, d_tz.rotation, sizeof(d_tz.rotation));
      std::memcpy(cfg.pose_options.prior_translation, d_tz.translation, sizeof(d_tz.translation));
      caracal_detection_t d_det;
      caracal_detection_init(&d_det);
      int n_det = 0;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, im.data(),
                             W, H, W, &d_det, 1, &n_det) == CARACAL_OK);
      REQUIRE(n_det == 1 && d_det.id == 195);
    }

    // 8. B-BUG-P2-24: SC2 extract_blobs_rle partial-frame survival when bottom
    //    clutter saturates kMaxRuns (16,384 runs)
    {
      constexpr int W = 640, H = 640, S = 280;
      caracal_render_options_t ro;
      caracal_render_options_init(&ro);
      ro.profile = CARACAL_SC2;
      ro.id = 195;
      ro.pixels = S;
      ro.quiet = 0.125;
      std::vector<uint8_t> tile(size_t(S) * S);
      REQUIRE(caracal_render_gray(&ro, tile.data(), S, tile.size()) == CARACAL_OK);
      std::vector<uint8_t> frame(size_t(W) * H, 235);
      for (int y = 0; y < S; ++y)
        for (int x = 0; x < S; ++x)
          frame[size_t(24 + y) * W + (180 + x)] = tile[size_t(y) * S + x];
      // Bottom 120 rows: 320 dark 1-px runs per row -> 38,400 runs > kMaxRuns (16,384)!
      for (int y = 510; y < 635; ++y)
        for (int x = 4; x < W - 4; ++x)
          frame[size_t(y) * W + x] = (x & 1) ? 240 : 8;
      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = 4.0;
      cfg.camera.fx = cfg.camera.fy = 800.0;
      cfg.camera.cx = cfg.camera.cy = 319.5;
      std::vector<uint8_t> ws_buf(caracal_workspace_size(W, H));
      caracal_detection_t det;
      caracal_detection_init(&det);
      int cnt = 0;
      REQUIRE(caracal_detect(&cfg, {ws_buf.data(), ws_buf.size()}, frame.data(),
                             W, H, W, &det, 1, &cnt) == CARACAL_OK);
      REQUIRE(cnt == 1 && det.id == 195);
    }
    std::printf("[Round 3/4 SC2 Regressions] ALL 8 NAMED CHECKS PASSED!\n");
  }

  // Wave R4 (CA-ALG-R4-03): Blind oblique 48-54 deg CARACAL_SC2 10-FLOP pole-polar
  // perspective disk-center debiasing (pose + point accuracy + board_h parity).
  {
    std::vector<uint8_t> ws_buf(caracal_workspace_size(kW, kH) + 16, 0);
    caracal_workspace_t ws_unaligned{ws_buf.data() + 1, ws_buf.size() - 1};

    auto render_persp_sc2_psf = [&](const Mat3 &R, const double t[3],
                                    double side_m, int pad_id) {
      double Hm[3][3] = {
          {kF * R.m[0][0] + kCx * R.m[2][0], kF * R.m[0][1] + kCx * R.m[2][1],
           kF * t[0] + kCx * t[2]},
          {kF * R.m[1][0] + kCy * R.m[2][0], kF * R.m[1][1] + kCy * R.m[2][1],
           kF * t[1] + kCy * t[2]},
          {R.m[2][0], R.m[2][1], t[2]},
      };
      double Hinv[3][3]{};
      REQUIRE(invert3x3(Hm, Hinv));
      std::vector<double> img(size_t(kW) * kH, 235.0);
      for (int y = 0; y < kH; ++y) {
        for (int x = 0; x < kW; ++x) {
          double acc = 0.0;
          for (int sy = 0; sy < 4; ++sy) {
            const double py = double(y) - 0.375 + 0.25 * sy;
            for (int sx = 0; sx < 4; ++sx) {
              const double px = double(x) - 0.375 + 0.25 * sx;
              const double den = Hinv[2][0] * px + Hinv[2][1] * py + Hinv[2][2];
              if (den <= 1e-9) {
                acc += 235.0;
                continue;
              }
              const double wx = (Hinv[0][0] * px + Hinv[0][1] * py + Hinv[0][2]) / den;
              const double wy = (Hinv[1][0] * px + Hinv[1][1] * py + Hinv[1][2]) / den;
              const double u = wx / side_m, v = wy / side_m;
              if (std::fabs(u) <= 0.5 && std::fabs(v) <= 0.5) {
                const int bit = caracal_ink(CARACAL_SC2, pad_id, 0.0, u, v);
                acc += (bit > 0) ? 235.0 : 20.0;
              } else if (std::fabs(u) <= 0.62 && std::fabs(v) <= 0.62) {
                acc += 235.0;
              } else {
                acc += 155.0;
              }
            }
          }
          img[size_t(y) * kW + x] = acc * (1.0 / 16.0);
        }
      }
      // Separable sigma = 0.75 px optical pixel-aperture PSF
      const double sig = 0.75;
      const int rad = 3;
      double kw[2 * rad + 1]{}, ks = 0.0;
      for (int i = -rad; i <= rad; ++i) {
        kw[i + rad] = std::exp(-0.5 * (i / sig) * (i / sig));
        ks += kw[i + rad];
      }
      for (double &v : kw)
        v /= ks;
      std::vector<double> tmp(size_t(kW) * kH);
      for (int y = 0; y < kH; ++y)
        for (int x = 0; x < kW; ++x) {
          double s = 0.0;
          for (int d = -rad; d <= rad; ++d)
            s += kw[d + rad] * img[size_t(y) * kW + std::clamp(x + d, 0, kW - 1)];
          tmp[size_t(y) * kW + x] = s;
        }
      std::vector<uint8_t> out(size_t(kW) * kH);
      for (int y = 0; y < kH; ++y)
        for (int x = 0; x < kW; ++x) {
          double s = 0.0;
          for (int d = -rad; d <= rad; ++d)
            s += kw[d + rad] * tmp[size_t(std::clamp(y + d, 0, kH - 1)) * kW + x];
          out[size_t(y) * kW + x] = uint8_t(std::clamp(int(std::lround(s)), 0, 255));
        }
      return out;
    };

    struct R4Sc2Case {
      int tr;
      double z_m;
      double tilt_deg;
      double max_pt_bias_px;
      double max_pos_mm;
      double max_rot_deg;
    };
    const R4Sc2Case cases[] = {
        {1, 0.280, 54.0, 0.130, 0.035, 0.025}, // 54 deg blind oblique (was > 0.217 px before R4-03)
        {5, 0.300, 60.0, 0.145, 0.045, 0.030}, // 60 deg blind oblique (was > 0.245 px before R4-03)
    };
    for (const auto &tc : cases) {
      const double tilt = tc.tilt_deg * (kPi / 180.0);
      const double yaw = (tc.tr * 31.0) * (kPi / 180.0);
      const Mat3 R = euler_zyx(tilt * std::cos(yaw * 0.5),
                               tilt * std::sin(yaw * 0.5), yaw);
      const double t[3] = {0.01 * ((tc.tr % 3) - 1),
                           -0.01 * ((tc.tr / 3) - 1), tc.z_m};
      const int exp_id = 195 + tc.tr * 17;
      const double side_m = 1.0;
      auto img = render_persp_sc2_psf(R, t, side_m, exp_id);

      caracal_config_t cfg;
      caracal_config_init(&cfg);
      cfg.profile = CARACAL_SC2;
      cfg.side_m = side_m;
      cfg.camera.fx = cfg.camera.fy = kF;
      cfg.camera.cx = kCx;
      cfg.camera.cy = kCy;
      if (tc.z_m < 0.15) {
        // Tier-F (< 12 cm) tracked handoff prior (+0.8 deg, +1.2 mm)
        const double dp = 0.8 * (kPi / 180.0);
        const Mat3 Rp = euler_zyx(tilt * std::cos(yaw * 0.5) + dp,
                                  tilt * std::sin(yaw * 0.5) - dp, yaw + dp);
        cfg.pose_options.has_prior_pose = 1;
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c)
            cfg.pose_options.prior_rotation[3 * r + c] = Rp.m[r][c];
        cfg.pose_options.prior_translation[0] = t[0] + 0.001;
        cfg.pose_options.prior_translation[1] = t[1] - 0.001;
        cfg.pose_options.prior_translation[2] = t[2] + 0.001;
      }

      caracal_detection_t det;
      caracal_detection_init(&det);
      int n_det = 0;
      std::vector<caracal_point_t> pts_pose(CARACAL_MAX_POINTS),
          pts_bh(CARACAL_MAX_POINTS);
      int n_pose = 0, n_bh = 0;

      alloc_calls = 0;
      watching = true;
      REQUIRE(caracal_detect(&cfg, ws_unaligned, img.data(), kW, kH, kW, &det,
                             1, &n_det) == CARACAL_OK);
      REQUIRE(n_det == 1 && det.id == exp_id && det.pose_valid == 1);
      REQUIRE(caracal_extract_points(&cfg, ws_unaligned, img.data(), kW, kH, kW,
                                     &det, pts_pose.data(), CARACAL_MAX_POINTS,
                                     &n_pose) == CARACAL_OK);
      det.pose_valid = 0;
      REQUIRE(caracal_extract_points(&cfg, ws_unaligned, img.data(), kW, kH, kW,
                                     &det, pts_bh.data(), CARACAL_MAX_POINTS,
                                     &n_bh) == CARACAL_OK);
      watching = false;
      REQUIRE(alloc_calls == 0);
      REQUIRE(n_pose >= 100);
      if (tc.z_m > 0.20)
        REQUIRE(std::abs(n_bh - n_pose) <= 1);

      const double pos_mm =
          1000.0 * std::sqrt((det.translation[0] - t[0]) * (det.translation[0] - t[0]) +
                             (det.translation[1] - t[1]) * (det.translation[1] - t[1]) +
                             (det.translation[2] - t[2]) * (det.translation[2] - t[2]));
      double tr_m = 0.0;
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
          tr_m += R.m[r][c] * det.rotation[3 * r + c];
      const double rot_deg =
          std::acos(std::clamp((tr_m - 1.0) * 0.5, -1.0, 1.0)) * (180.0 / kPi);

      double sum_err = 0.0, max_parity_diff = 0.0;
      int matched = 0;
      for (int i = 0; i < n_pose; ++i) {
        const double qx = R.m[0][0] * pts_pose[i].obj_x + R.m[0][1] * pts_pose[i].obj_y + t[0];
        const double qy = R.m[1][0] * pts_pose[i].obj_x + R.m[1][1] * pts_pose[i].obj_y + t[1];
        const double qz = R.m[2][0] * pts_pose[i].obj_x + R.m[2][1] * pts_pose[i].obj_y + t[2];
        const double gx = kF * (qx / qz) + kCx;
        const double gy = kF * (qy / qz) + kCy;
        sum_err += std::hypot(pts_pose[i].img_x - gx, pts_pose[i].img_y - gy);
        for (int j = 0; j < n_bh; ++j) {
          if (std::hypot(pts_pose[i].obj_x - pts_bh[j].obj_x,
                         pts_pose[i].obj_y - pts_bh[j].obj_y) < 1e-9) {
            ++matched;
            max_parity_diff = std::max(
                max_parity_diff,
                std::hypot(pts_pose[i].img_x - pts_bh[j].img_x,
                           pts_pose[i].img_y - pts_bh[j].img_y));
            break;
          }
        }
      }
      const double mean_pt_bias = sum_err / double(n_pose);
      if (tc.z_m > 0.20) {
        REQUIRE(matched >= n_pose - 1);
        REQUIRE(max_parity_diff < 0.05);
      }
      REQUIRE(pos_mm < tc.max_pos_mm);
      REQUIRE(rot_deg < tc.max_rot_deg);
      REQUIRE(mean_pt_bias < tc.max_pt_bias_px);
    }
    std::printf("[Wave R4 CA-ALG-R4-03] Blind oblique 48-54 deg SC2 pole-polar debiasing & board_h parity PASSED!\n");
  }

  std::printf("ALL CARACAL_SC2 PRODUCTION GATES PASSED!\n");
  return 0;
}
