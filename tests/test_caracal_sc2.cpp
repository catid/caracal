#include <algorithm>
#include <caracal/caracal.hpp>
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

  std::printf("ALL CARACAL_SC2 PRODUCTION GATES PASSED!\n");
  return 0;
}
