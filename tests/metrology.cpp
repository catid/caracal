#include "../tests/image.hpp"
#include <algorithm>
#include <caracal/caracal.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
using namespace std;
static bool watching;
static int calls;
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  calls += watching;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m, size_t n) {
  calls += watching;
  return __real_calloc(m, n);
}
void *__wrap_realloc(void *p, size_t n) {
  calls += watching;
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  calls += watching;
  return __real_aligned_alloc(a, n);
}
}
#endif
#define REQUIRE(x)                                                             \
  do {                                                                         \
    if (!(x)) {                                                                \
      fprintf(stderr, "failure line %d %s\n", __LINE__, #x);                   \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)
#include "caracal/geometry.hpp"
#include <chrono>
#include <random>
using Clock = chrono::steady_clock;
double us(Clock::time_point start) {
  return chrono::duration<double, micro>(Clock::now() - start).count();
}
using namespace caracal::geo;
using caracal::P;
constexpr double rad = numbers::pi / 180;
static unsigned char arena[8 << 20];
Ws testWorkspace{arena + 1, sizeof arena - 1};
using Points = vector<Point>;
View view(const Points &p) { return {p.data(), int(p.size())}; }
double angle(T a, T b) { return logR(a.r * b.r.tr()).len() / rad; }
double distance(T a, T b) { return (a.t - b.t).len() * 1000; }
Cam lens(int model) {
  Cam c;
  caracal_camera_init(&c);
  c.model = model;
  c.cx = 319.5;
  c.cy = 239.5;
  c.fx = model == 2 ? 245 : 540;
  c.fy = c.fx * 1.01;
  if (model == 1) {
    c.k1 = -.21;
    c.k2 = .08;
    c.k3 = -.01;
    c.p1 = .001;
    c.p2 = -.002;
  }
  if (model == 2) {
    c.k1 = .038;
    c.k2 = -.01;
    c.k3 = .003;
    c.k4 = -.0005;
  }
  return c;
}
P forward(Cam c, Vec p) {
  double x = p.x / p.z, y = p.y / p.z, r = x * x + y * y;
  if (c.model == 1) {
    double f = 1 + c.k1 * r + c.k2 * r * r + c.k3 * r * r * r;
    double u = x * f + 2 * c.p1 * x * y + c.p2 * (r + 2 * x * x),
           v = y * f + c.p1 * (r + 2 * y * y) + 2 * c.p2 * x * y;
    x = u;
    y = v;
  }
  if (c.model == 2 && r) {
    double t = atan(sqrt(r)), z = t * t;
    double f =
        t * (1 + z * (c.k1 + z * (c.k2 + z * (c.k3 + z * c.k4)))) / sqrt(r);
    x *= f;
    y *= f;
  }
  return {c.cx + c.fx * x, c.cy + c.fy * y};
}
Points sample(Cam c, T p, int n = 2, double side = .3) {
  Points a;
  for (int y = 0; y < n; y++)
    for (int x = 0; x < n; x++) {
      Vec q{side * (x / (n - 1.) - .5), side * (y / (n - 1.) - .5), 0};
      P z = forward(c, p * q);
      a.push_back({q.x, q.y, z.x, z.y});
    }
  return a;
}
mt19937 rng(39812);
double noise() { return normal_distribution<double>{}(rng); }
void jitter(Points &v, double sd) {
  for (auto &p : v) {
    p.img_x += sd * noise();
    p.img_y += sd * noise();
  }
}
void poseTests() {
  Cam c = lens(1);
  Opt o{};
  o.sigma_px = .15;
  T p{expR({.35, -.2, .012}), {.02, .05, .86}};
  double var[6]{}, pred[6]{};
  double poseTime = 0;
  for (int i = 0; i < 600; i++) {
    auto points = sample(c, p, 5);
    jitter(points, o.sigma_px);
    Pose r{};
    auto start = Clock::now();
    watching = true;
    auto s = caracal_estimate_pose(&c, testWorkspace, view(points), &o, &r);
    watching = false;
    poseTime += us(start);
    REQUIRE(!s && r.covariance_valid);
    T a = load(r.pose);
    Vec rot = logR(a.r * p.r.tr()), t = a.t - p.t;
    for (int j = 0; j < 6; j++) {
      double d = j < 3 ? rot[j] : t[j - 3];
      var[j] += d * d;
      pred[j] += r.pose_cov[7 * j];
    }
  }
  printf("pose %.3f us\n", poseTime / 600);
  printf("Monte Carlo empirical/predicted");
  for (int j = 0; j < 6; j++) {
    printf(" %.3f", var[j] / pred[j]);
    REQUIRE(abs(var[j] / pred[j] - 1) < .28);
  }
  puts("");
  for (double a : {0., .45}) {
    T truth{expR({a, 0, 0}), {0, 0, 1}};
    auto pts = sample(c, truth);
    Pose result{};
    REQUIRE(
        !caracal_estimate_pose(&c, testWorkspace, view(pts), nullptr, &result));
    printf("planar %.2f ambiguity %.3g\n", a, result.pose_ambiguity);
    REQUIRE(a ? result.pose_ambiguity > 3 : result.pose_ambiguity < 1.1);
  }
  // A small distant square with nearly affine projections.
  o.has_seed_pose = 1;
  o.sigma_px = .28;
  double raw = 0, tracked = 0;
  int jumps = 0, smooth = 0;
  T poseSeed{expR({.095, -.01, 0}), {0, 0, 2.8}}, prev = poseSeed;
  for (int i = 0; i < 80; i++) {
    auto expected = poseSeed.save();
    copy_n(expected.rotation, 9, o.seed_rotation);
    copy_n(expected.translation, 3, o.seed_translation);
    T truth{expR({.095 + .035 * sin(.05 * i), .018 * sin(.08 * i), 0}),
            {0, 0, 2.8}};
    auto pts = sample(c, truth, 2, .135);
    jitter(pts, .075);
    Pose a{}, b{};
    REQUIRE(!caracal_estimate_pose(&c, testWorkspace, view(pts), nullptr, &a));
    REQUIRE(!caracal_estimate_pose(&c, testWorkspace, view(pts), &o, &b));
    REQUIRE(a.pose_ambiguity == b.pose_ambiguity);
    jumps += load(a.pose).r.c.y * prev.r.c.y < 0;
    smooth += load(b.pose).r.c.y * poseSeed.r.c.y < 0;
    raw += angle(load(a.pose), prev);
    tracked += angle(load(b.pose), poseSeed);
    prev = load(a.pose);
    poseSeed = load(b.pose);
  }
  printf("poseSeed angle travel %.3f -> %.3f degrees\n", raw, tracked);
  printf("flips %d -> %d\n", jumps, smooth);
  REQUIRE(tracked < raw && jumps > 0 && smooth == 0);
}
void handeye() {
  for (int mode : {0, 1}) {
    T x{expR({.11, .35, -.25}), {.04, .11, -.08}},
        y{expR({-.3, .08, .12}), {.02, .01, .65}};
    Tf g[36], c[36];
    for (int i = 0; i < 36; i++) {
      T gr{expR({.6 * sin(i), .5 * cos(i * .6), .35 * sin(.4 * i)}),
           {.2 * sin(i * .2), .13 * cos(i * .8), .12 * sin(i)}};
      T camera = x.inv() * (mode ? gr : gr.inv()) * y;
      double d[6];
      for (int j = 0; j < 6; j++)
        d[j] = noise() * (j < 3 ? .0004 : .0002);
      g[i] = gr.save();
      c[i] = camera.plus(d).save();
    }
    caracal_hand_eye_t result;
    auto start = Clock::now();
    watching = true;
    auto rc =
        caracal_calibrate_hand_eye(mode, g, c, 36, testWorkspace, &result);
    watching = false;
    REQUIRE(!rc);
    printf("elapsed %.3f us ", us(start));
    printf(
        "handeye %d %.5f mm %.5f deg residual %.6f rad %.6f m iterations %d\n",
        mode, distance(load(result.transform), x),
        angle(load(result.transform), x), result.rot_err_rad,
        result.trans_err_m, result.iterations);
    REQUIRE(distance(load(result.transform), x) < 1 &&
            angle(load(result.transform), x) < .1);
    fill_n(g, 36, T{}.save());
    REQUIRE(caracal_calibrate_hand_eye(mode, g, c, 36, testWorkspace,
                                       &result) == CARACAL_DEGENERATE);
  }
}
void rigs() {
  for (int model : {0, 1, 2})
    for (int bent : {0, 1}) {
      Cam c = lens(model);
      T truth{expR({.13, -.24, .07}), {.01, -.06, .92}};
      caracal_rig_marker_t m[3];
      Points obs[3];
      for (int i = 0; i < 3; i++) {
        T f{expR({0., bent * .75 * (1 - i), 0}),
            {.19 * (i - 1), .05 * (i % 2), bent * .1 * (i % 2)}};
        obs[i] = sample(c, truth * f, 4, .15);
        jitter(obs[i], .08);
        obs[i][2].img_x += 25;
        m[i] = {i, 2, .15, f.save(), view(obs[i])};
      }
      Pose result{};
      auto start = Clock::now();
      watching = true;
      auto s = caracal_localize_rig(&c, testWorkspace, m, 3, nullptr, &result);
      watching = false;
      REQUIRE(!s);
      T a = load(result.pose);
      printf("elapsed %.3f us ", us(start));
      printf("rig model %d bent %d %.5f mm %.5f deg %.5f px ambiguity %.3g\n",
             model, bent, distance(a, truth), angle(a, truth),
             result.reproj_err_px, result.pose_ambiguity);
      REQUIRE(result.inliers == 45 && result.matched_markers == 3 &&
              distance(a, truth) < 3 && angle(a, truth) < .5);
    }
}
void synthetic() {
  for (int model : {0, 1, 2}) {
    Cam c = lens(model);
    Points pts[14];
    View v[14];
    caracal_view_result_t per[14];
    for (int i = 0; i < 14; i++) {
      T truth{expR({.45 * cos(i), .48 * sin(i * .6), .25 * sin(.8 * i)}),
              {.13 * sin(i), .11 * cos(.9 * i),
               (.42 + .04 * sin(i)) * (model == 2 ? .52 : 1)}};
      pts[i] = sample(c, truth, 9);
      jitter(pts[i], .08);
      pts[i][17].img_x += 36;
      pts[i][48].img_y -= 25;
      v[i] = view(pts[i]);
    }
    caracal_calibration_t out;
    watching = true;
    auto rc =
        caracal_calibrate(model, 640, 480, v, 14, testWorkspace, &out, per);
    watching = false;
    auto k = out.camera;
    printf("synthetic %d status%d %.4f %.4f %.4f %.4f err %.4f inliers %d sig "
           "%.4f\n",
           model, rc, k.fx, k.fy, k.cx, k.cy, out.rms_px, out.inliers,
           out.sigma_fx);
    REQUIRE(!rc && abs(k.fx - c.fx) < 1 && abs(k.fy - c.fy) < 1 &&
            out.rms_px < .2 && out.inliers == 1106);
  }
}
constexpr int W = 640, H = 480;
using Bytes = vector<unsigned char>;
struct Renderer {
  Cam c;
  vector<Vec> rays;
  Renderer(Cam k) : c(k), rays(W * H * 4) {
    for (int y = 0; y < H; y++)
      for (int x = 0; x < W; x++)
        for (int j = 0; j < 4; j++) {
          double u = (x + (j % 2 ? .25 : -.25) - c.cx) / c.fx,
                 v = (y + (j / 2 ? .25 : -.25) - c.cy) / c.fy;
          double a = u, b = v;
          if (c.model == 1)
            for (int k = 0; k < 15; k++) {
              double z = a * a + b * b,
                     f = 1 + z * (c.k1 + z * (c.k2 + z * c.k3));
              double m = (u - 2 * c.p1 * a * b - c.p2 * (z + 2 * a * a)) / f;
              b = (v - c.p1 * (z + 2 * b * b) - 2 * c.p2 * a * b) / f;
              a = m;
            }
          if (c.model == 2) {
            double r = hypot(u, v), t = r;
            for (int k = 0; k < 15; k++) {
              double z = t * t;
              t = r / (1 + z * (c.k1 + z * (c.k2 + z * (c.k3 + z * c.k4))));
            }
            double s = r > 0 && t < 1.569 ? tan(t) / r : 1e5;
            a = u * s;
            b = v * s;
          }
          rays[4 * (x + y * W) + j] = {a, b, 1};
        }
  }
  Bytes render(int profile, T p, Opt o = {}) {
    Bytes gray(W * H);
    for (int y = 0; y < H; y++) {
      double dt = o.readout_time_s * (double(y) / H - .5);
      Rot row = expR(vec(o.ang_vel_rad_s) * (-dt));
      T t{row * p.r, row * (p.t - vec(o.lin_vel_m_s) * dt)};
      auto inv = t.inv();
      double dot = t.t.dot(t.r.c);
      for (int x = 0; x < W; x++) {
        int value = 0;
        for (int j = 0; j < 4; j++) {
          auto ray = rays[4 * (x + W * y) + j];
          double z = dot / t.r.c.dot(ray);
          Vec q = inv * (ray * z);
          int b = z > 0 && abs(q.x) <= .15 && abs(q.y) <= .15
                      ? caracal_ink(profile, 195, 0, q.x / .3, q.y / .3)
                      : -1;
          value += b < 0 ? 128 : b ? 235 : 12;
        }
        gray[x + W * y] = value / 4;
      }
    }
    return gray;
  }
};
caracal_config_t config(Cam c, int p) {
  caracal_config_t cfg;
  caracal_config_init(&cfg);
  cfg.profile = p;
  cfg.camera = c;
  cfg.side_m = .30;
  return cfg;
}
Points read(const Bytes &a, caracal_config_t cfg, caracal_detection_t &d) {
  caracal_detection_init(&d);
  int count = 0;
  static Point out[CARACAL_MAX_POINTS];
  watching = true;
  auto s =
      caracal_detect(&cfg, testWorkspace, gray_view(a.data(), W, H, W), &d, 1, &count);
  REQUIRE(!s);
  if (!count) {
    watching = false;
    return {};
  }
  REQUIRE(d.id == 195);
  auto rc = caracal_extract_points(&cfg, testWorkspace, gray_view(a.data(), W, H, W), &d, out, CARACAL_MAX_POINTS, &count);
  watching = false;
  REQUIRE(!rc);
  return Points(out, out + count);
}
void rendered(int model) {
  Cam c = lens(model);
  Renderer r(c);
  T link{expR({.004, .012, -.003}), {-.074, .001, .002}};
  Cam guess = c;
  guess.fx *= 1.006;
  guess.fy *= 1.006;
  guess.cx += 1;
  guess.cy -= 1;
  guess.k1 *= .92;
  vector<Points> left, right;
  caracal_detection_t d;
  int partial = 0, full = 0;
  for (int i = 0; i < 16; i++) {
    int p = i % 2 + 1;
    double z = .30 * c.fx / (i < 8 ? 255 : 410);
    T pose{expR({.30 * sin(i * 1.7), .28 * cos(i * 1.3), .10 * cos(.7 * i)}),
           {.05 + (i < 8 ? .03 : .11) * sin(i * 2.1),
            (i < 8 ? .02 : .10) * cos(i), z}};
    auto cfg = config(guess, p);
    auto a = read(r.render(p, pose), cfg, d),
         b = read(r.render(p, link * pose), cfg, d);
    printf("pair %d %d %d %zu %zu\n", model, p, i, a.size(), b.size());
    if (a.size() < 10 || b.size() < 10)
      continue;
    if (i < 8)
      full++;
    else
      partial++;
    left.push_back(a);
    right.push_back(b);
  }
  vector<View> l, b;
  for (auto &v : left)
    l.push_back(view(v));
  for (auto &v : right)
    b.push_back(view(v));
  int n = int(l.size());
  caracal_stereo_t stereo{};
  vector<caracal_view_result_t> result(n);
  auto start = Clock::now();
  watching = true;
  auto code = caracal_calibrate_stereo(&c, &c, l.data(), b.data(), n,
                                       testWorkspace, &stereo, result.data());
  watching = false;
  auto fitted = load(stereo.camera1_to_camera2);
  printf("elapsed %.3f us ", us(start));
  printf("stereo %d status %d full %d partial %d error %.4f mm %.5f deg %.5f "
         "px baseline %.4f sigma %.4f\n",
         model, code, full, partial, distance(fitted, link),
         angle(fitted, link), stereo.rms_px, 1000 * stereo.baseline_m,
         1000 * stereo.sigma_baseline_m);
  REQUIRE(!code && full == 8 && partial == 8 && distance(fitted, link) < .3 &&
          angle(fitted, link) < .05 && stereo.covariance_valid);
  printf("stereo rms left %.6f right %.6f iterations %d inliers %d\n",
         stereo.rms_left_px, stereo.rms_right_px, stereo.iterations,
         stereo.inliers);
  REQUIRE(stereo.rms_left_px < .25 && stereo.rms_right_px < .25 &&
          stereo.sigma_baseline_m > 0 && stereo.sigma_baseline_m < .0001);
  // Solve each profile separately on full targets, overlapping strips,
  // and completely disjoint board regions. No point matching by index.
  for (int p = 0; p < 2; p++)
    for (int mode = 0; mode < 3; mode++) {
      Points a[8], z[8];
      View x[8], y[8];
      int pairs = 0;
      for (int i = p; i < (mode ? 16 : 8); i += 2) {
        double margin = mode == 1 ? .045 : 0;
        for (auto q : left[i])
          if (!mode || q.obj_x > -margin)
            a[pairs].push_back(q);
        for (auto q : right[i])
          if (!mode || q.obj_x < margin)
            z[pairs].push_back(q);
        REQUIRE(a[pairs].size() >= 4 && z[pairs].size() >= 4);
        x[pairs] = view(a[pairs]);
        y[pairs] = view(z[pairs]);
        pairs++;
      }
      auto rc = caracal_calibrate_stereo(&c, &c, x, y, pairs, testWorkspace,
                                         &stereo, nullptr);
      fitted = load(stereo.camera1_to_camera2);
      printf("overlap model %d profile %d mode %d views %d rc %d %.5f mm %.5f "
             "deg %.5f px\n",
             model, p + 1, mode, pairs, rc, distance(fitted, link),
             angle(fitted, link), stereo.rms_px);
      REQUIRE(!rc && distance(fitted, link) < .65 && angle(fitted, link) < .1 &&
              stereo.rms_px < .25);
    }
  // Restrict observations to completely disjoint regions of each capture.
  auto cropped = [](const Points &src, bool rightHalf) {
    Points dst;
    for (auto p : src)
      if (rightHalf ? p.obj_x > 0 : p.obj_x < 0)
        dst.push_back(p);
    return dst;
  };
  vector<Points> ca, cb;
  for (int i = 0; i < n; i++) {
    auto x = cropped(left[i], true), y = cropped(right[i], false);
    if (x.size() >= 8 && y.size() >= 8) {
      ca.push_back(x);
      cb.push_back(y);
    }
  }
  vector<View> va, vb;
  for (size_t i = 0; i < ca.size(); i++) {
    va.push_back(view(ca[i]));
    vb.push_back(view(cb[i]));
  }
  auto dis =
      caracal_calibrate_stereo(&c, &c, va.data(), vb.data(), int(va.size()),
                               testWorkspace, &stereo, nullptr);
  fitted = load(stereo.camera1_to_camera2);
  printf("disjoint %d pairs %zu rc%d %.4f mm %.4f deg %.4f px\n", model,
         va.size(), dis, distance(fitted, link), angle(fitted, link),
         stereo.rms_px);
  REQUIRE(!dis && va.size() >= 12 && distance(fitted, link) < .5 &&
          angle(fitted, link) < .08);
  for (auto &v : left)
    v[1].img_x += 28;
  l.insert(l.end(), b.begin(), b.end());
  // Also include large markers clipped at both the bottom and right edges.
  Points extra[2];
  for (int profile : {1, 2}) {
    double x = model == 2 ? 480 : 295, y = x * .73,
           z = c.fx * .3 / (model == 2 ? 670 : 520);
    auto cfg = config(guess, profile);
    cfg.offset_x_px = x;
    cfg.offset_y_px = y;
    T pose{expR({.02, -.025, .02}), {x * z / c.fx, y * z / c.fy, z}};
    extra[profile - 1] = read(r.render(profile, pose), cfg, d);
    REQUIRE(extra[profile - 1].size() >= 10);
    l.push_back(view(extra[profile - 1]));
  }
  caracal_calibration_t mono;
  start = Clock::now();
  watching = true;
  auto rc = caracal_calibrate(model, W, H, l.data(), int(l.size()),
                              testWorkspace, &mono, nullptr);
  watching = false;
  auto k = mono.camera;
  printf("elapsed %.3f us ", us(start));
  printf("rendered %d status%d %.4f %.4f %.4f %.4f k1 %.4f err %.4f inliers %d "
         "sig %.4f %.4f coverage %04x tilt %.3f..%.3f iter %d\n",
         model, rc, k.fx, k.fy, k.cx, k.cy, k.k1, mono.rms_px, mono.inliers,
         mono.sigma_fx, mono.sigma_fy, mono.fov_coverage_mask,
         mono.min_tilt_deg, mono.max_tilt_deg, mono.iterations);
  REQUIRE(!rc && abs(k.fx - c.fx) < 1.5 && abs(k.fy - c.fy) < 1.5 &&
          abs(k.cx - c.cx) < 1 && abs(k.cy - c.cy) < 1 && mono.rms_px < .25);
  REQUIRE(mono.filled_cells == 16 && mono.sigma_fx > 0 && mono.sigma_cx > 0 &&
          mono.sigma_dist[0] > 0 && mono.tilt_span_deg > 15);
  printf("sigma c %.5f %.5f dist", mono.sigma_cx, mono.sigma_cy);
  for (double d : mono.sigma_dist)
    printf(" %.7f", d);
  printf(" tilt std %.5f yaw pitch roll %.3f %.3f %.3f flags %d\n",
         mono.tilt_std_deg, mono.yaw_std_deg, mono.pitch_std_deg,
         mono.roll_std_deg, mono.flags);
  REQUIRE(mono.flags == 0 && mono.yaw_std_deg > 1 && mono.roll_std_deg > 5 &&
          mono.pitch_std_deg > 5 && mono.sigma_cy > 0);
  for (int j = 0; j < (model == 1 ? 5 : 4); j++)
    REQUIRE(mono.sigma_dist[j] > 0);
  for (auto n : mono.cell_counts)
    REQUIRE(n > 0);
  if (!rc) {
    T truth{expR({.12, .18, -.04}), {.01, .01, .30 * c.fx / 240}};
    auto a = read(r.render(2, truth), config(k, 2), d);
    REQUIRE(!a.empty() && d.pose_valid &&
            abs(d.translation[2] - truth.t.z) < .002);
    T held = load(d.rotation, d.translation);
    printf("heldout %zu valid %d %.6f mm %.6f deg %.6f px\n", a.size(),
           d.pose_valid, distance(held, truth), angle(held, truth),
           d.reproj_err_px);
    REQUIRE(distance(held, truth) < 1.5 && angle(held, truth) < .5);
  }
}
void rolling() {
  Cam c = lens(0);
  Renderer r(c);
  T truth{expR({.20, -.15, .08}), {.02, .01, .51}};
  Opt o{};
  o.readout_time_s = .019;
  o.image_height = H;
  o.ang_vel_rad_s[1] = 2.5;
  o.lin_vel_m_s[0] = .32;
  o.lin_vel_m_s[2] = .1;
  auto a = r.render(2, truth, o);
  caracal_detection_t d;
  auto cfg = config(c, 2);
  cfg.pose_options = o;
  auto pts = read(a, cfg, d);
  printf("rolling %zu %d\n", pts.size(), d.pose_valid);
  REQUIRE(d.pose_valid && pts.size() > 100 && d.reproj_err_px < .3);
  for (auto opt : {Opt{}, o}) {
    auto start = Clock::now();
    Pose res{};
    auto status =
        caracal_estimate_pose(&c, testWorkspace, view(pts), &opt, &res);
    printf("rolling elapsed %.3f us\n", us(start));
    T p = load(res.pose);
    REQUIRE(!status);
    if (opt.readout_time_s)
      REQUIRE(res.reproj_err_px < .3 && distance(p, truth) < .5 &&
              angle(p, truth) < .1);
    else
      REQUIRE(res.reproj_err_px > 1 && distance(p, truth) > 4 &&
              angle(p, truth) > 2);
    caracal_rig_marker_t marker{195, 2, .30, T{}.save(), view(pts)};
    Pose rig{};
    REQUIRE(!caracal_localize_rig(&c, testWorkspace, &marker, 1, &opt, &rig));
    if (opt.readout_time_s)
      REQUIRE(rig.reproj_err_px < .3 && distance(load(rig.pose), truth) < .5);
    printf("rolling %.3f status%d %.4f mm %.4f deg %.4f px\n",
           opt.readout_time_s, status, distance(p, truth), angle(p, truth),
           res.reproj_err_px);
  }
}
void edges() {
  for (int model : {1, 2}) {
    Cam c = lens(model);
    Renderer renderer(c);
    for (int profile : {1, 2}) {
      for (int i = 0; i < 4; i++) {
        double x = model == 2 ? 480 + 110 * i : 260 + 35 * i, y = .73 * x;
        double z = c.fx * .3 / (model == 2 ? 670 : 520);
        T p{expR({.02, -.025, .02}), {x * z / c.fx, y * z / c.fy, z}};
        auto cfg = config(c, profile);
        cfg.offset_x_px = x;
        cfg.offset_y_px = y;
        caracal_detection_t d;
        auto pts = read(renderer.render(profile, p), cfg, d);
        double err = 0, far = 0;
        for (auto v : pts) {
          err += (forward(c, p * obj(v)) - img(v)).sq();
          far = max(far, hypot(v.img_x - c.cx, v.img_y - c.cy));
        }
        REQUIRE(pts.size() >= 8 && far > 320 && sqrt(err / pts.size()) < .65);
        printf("edge %d %d %d count %zu maxR %.1f rms %.4f\n", model, profile,
               i, pts.size(), far, sqrt(err / max<size_t>(1, pts.size())));
      }
    }
  }
  Cam c = lens(0);
  Renderer r(c);
  for (int p : {0, 3}) {
    T pose{expR({.09, .06, .02}), {0, 0, .51}};
    caracal_detection_t d;
    auto pts = read(r.render(p, pose), config(c, p), d);
    double err = 0;
    for (auto v : pts)
      err += (forward(c, pose * obj(v)) - img(v)).sq();
    const double rms = sqrt(err / max<size_t>(1, pts.size()));
    REQUIRE((p == 0 ? pts.size() == 4 : pts.size() >= 16) && rms < 0.65);
    printf("other %d points %zu rms %.4f\n", p, pts.size(), rms);
  }
}
void singleEdge() {
  auto cfg = config(lens(0), CARACAL_FAR);
  caracal_detection_t d;
  caracal_detection_init(&d);
  d.id = 195;
  d.board_h[0] = d.board_h[4] = 360;
  d.board_h[2] = 320;
  d.board_h[5] = 240;
  Bytes image(W * H);
  for (int y = 0; y < H; y++)
    for (int x = 0; x < W; x++)
      image[y * W + x] = uint8_t(clamp(
          127.5 + 850 * (.4465 - (x - 170) / 30. - (y - 90) / 30.), 0., 255.));
  Point out[4];
  int n;
  REQUIRE(!caracal_extract_points(&cfg, testWorkspace, gray_view(image.data(), W, H, W), &d, out, 4, &n) &&
          n == 0);
}
void guardrails() {
  REQUIRE(!caracal_calibration_workspace_size(0) &&
          !caracal_calibration_workspace_size(1025));
  Cam c = lens(0);
  Points cloud[6];
  View views[6];
  for (int i = 0; i < 6; ++i) {
    T truth{expR({.12 * cos(i), .115 * sin(i), .2 * i}), {0, 0, 1}};
    cloud[i] = sample(c, truth, 5, .12);
    views[i] = view(cloud[i]);
  }
  size_t n = caracal_calibration_workspace_size(6);
  Ws ws{arena + 1, n - 1};
  caracal_calibration_t fit{};
  REQUIRE(caracal_calibrate(0, W, H, views, 6, ws, &fit, nullptr) ==
          CARACAL_BUFFER_TOO_SMALL);
  ws.bytes++;
  arena[n + 1] = 219;
  REQUIRE(!caracal_calibrate(0, W, H, views, 6, ws, &fit, nullptr));
  REQUIRE(arena[n + 1] == 219 && fit.filled_cells == 4 &&
          fit.flags == (CARACAL_WEAK_COVERAGE | CARACAL_WEAK_TILT));
  for (int weak : {CARACAL_WEAK_COVERAGE, CARACAL_WEAK_TILT}) {
    bool small = weak == CARACAL_WEAK_COVERAGE;
    for (int i = 0; i < 6; ++i) {
      double tilt = small ? .04 + .1 * i : .12;
      T p{expR({tilt * cos(i), tilt * sin(i), .2 * i}), {0, 0, 1}};
      cloud[i] = sample(c, p, 7, small ? .12 : .8);
      views[i] = view(cloud[i]);
    }
    REQUIRE(!caracal_calibrate(0, W, H, views, 6, ws, &fit, nullptr));
    REQUIRE(fit.flags == weak);
  }
  Pose result{};
  Opt options{};
  options.has_seed_pose = 1;
  T truth{expR({.45, -.27, 0}), {.02, .01, .7}};
  auto observations = sample(c, truth, 4);
  auto wrong = T{expR({-.45, .27, 0}), {-.05, .09, 1.1}}.save();
  copy_n(wrong.rotation, 9, options.seed_rotation);
  copy_n(wrong.translation, 3, options.seed_translation);
  REQUIRE(
      !caracal_estimate_pose(&c, ws, view(observations), &options, &result));
  REQUIRE(angle(load(result.pose), truth) < .001);
  REQUIRE(distance(load(result.pose), truth) < .001);
  for (double depth : {-1., 0., 1e-12}) {
    P q = pixel(c, {1, 1, depth});
    REQUIRE(q.x == bad && q.y == bad);
  }
  options.seed_translation[2] = std::numeric_limits<double>::infinity();
  REQUIRE(caracal_estimate_pose(&c, ws, view(observations), &options,
                                &result) == CARACAL_INVALID_ARGUMENT);
  options.seed_translation[2] = wrong.translation[2];
  options.seed_rotation[0] = NAN;
  REQUIRE(caracal_estimate_pose(&c, ws, view(observations), &options,
                                &result) == CARACAL_INVALID_ARGUMENT);
}
void pointSpans() {
  std::vector<uint8_t> reader_arena(caracal_workspace_size(W, H));
  caracal::detector reader(W, H, reader_arena);
  Cam c = lens(0);
  auto cfg = config(c, CARACAL_ARRAY16);
  Renderer render(c);
  auto frame = render.render(2, {expR({.15, -.1, 0}), {0, 0, .56}});
  caracal_detection_t hit[1];
  vector<Point> points(225);
  REQUIRE(reader.detect(cfg, frame, W, hit) == 1);
  points[1] = {2, 3, -4, -5};
  REQUIRE(!reader.points(cfg, frame, W, hit[0], span(points).first(1)));
  REQUIRE(points[1].obj_x == 2 && points[1].obj_y == 3 &&
          points[1].img_x == -4 && points[1].img_y == -5);
  REQUIRE(reader.status() == CARACAL_BUFFER_TOO_SMALL && reader.required_points() == 225);
  REQUIRE(reader.points(cfg, frame, W, hit[0], points) == 225);
  REQUIRE(!reader.points(cfg, span(frame).first(W), W, hit[0], points));
  REQUIRE(reader.status() == CARACAL_INVALID_ARGUMENT);
}
void largeRig() {
  Cam c = lens(0);
  T truth{expR({.25, -.18, .11}), {0, 0, .87}};
  Points p = sample(c, truth, 70);
  // Each observed strip is collinear, so only the sampled combined
  // plane can initialize the solve. All 4,900 points must support it.
  caracal_rig_marker_t m[70];
  for (int j = 0; j < 70; j++) {
    Point *row = p.data() + j * 70;
    T f{};
    f.t.y = row[0].obj_y;
    for (int k = 0; k < 70; k++)
      row[k].obj_y = 0;
    m[j] = {j, 2, .30, f.save(), {row, 70}};
  }
  Pose result{};
  REQUIRE(!caracal_localize_rig(&c, testWorkspace, m, 70, nullptr, &result));
  REQUIRE(result.matched_markers == 70);
  REQUIRE(result.inliers == 4900 && distance(load(result.pose), truth) < .001);
}
void degeneracy() {
  Tf a[] = {
      T{}.save(), T{expR({numbers::pi / 2, 0, 0})}.save(),
      T{expR({-numbers::pi / 2, 0, 0}) * expR({0, numbers::pi / 2, 0})}.save()};
  Tf b[3];
  for (int i = 0; i < 3; i++)
    b[i] = load(a[i]).inv().save();
  caracal_hand_eye_t hand{};
  REQUIRE(!caracal_calibrate_hand_eye(0, a, b, 3, testWorkspace, &hand) &&
          angle(load(hand.transform), T{}) < 1e-6);
  Point p[] = {{0, 0, 0, 0}, {1, 0, 1, 1}, {2, 0, 2, 2}, {3, 0, 3, 3}};
  View v[] = {{p, 4}, {p, 4}, {p, 4}};
  Cam c = lens(0);
  Pose out{};
  REQUIRE(caracal_estimate_pose(&c, testWorkspace, v[0], nullptr, &out) ==
          CARACAL_DEGENERATE);
  caracal_calibration_t k{};
  REQUIRE(caracal_calibrate(0, W, H, v, 3, testWorkspace, &k, nullptr) ==
          CARACAL_DEGENERATE);
  T truth{expR({.15, .20, -.01}), {.05, .01, .8}};
  caracal_rig_marker_t markers[2];
  Points m[2];
  for (int j = 0; j < 2; j++) {
    T rig{expR({.12 * j, .45 * j, .07 * j}), {.20 * j, .1 * j, .13 * j}};
    m[j] = sample(c, truth * rig, 2, .14);
    m[j].erase(m[j].begin() + j);
    markers[j] = {j, 1, .14, rig.save(), view(m[j])};
  }
  REQUIRE(!caracal_localize_rig(&c, testWorkspace, markers, 2, nullptr, &out) &&
          distance(load(out.pose), truth) < .001);
  T f{expR({.5, 0, 0}), {.25, 0, 0}};
  m[1].clear();
  for (auto x : {Vec{-.04, 0, 0}, Vec{.05, 0, 0}, Vec{0, .06, 0}}) {
    auto q = forward(c, truth * (f * x));
    m[1].push_back({x.x, x.y, q.x, q.y});
  }
  markers[1].marker_to_rig = f.save();
  markers[1].view = view(m[1]);
  REQUIRE(!caracal_localize_rig(&c, testWorkspace, markers, 2, nullptr, &out) &&
          distance(load(out.pose), truth) < .001);
}
static void translatedHomographies() {
  // Exactly representable squares. The raw second moment rounds to
  // the squared centroid on the translated plane.
  Cam cam = lens(0);
  cam.fx = cam.fy = 1024;
  cam.cx = 320;
  cam.cy = 240;
  for (bool translateObject : {false, true}) {
    Points pts;
    for (int x : {-1, 1})
      for (int y : {-1, 1}) {
        double dx = x / 1024., dy = y / 1024.;
        if (translateObject)
          pts.push_back({524288 + dx, dy, 320. + x, 240. + y});
        else
          pts.push_back({double(x), double(y), 524288 + dx, dy});
      }
    for (const Cam *c : {static_cast<Cam *>(nullptr), &cam}) {
      caracal::H map{};
      REQUIRE(homography(view(pts), c, map));
      for (auto p : pts) {
        P expected = c ? unproject(*c, img(p)) : img(p);
        REQUIRE((map(p.obj_x, p.obj_y) - expected).sq() < 1e-18);
      }
    }
  }
}

int main() {
  translatedHomographies();
  setbuf(stdout, nullptr);
  poseTests();
  handeye();
  rigs();
  synthetic();
  rolling();
  rendered(1);
  rendered(2);
  edges();
  singleEdge();
  guardrails();
  pointSpans();
  largeRig();
  degeneracy();

  // Metrology Edge & Disjoint-Stereo Regressions
  {
    // 1. R4-CAR-P1-05: Rank-deficient pure fronto-parallel (0 deg tilt) multi-view
    //    dataset MUST return CARACAL_DEGENERATE with CARACAL_SINGULAR flag!
    Cam c0 = lens(0);
    Points fp_pts[6];
    View fp_views[6];
    for (int i = 0; i < 6; ++i) {
      T pose{expR({0, 0, 0}), {0.06 * (i % 3 - 1), 0.05 * (i / 3 - 0.5), 0.65}};
      fp_pts[i] = sample(c0, pose, 5, 0.28);
      fp_views[i] = view(fp_pts[i]);
    }
    caracal_calibration_t cal_fp{};
    watching = true;
    auto st_fp = caracal_calibrate(CARACAL_PINHOLE, W, H, fp_views, 6,
                                   testWorkspace, &cal_fp, nullptr);
    watching = false;
    REQUIRE(st_fp == CARACAL_DEGENERATE && (cal_fp.flags & CARACAL_SINGULAR) != 0);

    // 2. Virtual pinhole window offset (offset_x_px, offset_y_px)
    //    on SC2 and GRID recovers exact sensor-frame corners and 3D translation
    Cam cb = lens(1);
    Renderer rend(cb);
    const double ox = 75.0, oy = 55.0, z = 0.65;
    T pose{expR({0.06, -0.05, 0.08}), {ox * z / cb.fx, oy * z / cb.fy, z}};
    for (int prof : {int(CARACAL_GRID), int(CARACAL_SC2)}) {
      Bytes full_im = rend.render(prof, pose);
      auto cfg_full = config(cb, prof);
      auto cfg_off = cfg_full;
      cfg_off.offset_x_px = ox;
      cfg_off.offset_y_px = oy;
      caracal_detection_t d_full, d_off;
      caracal_detection_init(&d_full);
      caracal_detection_init(&d_off);
      int n_full = 0, n_off = 0;
      watching = true;
      REQUIRE(caracal_detect(&cfg_full, testWorkspace, gray_view(full_im.data(), W, H, W), &d_full, 1, &n_full) == CARACAL_OK);
      REQUIRE(caracal_detect(&cfg_off, testWorkspace, gray_view(full_im.data(), W, H, W), &d_off, 1, &n_off) == CARACAL_OK);
      watching = false;
      REQUIRE(n_full == 1 && n_off == 1 && d_off.id == 195 && d_off.pose_valid == 1);
      const double c_tol = (prof == CARACAL_GRID) ? 0.35 : 1.5;
      for (int k = 0; k < 8; ++k)
        REQUIRE(abs(d_full.corners[k] - d_off.corners[k]) < c_tol);
      for (int k = 0; k < 3; ++k)
        REQUIRE(abs(d_full.translation[k] - d_off.translation[k]) < 0.0025);
    }
  }
  REQUIRE(!calls);
}
