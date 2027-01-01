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
constexpr int W = 480, N = 880;
constexpr double pi = 3.141592653589793;
using Bytes = vector<uint8_t>;
static unsigned rng = 13251;
int noise() {
  rng = rng * 1664525u + 1013904223u;
  return rng >> 24;
}
void check_api() {
  caracal_camera_t lens;
  caracal_camera_init(&lens);
  lens.model = 2;
  double u, v;
  REQUIRE(!caracal_undistort_point(&lens, 80 * pi / 180, 0, &u, &v) &&
          abs(u - tan(80 * pi / 180)) < 1e-10);
  REQUIRE(caracal_undistort_point(&lens, pi / 2 + 5e-14, 0, &u, &v) ==
          CARACAL_INVALID_ARGUMENT);
  lens.k1 = 1;
  lens.k2 = -.27;
  REQUIRE(!caracal_undistort_point(&lens, 1.55, 0, &u, &v));
  double t = atan(u);
  REQUIRE(abs(t * (1 + t * t * (1 - .27 * t * t)) - 1.55) < 1e-10);
  lens.k1 = lens.k3 = 8;
  lens.k2 = -16;
  for (int model : {1, 2}) {
    lens.model = model;
    REQUIRE(!caracal_undistort_point(&lens, 1, 0, &u, &v));
    REQUIRE((model == 1 ? u : atan(u)) < .5);
  }
  lens.k2 = 0;
  lens.model = 1;
  lens.k1 = 0;
  lens.k3 = .125;
  REQUIRE(!caracal_undistort_point(&lens, 18, 0, &u, &v) && abs(u - 2) < 1e-10);
  lens.k3 = 0;
  lens.k1 = -.2;
  lens.p2 = .003;
  REQUIRE(!caracal_undistort_point(&lens, .47725, 0, &u, &v) &&
          abs(u - .5) < 1e-10);
  caracal_config_t c;
  caracal_config_init(&c);
  caracal_detection_t d;
  caracal_detection_init(&d);
  Bytes buf(4096), s(caracal_workspace_size(64, 64));
  int n = 1;
  auto run = [&]() {
    return caracal_detect(&c, {s.data(), s.size()}, gray_view(buf.data(), 64, 64, 64), &d, 1, &n);
  };
  c.struct_size--;
  REQUIRE(run() == CARACAL_ABI_MISMATCH && !n);
  c.struct_size++;
  d.abi_version++;
  REQUIRE(run() == CARACAL_ABI_MISMATCH);
  d.abi_version--;
  c.camera.struct_size = 0;
  REQUIRE(run() == CARACAL_ABI_MISMATCH);
  caracal_camera_init(&c.camera);
  c.camera.k2 = NAN;
  REQUIRE(run() == CARACAL_INVALID_ARGUMENT);
  c.camera.k2 = 0;
  c.camera.fx = INFINITY;
  REQUIRE(run() == CARACAL_INVALID_ARGUMENT);
  c.camera.fx = 60;
  c.side_m = 0;
  REQUIRE(run() == CARACAL_INVALID_ARGUMENT);
  c.side_m = .1;
  c.backend = 6;
  REQUIRE(run() == CARACAL_INVALID_ARGUMENT);
  for (int b = 0; b < 6; b++) {
    c.backend = b;
    REQUIRE(run() ==
            (caracal_available(b) ? CARACAL_OK : CARACAL_UNSUPPORTED_BACKEND));
  }
  c.backend = 0;
  c.detect_flags = CARACAL_FLAG_MOTION_BLUR;
  REQUIRE(run() == CARACAL_OK);
  c.detect_flags = 128;
  REQUIRE(run() == CARACAL_INVALID_ARGUMENT);
  c.detect_flags = 0;
  s.pop_back();
  REQUIRE(run() == CARACAL_BUFFER_TOO_SMALL);
  REQUIRE(!caracal_workspace_size(-1, 640));
  REQUIRE(caracal_detect(&c, {}, gray_view(nullptr, 64, 64, 63), &d, 1, &n) ==
          CARACAL_INVALID_ARGUMENT);
  std::vector<uint8_t> session_arena(caracal_workspace_size(64, 64));
  caracal::detector session(64, 64, session_arena);
  auto moved = std::move(session);
  REQUIRE(!moved.detect(c, buf, 64, span(&d, 1)) && moved.status() == 0);
  REQUIRE(!moved.detect(c, buf, 65, span(&d, 1)) &&
          moved.status() == CARACAL_INVALID_ARGUMENT);
}
Bytes marker(int p, int id, int n, int logo = 0) {
  caracal_render_options_t o;
  caracal_render_options_init(&o);
  o.profile = p;
  o.pixels = n;
  o.quiet = 0;
  o.id = id;
  o.logo = logo;
  if (logo)
    o.logo_width = o.logo_height = .08;
  Bytes a(n * n);
  watching = true;
  REQUIRE(!caracal_render_gray(&o, a.data(), n, a.size()));
  watching = false;
  if (n == N) {
    size_t need;
    REQUIRE(!caracal_render_svg(&o, nullptr, 0, &need));
    vector<char> s(need);
    REQUIRE(caracal_render_svg(&o, s.data(), 3, &need) ==
            CARACAL_BUFFER_TOO_SMALL);
    watching = true;
    REQUIRE(!caracal_render_svg(&o, s.data(), need, &need));
    watching = false;
    REQUIRE(strstr(s.data(), "100.000000mm") && strlen(s.data()) + 1 == need);
    o.logo = 1;
    o.logo_width = o.logo_height = .5;
    uint64_t mask;
    REQUIRE(caracal_logo_mask(&o, &mask) == CARACAL_INVALID_ARGUMENT);
  }
  return a;
}
// Independent inverse ray trace into a tilted plane. Iterate the inverse
// lens polynomial, then intersect the ray with the physical square.
Bytes warp(const Bytes &tex, const caracal_camera_t &c, double side,
           double depth, double angle) {
  Bytes a(W * W, 128);
  double ct = cos(angle), st = sin(angle);
  for (int j = 0; j < W; j++)
    for (int i = 0; i < W; i++) {
      double u = (i - c.cx) / c.fx, v = (j - c.cy) / c.fy, x = u, y = v;
      if (c.model == 1)
        for (int k = 0; k < 10; k++) {
          double r = x * x + y * y, f = 1 + r * (c.k1 + r * (c.k2 + r * c.k3));
          double nx = (u - 2 * c.p1 * x * y - c.p2 * (r + 2 * x * x)) / f;
          y = (v - c.p1 * (r + 2 * y * y) - 2 * c.p2 * x * y) / f;
          x = nx;
        }
      if (c.model == 2) {
        double r = hypot(u, v), t = r;
        for (int k = 0; k < 8; k++) {
          double z = t * t;
          t = r / (1 + z * (c.k1 + z * (c.k2 + z * (c.k3 + z * c.k4))));
        }
        if (t > 1.52)
          continue;
        x *= tan(t) / r;
        y *= tan(t) / r;
      }
      double b = depth * y / (ct - st * y), a0 = (depth + st * b) * x;
      double tx = (.5 + a0 / side) * N, ty = (.5 + b / side) * N;
      if (tx >= 0 && tx < N && ty >= 0 && ty < N)
        a[j * W + i] = tex[int(tx) + int(ty) * N];
    }
  return a;
}
int main() {
  setbuf(stdout, nullptr);
  check_api();
  std::vector<uint8_t> session_arena(caracal_workspace_size(W, W));
  caracal::detector session(W, W, session_arena);
  caracal_detection_t d[4];
  caracal_config_t c;
  for (int p = 0; p < 4; p++) {
    caracal_config_init(&c);
    c.profile = p;
    c.side_m = .30;
    auto &k = c.camera;
    k.cx = k.cy = 239.5;
    auto run = [&](const Bytes &a) {
      watching = true;
      int n = session.detect(c, a, W, d);
      watching = false;
      REQUIRE(!session.status() && !calls);
      return n;
    };
    auto tex = marker(p, 195, N);
    for (int model = 0; model < 3; model++) {
      k.model = model;
      k.fx = k.fy = model == 2 ? 180 : 600;
      k.k1 = model == 2 ? .035 : -.19;
      k.k2 = .025;
      k.k3 = -.001;
      k.k4 = .0001;
      k.p1 = .002;
      k.p2 = -.001;
      double angle = 20 * pi / 180, depth = k.fx * c.side_m / 220;
      auto a = warp(tex, k, c.side_m, depth, angle);
      int n = run(a);
      printf("pose %d %d n%d id%d ", p, model, n, d[0].id);
      REQUIRE(n == 1);
      if (n) {
        auto r = d[0].rotation, t = d[0].translation;
        double err = hypot(hypot(t[0], t[1]), t[2] - depth) * 1000;
        double deg = acos(clamp((r[0] + cos(angle) * (r[4] + r[8]) +
                                 sin(angle) * (r[7] - r[5]) - 1) *
                                    .5,
                                -1., 1.)) *
                     180 / pi;
        printf("%.4f mm %.4f deg %.4f px", err, deg, d[0].reproj_err_px);
        REQUIRE(d[0].id == 195 && d[0].pose_valid && err < 1.5 && deg < .75 &&
                d[0].reproj_err_px < .4);
      }
      puts("");
    }
    k.model = 0;
    k.fx = k.fy = 600;
    Bytes img(W * W, 128);
    for (int i = 0; i < 4; i++) {
      int n = p == 2 ? 192 : 176;
      auto m = marker(p, 42 - i, n);
      for (int j = 0; j < n; j++)
        memcpy(&img[((i / 2) * 240 + 120 - n / 2 + j) * W + (i % 2) * 240 +
                    120 - n / 2],
               m.data() + j * n, n);
    }
    int total = run(img);
    REQUIRE(total == 4);
    printf("multi %d count %d", p, total);
    for (int i = 0; i < total; i++) {
      printf(" %d", d[i].id);
      REQUIRE(d[i].id >= 39 && d[i].id <= 42 && (!i || d[i - 1].id < d[i].id));
    }
    puts("");
    // Keep two distinct instances of the same physical design.
    for (int y = 0; y < 240; ++y)
      copy_n(img.data() + y * W, 240, img.data() + y * W + 240);
    fill(img.begin() + 240 * W, img.end(), 128);
    REQUIRE(run(img) == 2 && d[0].id == 42 && d[1].id == 42);
    REQUIRE(d[0].corners[0] + 100 < d[1].corners[0]);
    if (p == CARACAL_ARRAY16) {
      // False sublattice IDs used to win before the true mirrored,
      // inverted lattice was tried.
      c.detect_flags |= CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED;
      for (int id : {93, 195}) {
        auto a = warp(marker(p, id, N), k, .3, 180. / (id == 93 ? 240 : 320),
                      (id == 93 ? 33 : 55) * pi / 180);
        for (int y = 0; y < W; ++y)
          reverse(a.begin() + y * W, a.begin() + (y + 1) * W);
        for (auto &v : a)
          v = 255 - v;
        REQUIRE(run(a) == 1 && d[0].id == id && d[0].mirrored && d[0].inverted);
      }
      c.detect_flags &= ~(CARACAL_FLAG_ALLOW_MIRRORED | CARACAL_FLAG_ALLOW_INVERTED);
    }
    auto base = warp(tex, k, .3, 180. / (p == 2 ? 192 : 220), 0);
    printf("stress %d ", p);
    for (int mode = 0; mode < 9; mode++) {
      auto a = base;
      if (mode < 4)
        for (int j = 2; j < W - 2; j++)
          for (int i = 2; i < W - 2; i++) {
            int z = j * W + i;
            if (mode == 0)
              a[z] =
                  (4 * base[z] +
                   2 * (base[z - 1] + base[z + 1] + base[z - W] + base[z + W]) +
                   base[z - W - 1] + base[z - W + 1] + base[z + W - 1] +
                   base[z + W + 1]) /
                  16;
            if (mode == 1)
              a[z] = (base[z - 1] + base[z] + base[z + 1]) / 3;
            if (mode == 2)
              a[z] = clamp(base[z] + noise() % 25 - 12 + (i - 240) / 4, 0, 245);
            if (mode == 3 && hypot(i - 188, j - 200) < 12)
              a[z] = 255;
          }
      if (mode == 4)
        for (int y = 137; y < 171; y++)
          fill_n(a.data() + y * W + 137, 28, 128);
      if (mode == 5 || mode == 6)
        a = warp(marker(p, 195, N, mode - 4), k, .3,
                 180. / (p == 2 ? 192 : 220), 0);
      if (mode > 6)
        a = warp(tex, k, .3, 180. / 220, (mode == 7 ? 33 : 65) * pi / 180);
      int n = run(a);
      printf("%d", n);
      if (mode == 8 && p == 2)
        printf(" mesh%d", d[0].mesh_count);
      REQUIRE(n == 1 && d[0].id == 195);
    }
    puts("");
    if (p >= 3) {
      printf("range %d ", p);
      c.side_m = .5;
      k.fx = k.fy = 900;
      for (double z : {.15, .3, .6, 1., 1.5, 2., 3., 5., 10., 15.}) {
        auto a = warp(tex, k, .5, z, 0);
        if (z >= 3) {
          int width = int(450 / z);
          auto print = marker(p, 195, width);
          fill(a.begin(), a.end(), 128);
          for (int i = 0; i < width; i++)
            memcpy(a.data() + (i + (W - width) / 2) * W + (W - width) / 2,
                   print.data() + i * width, width);
        }
        int n = run(a);
        printf("%d", n ? d[0].tier : 0);
        REQUIRE(n == 1 && d[0].id == 195);
      }
      puts("");
    }
    c.detect_flags |= 3;
    std::vector<uint8_t> small_arena(caracal_workspace_size(96, 96));
    caracal::detector small(96, 96, small_arena);
    Bytes h0(96 * 96);
    for (int trial = 0; trial < 64; trial++) {
      for (int y = 0; y < 96; y++)
        for (int x = 0; x < 96; x++) {
          int v = noise();
          int family[] = {v,
                          128 + v % 25,
                          ((x / 6 + y / 6) & 1) * 210,
                          ((x / 4) & 1) * 215,
                          x + y,
                          ((x * x + y * y) / 96) % 2 * 222,
                          ((x * y) % 53) * 4,
                          noise() % 2 * 220};
          h0[y * 96 + x] = family[trial % 8];
        }
      REQUIRE(!small.detect(c, h0, 96, d) && !small.status());
    }
    printf("H0 %d 0/64\n", p);
  }
  printf("allocation calls %d\n", calls);
}
