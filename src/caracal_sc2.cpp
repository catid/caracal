#include "caracal_sc2.hpp"
#include "caracal_sc2_tables.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>

#if defined(_MSC_VER)
#define SC2_NOINLINE __declspec(noinline)
#else
#define SC2_NOINLINE __attribute__((noinline))
#endif

namespace caracal {
namespace {

using namespace sc2_v21;

struct Vec2 {
  double x = 0.0;
  double y = 0.0;
};

struct Vec3 {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

struct Mat3 {
  double m[3][3]{};
};

inline double clampd(double v, double lo, double hi) noexcept {
  return v < lo ? lo : (v > hi ? hi : v);
}

template <class T>
inline void small_sort(T *a, int n) noexcept {
  for (int i = 1; i < n; ++i) {
    T key = a[i];
    int j = i - 1;
    while (j >= 0 && key < a[j]) {
      a[j + 1] = a[j];
      --j;
    }
    a[j + 1] = key;
  }
}

template <class T, class Less>
inline void small_sort(T *a, int n, Less less) noexcept {
  for (int i = 1; i < n; ++i) {
    T key = a[i];
    int j = i - 1;
    while (j >= 0 && less(key, a[j])) {
      a[j + 1] = a[j];
      --j;
    }
    a[j + 1] = key;
  }
}

template <class T, class Less>
inline void sc2_sort(T *first, T *last, Less less) noexcept {
  const int n = int(last - first);
  if (n <= 16) {
    small_sort(first, n, less);
    return;
  }
  auto sift_down = [&](int start, int end) noexcept {
    int root = start;
    while (2 * root + 1 < end) {
      int child = 2 * root + 1;
      if (child + 1 < end && less(first[child], first[child + 1]))
        ++child;
      if (!less(first[root], first[child]))
        return;
      std::swap(first[root], first[child]);
      root = child;
    }
  };
  for (int i = n / 2 - 1; i >= 0; --i)
    sift_down(i, n);
  for (int end = n - 1; end > 0; --end) {
    std::swap(first[0], first[end]);
    sift_down(0, end);
  }
}

template <class T>
inline void sc2_sort(T *first, T *last) noexcept {
  sc2_sort(first, last, [](const T &a, const T &b) noexcept { return a < b; });
}

inline double wrap_angle_pi(double a) noexcept {
  constexpr double kTwoPi = 2.0 * kPi;
  constexpr double kInvTwoPi = 1.0 / (2.0 * kPi);
  return a - kTwoPi * std::round(a * kInvTwoPi);
}

inline double taper_cos(double t) noexcept {
  if (t <= 0.0)
    return 0.0;
  if (t >= 1.0)
    return 1.0;
  return 0.5 - 0.5 * std::cos(kPi * t);
}

inline Mat3 mat_identity() noexcept {
  Mat3 I{};
  I.m[0][0] = I.m[1][1] = I.m[2][2] = 1.0;
  return I;
}

inline Mat3 mat_mul(const Mat3 &A, const Mat3 &B) noexcept {
  Mat3 C{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      C.m[i][j] = A.m[i][0] * B.m[0][j] + A.m[i][1] * B.m[1][j] + A.m[i][2] * B.m[2][j];
  return C;
}

inline Vec3 mat_vec(const Mat3 &A, const Vec3 &v) noexcept {
  return {A.m[0][0] * v.x + A.m[0][1] * v.y + A.m[0][2] * v.z,
          A.m[1][0] * v.x + A.m[1][1] * v.y + A.m[1][2] * v.z,
          A.m[2][0] * v.x + A.m[2][1] * v.y + A.m[2][2] * v.z};
}

inline Vec3 vec_cross(const Vec3 &a, const Vec3 &b) noexcept {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

inline double vec_norm(const Vec3 &v) noexcept {
  return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

inline Mat3 rodrigues_so3(double wx, double wy, double wz) noexcept {
  const double th = std::sqrt(wx * wx + wy * wy + wz * wz);
  if (th < 1e-12)
    return mat_identity();
  const double kx = wx / th, ky = wy / th, kz = wz / th;
  const double c = std::cos(th), s = std::sin(th), v = 1.0 - c;
  Mat3 R{};
  R.m[0][0] = kx * kx * v + c;      R.m[0][1] = kx * ky * v - kz * s; R.m[0][2] = kx * kz * v + ky * s;
  R.m[1][0] = ky * kx * v + kz * s; R.m[1][1] = ky * ky * v + c;      R.m[1][2] = ky * kz * v - kx * s;
  R.m[2][0] = kz * kx * v - ky * s; R.m[2][1] = kz * ky * v + kx * s; R.m[2][2] = kz * kz * v + c;
  return R;
}

inline bool invert3x3(const double H[3][3], double inv[3][3]) noexcept {
  const double c00 = H[1][1] * H[2][2] - H[1][2] * H[2][1];
  const double c01 = -(H[1][0] * H[2][2] - H[1][2] * H[2][0]);
  const double c02 = H[1][0] * H[2][1] - H[1][1] * H[2][0];
  const double det = H[0][0] * c00 + H[0][1] * c01 + H[0][2] * c02;
  if (!(std::isfinite(det) && std::fabs(det) >= 1e-18))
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

inline double bilerp_gray(const uint8_t *img, int w, int h, double x, double y) noexcept {
  x = clampd(x, 0.0, double(w) - 1.001);
  y = clampd(y, 0.0, double(h) - 1.001);
  const int ix = int(x), iy = int(y);
  const double fx = x - ix, fy = y - iy;
  const uint8_t *r0 = img + size_t(iy) * size_t(w) + ix;
  const uint8_t *r1 = r0 + w;
  return (1.0 - fy) * ((1.0 - fx) * r0[0] + fx * r0[1]) +
         fy * ((1.0 - fx) * r1[0] + fx * r1[1]);
}

// In-place dense linear solver A x = b (Gaussian elimination with partial pivoting, 0 heap allocs).
inline bool solve_linear_inplace(int n, double *A, double *b, double *x) noexcept {
  for (int i = 0; i < n; ++i)
    x[i] = 0.0;
  for (int col = 0; col < n; ++col) {
    int piv = col;
    double best = std::fabs(A[col * n + col]);
    for (int r = col + 1; r < n; ++r) {
      const double v = std::fabs(A[r * n + col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(std::isfinite(best) && best >= 1e-12))
      return false;
    if (piv != col) {
      for (int c = col; c < n; ++c)
        std::swap(A[col * n + c], A[piv * n + c]);
      std::swap(b[col], b[piv]);
    }
    const double inv_p = 1.0 / A[col * n + col];
    for (int r = col + 1; r < n; ++r) {
      const double f = A[r * n + col] * inv_p;
      A[r * n + col] = 0.0;
      for (int c = col + 1; c < n; ++c)
        A[r * n + c] -= f * A[col * n + c];
      b[r] -= f * b[col];
    }
  }
  for (int r = n - 1; r >= 0; --r) {
    double s = b[r];
    for (int c = r + 1; c < n; ++c)
      s -= A[r * n + c] * x[c];
    x[r] = s / A[r * n + r];
    if (!std::isfinite(x[r]))
      return false;
  }
  return true;
}

inline bool fit_homography_dlt(const Vec2 *uv, const Vec2 *px, int count,
                               double H[3][3]) noexcept {
  if (count < 4)
    return false;
  double mu = 0.0, mv = 0.0, mx = 0.0, my = 0.0;
  for (int i = 0; i < count; ++i) {
    mu += uv[i].x;
    mv += uv[i].y;
    mx += px[i].x;
    my += px[i].y;
  }
  const double inv_n = 1.0 / double(count);
  mu *= inv_n;
  mv *= inv_n;
  mx *= inv_n;
  my *= inv_n;
  double su = 0.0, sx = 0.0;
  for (int i = 0; i < count; ++i) {
    su += std::hypot(uv[i].x - mu, uv[i].y - mv);
    sx += std::hypot(px[i].x - mx, px[i].y - my);
  }
  constexpr double kSqrt2 = 1.4142135623730950488;
  su = (su * inv_n > 1e-9) ? (kSqrt2 / (su * inv_n)) : 1.0;
  sx = (sx * inv_n > 1e-9) ? (kSqrt2 / (sx * inv_n)) : 1.0;

  double ATA[64]{}, ATb[8]{}, h[8]{};
  for (int i = 0; i < count; ++i) {
    const double u = (uv[i].x - mu) * su, v = (uv[i].y - mv) * su;
    const double x = (px[i].x - mx) * sx, y = (px[i].y - my) * sx;
    const double r0[8] = {u, v, 1.0, 0.0, 0.0, 0.0, -u * x, -v * x};
    const double r1[8] = {0.0, 0.0, 0.0, u, v, 1.0, -u * y, -v * y};
    for (int a = 0; a < 8; ++a) {
      ATb[a] += r0[a] * x + r1[a] * y;
      for (int b = 0; b < 8; ++b)
        ATA[a * 8 + b] += r0[a] * r0[b] + r1[a] * r1[b];
    }
  }
  if (!solve_linear_inplace(8, ATA, ATb, h))
    return false;
  const Mat3 Hn{{{h[0], h[1], h[2]}, {h[3], h[4], h[5]}, {h[6], h[7], 1.0}}};
  const Mat3 Tu{{{su, 0.0, -mu * su}, {0.0, su, -mv * su}, {0.0, 0.0, 1.0}}};
  const Mat3 Tx_inv{{{1.0 / sx, 0.0, mx}, {0.0, 1.0 / sx, my}, {0.0, 0.0, 1.0}}};
  const Mat3 Hfull = mat_mul(Tx_inv, mat_mul(Hn, Tu));
  if (!(std::isfinite(Hfull.m[2][2]) && std::fabs(Hfull.m[2][2]) >= 1e-12))
    return false;
  const double inv22 = 1.0 / Hfull.m[2][2];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      H[i][j] = Hfull.m[i][j] * inv22;
  return true;
}

inline bool fit_affine_2d(const Vec2 *uv, const Vec2 *px, int count,
                          double H[3][3]) noexcept {
  if (count < 4)
    return false;
  double su = 0.0, sv = 0.0, suu = 0.0, svv = 0.0, suv = 0.0;
  double sx = 0.0, sy = 0.0, sux = 0.0, svx = 0.0, suy = 0.0, svy = 0.0;
  const double n = double(count);
  for (int i = 0; i < count; ++i) {
    const double u = uv[i].x, v = uv[i].y, x = px[i].x, y = px[i].y;
    su += u; sv += v; suu += u * u; svv += v * v; suv += u * v;
    sx += x; sy += y; sux += u * x; svx += v * x; suy += u * y; svy += v * y;
  }
  double A1[9] = {suu, suv, su, suv, svv, sv, su, sv, n};
  double A2[9] = {suu, suv, su, suv, svv, sv, su, sv, n};
  double bx[3] = {sux, svx, sx}, by[3] = {suy, svy, sy};
  double ax[3]{}, ay[3]{};
  if (!solve_linear_inplace(3, A1, bx, ax) || !solve_linear_inplace(3, A2, by, ay))
    return false;
  H[0][0] = ax[0]; H[0][1] = ax[1]; H[0][2] = ax[2];
  H[1][0] = ay[0]; H[1][1] = ay[1]; H[1][2] = ay[2];
  H[2][0] = 0.0;   H[2][1] = 0.0;   H[2][2] = 1.0;
  return true;
}

// Visible-centroid recentered SE(3) planar pose solver on rectified pinhole camera.
// Supports off-center close-up views where pad origin (0,0) lies behind the camera plane (t.z <= 0)
// while all observed points lie strictly in front of the camera (q.z > 0).
SC2_NOINLINE bool solve_planar_pose_pnp(const Vec2 *uv, const Vec2 *px, int count,
                                        const caracal_camera_t &cam, double side_m,
                                        Mat3 &R_out, Vec3 &t_out,
                                        double &rmse_out) noexcept {
  if (count < 4 || !(cam.fx > 1e-3 && cam.fy > 1e-3 && side_m > 0.0))
    return false;
  double ub = 0.0, vb = 0.0;
  for (int i = 0; i < count; ++i) {
    ub += uv[i].x;
    vb += uv[i].y;
  }
  ub /= double(count);
  vb /= double(count);

  constexpr int kMaxPts = 256;
  const int n = count < kMaxPts ? count : kMaxPts;
  Vec2 duv[kMaxPts];
  for (int i = 0; i < n; ++i)
    duv[i] = {uv[i].x - ub, uv[i].y - vb};

  double H[3][3];
  if (!fit_homography_dlt(duv, px, n, H))
    return false;

  auto kinv = [&](double h0, double h1, double h2) -> Vec3 {
    return {(h0 - cam.cx * h2) / cam.fx, (h1 - cam.cy * h2) / cam.fy, h2};
  };
  Vec3 c0 = kinv(H[0][0], H[1][0], H[2][0]);
  Vec3 c1 = kinv(H[0][1], H[1][1], H[2][1]);
  Vec3 c2 = kinv(H[0][2], H[1][2], H[2][2]);
  if (c2.z < 0.0) {
    c0 = {-c0.x, -c0.y, -c0.z};
    c1 = {-c1.x, -c1.y, -c1.z};
    c2 = {-c2.x, -c2.y, -c2.z};
  }
  const double n0 = vec_norm(c0), n1 = vec_norm(c1);
  if (!(n0 > 1e-9 && n1 > 1e-9))
    return false;
  const Vec3 r0{c0.x / n0, c0.y / n0, c0.z / n0};
  const Vec3 r1{c1.x / n1, c1.y / n1, c1.z / n1};
  Vec3 sp{r0.x + r1.x, r0.y + r1.y, r0.z + r1.z};
  Vec3 sm{r0.x - r1.x, r0.y - r1.y, r0.z - r1.z};
  const double np = vec_norm(sp), nm = vec_norm(sm);
  if (!(np > 1e-9 && nm > 1e-9))
    return false;
  sp = {sp.x / np, sp.y / np, sp.z / np};
  sm = {sm.x / nm, sm.y / nm, sm.z / nm};
  constexpr double kInvSqrt2 = 0.7071067811865475244;
  const Vec3 u0{(sp.x + sm.x) * kInvSqrt2, (sp.y + sm.y) * kInvSqrt2, (sp.z + sm.z) * kInvSqrt2};
  const Vec3 u1{(sp.x - sm.x) * kInvSqrt2, (sp.y - sm.y) * kInvSqrt2, (sp.z - sm.z) * kInvSqrt2};
  const Vec3 u2 = vec_cross(u0, u1);

  Mat3 R{{{u0.x, u1.x, u2.x}, {u0.y, u1.y, u2.y}, {u0.z, u1.z, u2.z}}};
  const double sc = side_m / std::sqrt(n0 * n1);
  const Vec3 t_vis{c2.x * sc, c2.y * sc, c2.z * sc};
  if (!(t_vis.z > 1e-5 && std::isfinite(t_vis.z)))
    return false;
  const Vec3 c_off = mat_vec(R, {ub * side_m, vb * side_m, 0.0});
  Vec3 t{t_vis.x - c_off.x, t_vis.y - c_off.y, t_vis.z - c_off.z};

  auto eval_cost = [&](const Mat3 &Rc, const Vec3 &tc) -> double {
    double err = 0.0;
    for (int i = 0; i < n; ++i) {
      Vec3 q = mat_vec(Rc, {uv[i].x * side_m, uv[i].y * side_m, 0.0});
      q.x += tc.x; q.y += tc.y; q.z += tc.z;
      if (!(q.z > 1e-5))
        return 1e18;
      const double rx = cam.fx * (q.x / q.z) + cam.cx - px[i].x;
      const double ry = cam.fy * (q.y / q.z) + cam.cy - px[i].y;
      err += rx * rx + ry * ry;
    }
    return err;
  };

  double cur_err = eval_cost(R, t);
  if (!(cur_err < 1e17))
    return false;

  double lambda = 1e-3;
  for (int it = 0; it < 10; ++it) {
    double JTJ[36]{}, JTr[6]{};
    for (int i = 0; i < n; ++i) {
      Vec3 q = mat_vec(R, {uv[i].x * side_m, uv[i].y * side_m, 0.0});
      q.x += t.x; q.y += t.y; q.z += t.z;
      if (!(q.z > 1e-5))
        return false;
      const double inv_z = 1.0 / q.z;
      const double xn = q.x * inv_z, yn = q.y * inv_z;
      const double rx = (cam.fx * xn + cam.cx) - px[i].x;
      const double ry = (cam.fy * yn + cam.cy) - px[i].y;

      // Left perturbation: q_new = (I + [w]_x) q + dt -> dq = -q x w + dt
      const double jx[6] = {
          -cam.fx * xn * yn,
          cam.fx * (1.0 + xn * xn),
          -cam.fx * yn,
          cam.fx * inv_z,
          0.0,
          -cam.fx * xn * inv_z};
      const double jy[6] = {
          -cam.fy * (1.0 + yn * yn),
          cam.fy * xn * yn,
          cam.fy * xn,
          0.0,
          cam.fy * inv_z,
          -cam.fy * yn * inv_z};
      for (int a = 0; a < 6; ++a) {
        JTr[a] -= jx[a] * rx + jy[a] * ry;
        for (int b = 0; b < 6; ++b)
          JTJ[a * 6 + b] += jx[a] * jx[b] + jy[a] * jy[b];
      }
    }
    double A6[36], b6[6], dx[6];
    std::memcpy(A6, JTJ, sizeof(A6));
    std::memcpy(b6, JTr, sizeof(b6));
    for (int a = 0; a < 6; ++a)
      A6[a * 6 + a] += lambda * (JTJ[a * 6 + a] + 1.0);
    if (!solve_linear_inplace(6, A6, b6, dx)) {
      lambda *= 10.0;
      continue;
    }
    const Mat3 dR = rodrigues_so3(dx[0], dx[1], dx[2]);
    const Mat3 Rn = mat_mul(dR, R);
    const Vec3 rt = mat_vec(dR, t);
    const Vec3 tn{rt.x + dx[3], rt.y + dx[4], rt.z + dx[5]};
    const double nerr = eval_cost(Rn, tn);
    if (nerr < cur_err) {
      const double impr = cur_err - nerr;
      R = Rn;
      t = tn;
      cur_err = nerr;
      lambda = std::max(1e-7, lambda * 0.3);
      if (impr < 1e-10)
        break;
    } else {
      lambda *= 5.0;
    }
  }
  rmse_out = std::sqrt(cur_err / double(n));
  R_out = R;
  t_out = t;
  return std::isfinite(rmse_out);
}

// ============================================================================
// Workspace Arena & Non-Owning Bounded Slice
// ============================================================================
struct Arena {
  uint8_t *ptr = nullptr;
  size_t rem = 0;
  Arena() = default;
  explicit Arena(caracal_workspace_t ws) noexcept {
    if (!ws.data || ws.bytes < 64)
      return;
    const uintptr_t raw = reinterpret_cast<uintptr_t>(ws.data);
    const uintptr_t al = (raw + 63u) & ~uintptr_t(63u);
    const size_t diff = size_t(al - raw);
    if (diff < ws.bytes) {
      ptr = reinterpret_cast<uint8_t *>(al);
      rem = ws.bytes - diff;
    }
  }
  template <class T> T *alloc(size_t count) noexcept {
    if (count == 0)
      return reinterpret_cast<T *>(ptr);
    if (count > rem / sizeof(T))
      return nullptr;
    const size_t need = (count * sizeof(T) + 63u) & ~size_t(63u);
    if (need > rem) {
      const size_t exact = count * sizeof(T);
      if (exact > rem)
        return nullptr;
      T *out = reinterpret_cast<T *>(ptr);
      ptr += exact;
      rem = 0;
      return out;
    }
    T *out = reinterpret_cast<T *>(ptr);
    ptr += need;
    rem -= need;
    return out;
  }
};

template <class T> struct Slice {
  T *data = nullptr;
  int sz = 0;
  int cap = 0;
  void init(T *p, int c) noexcept {
    data = p;
    sz = 0;
    cap = p ? c : 0;
  }
  void clear() noexcept { sz = 0; }
  int size() const noexcept { return sz; }
  bool empty() const noexcept { return sz == 0; }
  bool push_back(const T &v) noexcept {
    if (sz >= cap)
      return false;
    data[sz++] = v;
    return true;
  }
  void resize(int n) noexcept {
    if (n < sz)
      sz = n < 0 ? 0 : n;
  }
  T &operator[](int i) noexcept { return data[i]; }
  const T &operator[](int i) const noexcept { return data[i]; }
  T *begin() noexcept { return data; }
  T *end() noexcept { return data + sz; }
  const T *begin() const noexcept { return data; }
  const T *end() const noexcept { return data + sz; }
};

// ============================================================================
// Physical 100%-Binary V2_SC2_v21_Framed Artwork Sampler
// ============================================================================
inline void tier_m_cell_info(int id, int ix_m, int iy_m, bool &active,
                             double &cx_m, double &cy_m,
                             double &ax_m, double &ay_m,
                             double &dx_m, double &dy_m) noexcept {
  active = false;
  if (unsigned(ix_m) >= 64u || unsigned(iy_m) >= 64u)
    return;
  cx_m = (double(ix_m) + 0.5 - 32.0) * kV21TierMPitchU;
  cy_m = (double(iy_m) + 0.5 - 32.0) * kV21TierMPitchU;
  if (std::hypot(cx_m, cy_m) + 0.47 * kV21TierMPitchU > kV21TierMRadMaxU)
    return;
  active = true;
  const uint8_t symA = kAlg.address_sym(ix_m, iy_m);
  const int b = (ix_m % 3) + 3 * (iy_m % 3);
  const uint8_t symD = symA ^ kAlg.id_cw[id & 0xFFF][b];
  ax_m = cx_m + kV21AddrOrbitR * kV21TierMPitchU * kCos8[symA];
  ay_m = cy_m + kV21AddrOrbitR * kV21TierMPitchU * kSin8[symA];
  dx_m = cx_m + kV21PayOrbitR  * kV21TierMPitchU * kCos8Pay[symD];
  dy_m = cy_m + kV21PayOrbitR  * kV21TierMPitchU * kSin8Pay[symD];
}

inline bool tier_f_cell_punctured(int id, int ix_f, int iy_f, double cx_f,
                                  double cy_f) noexcept {
  const uint8_t symAf = kAlg.address_sym(64 + ix_f, iy_f);
  const int bf = ((64 + ix_f) % 3) + 3 * (iy_f % 3);
  const uint8_t symDf = symAf ^ kAlg.id_cw[id & 0xFFF][bf];
  const Vec2 fc[3] = {
      {cx_f, cy_f},
      {cx_f + kV21AddrOrbitR * kV21TierFPitchU * kCos8[symAf],
       cy_f + kV21AddrOrbitR * kV21TierFPitchU * kSin8[symAf]},
      {cx_f + kV21PayOrbitR  * kV21TierFPitchU * kCos8Pay[symDf],
       cy_f + kV21PayOrbitR  * kV21TierFPitchU * kSin8Pay[symDf]}};
  const double fr[3] = {
      kV21BullRingOutR * kV21TierFPitchU,
      kV21AddrDiscR    * kV21TierFPitchU,
      kV21PayDiscR     * kV21TierFPitchU};
  const double moat = 0.14 * kV21TierFPitchU;

  const double fx_m = cx_f / kV21TierMPitchU + 32.0;
  const double fy_m = cy_f / kV21TierMPitchU + 32.0;
  const int ix_m = int(std::floor(fx_m));
  const int iy_m = int(std::floor(fy_m));
  for (int dy = -1; dy <= 1; ++dy) {
    for (int dx = -1; dx <= 1; ++dx) {
      bool act = false;
      double cmx = 0, cmy = 0, amx = 0, amy = 0, dmx = 0, dmy = 0;
      tier_m_cell_info(id, ix_m + dx, iy_m + dy, act, cmx, cmy, amx, amy, dmx, dmy);
      if (!act)
        continue;
      const Vec2 mc[3] = {{cmx, cmy}, {amx, amy}, {dmx, dmy}};
      const double mr[3] = {
          kV21BullRingOutR * kV21TierMPitchU,
          kV21AddrDiscR    * kV21TierMPitchU,
          kV21PayDiscR     * kV21TierMPitchU};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          if (std::hypot(fc[i].x - mc[j].x, fc[i].y - mc[j].y) <= fr[i] + mr[j] + moat)
            return true;
    }
  }
  return false;
}

inline bool sample_bullseye_cell_local(uint8_t symA, uint8_t symD, double dx,
                                       double dy) noexcept {
  const double d2 = dx * dx + dy * dy;
  if (d2 > 0.465 * 0.465)
    return false;
  if (d2 <= kV21BullCoreR * kV21BullCoreR)
    return true;
  if (d2 >= kV21BullMoatInR * kV21BullMoatInR &&
      d2 <= kV21BullRingOutR * kV21BullRingOutR)
    return true;
  const double dax = dx - kV21AddrOrbitR * kCos8[symA];
  const double day = dy - kV21AddrOrbitR * kSin8[symA];
  if (dax * dax + day * day <= kV21AddrDiscR * kV21AddrDiscR)
    return true;
  const double ddx = dx - kV21PayOrbitR * kCos8Pay[symD];
  const double ddy = dy - kV21PayOrbitR * kSin8Pay[symD];
  return (ddx * ddx + ddy * ddy <= kV21PayDiscR * kV21PayDiscR);
}

// Returns ink coverage in [0.0, 1.0]: 1.0 = pure dark ink, 0.0 = pure white background,
// or analytical mean ink fraction in (0, 1) when foot_u exceeds micro-tier Nyquist pitch.
inline double sample_sc2_v21_ink_frac(int id, double u, double v,
                                      double foot_u) noexcept {
  const double mu = std::max(std::fabs(u), std::fabs(v));
  if (mu > 0.496)
    return 0.0;

  // 1. Outer square black border + 32 [24, 12, 8] Golay + 8-Sync spandrel tiles
  if (mu > 0.442)
    return 1.0;
  if (mu > 0.436)
    return 0.0;
  {
    const double fx_g = (u + 0.436) / 0.109;
    const double fy_g = (v + 0.436) / 0.109;
    const int gx = std::clamp(int(std::floor(fx_g)), 0, 7);
    const int gy = std::clamp(int(std::floor(fy_g)), 0, 7);
    const int cidx = kAlg.cell32_lut[gy][gx];
    if (cidx >= 0) {
      const double lx = fx_g - gx, ly = fy_g - gy;
      if (lx >= 0.06 && lx <= 0.94 && ly >= 0.06 && ly <= 0.94)
        return ((kAlg.frame_cw32[id & 0xFFF] >> cidx) & 1u) ? 1.0 : 0.0;
      return 0.0;
    }
  }

  // 2. 4 Disjoint [9, 4, 6]_8 + 18-Primary concentric circular rings
  const double r = std::hypot(u, v);
  if (r >= 0.0792) {
    for (int j = 0; j < kNumRings; ++j) {
      const double ur = kRingUR[j];
      if (r < 0.735 * ur || r > 1.050 * ur)
        continue;
      if (r >= 0.950 * ur && r <= 1.046 * ur) {
        const double rp2 = (0.038 * ur) * (0.038 * ur);
        for (int k = 0; k < 18; ++k) {
          const double dx = u - kPrim18Pos[j][k][0];
          const double dy = v - kPrim18Pos[j][k][1];
          if (dx * dx + dy * dy <= rp2)
            return 1.0;
        }
      }
      if (r >= 0.740 * ur && r <= 0.920 * ur) {
        double ang = std::atan2(v, u);
        if (ang < 0.0)
          ang += 2.0 * kPi;
        const int k = int(ang / (2.0 * kPi / 18.0)) % 18;
        const int b = (k + 3 * j) % 9;
        const uint8_t slot = kAlg.id_cw[id & 0xFFF][b] ^ kAlg.ring_wh[j][k];
        const double rd2 = (0.034 * ur) * (0.034 * ur);
        const double dx = u - kRingSlotPos[j][k][slot][0];
        const double dy = v - kRingSlotPos[j][k][slot][1];
        if (dx * dx + dy * dy <= rd2)
          return 1.0;
      }
    }
    return 0.0;
  }

  // 3. Disjoint Punctured-Moat Self-Indexing Bullseye Micro-Field (r <= 0.0785 S)
  if (foot_u > 0.48 * kV21TierMPitchU)
    return kV21BullMeanInk;
  {
    const double fx_m = u / kV21TierMPitchU + 32.0;
    const double fy_m = v / kV21TierMPitchU + 32.0;
    const int ix_m = int(std::floor(fx_m));
    const int iy_m = int(std::floor(fy_m));
    if (unsigned(ix_m) < 64u && unsigned(iy_m) < 64u) {
      const double cx_m = (double(ix_m) + 0.5 - 32.0) * kV21TierMPitchU;
      const double cy_m = (double(iy_m) + 0.5 - 32.0) * kV21TierMPitchU;
      if (std::hypot(cx_m, cy_m) + 0.47 * kV21TierMPitchU <= kV21TierMRadMaxU) {
        const uint8_t symA = kAlg.address_sym(ix_m, iy_m);
        const int b = (ix_m % 3) + 3 * (iy_m % 3);
        const uint8_t symD = symA ^ kAlg.id_cw[id & 0xFFF][b];
        if (sample_bullseye_cell_local(symA, symD, (fx_m - ix_m) - 0.5,
                                       (fy_m - iy_m) - 0.5))
          return 1.0;
      }
    }
  }

  if (r <= kV21TierFRadMaxU) {
    if (foot_u > 0.48 * kV21TierFPitchU)
      return 0.78 * kV21BullMeanInk;
    const double fx_f = u / kV21TierFPitchU + 128.0;
    const double fy_f = v / kV21TierFPitchU + 128.0;
    const int ix_f = int(std::floor(fx_f));
    const int iy_f = int(std::floor(fy_f));
    if (unsigned(ix_f) < 256u && unsigned(iy_f) < 256u) {
      const double cx_f = (double(ix_f) + 0.5 - 128.0) * kV21TierFPitchU;
      const double cy_f = (double(iy_f) + 0.5 - 128.0) * kV21TierFPitchU;
      if (std::hypot(cx_f, cy_f) + 0.47 * kV21TierFPitchU <= kV21TierFRadMaxU &&
          !tier_f_cell_punctured(id, ix_f, iy_f, cx_f, cy_f)) {
        const uint8_t symA = kAlg.address_sym(64 + ix_f, iy_f);
        const int b = ((64 + ix_f) % 3) + 3 * (iy_f % 3);
        const uint8_t symD = symA ^ kAlg.id_cw[id & 0xFFF][b];
        if (sample_bullseye_cell_local(symA, symD, (fx_f - ix_f) - 0.5,
                                       (fy_f - iy_f) - 0.5))
          return 1.0;
      }
    }
  }
  return 0.0;
}

inline bool logo_blank(const caracal_render_options_t &o, double u,
                       double v) noexcept {
  if (!o.logo)
    return false;
  if (o.logo == 2)
    return 4.0 * (u * u + v * v) < o.logo_width * o.logo_width;
  return std::fabs(u) * 2.0 < o.logo_width &&
         std::fabs(v) * 2.0 < o.logo_height;
}

// ============================================================================
// Detector Data Structures & Shared Primitives
// ============================================================================
struct RichBlob {
  double x = 0.0, y = 0.0;
  double area = 0.0;
  double mass = 0.0;
  double contrast = 0.0;
  double elong = 1.0;
  double compact = 1.0;
  int16_t x0 = 0, x1 = 0, y0 = 0, y1 = 0;
  uint8_t border = 0;
  bool is_bullseye = false;
};

struct RleRun {
  int32_t parent;
  int16_t rx0, rx1;
  int16_t bx0, bx1, by0, by1;
  int32_t area;
  uint8_t border;
  double sw, sx, sy, sx2, sy2, sxy, max_drop;
};

struct Sc2Lock {
  bool detected = false;
  int id = -1;
  int tier = 1;
  double score = 0.0;
  double rmse = 0.0;
  Mat3 R{};
  Vec3 t{};
  int n_pts = 0;
};

inline uint32_t sat_box_sum(const uint32_t *sat, int W, int H, int cx, int cy,
                            int rad, int &out_area) noexcept {
  const int x0 = std::max(0, cx - rad), y0 = std::max(0, cy - rad);
  const int x1 = std::min(W, cx + rad + 1), y1 = std::min(H, cy + rad + 1);
  out_area = std::max(1, (x1 - x0) * (y1 - y0));
  const size_t st = size_t(W + 1);
  return sat[size_t(y1) * st + x1] - sat[size_t(y0) * st + x1] -
         sat[size_t(y1) * st + x0] + sat[size_t(y0) * st + x0];
}

SC2_NOINLINE void extract_rich_blobs_rle(const uint8_t *gray, int W, int H,
                                         const uint32_t *sat, int bg_rad,
                                         int thr_drop, Arena sub,
                                         size_t max_runs,
                                         Slice<RichBlob> &out_blobs) noexcept {
  out_blobs.clear();
  RleRun *runs = sub.alloc<RleRun>(max_runs);
  const int max_row_runs = W / 2 + 8;
  int32_t *prev_row = sub.alloc<int32_t>(size_t(max_row_runs));
  int32_t *cur_row = sub.alloc<int32_t>(size_t(max_row_runs));
  int32_t *bg_lut = sub.alloc<int32_t>(size_t(W / 4 + 8));
  if (!runs || !prev_row || !cur_row || !bg_lut)
    return;

  int32_t n_runs = 0;
  int n_prev = 0, n_cur = 0;

  auto uf_find = [&](int32_t x) noexcept {
    while (runs[x].parent != x) {
      runs[x].parent = runs[runs[x].parent].parent;
      x = runs[x].parent;
    }
    return x;
  };
  auto uf_union = [&](int32_t a, int32_t b) noexcept {
    a = uf_find(a);
    b = uf_find(b);
    if (a == b)
      return;
    if (a > b)
      std::swap(a, b);
    runs[b].parent = a;
    runs[a].area += runs[b].area;
    runs[a].border |= runs[b].border;
    runs[a].bx0 = std::min(runs[a].bx0, runs[b].bx0);
    runs[a].bx1 = std::max(runs[a].bx1, runs[b].bx1);
    runs[a].by0 = std::min(runs[a].by0, runs[b].by0);
    runs[a].by1 = std::max(runs[a].by1, runs[b].by1);
    runs[a].sw += runs[b].sw;
    runs[a].sx += runs[b].sx;
    runs[a].sy += runs[b].sy;
    runs[a].sx2 += runs[b].sx2;
    runs[a].sy2 += runs[b].sy2;
    runs[a].sxy += runs[b].sxy;
    runs[a].max_drop = std::max(runs[a].max_drop, runs[b].max_drop);
  };

  for (int y = 1; y < H - 1 && size_t(n_runs) < max_runs; ++y) {
    n_cur = 0;
    const uint8_t *row = gray + size_t(y) * size_t(W);
    for (int bx = 0; bx < W; bx += 4) {
      int area = 1;
      const uint32_t s = sat_box_sum(sat, W, H, std::min(W - 1, bx + 2), y, bg_rad, area);
      bg_lut[bx >> 2] = int32_t(s / uint32_t(area));
    }
    int x = 1;
    while (x < W - 1 && size_t(n_runs) < max_runs && n_cur < max_row_runs) {
      const int drop = bg_lut[x >> 2] - int(row[x]);
      if (drop < thr_drop) {
        ++x;
        continue;
      }
      const int rx0 = x;
      int32_t area = 0;
      uint8_t brd = (y <= 2 || y >= H - 3 || rx0 <= 2) ? 1 : 0;
      double sw = 0, sx = 0, sy = 0, sx2 = 0, sy2 = 0, sxy = 0, mdrop = 0;
      while (x < W - 1) {
        const int d = bg_lut[x >> 2] - int(row[x]);
        if (d < thr_drop)
          break;
        const double w = double(d);
        ++area;
        sw += w;
        sx += w * x;
        sy += w * y;
        sx2 += w * x * x;
        sy2 += w * y * y;
        sxy += w * x * y;
        if (w > mdrop)
          mdrop = w;
        ++x;
      }
      const int rx1 = x - 1;
      if (rx1 >= W - 3)
        brd = 1;
      const int32_t rid = n_runs++;
      runs[rid] = {rid, int16_t(rx0), int16_t(rx1),
                   int16_t(rx0), int16_t(rx1), int16_t(y), int16_t(y),
                   area, brd, sw, sx, sy, sx2, sy2, sxy, mdrop};
      cur_row[n_cur++] = rid;
    }
    int ip = 0, ic = 0;
    while (ip < n_prev && ic < n_cur) {
      const int32_t rp = prev_row[ip], rc = cur_row[ic];
      if (runs[rp].rx1 + 1 < runs[rc].rx0)
        ++ip;
      else if (runs[rc].rx1 + 1 < runs[rp].rx0)
        ++ic;
      else {
        uf_union(rp, rc);
        if (runs[rp].rx1 < runs[rc].rx1)
          ++ip;
        else
          ++ic;
      }
    }
    std::swap(prev_row, cur_row);
    n_prev = n_cur;
  }

  for (int32_t i = 0; i < n_runs; ++i) {
    if (runs[i].parent != i)
      continue;
    const auto &r = runs[i];
    if (r.area < 2 || r.area > 12000 || r.sw <= 0.0)
      continue;
    const double cx = r.sx / r.sw, cy = r.sy / r.sw;
    const double vx = std::max(0.08, r.sx2 / r.sw - cx * cx);
    const double vy = std::max(0.08, r.sy2 / r.sw - cy * cy);
    const double vxy = r.sxy / r.sw - cx * cy;
    const double tr = vx + vy;
    const double disc = std::sqrt(std::max(0.0, (vx - vy) * (vx - vy) + 4.0 * vxy * vxy));
    const double l1 = std::max(0.05, 0.5 * (tr - disc));
    const double l2 = std::max(0.05, 0.5 * (tr + disc));
    const double elong = std::sqrt(l2 / l1);
    if (elong > 9.5)
      continue;
    const double bbw = double(r.bx1 - r.bx0 + 1), bbh = double(r.by1 - r.by0 + 1);
    const double compact = double(r.area) / std::max(1.0, bbw * bbh);
    if (!out_blobs.push_back({cx, cy, double(r.area), r.sw, r.max_drop, elong,
                              compact, r.bx0, r.bx1, r.by0, r.by1, r.border,
                              false})) {
      break;
    }
  }
}

inline int convex_hull_pts_ccw(const Vec2 *pts, int n, const uint8_t *excluded,
                               int *idx_buf, int *h_buf) noexcept {
  int ni = 0;
  for (int i = 0; i < n; ++i)
    if (!excluded || !excluded[i])
      idx_buf[ni++] = i;
  if (ni <= 3) {
    for (int i = 0; i < ni; ++i)
      h_buf[i] = idx_buf[i];
    return ni;
  }
  sc2_sort(idx_buf, idx_buf + ni, [&](int a, int b) {
    return (pts[a].x < pts[b].x) ||
           (pts[a].x == pts[b].x && pts[a].y < pts[b].y);
  });
  auto cross = [&](int o, int a, int b) noexcept {
    return (pts[a].x - pts[o].x) * (pts[b].y - pts[o].y) -
           (pts[a].y - pts[o].y) * (pts[b].x - pts[o].x);
  };
  int nh = 0;
  for (int k = 0; k < ni; ++k) {
    const int id = idx_buf[k];
    while (nh >= 2 && cross(h_buf[nh - 2], h_buf[nh - 1], id) <= 0.0)
      --nh;
    h_buf[nh++] = id;
  }
  const int lo_sz = nh + 1;
  for (int k = ni - 2; k >= 0; --k) {
    const int id = idx_buf[k];
    while (nh >= lo_sz && cross(h_buf[nh - 2], h_buf[nh - 1], id) <= 0.0)
      --nh;
    h_buf[nh++] = id;
  }
  return nh - 1;
}

inline double conic_5pt_cr(Vec2 p0, Vec2 p1, Vec2 p2, Vec2 p3, Vec2 p4) noexcept {
  auto det2 = [](Vec2 a, Vec2 b, Vec2 c) noexcept {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
  };
  const double n = det2(p0, p1, p3) * det2(p0, p2, p4);
  const double d = det2(p0, p2, p3) * det2(p0, p1, p4);
  return (std::fabs(d) < 1e-12) ? 1e9 : (n / d);
}

inline bool fit_ellipse_5pt(const Vec2 pts[5], Vec2 &center_out, double &rx_out,
                            double &ry_out, double &phi_out) noexcept {
  double mx = 0.0, my = 0.0;
  for (int i = 0; i < 5; ++i) {
    mx += pts[i].x;
    my += pts[i].y;
  }
  mx *= 0.2;
  my *= 0.2;
  double sc = 0.0;
  for (int i = 0; i < 5; ++i)
    sc += std::hypot(pts[i].x - mx, pts[i].y - my);
  sc = (sc > 1e-6) ? (5.0 / sc) : 1.0;
  double A[25]{}, b[5] = {-1.0, -1.0, -1.0, -1.0, -1.0}, x[5]{};
  for (int i = 0; i < 5; ++i) {
    const double u = (pts[i].x - mx) * sc, v = (pts[i].y - my) * sc;
    A[i * 5 + 0] = u * u;
    A[i * 5 + 1] = u * v;
    A[i * 5 + 2] = v * v;
    A[i * 5 + 3] = u;
    A[i * 5 + 4] = v;
  }
  if (!solve_linear_inplace(5, A, b, x))
    return false;
  const double a = x[0], bb = x[1], c = x[2], d = x[3], e = x[4];
  const double disc = 4.0 * a * c - bb * bb;
  if (disc <= 1e-6)
    return false;
  const double uc = (bb * e - 2.0 * c * d) / disc;
  const double vc = (bb * d - 2.0 * a * e) / disc;
  const double f0 = a * uc * uc + bb * uc * vc + c * vc * vc + d * uc + e * vc + 1.0;
  if (std::fabs(f0) < 1e-8)
    return false;
  const double An = -a / f0, Bn = -bb / f0, Cn = -c / f0;
  if (An <= 0.0 || Cn <= 0.0)
    return false;
  const double tr = An + Cn;
  const double root = std::sqrt(std::max(0.0, (An - Cn) * (An - Cn) + Bn * Bn));
  const double l1 = 0.5 * (tr - root), l2 = 0.5 * (tr + root);
  if (l1 <= 1e-6)
    return false;
  center_out = {mx + uc / sc, my + vc / sc};
  rx_out = (1.0 / std::sqrt(l1)) / sc;
  ry_out = (1.0 / std::sqrt(l2)) / sc;
  phi_out = 0.5 * std::atan2(Bn, An - Cn);
  return (rx_out >= 6.0 && rx_out <= 800.0 && ry_out >= 1.5 &&
          rx_out / ry_out <= 8.5);
}

inline bool measure_isolated_disc(const uint8_t *gray, int W, int H,
                                  const double H_pad[3][3], double u, double v,
                                  double rad_u, bool allow_centroid_snap,
                                  double &out_med_drop, double &out_iso_drop,
                                  double &out_min_ax, double &out_max_ax,
                                  Vec2 &out_ref_px) noexcept {
  const double h_det =
      H_pad[0][0] * (H_pad[1][1] * H_pad[2][2] - H_pad[1][2] * H_pad[2][1]) -
      H_pad[0][1] * (H_pad[1][0] * H_pad[2][2] - H_pad[1][2] * H_pad[2][0]) +
      H_pad[0][2] * (H_pad[1][0] * H_pad[2][1] - H_pad[1][1] * H_pad[2][0]);
  const double fg_sign = (h_det >= 0.0) ? 1.0 : -1.0;
  auto map_pt = [&](double uu, double vv, Vec2 &px) noexcept -> bool {
    const double den = H_pad[2][0] * uu + H_pad[2][1] * vv + H_pad[2][2];
    if (!(fg_sign * den > 1e-4 && std::isfinite(den)))
      return false;
    px.x = (H_pad[0][0] * uu + H_pad[0][1] * vv + H_pad[0][2]) / den;
    px.y = (H_pad[1][0] * uu + H_pad[1][1] * vv + H_pad[1][2]) / den;
    return (px.x >= 2.0 && px.x <= W - 3.0 && px.y >= 2.0 && px.y <= H - 3.0);
  };
  Vec2 cpx, px_u, px_v;
  if (!map_pt(u, v, cpx) || !map_pt(u + rad_u, v, px_u) ||
      !map_pt(u, v + rad_u, px_v))
    return false;
  const double du_x = px_u.x - cpx.x, du_y = px_u.y - cpx.y;
  const double dv_x = px_v.x - cpx.x, dv_y = px_v.y - cpx.y;
  const double s1 = du_x * du_x + du_y * du_y + dv_x * dv_x + dv_y * dv_y;
  const double det = std::fabs(du_x * dv_y - du_y * dv_x);
  const double disc = std::sqrt(std::max(0.0, s1 * s1 - 4.0 * det * det));
  out_max_ax = std::sqrt(std::max(0.01, 0.5 * (s1 + disc)));
  out_min_ax = std::sqrt(std::max(0.01, 0.5 * (s1 - disc)));
  if (out_min_ax < 0.34 || out_max_ax > 80.0)
    return false;

  double in_mean = bilerp_gray(gray, W, H, cpx.x, cpx.y);
  if (out_min_ax >= 0.90) {
    double in_s = 2.0 * in_mean;
    int in_w = 2;
    const double off4[4][2] = {{0.36, 0}, {-0.36, 0}, {0, 0.36}, {0, -0.36}};
    for (const auto &o : off4) {
      Vec2 p;
      if (map_pt(u + o[0] * rad_u, v + o[1] * rad_u, p)) {
        in_s += bilerp_gray(gray, W, H, p.x, p.y);
        ++in_w;
      }
    }
    in_mean = in_s / in_w;
  }

  double bg_vals[8];
  const double moat_mult = (out_min_ax < 0.95) ? 2.55 : 2.15;
  for (int m = 0; m < 8; ++m) {
    Vec2 p;
    if (!map_pt(u + moat_mult * rad_u * kCos8[m],
                v + moat_mult * rad_u * kSin8[m], p))
      return false;
    bg_vals[m] = bilerp_gray(gray, W, H, p.x, p.y);
  }
  small_sort(bg_vals, 8);
  out_med_drop = bg_vals[5] - in_mean;
  out_iso_drop = bg_vals[1] - in_mean;
  out_ref_px = cpx;

  if (allow_centroid_snap && out_med_drop > 13.0 && out_iso_drop > 7.5 &&
      out_min_ax >= 0.85) {
    const int sr = std::clamp(int(std::ceil(out_max_ax * 1.45)), 1, 9);
    double wx = 0.0, wy = 0.0, ws = 0.0;
    const int cx0 = int(std::lround(cpx.x)), cy0 = int(std::lround(cpx.y));
    const double bg_thr = bg_vals[4] - 10.0;
    for (int dy = -sr; dy <= sr; ++dy) {
      const int py = cy0 + dy;
      if (py < 1 || py >= H - 1)
        continue;
      for (int dx = -sr; dx <= sr; ++dx) {
        const int px = cx0 + dx;
        if (px < 1 || px >= W - 1)
          continue;
        const double w = std::max(0.0, bg_thr - double(gray[size_t(py) * size_t(W) + px]));
        ws += w;
        wx += w * px;
        wy += w * py;
      }
    }
    if (ws > 12.0) {
      const double nx = wx / ws, ny = wy / ws;
      if (std::hypot(nx - cpx.x, ny - cpx.y) <= std::max(1.5, 1.35 * out_max_ax))
        out_ref_px = {nx, ny};
    }
  }
  return true;
}

inline bool decode_id_9_4_6_v21(const double sym_ll[9][8],
                                const int hard_votes[9][8],
                                double total_pos_ll, int total_obs,
                                int min_active_coords, double min_margin,
                                double min_coherence,
                                bool subpixel_far_single_ring, int &out_id,
                                double &out_margin,
                                bool single_resolved_ring = false) noexcept {
  if (total_pos_ll < 7.5 || total_obs < 7)
    return false;
  int active_b = 0;
  for (int b = 0; b < 9; ++b) {
    double lo = 1e9, hi = -1e9;
    for (int s = 0; s < 8; ++s) {
      lo = std::min(lo, sym_ll[b][s]);
      hi = std::max(hi, sym_ll[b][s]);
    }
    if (hi - lo >= 0.75)
      ++active_b;
  }
  if (active_b < min_active_coords)
    return false;

  double best_sc = -1e9, second_sc = -1e9;
  int best_id = -1;
  for (int id = 0; id < kMaxSc2Id; ++id) {
    const uint8_t *cw = kAlg.id_cw[id];
    const double sc = sym_ll[0][cw[0]] + sym_ll[1][cw[1]] + sym_ll[2][cw[2]] +
                      sym_ll[3][cw[3]] + sym_ll[4][cw[4]] + sym_ll[5][cw[5]] +
                      sym_ll[6][cw[6]] + sym_ll[7][cw[7]] + sym_ll[8][cw[8]];
    if (sc > best_sc) {
      second_sc = best_sc;
      best_sc = sc;
      best_id = id;
    } else if (sc > second_sc) {
      second_sc = sc;
    }
  }
  out_margin = best_sc - second_sc;
  const double coherence = best_sc / std::max(1e-6, total_pos_ll);
  const double eff_coh = (active_b <= 7) ? std::max(0.62, min_coherence) : min_coherence;
  const double eff_mrg = (active_b <= 7) ? std::max(5.2, min_margin) : min_margin;
  if (best_id < 0 || best_sc < 8.0 || coherence < eff_coh)
    return false;
  if (out_margin < std::max(eff_mrg, (subpixel_far_single_ring ? 0.22 : 0.27) * best_sc))
    return false;

  int agree = 0;
  for (int b = 0; b < 9; ++b)
    agree += hard_votes[b][kAlg.id_cw[best_id][b]];
  int req = 0;
  if (subpixel_far_single_ring && total_obs >= 12) {
    req = int(std::ceil(0.64 * double(total_obs)));
  } else if (single_resolved_ring) {
    req = (total_obs <= 11) ? total_obs
        : ((total_obs <= 15) ? (total_obs - 1) : (total_obs - 2));
  } else {
    req = (total_obs <= 10) ? total_obs
        : ((total_obs <= 14) ? (total_obs - 1)
                             : int(std::ceil(0.71 * double(total_obs))));
  }
  if (agree < req)
    return false;
  out_id = best_id;
  return true;
}

SC2_NOINLINE bool check_single_ring_primaries_v21(
    const uint8_t *gray, int W, int H, int j, const double H_pad[3][3],
    Vec2 *out_ring_uv, Vec2 *out_ring_px, int &out_n_ring,
    int &out_prim_vis_resolved, int &out_empty_checked, int &out_empty_dark,
    bool fast_abort = false) noexcept {
  const double ur = kRingUR[j];
  const double rp = 0.038 * ur;
  out_n_ring = 0;
  out_prim_vis_resolved = 0;
  out_empty_checked = 0;
  out_empty_dark = 0;

  {
    const double h_det =
        H_pad[0][0] * (H_pad[1][1] * H_pad[2][2] - H_pad[1][2] * H_pad[2][1]) -
        H_pad[0][1] * (H_pad[1][0] * H_pad[2][2] - H_pad[1][2] * H_pad[2][0]) +
        H_pad[0][2] * (H_pad[1][0] * H_pad[2][1] - H_pad[1][1] * H_pad[2][0]);
    const double fg = (h_det >= 0.0) ? 1.0 : -1.0;
    const double d0 = H_pad[2][2];
    const double du = H_pad[2][0] * ur + H_pad[2][2];
    const double dv = H_pad[2][1] * ur + H_pad[2][2];
    if (fg * d0 > 1e-4 && fg * du > 1e-4 && fg * dv > 1e-4) {
      const double cx0 = H_pad[0][2] / d0, cy0 = H_pad[1][2] / d0;
      const double ru = std::hypot((H_pad[0][0] * ur + H_pad[0][2]) / du - cx0,
                                   (H_pad[1][0] * ur + H_pad[1][2]) / du - cy0);
      const double rv = std::hypot((H_pad[0][1] * ur + H_pad[0][2]) / dv - cx0,
                                   (H_pad[1][1] * ur + H_pad[1][2]) / dv - cy0);
      const double r_max = std::max(ru, rv), r_min = std::min(ru, rv);
      if (r_max < 13.5 || r_min < 2.2 || r_max > 2200.0)
        return false;
    }
  }

  int prim_vis = 0, prim_ok = 0;
  uint8_t ok_flags[36]{};
  Vec2 ok_uv_arr[18]{}, ok_px_arr[18]{};
  double ok_ax_arr[18]{};

  auto eval_one_prim = [&](int k) noexcept {
    const Vec2 pc{kPrim18Pos[j][k][0], kPrim18Pos[j][k][1]};
    double med_d = 0, iso_d = 0, min_ax = 0, max_ax = 0;
    Vec2 rpx;
    if (!measure_isolated_disc(gray, W, H, H_pad, pc.x, pc.y, rp, true, med_d,
                               iso_d, min_ax, max_ax, rpx))
      return;
    ++prim_vis;
    if (min_ax >= 1.35)
      ++out_prim_vis_resolved;
    const double req_med = clampd(10.5 * min_ax, 6.0, 17.0);
    const double req_iso = clampd(6.8 * min_ax, 3.2, 11.0);
    if (med_d >= req_med && iso_d >= req_iso) {
      ++prim_ok;
      ok_flags[k] = ok_flags[k + 18] = 1;
      ok_uv_arr[k] = pc;
      ok_px_arr[k] = rpx;
      ok_ax_arr[k] = max_ax;
    }
  };

  for (int k = 0; k < 18; k += 2)
    eval_one_prim(k);
  if (fast_abort && prim_ok == 0)
    return false;
  for (int k = 1; k < 18; k += 2) {
    eval_one_prim(k);
    if (fast_abort && prim_ok + (8 - (k >> 1)) < 5)
      return false;
  }
  if (prim_ok < 5)
    return false;

  int max_run = 0, cur = 0;
  for (int k = 0; k < 36; ++k) {
    if (ok_flags[k]) {
      ++cur;
      max_run = std::max(max_run, cur);
    } else {
      cur = 0;
    }
  }
  max_run = std::min(max_run, 18);
  if (!((prim_ok * 3 >= prim_vis * 2) || (max_run >= 5)))
    return false;

  double max_axes[18]{};
  for (int k = 0; k < 18; ++k) {
    if (ok_flags[k]) {
      out_ring_uv[out_n_ring] = ok_uv_arr[k];
      out_ring_px[out_n_ring] = ok_px_arr[k];
      max_axes[out_n_ring] = ok_ax_arr[k];
      ++out_n_ring;
    }
    double g_med = 0, g_iso = 0, g_min = 0, g_max = 0;
    Vec2 gpx;
    if (measure_isolated_disc(gray, W, H, H_pad, kPrim18GapMid[j][k][0],
                              kPrim18GapMid[j][k][1], rp * 0.72, false, g_med,
                              g_iso, g_min, g_max, gpx)) {
      ++out_empty_checked;
      if (g_med > 16.0)
        ++out_empty_dark;
    }
  }
  if (out_empty_checked >= 3 && out_empty_dark * 5 > out_empty_checked)
    return false;

  if (out_n_ring >= 6 && max_axes[0] >= 1.35) {
    double Hr[3][3];
    if (fit_homography_dlt(out_ring_uv, out_ring_px, out_n_ring, Hr)) {
      double err_rp = 0.0;
      for (int i = 0; i < out_n_ring; ++i) {
        const double den = Hr[2][0] * out_ring_uv[i].x + Hr[2][1] * out_ring_uv[i].y + Hr[2][2];
        if (std::fabs(den) < 1e-8)
          return false;
        const double px = (Hr[0][0] * out_ring_uv[i].x + Hr[0][1] * out_ring_uv[i].y + Hr[0][2]) / den;
        const double py = (Hr[1][0] * out_ring_uv[i].x + Hr[1][1] * out_ring_uv[i].y + Hr[1][2]) / den;
        err_rp += std::hypot(px - out_ring_px[i].x, py - out_ring_px[i].y) / std::max(1.20, max_axes[i]);
      }
      if (err_rp / double(out_n_ring) > 0.37)
        return false;
    }
  }
  return true;
}

SC2_NOINLINE bool decode_rings_from_homography_v21(
    const uint8_t *gray, int W, int H, const double H_pad[3][3],
    double sym_ll_accum[9][8], int hard_votes[9][8], double &out_total_pos_ll,
    int &out_valid_sectors, int &out_prim_verified, int &out_rings_verified,
    int &out_resolved_failed_rings, Slice<Vec2> &out_pose_uv,
    Slice<Vec2> &out_pose_px) noexcept {
  std::memset(sym_ll_accum, 0, sizeof(double) * 72);
  std::memset(hard_votes, 0, sizeof(int) * 72);
  out_total_pos_ll = 0.0;
  out_valid_sectors = 0;
  out_prim_verified = 0;
  out_rings_verified = 0;
  out_resolved_failed_rings = 0;
  out_pose_uv.clear();
  out_pose_px.clear();

  int total_empty_chk = 0, total_empty_dark = 0;
  for (int j = 0; j < kNumRings; ++j) {
    Vec2 r_uv[18], r_px[18];
    int n_r = 0, vis_res = 0, e_chk = 0, e_drk = 0;
    if (!check_single_ring_primaries_v21(gray, W, H, j, H_pad, r_uv, r_px, n_r,
                                         vis_res, e_chk, e_drk, false)) {
      if (vis_res >= 12 && e_drk >= 2)
        ++out_resolved_failed_rings;
      continue;
    }
    ++out_rings_verified;
    const double ur = kRingUR[j];
    out_prim_verified += n_r;
    total_empty_chk += e_chk;
    total_empty_dark += e_drk;
    for (int q = 0; q < n_r; ++q) {
      out_pose_uv.push_back(r_uv[q]);
      out_pose_px.push_back(r_px[q]);
    }

    const double rd = 0.034 * ur;
    for (int k = 0; k < 18; ++k) {
      double drops[8]{}, isos[8]{};
      Vec2 spx[8]{};
      double min_ax_sec = 1e9;
      bool all_vis = true;
      for (int s = 0; s < 8; ++s) {
        double ax_min = 0, ax_max = 0;
        if (!measure_isolated_disc(gray, W, H, H_pad, kRingSlotPos[j][k][s][0],
                                   kRingSlotPos[j][k][s][1], rd, false,
                                   drops[s], isos[s], ax_min, ax_max, spx[s])) {
          all_vis = false;
          break;
        }
        min_ax_sec = std::min(min_ax_sec, ax_min);
      }
      if (!all_vis)
        continue;

      double sd[8];
      std::memcpy(sd, drops, sizeof(sd));
      small_sort(sd, 8);
      const double med_bg_slot = sd[3];
      const double top_drop = sd[7] - sd[2];
      if (top_drop < clampd(6.5 * min_ax_sec, 4.2, 11.5))
        continue;
      if (sd[5] - sd[1] > 0.40 * top_drop + 6.5)
        continue;

      int best_s = 0;
      for (int s = 1; s < 8; ++s)
        if (drops[s] > drops[best_s])
          best_s = s;
      if (isos[best_s] < clampd(3.8 * min_ax_sec, 1.8, 7.0))
        continue;

      const int b = (k + 3 * j) % 9;
      const uint8_t wh = kAlg.ring_wh[j][k];
      const double scale_snr = 1.0 / std::max(5.0, 0.25 * top_drop);
      for (int s = 0; s < 8; ++s) {
        const double ll = clampd((drops[s] - med_bg_slot) * scale_snr, 0.0, 4.5);
        sym_ll_accum[b][s ^ wh] += ll;
        out_total_pos_ll += ll;
      }
      ++hard_votes[b][best_s ^ wh];
      ++out_valid_sectors;
    }
  }

  if (total_empty_chk >= 4 && total_empty_dark * 5 > total_empty_chk)
    return false;
  return (out_prim_verified >= 5 && out_valid_sectors >= 7);
}

// ============================================================================
// Path B: Self-Indexing Concentric Bullseye Micro-Lattice Decoder (0 allocs)
// ============================================================================
struct MicroObs {
  bool valid = false;
  Vec2 cell_center_px{};
  uint8_t hard_A = 0;
  uint8_t hard_D = 0;
  double pay_ll[8]{};
  double pos_ll_sum = 0.0;
};

struct MicroVote {
  int tier;
  int ox, oy;
  int rot;
  int count;
};

struct BullMicroWork {
  static constexpr int kRScan = 8;
  static constexpr int kGSide = 2 * kRScan + 1;
  MicroObs grid[kGSide * kGSide];
  MicroVote stage_a_votes[256];
  MicroVote votes[1024];
  Vec2 a_uv[kGSide * kGSide];
  Vec2 a_px[kGSide * kGSide];

  // Scratch for try_bullseye_anchor_set
  double nn_d[512];
  Vec2 steps[512];
  int order[512];
  double best_cell_err[21 * 21];
  Vec2 best_cell_px[21 * 21];
  Vec2 uv_fit[21 * 21];
  Vec2 px_fit[21 * 21];
  double x1[512], y1[512], x2[512], y2[512];
};

SC2_NOINLINE bool decode_bullseye_micro_from_homography(
    const uint8_t *gray, int W, int H, const double H_micro_in[3][3],
    bool skip_phase_search, const caracal_camera_t &cam, double side_m,
    BullMicroWork &bw, Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
    Sc2Lock &out_lock) noexcept {
  double H_micro[3][3];
  std::memcpy(H_micro, H_micro_in, sizeof(H_micro));

  const auto compute_fg = [&]() noexcept -> double {
    const double det3 =
        H_micro[0][0] * (H_micro[1][1] * H_micro[2][2] - H_micro[1][2] * H_micro[2][1]) -
        H_micro[0][1] * (H_micro[1][0] * H_micro[2][2] - H_micro[1][2] * H_micro[2][0]) +
        H_micro[0][2] * (H_micro[1][0] * H_micro[2][1] - H_micro[1][1] * H_micro[2][0]);
    return (det3 >= 0.0) ? 1.0 : -1.0;
  };
  double fg_sign = compute_fg();

  auto map_pt = [&](double uu, double vv, Vec2 &px) noexcept -> bool {
    const double den = H_micro[2][0] * uu + H_micro[2][1] * vv + H_micro[2][2];
    if (!(fg_sign * den > 0.05 * std::max(1e-3, std::fabs(H_micro[2][2])) && std::isfinite(den)))
      return false;
    px.x = (H_micro[0][0] * uu + H_micro[0][1] * vv + H_micro[0][2]) / den;
    px.y = (H_micro[1][0] * uu + H_micro[1][1] * vv + H_micro[1][2]) / den;
    return (px.x >= 2.0 && px.x <= W - 3.0 && px.y >= 2.0 && px.y <= H - 3.0);
  };
  auto bilerp_safe = [&](double uu, double vv) noexcept -> double {
    Vec2 p;
    return map_pt(uu, vv, p) ? bilerp_gray(gray, W, H, p.x, p.y) : 235.0;
  };

  double gdu = 0.0, gdv = 0.0;
  if (!skip_phase_search) {
    auto eval_phase = [&](double du, double dv) noexcept -> double {
      double acc = 0.0;
      int cnt = 0;
      for (int cv = -2; cv <= 2; ++cv) {
        for (int cu = -2; cu <= 2; ++cu) {
          Vec2 pc;
          if (!map_pt(cu + du, cv + dv, pc))
            continue;
          const double v_in =
              0.5 * bilerp_gray(gray, W, H, pc.x, pc.y) +
              0.125 * (bilerp_safe(cu + du + 0.15, cv + dv) +
                       bilerp_safe(cu + du - 0.15, cv + dv) +
                       bilerp_safe(cu + du, cv + dv + 0.15) +
                       bilerp_safe(cu + du, cv + dv - 0.15));
          const double v_out =
              0.25 * (bilerp_safe(cu + du + 0.23, cv + dv + 0.23) +
                      bilerp_safe(cu + du - 0.23, cv + dv + 0.23) +
                      bilerp_safe(cu + du + 0.23, cv + dv - 0.23) +
                      bilerp_safe(cu + du - 0.23, cv + dv - 0.23));
          acc += (v_out - v_in);
          ++cnt;
        }
      }
      return (cnt >= 5) ? (acc / cnt) : -1e9;
    };
    double best_sc = -1e9;
    for (int iy = 0; iy < 8; ++iy) {
      const double dv = (iy + 0.5) / 8.0 - 0.5;
      for (int ix = 0; ix < 8; ++ix) {
        const double du = (ix + 0.5) / 8.0 - 0.5;
        const double sc = eval_phase(du, dv);
        if (sc > best_sc) {
          best_sc = sc;
          gdu = du;
          gdv = dv;
        }
      }
    }
    if (best_sc < 5.0)
      return false;
  }

  constexpr int R_SCAN = BullMicroWork::kRScan;
  constexpr int G_SIDE = BullMicroWork::kGSide;
  for (int i = 0; i < G_SIDE * G_SIDE; ++i)
    bw.grid[i] = MicroObs{};
  int n_cells = 0;

  auto sample_disc5 = [&](double cu, double cv, double rad_c) noexcept -> double {
    double acc = 0.0;
    int cnt = 0;
    const double offs[5][2] = {{0, 0}, {rad_c, 0}, {-rad_c, 0}, {0, rad_c}, {0, -rad_c}};
    for (const auto &o : offs) {
      Vec2 p;
      if (map_pt(cu + o[0], cv + o[1], p)) {
        acc += bilerp_gray(gray, W, H, p.x, p.y);
        ++cnt;
      }
    }
    return (cnt > 0) ? (acc / cnt) : 255.0;
  };

  auto eval_cell = [&](int u, int v) noexcept {
    const double cu0 = u + gdu, cv0 = v + gdv;
    Vec2 c_chk;
    if (!map_pt(cu0 - 0.43, cv0 - 0.43, c_chk) ||
        !map_pt(cu0 + 0.43, cv0 + 0.43, c_chk))
      return;

    double moat_vals[8];
    for (int m = 0; m < 8; ++m)
      moat_vals[m] = bilerp_safe(cu0 + 0.232 * kCos8[m], cv0 + 0.232 * kSin8[m]);
    small_sort(moat_vals, 8);
    const double bg_moat = moat_vals[5];

    double wu = 0, wv = 0, wsum = 0, min_bull = 255.0;
    for (int sy = -3; sy <= 3; ++sy) {
      for (int sx = -3; sx <= 3; ++sx) {
        const double ox = sx * 0.055, oy = sy * 0.055;
        if (ox * ox + oy * oy > 0.195 * 0.195)
          continue;
        const double lv = bilerp_safe(cu0 + ox, cv0 + oy);
        min_bull = std::min(min_bull, lv);
        const double wt = std::max(0.0, bg_moat - 8.0 - lv);
        wsum += wt;
        wu += wt * ox;
        wv += wt * oy;
      }
    }
    if (bg_moat - min_bull < 8.0 || wsum < 8.0)
      return;
    const double bu = cu0 + clampd(wu / wsum, -0.09, 0.09);
    const double bv = cv0 + clampd(wv / wsum, -0.09, 0.09);

    double a_val[8], a_mid[8], d_val[8], d_mid[8];
    for (int m = 0; m < 8; ++m) {
      a_val[m] = sample_disc5(bu + kV21AddrOrbitR * kCos8[m],
                              bv + kV21AddrOrbitR * kSin8[m], 0.022);
      a_mid[m] = bilerp_safe(bu + kV21AddrOrbitR * kCos8Mid[m],
                             bv + kV21AddrOrbitR * kSin8Mid[m]);
      d_val[m] = sample_disc5(bu + kV21PayOrbitR * kCos8Pay[m],
                              bv + kV21PayOrbitR * kSin8Pay[m], 0.024);
      d_mid[m] = bilerp_safe(bu + kV21PayOrbitR * kCos8PayMid[m],
                             bv + kV21PayOrbitR * kSin8PayMid[m]);
    }

    double a_drops[8], d_drops[8];
    int best_a = 0, best_d = 0;
    for (int m = 0; m < 8; ++m) {
      a_drops[m] = 0.5 * (a_mid[(m + 7) & 7] + a_mid[m]) - a_val[m];
      if (a_drops[m] > a_drops[best_a])
        best_a = m;
      d_drops[m] = 0.5 * (d_mid[(m + 7) & 7] + d_mid[m]) - d_val[m];
      if (d_drops[m] > d_drops[best_d])
        best_d = m;
    }
    double sa[8], sd[8];
    std::memcpy(sa, a_drops, sizeof(sa));
    small_sort(sa, 8);
    std::memcpy(sd, d_drops, sizeof(sd));
    small_sort(sd, 8);
    if (sa[7] - sa[3] < 4.0 || sd[7] - sd[3] < 4.0)
      return;
    if (sa[5] - sa[1] > 0.42 * (sa[7] - sa[2]) + 6.0)
      return;
    if (sd[5] - sd[1] > 0.42 * (sd[7] - sd[2]) + 6.0)
      return;

    MicroObs &mo = bw.grid[(v + R_SCAN) * G_SIDE + (u + R_SCAN)];
    mo.valid = true;
    map_pt(bu, bv, mo.cell_center_px);
    mo.hard_A = uint8_t(best_a);
    mo.hard_D = uint8_t(best_d);
    const double sc_d = 1.0 / std::max(4.5, 0.26 * (sd[7] - sd[3]));
    mo.pos_ll_sum = 0.0;
    for (int m = 0; m < 8; ++m) {
      const double ll = clampd((d_drops[m] - sd[3]) * sc_d, 0.0, 4.5);
      mo.pay_ll[m] = ll;
      mo.pos_ll_sum += ll;
    }
    ++n_cells;
  };

  for (int v = -2; v <= 2; ++v)
    for (int u = -2; u <= 2; ++u)
      eval_cell(u, v);
  if (n_cells < 3)
    return false;
  for (int v = -4; v <= 4; ++v)
    for (int u = -4; u <= 4; ++u)
      if (std::abs(u) > 2 || std::abs(v) > 2)
        eval_cell(u, v);
  if (n_cells < 6)
    return false;

  auto decode_patch = [&](const uint8_t patch[9], int missing, int mp0, int mp1,
                          int &ax, int &ay) noexcept -> bool {
    int ne = 9;
    if (missing == 0)
      return kAlg.decode_address_3x3(patch, ax, ay, ne);
    if (missing == 1)
      return kAlg.solve_address_1eras(patch, mp0, ax, ay);
    if (missing == 2)
      return kAlg.solve_address_2eras(patch, mp0, mp1, ax, ay);
    return false;
  };

  int n_sa_votes = 0;
  int max_stage_a_wt = 0;
  for (int rot = 0; rot < 4 && max_stage_a_wt < 2; ++rot) {
    const int ang_shift = (8 - 2 * rot) & 7;
    for (int v0 = -4; v0 <= 2 && max_stage_a_wt < 2; ++v0) {
      for (int u0 = -4; u0 <= 2 && max_stage_a_wt < 2; ++u0) {
        uint8_t patch[9]{};
        int missing = 0, mp0 = -1, mp1 = -1;
        for (int dy = 0; dy < 3; ++dy) {
          for (int dx = 0; dx < 3; ++dx) {
            int tx = dx, ty = dy;
            for (int q = 0; q < rot; ++q) {
              int tmp = -ty;
              ty = tx;
              tx = tmp;
            }
            const int gu = u0 + tx, gv = v0 + ty;
            if (std::abs(gu) > 4 || std::abs(gv) > 4 ||
                !bw.grid[(gv + R_SCAN) * G_SIDE + (gu + R_SCAN)].valid) {
              if (missing == 0)
                mp0 = dy * 3 + dx;
              else if (missing == 1)
                mp1 = dy * 3 + dx;
              ++missing;
            } else {
              patch[dy * 3 + dx] = uint8_t(
                  (bw.grid[(gv + R_SCAN) * G_SIDE + (gu + R_SCAN)].hard_A + ang_shift) & 7);
            }
          }
        }
        if (missing > 2)
          continue;
        int ax = -1, ay = -1;
        if (!decode_patch(patch, missing, mp0, mp1, ax, ay))
          continue;
        int tier = -1;
        if (ax >= 0 && ax <= 61 && ay >= 0 && ay <= 61)
          tier = 0;
        else if (ax >= 64 && ax <= 317 && ay >= 0 && ay <= 253)
          tier = 1;
        if (tier < 0)
          continue;

        int inv_u0 = -u0, inv_v0 = -v0;
        for (int q = 0; q < ((4 - rot) & 3); ++q) {
          int tmp = -inv_v0;
          inv_v0 = inv_u0;
          inv_u0 = tmp;
        }
        const int ox = ax + inv_u0, oy = ay + inv_v0;
        const int wt = (missing <= 1) ? 2 : 1;
        bool found = false;
        for (int i = 0; i < n_sa_votes; ++i) {
          auto &vt = bw.stage_a_votes[i];
          if (vt.tier == tier && vt.ox == ox && vt.oy == oy && vt.rot == rot) {
            vt.count += wt;
            max_stage_a_wt = std::max(max_stage_a_wt, vt.count);
            found = true;
            break;
          }
        }
        if (!found && n_sa_votes < 256) {
          bw.stage_a_votes[n_sa_votes++] = {tier, ox, oy, rot, wt};
          max_stage_a_wt = std::max(max_stage_a_wt, wt);
        }
      }
    }
  }
  if (max_stage_a_wt < 2)
    return false;

  {
    int na = 0;
    for (int v = -4; v <= 4; ++v) {
      for (int u = -4; u <= 4; ++u) {
        const auto &mo = bw.grid[(v + R_SCAN) * G_SIDE + (u + R_SCAN)];
        if (mo.valid) {
          bw.a_uv[na] = {double(u), double(v)};
          bw.a_px[na] = mo.cell_center_px;
          ++na;
        }
      }
    }
    double H_anc[3][3];
    if (na >= 6 &&
        (na >= 14 ? fit_homography_dlt(bw.a_uv, bw.a_px, na, H_anc)
                  : fit_affine_2d(bw.a_uv, bw.a_px, na, H_anc))) {
      std::memcpy(H_micro, H_anc, sizeof(H_micro));
      fg_sign = compute_fg();
      gdu = 0.0;
      gdv = 0.0;
      for (int i = 0; i < G_SIDE * G_SIDE; ++i)
        bw.grid[i] = MicroObs{};
      n_cells = 0;
      for (int v = -4; v <= 4; ++v)
        for (int u = -4; u <= 4; ++u)
          eval_cell(u, v);
    }
  }

  for (int v = -R_SCAN; v <= R_SCAN; ++v)
    for (int u = -R_SCAN; u <= R_SCAN; ++u)
      if (std::abs(u) > 4 || std::abs(v) > 4)
        eval_cell(u, v);

  int n_votes = 0;
  for (int rot = 0; rot < 4; ++rot) {
    const int ang_shift = (8 - 2 * rot) & 7;
    for (int v0 = -R_SCAN + 2; v0 <= R_SCAN - 2; ++v0) {
      for (int u0 = -R_SCAN + 2; u0 <= R_SCAN - 2; ++u0) {
        uint8_t patch[9]{};
        int missing = 0, mp0 = -1, mp1 = -1;
        for (int dy = 0; dy < 3; ++dy) {
          for (int dx = 0; dx < 3; ++dx) {
            int tx = dx, ty = dy;
            for (int q = 0; q < rot; ++q) {
              int tmp = -ty;
              ty = tx;
              tx = tmp;
            }
            const int gu = u0 + tx, gv = v0 + ty;
            if (std::abs(gu) > R_SCAN || std::abs(gv) > R_SCAN ||
                !bw.grid[(gv + R_SCAN) * G_SIDE + (gu + R_SCAN)].valid) {
              if (missing == 0)
                mp0 = dy * 3 + dx;
              else if (missing == 1)
                mp1 = dy * 3 + dx;
              ++missing;
            } else {
              patch[dy * 3 + dx] = uint8_t(
                  (bw.grid[(gv + R_SCAN) * G_SIDE + (gu + R_SCAN)].hard_A + ang_shift) & 7);
            }
          }
        }
        if (missing > 2)
          continue;
        int ax = -1, ay = -1;
        if (!decode_patch(patch, missing, mp0, mp1, ax, ay))
          continue;
        int tier = -1;
        if (ax >= 0 && ax <= 61 && ay >= 0 && ay <= 61)
          tier = 0;
        else if (ax >= 64 && ax <= 317 && ay >= 0 && ay <= 253)
          tier = 1;
        if (tier < 0)
          continue;

        int inv_u0 = -u0, inv_v0 = -v0;
        for (int q = 0; q < ((4 - rot) & 3); ++q) {
          int tmp = -inv_v0;
          inv_v0 = inv_u0;
          inv_u0 = tmp;
        }
        const int ox = ax + inv_u0, oy = ay + inv_v0;
        const int wt = (missing <= 1) ? 2 : 1;
        bool found = false;
        for (int i = 0; i < n_votes; ++i) {
          auto &vt = bw.votes[i];
          if (vt.tier == tier && vt.ox == ox && vt.oy == oy && vt.rot == rot) {
            vt.count += wt;
            found = true;
            break;
          }
        }
        if (!found && n_votes < 1024)
          bw.votes[n_votes++] = {tier, ox, oy, rot, wt};
      }
    }
  }
  if (n_votes == 0)
    return false;
  int best_vi = 0;
  for (int i = 1; i < n_votes; ++i)
    if (bw.votes[i].count > bw.votes[best_vi].count)
      best_vi = i;
  const MicroVote win = bw.votes[best_vi];
  if (win.count < 2)
    return false;

  double sym_ll[9][8]{};
  int pay_hard_votes[9][8]{};
  double total_pos_ll = 0.0;
  out_uv.clear();
  out_px.clear();
  int addr_agree = 0, addr_tot = 0;
  const int n_side = (win.tier == 0) ? 64 : 256;
  const double uP = (win.tier == 0) ? kV21TierMPitchU : kV21TierFPitchU;
  const int x_base = (win.tier == 0) ? 0 : 64;
  const int ang_shift = (8 - 2 * win.rot) & 7;

  for (int v = -R_SCAN; v <= R_SCAN; ++v) {
    for (int u = -R_SCAN; u <= R_SCAN; ++u) {
      const auto &mo = bw.grid[(v + R_SCAN) * G_SIDE + (u + R_SCAN)];
      if (!mo.valid)
        continue;
      int dx = u, dy = v;
      for (int q = 0; q < ((4 - win.rot) & 3); ++q) {
        int tmp = -dy;
        dy = dx;
        dx = tmp;
      }
      const int x_addr = win.ox + dx, y_addr = win.oy + dy;
      const int ix = x_addr - x_base, iy = y_addr;
      if (unsigned(ix) >= unsigned(n_side) || unsigned(iy) >= unsigned(n_side))
        continue;
      ++addr_tot;
      const uint8_t true_A = kAlg.address_sym(x_addr, y_addr);
      if (((mo.hard_A + ang_shift) & 7) == true_A)
        ++addr_agree;
      const int b_rend = (x_addr % 3) + 3 * (y_addr % 3);
      ++pay_hard_votes[b_rend][((mo.hard_D + ang_shift) & 7) ^ true_A];
      for (int m = 0; m < 8; ++m) {
        const uint8_t rot_m = uint8_t((m + ang_shift) & 7);
        sym_ll[b_rend][rot_m ^ true_A] += mo.pay_ll[m];
      }
      total_pos_ll += mo.pos_ll_sum;
      out_uv.push_back({(double(ix) + 0.5 - 0.5 * n_side) * uP,
                        (double(iy) + 0.5 - 0.5 * n_side) * uP});
      out_px.push_back(mo.cell_center_px);
    }
  }
  if (addr_tot < 6 || addr_agree < 6 || addr_agree * 10 < addr_tot * 7)
    return false;

  int best_id = -1;
  double margin = 0.0;
  if (!decode_id_9_4_6_v21(sym_ll, pay_hard_votes, total_pos_ll, addr_tot,
                           (addr_tot >= 10 ? 8 : 7), 5.5, 0.61, false, best_id,
                           margin))
    return false;

  if (out_uv.size() < 5)
    return false;
  Mat3 R_fit;
  Vec3 t_fit;
  double rmse = 0.0;
  if (!solve_planar_pose_pnp(out_uv.data, out_px.data, out_uv.size(), cam,
                             side_m, R_fit, t_fit, rmse))
    return false;

  out_lock.detected = true;
  out_lock.id = best_id;
  out_lock.tier = (win.tier == 0) ? 2 : 3;
  out_lock.score = margin;
  out_lock.rmse = rmse;
  out_lock.R = R_fit;
  out_lock.t = t_fit;
  out_lock.n_pts = out_uv.size();
  return true;
}

SC2_NOINLINE bool try_bullseye_anchor_set(
    const uint8_t *gray, int W, int H, const Vec2 *anc_pts, int n_a_in,
    bool exact_bullseye_centers, const caracal_camera_t &cam, double side_m,
    BullMicroWork &bw, Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
    Sc2Lock &out_lock) noexcept {
  const int n_a = std::min(n_a_in, 512);
  if (n_a < 6)
    return false;

  int n_nn = 0;
  for (int i = 0; i < n_a; ++i) {
    double bd = 1e18;
    for (int j = 0; j < n_a; ++j) {
      if (i == j)
        continue;
      const double d = std::hypot(anc_pts[j].x - anc_pts[i].x,
                                  anc_pts[j].y - anc_pts[i].y);
      if (d < bd)
        bd = d;
    }
    if (bd < 1e17)
      bw.nn_d[n_nn++] = bd;
  }
  if (n_nn < 5)
    return false;
  sc2_sort(bw.nn_d, bw.nn_d + n_nn);
  const double s_anc = bw.nn_d[n_nn / 2];
  if (s_anc < 4.6 || s_anc > 180.0)
    return false;

  int n_steps = 0;
  for (int i = 0; i < n_a && n_steps < 512; ++i) {
    for (int j = 0; j < n_a && n_steps < 512; ++j) {
      if (i == j)
        continue;
      const double dx = anc_pts[j].x - anc_pts[i].x;
      const double dy = anc_pts[j].y - anc_pts[i].y;
      const double d = std::hypot(dx, dy);
      if (d > 0.66 * s_anc && d < 1.30 * s_anc)
        bw.steps[n_steps++] = {dx, dy};
    }
  }
  if (n_steps < 6)
    return false;

  Vec2 best_e1{0, 0}, best_e2{0, 0};
  int best_inl = -1;
  auto score_basis = [&](Vec2 e1, Vec2 e2, double max_det_mul) noexcept {
    const double det = e1.x * e2.y - e1.y * e2.x;
    if (det < 0.35 * s_anc * s_anc || det > max_det_mul * s_anc * s_anc)
      return;
    const double inv_det = 1.0 / det;
    int inl = 0;
    for (int k = 0; k < n_steps; ++k) {
      const auto &st = bw.steps[k];
      const double u = (e2.y * st.x - e2.x * st.y) * inv_det;
      const double v = (-e1.y * st.x + e1.x * st.y) * inv_det;
      const double au = std::fabs(u), av = std::fabs(v);
      if ((std::fabs(au - 0.5) < 0.18 && std::fabs(av - 0.5) < 0.18) ||
          (au < 0.18 && std::fabs(av - 0.5) < 0.18) ||
          (av < 0.18 && std::fabs(au - 0.5) < 0.18)) {
        inl -= 3;
        continue;
      }
      const double ru = std::round(u), rv = std::round(v);
      if (std::fabs(ru) + std::fabs(rv) == 1.0 &&
          std::hypot(u - ru, v - rv) < 0.21)
        ++inl;
    }
    if (inl > best_inl) {
      best_inl = inl;
      best_e1 = e1;
      best_e2 = e2;
    }
  };

  {
    double c4 = 0.0, s4 = 0.0;
    for (int k = 0; k < n_steps; ++k) {
      const double a = std::atan2(bw.steps[k].y, bw.steps[k].x);
      c4 += std::cos(4.0 * a);
      s4 += std::sin(4.0 * a);
    }
    const double th0 = 0.25 * std::atan2(s4, c4);
    const Vec2 d1{std::cos(th0), std::sin(th0)}, d2{-std::sin(th0), std::cos(th0)};
    int n1 = 0, n2 = 0;
    for (int k = 0; k < n_steps; ++k) {
      const auto &st = bw.steps[k];
      const double p1 = st.x * d1.x + st.y * d1.y;
      const double p2 = st.x * d2.x + st.y * d2.y;
      if (p1 > 0.60 * s_anc && std::fabs(p2) < 0.38 * s_anc) {
        bw.x1[n1] = st.x;
        bw.y1[n1] = st.y;
        ++n1;
      }
      if (p2 > 0.60 * s_anc && std::fabs(p1) < 0.38 * s_anc) {
        bw.x2[n2] = st.x;
        bw.y2[n2] = st.y;
        ++n2;
      }
    }
    if (n1 > 0 && n2 > 0) {
      sc2_sort(bw.x1, bw.x1 + n1);
      sc2_sort(bw.y1, bw.y1 + n1);
      sc2_sort(bw.x2, bw.x2 + n2);
      sc2_sort(bw.y2, bw.y2 + n2);
      score_basis({bw.x1[n1 / 2], bw.y1[n1 / 2]}, {bw.x2[n2 / 2], bw.y2[n2 / 2]}, 1.60);
    }
  }

  const int stride = std::max(1, n_steps / 24);
  for (int i = 0; i < n_steps; i += stride) {
    const Vec2 e1 = bw.steps[i];
    for (int j = 0; j < n_steps; j += stride) {
      const Vec2 e2 = bw.steps[j];
      const double cr = e1.x * e2.y - e1.y * e2.x;
      if (cr > 0.42 * s_anc * s_anc && cr < 1.50 * s_anc * s_anc)
        score_basis(e1, e2, 1.60);
    }
  }

  // Fallback for steep 55..65 deg foreshortened lattices where ||e_long|| >= 1.30 * ||e_short||
  if (best_inl < 6) {
    const int n_short = n_steps;
    Vec2 e_short = bw.steps[0];
    const double es_len = std::max(1e-6, std::hypot(e_short.x, e_short.y));
    const double ux = e_short.x / es_len, uy = e_short.y / es_len;
    int n1 = 0;
    for (int k = 0; k < n_short; ++k) {
      const double dot = bw.steps[k].x * ux + bw.steps[k].y * uy;
      if (dot > 0.60 * s_anc) {
        bw.x1[n1] = bw.steps[k].x;
        bw.y1[n1] = bw.steps[k].y;
        ++n1;
      } else if (dot < -0.60 * s_anc) {
        bw.x1[n1] = -bw.steps[k].x;
        bw.y1[n1] = -bw.steps[k].y;
        ++n1;
      }
    }
    if (n1 >= 4) {
      sc2_sort(bw.x1, bw.x1 + n1);
      sc2_sort(bw.y1, bw.y1 + n1);
      e_short = {bw.x1[n1 / 2], bw.y1[n1 / 2]};
      const double l1 = std::max(1e-6, std::hypot(e_short.x, e_short.y));
      for (int i = 0; i < n_a && n_steps < 512; ++i) {
        for (int j = 0; j < n_a && n_steps < 512; ++j) {
          if (i == j)
            continue;
          const double dx = anc_pts[j].x - anc_pts[i].x;
          const double dy = anc_pts[j].y - anc_pts[i].y;
          const double d = std::hypot(dx, dy);
          if (d >= 1.28 * s_anc && d < 2.45 * s_anc) {
            const double sin_th = (e_short.x * dy - e_short.y * dx) / (l1 * d);
            if (sin_th > 0.45)
              bw.steps[n_steps++] = {dx, dy};
          }
        }
      }
      const int n_trans = n_steps - n_short;
      if (n_trans >= 2) {
        const int st2 = std::max(1, n_trans / 32);
        for (int t_i = n_short; t_i < n_steps; t_i += st2)
          score_basis(e_short, bw.steps[t_i], 2.55);
      }
    }
  }
  if (best_inl < 6)
    return false;

  for (int i = 0; i < n_a; ++i)
    bw.order[i] = i;
  const double rcx = W * 0.5, rcy = H * 0.5;
  sc2_sort(bw.order, bw.order + n_a, [&](int a, int b) {
    return std::hypot(anc_pts[a].x - rcx, anc_pts[a].y - rcy) <
           std::hypot(anc_pts[b].x - rcx, anc_pts[b].y - rcy);
  });

  int best_nbr_anchor = bw.order[0];
  {
    const double b_det = best_e1.x * best_e2.y - best_e1.y * best_e2.x;
    if (std::fabs(b_det) > 1e-6) {
      const double inv_bdet = 1.0 / b_det;
      double best_sc_a = -1e18;
      for (int i = 0; i < n_a; ++i) {
        uint32_t nbr_mask = 0;
        for (int j = 0; j < n_a; ++j) {
          if (i == j)
            continue;
          const double dx = anc_pts[j].x - anc_pts[i].x;
          const double dy = anc_pts[j].y - anc_pts[i].y;
          const double u = (best_e2.y * dx - best_e2.x * dy) * inv_bdet;
          const double v = (-best_e1.y * dx + best_e1.x * dy) * inv_bdet;
          const int iu = int(std::lround(u)), iv = int(std::lround(v));
          if (std::abs(iu) <= 2 && std::abs(iv) <= 2 && (iu != 0 || iv != 0) &&
              std::hypot(u - double(iu), v - double(iv)) <= 0.23) {
            nbr_mask |= (1u << ((iv + 2) * 5 + (iu + 2)));
          }
        }
        const double sc_a = double(std::popcount(nbr_mask)) * 10000.0 -
                            std::hypot(anc_pts[i].x - rcx, anc_pts[i].y - rcy);
        if (sc_a > best_sc_a) {
          best_sc_a = sc_a;
          best_nbr_anchor = i;
        }
      }
    }
  }

  int tried_seeds = 0;
  const int step_si = std::max(1, n_a / 3);
  int cands[3] = {bw.order[0], bw.order[std::min(n_a - 1, step_si)], best_nbr_anchor};
  for (int s_k = 0; s_k < 3; ++s_k) {
    if (s_k < 2 && tried_seeds >= 2)
      continue;
    if (s_k == 2 && tried_seeds > 0)
      break;
    if ((s_k == 1 && cands[1] == cands[0]) ||
        (s_k == 2 && (cands[2] == cands[0] || cands[2] == cands[1]) && false))
      continue;
    const bool persp_seed = (s_k == 2);
    const Vec2 p0 = anc_pts[cands[s_k]];
    double Hm[3][3] = {{best_e1.x, best_e2.x, p0.x},
                       {best_e1.y, best_e2.y, p0.y},
                       {0.0, 0.0, 1.0}};
    int inl_pts = 0, local_4x4 = 0;
    bool ok_b = true;
    const int n_passes = persp_seed ? 4 : 3;
    for (int pass = 0; pass < n_passes; ++pass) {
      double Hinv[3][3];
      if (!invert3x3(Hm, Hinv)) {
        ok_b = false;
        break;
      }
      const int irad = (pass == 0) ? (persp_seed ? 2 : 3)
                                   : ((pass == 1) ? (persp_seed ? 4 : 6)
                                                  : ((pass == 2 && persp_seed) ? 7 : 10));
      const double err_gate = (persp_seed && pass <= 1) ? 0.28 : 0.23;
      const int gside = 2 * irad + 1;
      for (int k = 0; k < gside * gside; ++k)
        bw.best_cell_err[k] = 1e9;
      for (int k = 0; k < n_a; ++k) {
        const auto &ap = anc_pts[k];
        const double den = Hinv[2][0] * ap.x + Hinv[2][1] * ap.y + Hinv[2][2];
        if (std::fabs(den) < 1e-7)
          continue;
        const double fu = (Hinv[0][0] * ap.x + Hinv[0][1] * ap.y + Hinv[0][2]) / den;
        const double fv = (Hinv[1][0] * ap.x + Hinv[1][1] * ap.y + Hinv[1][2]) / den;
        const int iu = int(std::lround(fu)), iv = int(std::lround(fv));
        if (std::abs(iu) > irad || std::abs(iv) > irad)
          continue;
        const double err = std::hypot(fu - double(iu), fv - double(iv));
        if (err <= err_gate) {
          const int cidx = (iv + irad) * gside + (iu + irad);
          if (err < bw.best_cell_err[cidx]) {
            bw.best_cell_err[cidx] = err;
            bw.best_cell_px[cidx] = ap;
          }
        }
      }
      local_4x4 = 0;
      inl_pts = 0;
      for (int iv = -irad; iv <= irad; ++iv) {
        for (int iu = -irad; iu <= irad; ++iu) {
          const int cidx = (iv + irad) * gside + (iu + irad);
          if (bw.best_cell_err[cidx] < 1.0) {
            bw.uv_fit[inl_pts] = {double(iu), double(iv)};
            bw.px_fit[inl_pts] = bw.best_cell_px[cidx];
            ++inl_pts;
            if (std::abs(iu) <= 3 && std::abs(iv) <= 3)
              ++local_4x4;
          }
        }
      }
      if (inl_pts < 5) {
        ok_b = false;
        break;
      }
      const int dlt_thr = persp_seed ? 7 : 14;
      if (!(inl_pts >= dlt_thr
                ? fit_homography_dlt(bw.uv_fit, bw.px_fit, inl_pts, Hm)
                : fit_affine_2d(bw.uv_fit, bw.px_fit, inl_pts, Hm))) {
        ok_b = false;
        break;
      }
    }
    if (!ok_b || inl_pts < 6 || local_4x4 < 4)
      continue;
    ++tried_seeds;
    if (decode_bullseye_micro_from_homography(
            gray, W, H, Hm, exact_bullseye_centers, cam, side_m, bw, out_uv,
            out_px, out_lock))
      return true;
  }
  return false;
}

// ============================================================================
// Path C: [24, 12, 8] Golay + 8-Sync Outer Square Frame Fallback (0 allocs)
// ============================================================================
struct SideGrp {
  double ux, uy;
  double nx, ny, c;
  double tot_len;
  double swx, swy;
};

struct PsfTap {
  double ou, ov, w;
};

struct FrameDecodeWork {
  SideGrp grps[256];
  PsfTap taps[81];
  double M[1024];
  double ATA[1024];
  double ATb[32];
  double u_sol[32];
  float lut0[256];
  float lut1[256];
  float lut2[256];
};

inline bool simplify_hull_to_quad(const Vec2 *hull, int n,
                                  Vec2 quad_out[4]) noexcept {
  if (n < 4)
    return false;
  int i0 = 0, i2 = n / 2;
  double best_d2 = -1.0;
  const int step = std::max(1, n / 48);
  for (int i = 0; i < n; i += step) {
    for (int j = i + 1; j < n; j += step) {
      const double d2 = (hull[i].x - hull[j].x) * (hull[i].x - hull[j].x) +
                        (hull[i].y - hull[j].y) * (hull[i].y - hull[j].y);
      if (d2 > best_d2) {
        best_d2 = d2;
        i0 = i;
        i2 = j;
      }
    }
  }
  auto tri_area2 = [&](int a, int b, int c) noexcept {
    return std::fabs((hull[b].x - hull[a].x) * (hull[c].y - hull[a].y) -
                     (hull[b].y - hull[a].y) * (hull[c].x - hull[a].x));
  };
  int idx[4] = {i0, (i0 + n / 4) % n, i2, (i2 + n / 4) % n};
  if (i0 > i2)
    std::swap(idx[0], idx[2]);
  idx[1] = (idx[0] + idx[2]) / 2;
  idx[3] = (idx[2] + (idx[0] + n - idx[2]) / 2) % n;

  for (int iter = 0; iter < 4; ++iter) {
    for (int k = 0; k < 4; ++k) {
      const int prev = idx[(k + 3) & 3], next = idx[(k + 1) & 3];
      int best_v = idx[k];
      double best_a = -1.0;
      int cur = (prev + 1) % n;
      while (cur != next) {
        const double a = tri_area2(prev, cur, next);
        if (a > best_a) {
          best_a = a;
          best_v = cur;
        }
        cur = (cur + 1) % n;
      }
      idx[k] = best_v;
    }
  }
  for (int k = 0; k < 4; ++k)
    quad_out[k] = hull[idx[k]];
  const double cr =
      (quad_out[1].x - quad_out[0].x) * (quad_out[2].y - quad_out[0].y) -
      (quad_out[1].y - quad_out[0].y) * (quad_out[2].x - quad_out[0].x);
  const double cr2 =
      (quad_out[2].x - quad_out[0].x) * (quad_out[3].y - quad_out[0].y) -
      (quad_out[2].y - quad_out[0].y) * (quad_out[3].x - quad_out[0].x);
  if (std::fabs(cr) + std::fabs(cr2) < 840.0)
    return false;
  if (cr < 0.0)
    std::swap(quad_out[1], quad_out[3]);
  return true;
}

inline bool hull_to_quad_allow_clip(const Vec2 *hull, int n, int W, int H,
                                    bool touched_border, FrameDecodeWork &fw,
                                    Vec2 quad_out[4]) noexcept {
  if (!touched_border)
    return simplify_hull_to_quad(hull, n, quad_out);
  if (n < 4)
    return false;

  int n_grps = 0;
  for (int i = 0; i < n; ++i) {
    const Vec2 a = hull[i], b = hull[(i + 1) % n];
    if ((a.x <= 6.0 && b.x <= 6.0) || (a.x >= W - 7.0 && b.x >= W - 7.0) ||
        (a.y <= 6.0 && b.y <= 6.0) || (a.y >= H - 7.0 && b.y >= H - 7.0))
      continue;
    const double len = std::hypot(b.x - a.x, b.y - a.y);
    if (len < 5.0)
      continue;
    const double ux = (b.x - a.x) / len, uy = (b.y - a.y) / len;
    const double mx = 0.5 * (a.x + b.x), my = 0.5 * (a.y + b.y);
    bool merged = false;
    for (int g_i = 0; g_i < n_grps; ++g_i) {
      auto &g = fw.grps[g_i];
      if (ux * g.ux + uy * g.uy >= 0.94 &&
          std::fabs(g.nx * mx + g.ny * my + g.c) <= 6.5) {
        const double nl = g.tot_len + len;
        g.ux = (g.ux * g.tot_len + ux * len) / nl;
        g.uy = (g.uy * g.tot_len + uy * len) / nl;
        const double un = std::hypot(g.ux, g.uy);
        if (un > 1e-6) {
          g.ux /= un;
          g.uy /= un;
        }
        g.swx += mx * len;
        g.swy += my * len;
        g.tot_len = nl;
        g.nx = -g.uy;
        g.ny = g.ux;
        g.c = -(g.nx * (g.swx / nl) + g.ny * (g.swy / nl));
        merged = true;
        break;
      }
    }
    if (!merged && n_grps < 256) {
      const double nx = -uy, ny = ux;
      fw.grps[n_grps++] = {ux, uy, nx, ny, -(nx * mx + ny * my), len, mx * len, my * len};
    }
  }
  if (n_grps < 4)
    return false;
  sc2_sort(fw.grps, fw.grps + n_grps, [](const SideGrp &a, const SideGrp &b) {
    return a.tot_len > b.tot_len;
  });

  SideGrp top4[4];
  int n_top = 0;
  for (int i = 0; i < n_grps && n_top < 4; ++i) {
    const auto &g = fw.grps[i];
    if (g.tot_len < 16.0)
      break;
    bool dup = false;
    for (int k = 0; k < n_top; ++k)
      if (g.ux * top4[k].ux + g.uy * top4[k].uy > 0.90) {
        dup = true;
        break;
      }
    if (!dup)
      top4[n_top++] = g;
  }
  if (n_top < 4)
    return false;

  small_sort(top4, 4, [](const SideGrp &a, const SideGrp &b) {
    return std::atan2(a.uy, a.ux) < std::atan2(b.uy, b.ux);
  });

  for (int k = 0; k < 4; ++k) {
    const auto &L1 = top4[(k + 3) & 3];
    const auto &L2 = top4[k];
    const double det = L1.nx * L2.ny - L2.nx * L1.ny;
    if (std::fabs(det) < 0.08)
      return false;
    quad_out[k] = {(L1.ny * L2.c - L2.ny * L1.c) / det,
                   (L1.c * L2.nx - L2.c * L1.nx) / det};
    if (quad_out[k].x < -260.0 || quad_out[k].y < -260.0 ||
        quad_out[k].x > W + 260.0 || quad_out[k].y > H + 260.0)
      return false;
  }
  const double cr =
      (quad_out[1].x - quad_out[0].x) * (quad_out[2].y - quad_out[0].y) -
      (quad_out[1].y - quad_out[0].y) * (quad_out[2].x - quad_out[0].x);
  const double cr2 =
      (quad_out[2].x - quad_out[0].x) * (quad_out[3].y - quad_out[0].y) -
      (quad_out[2].y - quad_out[0].y) * (quad_out[3].x - quad_out[0].x);
  if (std::fabs(cr) + std::fabs(cr2) < 840.0)
    return false;
  if (cr < 0.0)
    std::swap(quad_out[1], quad_out[3]);
  return true;
}

inline bool quad_nyquist_ok_v21(const Vec2 q[4]) noexcept {
  double min_el = 1e9, max_el = 0.0, shoelace = 0.0;
  for (int k = 0; k < 4; ++k) {
    const int kn = (k + 1) & 3;
    const double el = std::hypot(q[kn].x - q[k].x, q[kn].y - q[k].y);
    min_el = std::min(min_el, el);
    max_el = std::max(max_el, el);
    shoelace += q[k].x * q[kn].y - q[kn].x * q[k].y;
  }
  const double area = 0.5 * std::fabs(shoelace);
  const double min_perp_h = area / std::max(1.0, max_el);
  return (min_el >= 16.0 && min_perp_h >= 16.0 && max_el <= 7.6 * min_perp_h);
}

SC2_NOINLINE bool decode_v2_framed_from_quad(
    const uint8_t *gray, int W, int H, const Vec2 quad_init[4],
    int &psf_budget, const caracal_camera_t &cam, double side_m,
    FrameDecodeWork &fw, Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
    Sc2Lock &out_lock) noexcept {
  if (!quad_nyquist_ok_v21(quad_init))
    return false;

  Vec2 quad[4] = {quad_init[0], quad_init[1], quad_init[2], quad_init[3]};
  const double mcx = 0.25 * (quad[0].x + quad[1].x + quad[2].x + quad[3].x);
  const double mcy = 0.25 * (quad[0].y + quad[1].y + quad[2].y + quad[3].y);
  const double q_area = 0.5 * std::fabs(
      (quad[0].x * quad[1].y - quad[1].x * quad[0].y) +
      (quad[1].x * quad[2].y - quad[2].x * quad[1].y) +
      (quad[2].x * quad[3].y - quad[3].x * quad[2].y) +
      (quad[3].x * quad[0].y - quad[0].x * quad[3].y));
  if (q_area < 360.0)
    return false;

  double lines_abc[4][3]{};
  double edge_elen[4]{};
  double edge_ramp_width[4]{};
  for (int e = 0; e < 4; ++e) {
    const Vec2 a = quad[e], b = quad[(e + 1) & 3];
    const double elen = std::hypot(b.x - a.x, b.y - a.y);
    if (elen < 10.0)
      return false;
    edge_elen[e] = elen;
    const double tx = (b.x - a.x) / elen, ty = (b.y - a.y) / elen;
    double nx = -ty, ny = tx;
    if (nx * (0.5 * (a.x + b.x) - mcx) + ny * (0.5 * (a.y + b.y) - mcy) < 0.0) {
      nx = -nx;
      ny = -ny;
    }

    int R_N = std::clamp(int(std::floor(0.115 * elen)), 3, 24);
    double t_lo = 0.05, t_hi = 0.95;
    auto try_clip_rn = [&](int rn) noexcept -> bool {
      t_lo = 0.05;
      t_hi = 0.95;
      const double pad_m = double(rn) + 3.0;
      auto clip_1d = [&](double p0, double dp, double lo, double hi) noexcept -> bool {
        if (std::fabs(dp) < 1e-6)
          return (p0 >= lo && p0 <= hi);
        double t0 = (lo - p0) / dp, t1 = (hi - p0) / dp;
        if (t0 > t1)
          std::swap(t0, t1);
        t_lo = std::max(t_lo, t0);
        t_hi = std::min(t_hi, t1);
        return t_lo < t_hi;
      };
      return clip_1d(a.x, b.x - a.x, pad_m, W - 1.0 - pad_m) &&
             clip_1d(a.y, b.y - a.y, pad_m, H - 1.0 - pad_m) &&
             (t_hi - t_lo) * elen >= 10.0;
    };
    while (R_N > 3 && !try_clip_rn(R_N))
      R_N = std::max(3, R_N / 2);
    if (!try_clip_rn(R_N))
      return false;

    Vec2 epts[20];
    int n_epts = 0;
    double sum_w = 0.0;
    int cnt_w = 0;

    for (int s = 0; s < 20; ++s) {
      const double frac = t_lo + (t_hi - t_lo) * (double(s) / 19.0);
      const double bx = a.x + frac * (b.x - a.x), by = a.y + frac * (b.y - a.y);
      double prof[52];
      bool oob = false;
      for (int k = -R_N; k <= R_N; ++k) {
        const double sx = bx + k * nx, sy = by + k * ny;
        if (sx < 1.5 || sy < 1.5 || sx >= W - 2.5 || sy >= H - 2.5) {
          oob = true;
          break;
        }
        prof[k + R_N] = bilerp_gray(gray, W, H, sx, sy);
      }
      if (oob)
        continue;
      double v_out = 0.0;
      for (int k = R_N + std::max(1, R_N / 3); k <= 2 * R_N; ++k)
        v_out = std::max(v_out, prof[k]);
      double v_dark = 255.0;
      int k_dark = R_N;
      for (int k = std::max(0, R_N / 4); k <= R_N + (2 * R_N) / 3; ++k) {
        if (prof[k] < v_dark) {
          v_dark = prof[k];
          k_dark = k;
        }
      }
      if (v_out - v_dark < 20.0)
        continue;
      const double thr = 0.50 * (v_out + v_dark);
      for (int k = 2 * R_N - 1; k >= k_dark; --k) {
        if (prof[k + 1] >= thr && prof[k] <= thr) {
          const double sub = (k - R_N) + (thr - prof[k]) / std::max(1e-3, prof[k + 1] - prof[k]);
          epts[n_epts++] = {bx + sub * nx, by + sub * ny};
          const double slope = std::max(2.0, 0.5 * (prof[std::min(2 * R_N, k + 2)] - prof[std::max(0, k - 1)]));
          sum_w += (v_out - v_dark) / slope;
          ++cnt_w;
          break;
        }
      }
    }
    if (n_epts < 4)
      return false;
    edge_ramp_width[e] = (cnt_w > 0) ? (sum_w / cnt_w) : 2.0;

    double wt[20];
    for (int i = 0; i < n_epts; ++i)
      wt[i] = 1.0;
    double la = nx, lb = ny, lc = -(nx * a.x + ny * a.y);
    for (int it = 0; it < 3; ++it) {
      double sw = 0.0, mx = 0.0, my = 0.0;
      for (int i = 0; i < n_epts; ++i) {
        sw += wt[i];
        mx += wt[i] * epts[i].x;
        my += wt[i] * epts[i].y;
      }
      mx /= sw;
      my /= sw;
      double sxx = 0.0, syy = 0.0, sxy = 0.0;
      for (int i = 0; i < n_epts; ++i) {
        const double dx = epts[i].x - mx, dy = epts[i].y - my;
        sxx += wt[i] * dx * dx;
        syy += wt[i] * dy * dy;
        sxy += wt[i] * dx * dy;
      }
      const double phi = 0.5 * std::atan2(2.0 * sxy, sxx - syy);
      la = -std::sin(phi);
      lb = std::cos(phi);
      if (la * nx + lb * ny < 0.0) {
        la = -la;
        lb = -lb;
      }
      lc = -(la * mx + lb * my);
      for (int i = 0; i < n_epts; ++i) {
        const double r = std::fabs(la * epts[i].x + lb * epts[i].y + lc);
        wt[i] = (r <= 0.65) ? 1.0 : (0.65 / r);
      }
    }
    lines_abc[e][0] = la;
    lines_abc[e][1] = lb;
    lines_abc[e][2] = lc;
  }

  Vec2 ref_q[4];
  for (int e = 0; e < 4; ++e) {
    const int ep = (e + 3) & 3;
    const double a1 = lines_abc[ep][0], b1 = lines_abc[ep][1], c1 = lines_abc[ep][2];
    const double a2 = lines_abc[e][0],  b2 = lines_abc[e][1],  c2 = lines_abc[e][2];
    const double det = a1 * b2 - a2 * b1;
    if (std::fabs(det) < 1e-6)
      return false;
    ref_q[e] = {(b1 * c2 - b2 * c1) / det, (c1 * a2 - c2 * a1) / det};
    if (ref_q[e].x < -260 || ref_q[e].y < -260 ||
        ref_q[e].x > W + 260 || ref_q[e].y > H + 260)
      return false;
  }
  if (!quad_nyquist_ok_v21(ref_q))
    return false;

  const Vec2 uv4[4] = {{-0.496, -0.496}, {0.496, -0.496}, {0.496, 0.496}, {-0.496, 0.496}};
  double H_pad[3][3];
  if (!fit_homography_dlt(uv4, ref_q, 4, H_pad))
    return false;

  auto map_pt = [&](double uu, double vv, Vec2 &px) noexcept -> bool {
    const double den = H_pad[2][0] * uu + H_pad[2][1] * vv + H_pad[2][2];
    if (den <= 0.05)
      return false;
    px.x = (H_pad[0][0] * uu + H_pad[0][1] * vv + H_pad[0][2]) / den;
    px.y = (H_pad[1][0] * uu + H_pad[1][1] * vv + H_pad[1][2]) / den;
    return (px.x >= 1.0 && px.x <= W - 2.0 && px.y >= 1.0 && px.y <= H - 2.0);
  };

  double b_samps[32], w_samps[32];
  int n_samps = 0;
  int good_sides = 0, full_solid_sides = 0;
  for (int side = 0; side < 4; ++side) {
    double sb = 0.0, sw = 0.0;
    int sc = 0, dark_k = 0;
    for (int k = 0; k < 8; ++k) {
      const double t = -0.42 + 0.12 * k;
      const double ub = (side == 0) ? t : (side == 1 ? 0.469 : (side == 2 ? t : -0.469));
      const double vb = (side == 0) ? -0.469 : (side == 1 ? t : (side == 2 ? 0.469 : t));
      const double uw = (side == 0) ? t : (side == 1 ? 0.550 : (side == 2 ? t : -0.550));
      const double vw = (side == 0) ? -0.550 : (side == 1 ? t : (side == 2 ? 0.550 : t));
      Vec2 pb, pw;
      if (map_pt(ub, vb, pb) && map_pt(uw, vw, pw)) {
        const double yb = bilerp_gray(gray, W, H, pb.x, pb.y);
        const double yw = bilerp_gray(gray, W, H, pw.x, pw.y);
        sb += yb;
        sw += yw;
        ++sc;
        if (yw - yb >= 15.0)
          ++dark_k;
        b_samps[n_samps] = yb;
        w_samps[n_samps] = yw;
        ++n_samps;
      }
    }
    if (sc >= 4 && dark_k * 2 >= sc && (sw - sb) / sc >= 20.0)
      ++good_sides;
    if (sc >= 6 && dark_k >= sc - 1 && (sw - sb) / sc >= 22.0)
      ++full_solid_sides;
  }
  const double edge_max_ramp = std::max(
      std::max(edge_ramp_width[0], edge_ramp_width[1]),
      std::max(edge_ramp_width[2], edge_ramp_width[3]));
  const int req_solid = (good_sides == 4 && edge_max_ramp < 4.5) ? 2 : 1;
  if (good_sides < 3 || full_solid_sides < req_solid || n_samps < 18)
    return false;
  sc2_sort(b_samps, b_samps + n_samps);
  sc2_sort(w_samps, w_samps + n_samps);
  const double Y_black = b_samps[n_samps / 4];
  const double Y_white = w_samps[(n_samps * 3) / 4];
  if (Y_white - Y_black < 26.0)
    return false;

  {
    int vis_corners = 0, good_L_corners = 0;
    for (int c = 0; c < 4; ++c) {
      const double su = (c == 1 || c == 2) ? 1.0 : -1.0;
      const double sv = (c >= 2) ? 1.0 : -1.0;
      Vec2 p0, p1, p2, pw;
      if (map_pt(su * 0.468, sv * 0.468, p0) &&
          map_pt(su * 0.392, sv * 0.468, p1) &&
          map_pt(su * 0.468, sv * 0.392, p2) &&
          map_pt(su * 0.550, sv * 0.550, pw)) {
        ++vis_corners;
        const double yw = bilerp_gray(gray, W, H, pw.x, pw.y);
        const double yb_max = std::max(
            bilerp_gray(gray, W, H, p0.x, p0.y),
            std::max(bilerp_gray(gray, W, H, p1.x, p1.y),
                     bilerp_gray(gray, W, H, p2.x, p2.y)));
        if (yw - yb_max >= 12.0)
          ++good_L_corners;
      }
    }
    const int req_L = (vis_corners == 4 && good_sides == 4 && edge_max_ramp < 5.0) ? 2 : 1;
    if (vis_corners >= 1 && good_L_corners < req_L)
      return false;
  }

  double obs_y[32]{}, obs_rng[32]{};
  uint8_t cell_valid[32]{};
  int n_valid_c = 0;
  for (int i = 0; i < 32; ++i) {
    const double cu = -0.436 + (kCells32[i][0] + 0.5) * 0.109;
    const double cv = -0.436 + (kCells32[i][1] + 0.5) * 0.109;
    double acc = 0.0, vmin = 255.0, vmax = 0.0;
    int cnt = 0;
    for (int sy = -1; sy <= 1; ++sy) {
      for (int sx = -1; sx <= 1; ++sx) {
        Vec2 p;
        if (map_pt(cu + sx * 0.020, cv + sy * 0.020, p)) {
          const double v = bilerp_gray(gray, W, H, p.x, p.y);
          acc += v;
          vmin = std::min(vmin, v);
          vmax = std::max(vmax, v);
          ++cnt;
        }
      }
    }
    if (cnt < 5)
      continue;
    obs_y[i] = acc / cnt;
    obs_rng[i] = vmax - vmin;
    cell_valid[i] = 1;
    ++n_valid_c;
  }
  if (n_valid_c < 22)
    return false;

  auto try_decode_32 = [&](const double u_bit[32], int &out_id, int &out_d4,
                           double &out_ratio, int &out_hd) noexcept -> bool {
    float best_sc = -1e9f, second_sc = -1e9f, best_mirror_sc = -1e9f;
    int best_m = -1, best_rot = -1;

    for (int d4 = 0; d4 < 8; ++d4) {
      float rot_u[32];
      for (int b = 0; b < 32; ++b)
        rot_u[b] = float(u_bit[kAlg.frame_perm_d4[d4][b]]);

      float sync_sc = 0.0f;
      int sync_act = 0, sync_err = 0;
      for (int b = 0; b < 8; ++b) {
        const uint32_t sb = (kFrameSync8 >> b) & 1u;
        sync_sc += sb ? rot_u[b] : -rot_u[b];
        if (std::fabs(rot_u[b]) >= 0.12f) {
          ++sync_act;
          if ((rot_u[b] > 0.0f ? 1u : 0u) != sb)
            ++sync_err;
        }
      }
      if ((d4 & 4) == 0 && sync_act >= 5 && sync_err > 1)
        continue;

      for (int byte = 0; byte < 256; ++byte) {
        float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f;
        for (int bit = 0; bit < 8; ++bit) {
          const bool on = ((byte >> bit) & 1) != 0;
          s0 += on ? rot_u[8 + bit]  : -rot_u[8 + bit];
          s1 += on ? rot_u[16 + bit] : -rot_u[16 + bit];
          s2 += on ? rot_u[24 + bit] : -rot_u[24 + bit];
        }
        fw.lut0[byte] = s0;
        fw.lut1[byte] = s1;
        fw.lut2[byte] = s2;
      }

      if (d4 & 4) {
        for (int id = 0; id < kMaxSc2Id; ++id) {
          const uint32_t g24 = kAlg.frame_cw32[id] >> 8;
          const float sc = sync_sc + fw.lut0[g24 & 255u] +
                           fw.lut1[(g24 >> 8) & 255u] +
                           fw.lut2[(g24 >> 16) & 255u];
          if (sc > best_mirror_sc)
            best_mirror_sc = sc;
        }
      } else {
        for (int id = 0; id < kMaxSc2Id; ++id) {
          const uint32_t g24 = kAlg.frame_cw32[id] >> 8;
          const float sc = sync_sc + fw.lut0[g24 & 255u] +
                           fw.lut1[(g24 >> 8) & 255u] +
                           fw.lut2[(g24 >> 16) & 255u];
          if (sc > best_sc) {
            if (id != best_m)
              second_sc = best_sc;
            best_sc = sc;
            best_m = id;
            best_rot = d4;
          } else if (sc > second_sc) {
            second_sc = sc;
          }
        }
      }
    }
    if (best_m < 0 || best_sc <= 11.5f || best_mirror_sc >= best_sc * 0.93f)
      return false;
    second_sc = std::max(second_sc, best_mirror_sc);
    out_ratio = double(best_sc) / std::max(1e-3, double(second_sc));

    const uint32_t win_cw = kAlg.frame_cw32[best_m];
    int hd = 0, sync_err = 0, sync_act_w = 0, active = 0, dark_agree = 0, light_agree = 0;
    for (int b = 0; b < 32; ++b) {
      const double v = u_bit[kAlg.frame_perm_d4[best_rot][b]];
      if (std::fabs(v) < 0.12)
        continue;
      ++active;
      if (b < 8)
        ++sync_act_w;
      const uint32_t hard_b = (v > 0.0) ? 1u : 0u;
      if (hard_b != ((win_cw >> b) & 1u)) {
        ++hd;
        if (b < 8)
          ++sync_err;
      } else {
        if (hard_b)
          ++dark_agree;
        else
          ++light_agree;
      }
    }
    const int req_pol = (active >= 27) ? 5 : 3;
    if (active < 20 || sync_act_w < 5 || dark_agree < req_pol ||
        light_agree < req_pol || out_ratio < 1.30)
      return false;
    if (active < 25) {
      if (hd > 0 || sync_err > 0 || out_ratio < 1.35)
        return false;
    } else {
      if (hd > 2 || sync_err > 0)
        return false;
    }
    out_id = best_m;
    out_d4 = best_rot;
    out_hd = hd;
    return true;
  };

  const double mid_y = 0.5 * (Y_white + Y_black);
  const double hspan = std::max(12.0, 0.5 * (Y_white - Y_black));
  double u_dir[32]{};
  for (int i = 0; i < 32; ++i) {
    if (!cell_valid[i]) {
      u_dir[i] = 0.0;
      continue;
    }
    const double un = clampd((mid_y - obs_y[i]) / hspan, -1.25, 1.25);
    if (edge_max_ramp < 3.2 && std::fabs(un) < 0.56 && obs_rng[i] < 28.0)
      u_dir[i] = 0.0;
    else
      u_dir[i] = un;
  }

  int win_id = -1, win_d4 = 0, win_hd = 99;
  double win_rat = 0.0;
  bool ok = try_decode_32(u_dir, win_id, win_d4, win_rat, win_hd);

  if ((!ok || win_hd > 1 || win_rat < 1.32) && edge_max_ramp >= 3.0 &&
      good_sides >= 3 && psf_budget > 0) {
    --psf_budget;
    double u_raw[32]{};
    for (int i = 0; i < 32; ++i)
      u_raw[i] = cell_valid[i] ? clampd((mid_y - obs_y[i]) / hspan, -1.25, 1.25) : 0.0;

    auto solve_psf_kernel = [&](double dx_cells, double dy_cells, bool is_gauss) noexcept {
      int n_taps = 0;
      double wsum = 0.0;
      if (is_gauss) {
        const double sig = dx_cells;
        for (int iy = -4; iy <= 4; ++iy) {
          for (int ix = -4; ix <= 4; ++ix) {
            const double ou = ix * 0.35 * sig, ov = iy * 0.35 * sig;
            const double w = std::exp(-0.5 * (ou * ou + ov * ov) / (sig * sig));
            fw.taps[n_taps++] = {ou, ov, w};
            wsum += w;
          }
        }
      } else {
        for (int k = -10; k <= 10; ++k) {
          const double t = k / 20.0;
          fw.taps[n_taps++] = {t * dx_cells, t * dy_cells, 1.0};
          wsum += 1.0;
        }
      }
      for (int i = 0; i < n_taps; ++i)
        fw.taps[i].w /= wsum;

      std::memset(fw.M, 0, sizeof(fw.M));
      double rhs[32]{};
      for (int i = 0; i < 32; ++i) {
        const double ci_x = kCells32[i][0] + 0.5;
        const double ci_y = kCells32[i][1] + 0.5;
        double fixed_bias = 0.0;
        for (int ti = 0; ti < n_taps; ++ti) {
          const auto &tp = fw.taps[ti];
          const double sx = ci_x + tp.ou, sy = ci_y + tp.ov;
          const double u_pad = -0.436 + sx * 0.109, v_pad = -0.436 + sy * 0.109;
          const double mu = std::max(std::fabs(u_pad), std::fabs(v_pad));
          if (mu > 0.496) {
            fixed_bias -= tp.w;
          } else if (mu > 0.442) {
            fixed_bias += tp.w;
          } else if (mu > 0.436) {
            fixed_bias -= tp.w;
          } else {
            const int gx = std::clamp(int(std::floor(sx)), 0, 7);
            const int gy = std::clamp(int(std::floor(sy)), 0, 7);
            const int j = kAlg.cell32_lut[gy][gx];
            if (j >= 0) {
              const double lx = sx - gx, ly = sy - gy;
              if (lx >= 0.06 && lx <= 0.94 && ly >= 0.06 && ly <= 0.94)
                fw.M[i * 32 + j] += tp.w;
              else
                fixed_bias -= tp.w;
            } else {
              fixed_bias -= 0.75 * tp.w;
            }
          }
        }
        rhs[i] = u_raw[i] - fixed_bias;
      }
      std::memset(fw.ATA, 0, sizeof(fw.ATA));
      std::memset(fw.ATb, 0, sizeof(fw.ATb));
      for (int r = 0; r < 32; ++r) {
        fw.ATA[r * 32 + r] = 0.035;
        for (int k = 0; k < 32; ++k) {
          const double mkr = fw.M[k * 32 + r];
          fw.ATb[r] += mkr * rhs[k];
          for (int c = 0; c < 32; ++c)
            fw.ATA[r * 32 + c] += mkr * fw.M[k * 32 + c];
        }
      }
      if (!solve_linear_inplace(32, fw.ATA, fw.ATb, fw.u_sol))
        return;
      int cid = -1, cd4 = 0, chd = 99;
      double crat = 0.0;
      if (try_decode_32(fw.u_sol, cid, cd4, crat, chd)) {
        if (!ok || crat > win_rat) {
          ok = true;
          win_id = cid;
          win_d4 = cd4;
          win_rat = crat;
          win_hd = chd;
        }
      }
    };

    const double mean_edge_px = 0.25 * (edge_elen[0] + edge_elen[1] + edge_elen[2] + edge_elen[3]);
    const double cell_px = std::max(3.0, mean_edge_px * (0.109 / 0.992));
    for (double sg_px : {3.2, 5.2})
      solve_psf_kernel(sg_px / cell_px, 0.0, true);
    for (double L_px : {18.0, 28.0, 40.0}) {
      const double L_c = L_px / cell_px;
      for (int ai = 0; ai < 6; ++ai) {
        const double th = ai * (kPi / 6.0);
        solve_psf_kernel(L_c * std::cos(th), L_c * std::sin(th), false);
      }
    }
  }
  if (!ok || win_id < 0)
    return false;

  Vec2 pose_q[4] = {ref_q[0], ref_q[1], ref_q[2], ref_q[3]};
  if (edge_max_ramp >= 6.0) {
    double plines[4][3];
    for (int e = 0; e < 4; ++e) {
      plines[e][0] = lines_abc[e][0];
      plines[e][1] = lines_abc[e][1];
      const double T_bar = std::max(1.5, (0.054 / 0.992) * (q_area / edge_elen[e]));
      const double shift_in = (edge_ramp_width[e] > 1.20 * T_bar && T_bar >= 4.0)
                                  ? (0.22 * (edge_ramp_width[e] - T_bar))
                                  : 0.0;
      plines[e][2] = lines_abc[e][2] + shift_in;
    }
    bool ok_pq = true;
    Vec2 pq[4];
    for (int e = 0; e < 4; ++e) {
      const int ep = (e + 3) & 3;
      const double det = plines[ep][0] * plines[e][1] - plines[e][0] * plines[ep][1];
      if (std::fabs(det) < 1e-6) {
        ok_pq = false;
        break;
      }
      pq[e] = {(plines[ep][1] * plines[e][2] - plines[e][1] * plines[ep][2]) / det,
               (plines[ep][2] * plines[e][0] - plines[e][2] * plines[ep][0]) / det};
    }
    if (ok_pq) {
      for (int k = 0; k < 4; ++k)
        pose_q[k] = pq[k];
    }
  }

  out_uv.clear();
  out_px.clear();
  const Vec2 cuv4[4] = {{-0.496, -0.496}, {0.496, -0.496}, {0.496, 0.496}, {-0.496, 0.496}};
  for (int k = 0; k < 4; ++k) {
    out_uv.push_back(cuv4[k]);
    out_px.push_back(pose_q[(k + win_d4) & 3]);
  }
  double H_canon[3][3];
  if (fit_homography_dlt(out_uv.data, out_px.data, 4, H_canon)) {
    const Vec2 inner4[4] = {{-0.3815, -0.3815}, {0.3815, -0.3815}, {0.3815, 0.3815}, {-0.3815, 0.3815}};
    for (int k = 0; k < 4; ++k) {
      const double den = H_canon[2][0] * inner4[k].x + H_canon[2][1] * inner4[k].y + H_canon[2][2];
      if (den > 0.05) {
        out_uv.push_back(inner4[k]);
        out_px.push_back({(H_canon[0][0] * inner4[k].x + H_canon[0][1] * inner4[k].y + H_canon[0][2]) / den,
                          (H_canon[1][0] * inner4[k].x + H_canon[1][1] * inner4[k].y + H_canon[1][2]) / den});
      }
    }
  }

  Mat3 R_fit;
  Vec3 t_fit;
  double rmse = 0.0;
  if (!solve_planar_pose_pnp(out_uv.data, out_px.data, out_uv.size(), cam,
                             side_m, R_fit, t_fit, rmse))
    return false;

  out_lock.detected = true;
  out_lock.id = win_id;
  out_lock.tier = 1;
  out_lock.score = win_rat * 10.0;
  out_lock.rmse = rmse;
  out_lock.R = R_fit;
  out_lock.t = t_fit;
  out_lock.n_pts = out_uv.size();
  return true;
}

// ============================================================================
// Stage O5 (Tracked Prior), Path A (Rings), Path B (Micro), Path C (Frame)
// ============================================================================
struct O5Work {
  BullMicroWork bw;
  FrameDecodeWork fw;
  Vec2 suv[128], spx[128];
  Vec2 puv_buf[256], ppx_buf[256];
};

SC2_NOINLINE bool run_o5_tracked(const uint8_t *gray, int W, int H,
                                 const caracal_camera_t &cam, double side_m,
                                 const Mat3 &R_prior, const Vec3 &t_prior,
                                 Arena phase_arena, Slice<Vec2> &out_uv,
                                 Slice<Vec2> &out_px, Sc2Lock &out_lock) noexcept {
  O5Work *ow = phase_arena.alloc<O5Work>(1);
  if (!ow)
    return false;

  // Keep unnormalized physical Z_cam in row 2 of Hp so t_prior.z <= 0 (close-up tilted pad
  // with origin behind camera plane) preserves positive Z_cam > 0 on all visible features!
  const double M[3][3] = {
      {R_prior.m[0][0] * side_m, R_prior.m[0][1] * side_m, t_prior.x},
      {R_prior.m[1][0] * side_m, R_prior.m[1][1] * side_m, t_prior.y},
      {R_prior.m[2][0] * side_m, R_prior.m[2][1] * side_m, t_prior.z}};
  double Hp[3][3] = {
      {cam.fx * M[0][0] + cam.cx * M[2][0], cam.fx * M[0][1] + cam.cx * M[2][1], cam.fx * M[0][2] + cam.cx * M[2][2]},
      {cam.fy * M[1][0] + cam.cy * M[2][0], cam.fy * M[1][1] + cam.cy * M[2][1], cam.fy * M[1][2] + cam.cy * M[2][2]},
      {M[2][0], M[2][1], M[2][2]}};

  const auto hp_fg = [&]() noexcept -> double {
    const double det3 =
        Hp[0][0] * (Hp[1][1] * Hp[2][2] - Hp[1][2] * Hp[2][1]) -
        Hp[0][1] * (Hp[1][0] * Hp[2][2] - Hp[1][2] * Hp[2][0]) +
        Hp[0][2] * (Hp[1][0] * Hp[2][1] - Hp[1][1] * Hp[2][0]);
    return (det3 >= 0.0) ? 1.0 : -1.0;
  };

  // 1. O5 Ring lock
  for (int pass = 0; pass < 2; ++pass) {
    const double fg = hp_fg();
    int ns = 0;
    for (int j = 0; j < kNumRings; ++j) {
      const double ur = kRingUR[j];
      const double rp = 0.038 * ur;
      for (int k = 0; k < 18 && ns < 128; ++k) {
        const Vec2 pc{kPrim18Pos[j][k][0], kPrim18Pos[j][k][1]};
        const double den = Hp[2][0] * pc.x + Hp[2][1] * pc.y + Hp[2][2];
        const double d2  = Hp[2][0] * (pc.x + rp) + Hp[2][1] * pc.y + Hp[2][2];
        if (!(fg * den > 1e-3 && fg * d2 > 1e-3))
          continue;
        const double cx = (Hp[0][0] * pc.x + Hp[0][1] * pc.y + Hp[0][2]) / den;
        const double cy = (Hp[1][0] * pc.x + Hp[1][1] * pc.y + Hp[1][2]) / den;
        const double rx = std::hypot(
            (Hp[0][0] * (pc.x + rp) + Hp[0][1] * pc.y + Hp[0][2]) / d2 - cx,
            (Hp[1][0] * (pc.x + rp) + Hp[1][1] * pc.y + Hp[1][2]) / d2 - cy);
        if (rx < 0.5 || rx > 85.0 || cx < 6 || cy < 6 || cx > W - 7 || cy > H - 7)
          continue;
        const int sr = std::clamp(int(std::ceil((pass == 0 ? 3.5 : 1.4) * rx)), 2, 32);
        int bx = int(std::lround(cx)), by = int(std::lround(cy)), min_v = 255;
        for (int dy = -sr; dy <= sr; ++dy) {
          for (int dx = -sr; dx <= sr; ++dx) {
            const int px = int(std::lround(cx)) + dx, py = int(std::lround(cy)) + dy;
            if (px >= 2 && py >= 2 && px < W - 2 && py < H - 2 &&
                gray[size_t(py) * size_t(W) + px] < min_v) {
              min_v = gray[size_t(py) * size_t(W) + px];
              bx = px;
              by = py;
            }
          }
        }
        double bg = 0.0;
        for (int m = 0; m < 4; ++m) {
          const int mx = std::clamp(bx + int(std::lround(2.2 * rx * kCos8[m * 2])), 1, W - 2);
          const int my = std::clamp(by + int(std::lround(2.2 * rx * kSin8[m * 2])), 1, H - 2);
          bg += gray[size_t(my) * size_t(W) + mx];
        }
        bg *= 0.25;
        if (bg - min_v < 22.0)
          continue;
        double wx = 0.0, wy = 0.0, ws = 0.0;
        const int cr = std::clamp(int(std::ceil(rx)), 1, 6);
        for (int dy = -cr; dy <= cr; ++dy) {
          for (int dx = -cr; dx <= cr; ++dx) {
            const int px = std::clamp(bx + dx, 1, W - 2);
            const int py = std::clamp(by + dy, 1, H - 2);
            const double w = std::max(0.0, bg - 10.0 - gray[size_t(py) * size_t(W) + px]);
            ws += w;
            wx += w * px;
            wy += w * py;
          }
        }
        if (ws > 12.0) {
          ow->suv[ns] = pc;
          ow->spx[ns] = {wx / ws, wy / ws};
          ++ns;
        }
      }
    }
    if (ns >= 6)
      fit_homography_dlt(ow->suv, ow->spx, ns, Hp);
  }
  {
    double sym_ll[9][8]{}, tot_ll = 0.0;
    int hvotes[9][8]{}, nsec = 0, nprim = 0, nr = 0, nfail = 0;
    Slice<Vec2> puv, ppx;
    puv.init(ow->puv_buf, 256);
    ppx.init(ow->ppx_buf, 256);
    if (decode_rings_from_homography_v21(gray, W, H, Hp, sym_ll, hvotes, tot_ll,
                                         nsec, nprim, nr, nfail, puv, ppx)) {
      int bid = -1;
      double mrg = 0.0;
      if (decode_id_9_4_6_v21(sym_ll, hvotes, tot_ll, nsec, 7, 5.4, 0.60,
                              (nr == 1 && nfail == 0), bid, mrg)) {
        Mat3 R_fit;
        Vec3 t_fit;
        double rmse = 0.0;
        if (puv.size() >= 5 &&
            solve_planar_pose_pnp(puv.data, ppx.data, puv.size(), cam, side_m,
                                  R_fit, t_fit, rmse)) {
          out_uv.clear();
          out_px.clear();
          for (int i = 0; i < puv.size(); ++i) {
            out_uv.push_back(puv[i]);
            out_px.push_back(ppx[i]);
          }
          out_lock = {true, bid, 1, mrg, rmse, R_fit, t_fit, out_uv.size()};
          return true;
        }
      }
    }
  }

  // 2. O5 Micro lock
  double Hinv[3][3];
  if (invert3x3(Hp, Hinv)) {
    const double fg = hp_fg();
    for (int tier : {1, 0}) {
      const double uP = (tier == 0) ? kV21TierMPitchU : kV21TierFPitchU;
      const double den0 = Hinv[2][0] * (W * 0.5) + Hinv[2][1] * (H * 0.5) + Hinv[2][2];
      if (std::fabs(den0) < 1e-8)
        continue;
      const double uc = (Hinv[0][0] * (W * 0.5) + Hinv[0][1] * (H * 0.5) + Hinv[0][2]) / den0;
      const double vc = (Hinv[1][0] * (W * 0.5) + Hinv[1][1] * (H * 0.5) + Hinv[1][2]) / den0;
      const int n_side = (tier == 0) ? 64 : 256;
      const int ix0 = int(std::floor(uc / uP + 0.5 * n_side));
      const int iy0 = int(std::floor(vc / uP + 0.5 * n_side));
      const double u0_pad = (ix0 + 0.5 - 0.5 * n_side) * uP;
      const double v0_pad = (iy0 + 0.5 - 0.5 * n_side) * uP;
      const Vec2 m_uv[4] = {{0, 0}, {4, 0}, {0, 4}, {4, 4}};
      Vec2 m_px[4];
      bool ok_m = true;
      for (int k = 0; k < 4; ++k) {
        const double uu = u0_pad + m_uv[k].x * uP, vv = v0_pad + m_uv[k].y * uP;
        const double dn = Hp[2][0] * uu + Hp[2][1] * vv + Hp[2][2];
        if (!(fg * dn > 1e-3)) {
          ok_m = false;
          break;
        }
        m_px[k] = {(Hp[0][0] * uu + Hp[0][1] * vv + Hp[0][2]) / dn,
                   (Hp[1][0] * uu + Hp[1][1] * vv + Hp[1][2]) / dn};
      }
      double Hm[3][3];
      if (ok_m && fit_homography_dlt(m_uv, m_px, 4, Hm) &&
          decode_bullseye_micro_from_homography(gray, W, H, Hm, false, cam,
                                                side_m, ow->bw, out_uv, out_px,
                                                out_lock))
        return true;
    }
  }

  // 3. O5 Outer Frame lock
  {
    const double fg = hp_fg();
    const Vec2 fuv[4] = {{-0.496, -0.496}, {0.496, -0.496}, {0.496, 0.496}, {-0.496, 0.496}};
    Vec2 fpx[4];
    bool ok_f = true;
    for (int k = 0; k < 4; ++k) {
      const double dn = Hp[2][0] * fuv[k].x + Hp[2][1] * fuv[k].y + Hp[2][2];
      if (!(fg * dn > 1e-3)) {
        ok_f = false;
        break;
      }
      fpx[k] = {(Hp[0][0] * fuv[k].x + Hp[0][1] * fuv[k].y + Hp[0][2]) / dn,
                (Hp[1][0] * fuv[k].x + Hp[1][1] * fuv[k].y + Hp[1][2]) / dn};
    }
    int o5_psf = 1;
    if (ok_f && decode_v2_framed_from_quad(gray, W, H, fpx, o5_psf, cam, side_m,
                                           ow->fw, out_uv, out_px, out_lock))
      return true;
  }
  return false;
}

struct TriedHomog {
  double cx, cy, rx, ry;
  int j;
};

struct OnRingPt {
  double ang;
  Vec2 pt;
};

struct RingSearchWork {
  static constexpr int kPoolCap = 144;
  RichBlob tiny_spots[256];
  RichBlob pools[6][kPoolCap];
  int pool_sz[6];
  TriedHomog tried[64];
  Vec2 puv_buf[256], ppx_buf[256];
  Vec2 puv2_buf[256], ppx2_buf[256];
  Vec2 best_uv_buf[256], best_px_buf[256];
  OnRingPt on_ring[kPoolCap];
  Vec2 m_uv[32], m_px[32];
  Vec2 ppts[kPoolCap];
  uint8_t excluded[kPoolCap];
  int hull_idx_tmp[kPoolCap];
  int hull_buf[kPoolCap * 2];
};

SC2_NOINLINE bool run_path_a_rings(const uint8_t *gray, int W, int H,
                                   const uint32_t *sat,
                                   const Slice<RichBlob> &rle_blobs,
                                   const caracal_camera_t &cam, double side_m,
                                   size_t max_runs, Arena phase_arena,
                                   Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
                                   Sc2Lock &out_lock) noexcept {
  RingSearchWork *rw = phase_arena.alloc<RingSearchWork>(1);
  if (!rw)
    return false;
  for (int i = 0; i < 6; ++i)
    rw->pool_sz[i] = 0;

  // 1. Subpixel tiny spot detector in central 281x281 window (for 40-50 m pads)
  int n_tiny = 0;
  {
    const int x_lo = std::max(4, W / 2 - 140), x_hi = std::min(W - 5, W / 2 + 140);
    const int y_lo = std::max(4, H / 2 - 140), y_hi = std::min(H - 5, H / 2 + 140);
    const int gw = x_hi - x_lo + 1, gh = y_hi - y_lo + 1;
    if (gw > 10 && gh > 10) {
      Arena sub_resp = phase_arena;
      float *resp = sub_resp.alloc<float>(size_t(gw) * size_t(gh));
      if (resp) {
        std::memset(resp, 0, size_t(gw) * size_t(gh) * sizeof(float));
        for (int y = y_lo; y <= y_hi; ++y) {
          const uint8_t *rc = gray + size_t(y) * size_t(W);
          for (int x = x_lo; x <= x_hi; ++x) {
            const int vc = rc[x];
            if (int(rc[x - 3]) - vc < 5 || int(rc[x + 3]) - vc < 5)
              continue;
            if (int(gray[size_t(y - 3) * size_t(W) + x]) - vc < 5 ||
                int(gray[size_t(y + 3) * size_t(W) + x]) - vc < 5)
              continue;
            int ai = 1, ao = 2;
            const uint32_t si = sat_box_sum(sat, W, H, x, y, 1, ai);
            const uint32_t so = sat_box_sum(sat, W, H, x, y, 3, ao);
            const double diff = double(so - si) / std::max(1, ao - ai) - double(si) / ai;
            if (diff >= 5.5)
              resp[size_t(y - y_lo) * size_t(gw) + (x - x_lo)] = float(diff);
          }
        }
        for (int gy = 2; gy < gh - 2; ++gy) {
          for (int gx = 2; gx < gw - 2; ++gx) {
            const float v = resp[size_t(gy) * size_t(gw) + gx];
            if (v < 5.5f)
              continue;
            bool mx = true;
            for (int dy = -2; dy <= 2 && mx; ++dy)
              for (int dx = -2; dx <= 2; ++dx)
                if ((dx || dy) && resp[size_t(gy + dy) * size_t(gw) + (gx + dx)] > v) {
                  mx = false;
                  break;
                }
            if (!mx)
              continue;
            const int cx0 = x_lo + gx, cy0 = y_lo + gy;
            int ao = 1;
            const double bg = double(sat_box_sum(sat, W, H, cx0, cy0, 3, ao)) / ao;
            double wx = 0.0, wy = 0.0, ws = 0.0;
            for (int dy = -2; dy <= 2; ++dy)
              for (int dx = -2; dx <= 2; ++dx) {
                const double w = std::max(0.0, bg - 4.0 - gray[size_t(cy0 + dy) * size_t(W) + (cx0 + dx)]);
                ws += w;
                wx += w * (cx0 + dx);
                wy += w * (cy0 + dy);
              }
            if (ws > 4.0 && n_tiny < 256) {
              RichBlob tb{};
              tb.x = wx / ws;
              tb.y = wy / ws;
              tb.area = 3.0;
              tb.mass = ws;
              tb.contrast = v;
              rw->tiny_spots[n_tiny++] = tb;
            }
          }
        }
        sc2_sort(rw->tiny_spots, rw->tiny_spots + n_tiny,
                  [](const RichBlob &a, const RichBlob &b) { return a.contrast > b.contrast; });
        const int keep_t = std::min(n_tiny, 64);
        for (int i = 0; i < keep_t; ++i)
          rw->pools[0][i] = rw->tiny_spots[i];
        rw->pool_sz[0] = keep_t;
      }
    }
  }

  // 2. High-contrast pass & 5 octave area bands
  Slice<RichBlob> rle_hi;
  Arena sub_hi = phase_arena;
  if (rle_blobs.size() >= 110) {
    RichBlob *hi_mem = sub_hi.alloc<RichBlob>(2048);
    if (hi_mem) {
      rle_hi.init(hi_mem, 2048);
      extract_rich_blobs_rle(gray, W, H, sat, 22, 56, sub_hi, max_runs, rle_hi);
    }
  }

  const double area_bands[5][2] = {{2.0, 18.0}, {8.0, 48.0}, {28.0, 165.0}, {105.0, 580.0}, {380.0, 2600.0}};
  for (int b = 0; b < 5; ++b) {
    const Slice<RichBlob> &src = (!rle_hi.empty() && b >= 1 && b <= 3) ? rle_hi : rle_blobs;
    int cnt = 0;
    for (int i = 0; i < src.size(); ++i) {
      const auto &bl = src[i];
      if (!bl.border && bl.area >= area_bands[b][0] && bl.area <= area_bands[b][1]) {
        if (cnt < RingSearchWork::kPoolCap) {
          rw->pools[b + 1][cnt++] = bl;
        } else {
          int min_i = 0;
          double min_sc = rw->pools[b + 1][0].area * rw->pools[b + 1][0].contrast;
          for (int k = 1; k < RingSearchWork::kPoolCap; ++k) {
            const double sc = rw->pools[b + 1][k].area * rw->pools[b + 1][k].contrast;
            if (sc < min_sc) {
              min_sc = sc;
              min_i = k;
            }
          }
          if (bl.area * bl.contrast > min_sc)
            rw->pools[b + 1][min_i] = bl;
        }
      }
    }
    if (cnt < 12 && src.data != rle_blobs.data) {
      cnt = 0;
      for (int i = 0; i < rle_blobs.size(); ++i) {
        const auto &bl = rle_blobs[i];
        if (!bl.border && bl.area >= area_bands[b][0] && bl.area <= area_bands[b][1]) {
          if (cnt < RingSearchWork::kPoolCap)
            rw->pools[b + 1][cnt++] = bl;
        }
      }
    }
    sc2_sort(rw->pools[b + 1], rw->pools[b + 1] + cnt,
              [](const RichBlob &a, const RichBlob &b2) {
                return a.area * a.contrast > b2.area * b2.contrast;
              });
    rw->pool_sz[b + 1] = std::min(cnt, 96);
  }

  Sc2Lock best_ring_lock{};
  int best_n_pts = 0;
  double best_ring_margin = -1.0;
  int full_ring_decodes = 0;
  int n_tried = 0;

  auto try_ring_j_and_pad_H = [&](int seed_j, const double H_seed[3][3],
                                  bool has_center_anchor) noexcept -> bool {
    if (full_ring_decodes >= 44)
      return false;
    Vec2 r_uv[18], r_px[18];
    int n_r = 0, vis_res = 0, e_chk = 0, e_drk = 0;
    if (!check_single_ring_primaries_v21(gray, W, H, seed_j, H_seed, r_uv, r_px,
                                         n_r, vis_res, e_chk, e_drk, true))
      return false;

    double H_cur[3][3];
    std::memcpy(H_cur, H_seed, sizeof(H_cur));
    if (n_r >= (has_center_anchor ? 7 : 6))
      fit_homography_dlt(r_uv, r_px, n_r, H_cur);

    const double d0 = H_cur[2][2];
    const double ur_j = kRingUR[seed_j];
    const double d1 = H_cur[2][0] * ur_j + H_cur[2][2];
    if (std::fabs(d0) > 1e-8 && std::fabs(d1) > 1e-8) {
      const double cx0 = H_cur[0][2] / d0, cy0 = H_cur[1][2] / d0;
      const double rx1 = (H_cur[0][0] * ur_j + H_cur[0][2]) / d1;
      const double ry1 = (H_cur[1][0] * ur_j + H_cur[1][2]) / d1;
      for (int i = 0; i < n_tried; ++i) {
        const auto &th = rw->tried[i];
        if (th.j == seed_j && std::hypot(th.cx - cx0, th.cy - cy0) < 5.0 &&
            std::hypot(th.rx - rx1, th.ry - ry1) < 5.0)
          return false;
      }
      if (n_tried < 64)
        rw->tried[n_tried++] = {cx0, cy0, rx1, ry1, seed_j};
    }
    ++full_ring_decodes;

    double sym_ll[9][8]{}, tot_ll = 0.0;
    int hvotes[9][8]{}, nsec = 0, nprim = 0, nr = 0, nfail = 0;
    Slice<Vec2> puv, ppx;
    puv.init(rw->puv_buf, 256);
    ppx.init(rw->ppx_buf, 256);
    if (!decode_rings_from_homography_v21(gray, W, H, H_cur, sym_ll, hvotes,
                                          tot_ll, nsec, nprim, nr, nfail, puv,
                                          ppx))
      return false;

    double H_pol[3][3];
    if (puv.size() >= 6 && fit_homography_dlt(puv.data, ppx.data, puv.size(), H_pol)) {
      double sym_ll2[9][8]{}, tot_ll2 = 0.0;
      int hvotes2[9][8]{}, nsec2 = 0, nprim2 = 0, nr2 = 0, nfail2 = 0;
      Slice<Vec2> puv2, ppx2;
      puv2.init(rw->puv2_buf, 256);
      ppx2.init(rw->ppx2_buf, 256);
      if (decode_rings_from_homography_v21(gray, W, H, H_pol, sym_ll2, hvotes2,
                                           tot_ll2, nsec2, nprim2, nr2, nfail2,
                                           puv2, ppx2)) {
        std::memcpy(sym_ll, sym_ll2, sizeof(sym_ll));
        std::memcpy(hvotes, hvotes2, sizeof(hvotes));
        tot_ll = tot_ll2;
        nsec = nsec2;
        nprim = nprim2;
        nr = nr2;
        nfail = nfail2;
        puv = puv2;
        ppx = ppx2;
      }
    }

    double ring0_rad_px = 999.0;
    if (std::fabs(H_cur[2][2]) > 1e-8) {
      const double cx0 = H_cur[0][2] / H_cur[2][2], cy0 = H_cur[1][2] / H_cur[2][2];
      const double d_r0 = H_cur[2][0] * kRingUR[0] + H_cur[2][2];
      if (std::fabs(d_r0) > 1e-8)
        ring0_rad_px = std::hypot(
            (H_cur[0][0] * kRingUR[0] + H_cur[0][2]) / d_r0 - cx0,
            (H_cur[1][0] * kRingUR[0] + H_cur[1][2]) / d_r0 - cy0);
    }
    if (nfail > 0)
      return false;
    const bool subpx_far = (nr == 1 && nprim >= 11 && ring0_rad_px <= 39.0);
    const bool single_res = (nr == 1 && !subpx_far);
    const bool clipped_single = (single_res && nsec < 13);

    int bid = -1;
    double mrg = 0.0;
    if (!decode_id_9_4_6_v21(sym_ll, hvotes, tot_ll, nsec,
                             clipped_single ? 8 : 7,
                             subpx_far ? 4.6 : (single_res ? 11.2 : 5.5),
                             subpx_far ? 0.54 : (single_res ? 0.67 : 0.61),
                             subpx_far, bid, mrg, single_res))
      return false;

    if (mrg > best_ring_margin && puv.size() >= 5) {
      Mat3 R_fit;
      Vec3 t_fit;
      double rmse = 0.0;
      if (solve_planar_pose_pnp(puv.data, ppx.data, puv.size(), cam, side_m,
                                R_fit, t_fit, rmse)) {
        best_ring_margin = mrg;
        best_ring_lock = {true, bid, 1, mrg, rmse, R_fit, t_fit, puv.size()};
        best_n_pts = puv.size();
        for (int i = 0; i < best_n_pts; ++i) {
          rw->best_uv_buf[i] = puv[i];
          rw->best_px_buf[i] = ppx[i];
        }
        if (nr >= 2 && mrg >= 24.0)
          return true;
      }
    }
    return false;
  };

  auto finish_best = [&]() noexcept -> bool {
    if (!best_ring_lock.detected)
      return false;
    out_uv.clear();
    out_px.clear();
    for (int i = 0; i < best_n_pts; ++i) {
      out_uv.push_back(rw->best_uv_buf[i]);
      out_px.push_back(rw->best_px_buf[i]);
    }
    out_lock = best_ring_lock;
    return true;
  };

  for (int bi : {5, 4, 3, 2, 1, 0}) {
    const RichBlob *pool = rw->pools[bi];
    const int n_p = rw->pool_sz[bi];
    if (n_p < 5)
      continue;
    const int band_start = full_ring_decodes;

    auto eval_5arc_and_ellipse = [&](const Vec2 q[5], bool run_full_comb) noexcept -> bool {
      if (full_ring_decodes - band_start >= (bi == 0 ? 18 : 10))
        return false;
      Vec2 ec;
      double erx = 0, ery = 0, ephi = 0;
      if (!fit_ellipse_5pt(q, ec, erx, ery, ephi))
        return false;

      const double cr0 = conic_5pt_cr(q[0], q[1], q[2], q[3], q[4]);
      const double cr4 = conic_5pt_cr(q[4], q[0], q[1], q[2], q[3]);
      struct ArcCand { int idx; double err; };
      ArcCand top2[2] = {{-1, 1e9}, {-1, 1e9}};
      for (int ai = 0; ai < 72; ++ai) {
        const auto &ent = kArc5[ai];
        const double e0 = std::fabs(ent.cr0 - cr0) / std::max(1.0, std::fabs(ent.cr0));
        const double e4 = std::fabs(ent.cr4 - cr4) / std::max(1.0, std::fabs(ent.cr4));
        if (e0 > 0.16 || e4 > 0.16)
          continue;
        const double e = e0 + e4;
        if (e < top2[1].err) {
          top2[1] = {ai, e};
          if (top2[1].err < top2[0].err)
            std::swap(top2[1], top2[0]);
        }
      }
      for (int ti = 0; ti < 2 && top2[ti].idx >= 0; ++ti) {
        if (ti == 1 && top2[1].err > top2[0].err + 0.05)
          break;
        const auto &ent = kArc5[top2[ti].idx];
        Vec2 uv6[6], px6[6];
        for (int k = 0; k < 5; ++k) {
          const int pk = (ent.start_k + k) % 18;
          uv6[k] = {kPrim18Pos[ent.ring_j][pk][0], kPrim18Pos[ent.ring_j][pk][1]};
          px6[k] = q[k];
        }
        uv6[5] = {0.0, 0.0};
        px6[5] = ec;
        double Hc[3][3];
        if (fit_homography_dlt(uv6, px6, 6, Hc) &&
            try_ring_j_and_pad_H(ent.ring_j, Hc, true) &&
            best_ring_margin >= 13.0)
          return true;
      }

      if (!run_full_comb)
        return false;
      const double cp = std::cos(-ephi), sp = std::sin(-ephi);
      int n_on = 0;
      for (int k = 0; k < n_p; ++k) {
        const double dx = pool[k].x - ec.x, dy = pool[k].y - ec.y;
        const double ux = (dx * cp - dy * sp) / erx;
        const double uy = (dx * sp + dy * cp) / ery;
        const double rn = std::hypot(ux, uy);
        if (rn >= 0.88 && rn <= 1.12)
          rw->on_ring[n_on++] = {std::atan2(uy, ux), {pool[k].x, pool[k].y}};
      }
      if (n_on >= 9) {
        int best_j = -1, best_a0 = 0, best_k0 = 0;
        double best_err = 1e9;
        for (int j = 0; j < kNumRings; ++j) {
          const double *pang = kPrim18Ang[j];
          for (int a0 = 0; a0 < std::min(n_on, 2); ++a0) {
            for (int k0 = 0; k0 < 18; ++k0) {
              const double dphi = rw->on_ring[a0].ang - pang[k0];
              int cnt = 0;
              double aerr = 0.0;
              uint32_t used_mask = 0;
              for (int oi = 0; oi < n_on; ++oi) {
                const double target = rw->on_ring[oi].ang - dphi;
                int bk = -1;
                double bda = 0.11;
                for (int kk = 0; kk < 18; ++kk) {
                  if (used_mask & (1u << kk))
                    continue;
                  const double da = std::fabs(wrap_angle_pi(target - pang[kk]));
                  if (da < bda) {
                    bda = da;
                    bk = kk;
                  }
                }
                if (bk >= 0) {
                  used_mask |= (1u << bk);
                  ++cnt;
                  aerr += bda;
                }
              }
              if (cnt < 7)
                continue;
              const double sc_e = aerr / cnt - 0.009 * cnt;
              if (sc_e < best_err) {
                best_err = sc_e;
                best_j = j;
                best_a0 = a0;
                best_k0 = k0;
              }
            }
          }
        }
        if (best_j >= 0) {
          const double *pang = kPrim18Ang[best_j];
          const double dphi = rw->on_ring[best_a0].ang - pang[best_k0];
          int nm = 0;
          uint32_t used_mask = 0;
          for (int oi = 0; oi < n_on; ++oi) {
            const double target = rw->on_ring[oi].ang - dphi;
            int bk = -1;
            double bda = 0.11;
            for (int kk = 0; kk < 18; ++kk) {
              if (used_mask & (1u << kk))
                continue;
              const double da = std::fabs(wrap_angle_pi(target - pang[kk]));
              if (da < bda) {
                bda = da;
                bk = kk;
              }
            }
            if (bk >= 0 && nm < 30) {
              used_mask |= (1u << bk);
              rw->m_uv[nm] = {kPrim18Pos[best_j][bk][0], kPrim18Pos[best_j][bk][1]};
              rw->m_px[nm] = rw->on_ring[oi].pt;
              ++nm;
            }
          }
          rw->m_uv[nm] = {0.0, 0.0};
          rw->m_px[nm] = ec;
          ++nm;
          double Hc[3][3];
          if (fit_homography_dlt(rw->m_uv, rw->m_px, nm, Hc) &&
              try_ring_j_and_pad_H(best_j, Hc, true) &&
              best_ring_margin >= 13.0)
            return true;
        }
      }
      return false;
    };

    for (int i = 0; i < n_p; ++i) {
      rw->ppts[i] = {pool[i].x, pool[i].y};
      rw->excluded[i] = 0;
    }
    for (int layer = 0; layer < 2; ++layer) {
      const int nh = convex_hull_pts_ccw(rw->ppts, n_p, rw->excluded,
                                         rw->hull_idx_tmp, rw->hull_buf);
      if (nh < 5)
        break;
      if (nh >= 7) {
        for (int off = 0; off < 3; ++off) {
          Vec2 qs[5];
          for (int k = 0; k < 5; ++k)
            qs[k] = rw->ppts[rw->hull_buf[(off + (k * nh) / 5) % nh]];
          if (eval_5arc_and_ellipse(qs, true))
            return finish_best();
        }
      }
      const int h_step = (nh > 16) ? 2 : 1;
      for (int h0 = 0; h0 < nh; h0 += h_step) {
        Vec2 q[5], qr[5];
        for (int k = 0; k < 5; ++k) {
          q[k] = rw->ppts[rw->hull_buf[(h0 + k) % nh]];
          qr[4 - k] = q[k];
        }
        if (eval_5arc_and_ellipse(q, false) || eval_5arc_and_ellipse(qr, false))
          return finish_best();
      }
      for (int k = 0; k < nh; ++k)
        rw->excluded[rw->hull_buf[k]] = 1;
    }

    int chain_tries = 0;
    for (int i0 = 0; i0 < std::min(n_p, 48) && chain_tries < 32; ++i0) {
      struct Nn { int idx; double d; };
      Nn nn[3] = {{-1, 1e9}, {-1, 1e9}, {-1, 1e9}};
      for (int j = 0; j < n_p; ++j) {
        if (j == i0)
          continue;
        const double ar_rat = pool[j].area / std::max(1.0, pool[i0].area);
        if (ar_rat < 0.50 || ar_rat > 2.00)
          continue;
        const double d = std::hypot(pool[j].x - pool[i0].x, pool[j].y - pool[i0].y);
        if (d < 2.2 || d > 165.0)
          continue;
        if (d < nn[2].d) {
          nn[2] = {j, d};
          if (nn[2].d < nn[1].d)
            std::swap(nn[2], nn[1]);
          if (nn[1].d < nn[0].d)
            std::swap(nn[1], nn[0]);
        }
      }
      for (int ti = 0; ti < 3 && nn[ti].idx >= 0 && chain_tries < 32; ++ti) {
        int chain[5] = {i0, nn[ti].idx, -1, -1, -1};
        bool ok_chain = true;
        for (int sc = 2; sc < 5; ++sc) {
          const Vec2 pa = rw->ppts[chain[sc - 2]], pb = rw->ppts[chain[sc - 1]];
          const Vec2 dir{pb.x - pa.x, pb.y - pa.y};
          const double dp = std::hypot(dir.x, dir.y);
          int bn = -1;
          double bc = 1e9;
          for (int cand = 0; cand < n_p; ++cand) {
            bool used = false;
            for (int q = 0; q < sc; ++q)
              if (chain[q] == cand)
                used = true;
            if (used)
              continue;
            const double ar_rat = pool[cand].area / std::max(1.0, pool[chain[sc - 1]].area);
            if (ar_rat < 0.45 || ar_rat > 2.20)
              continue;
            const Vec2 v2{rw->ppts[cand].x - pb.x, rw->ppts[cand].y - pb.y};
            const double dc = std::hypot(v2.x, v2.y);
            if (dc < 0.60 * dp || dc > 1.62 * dp)
              continue;
            const double cross = (dir.x * v2.y - dir.y * v2.x) / (dp * dc);
            const double dot = (dir.x * v2.x + dir.y * v2.y) / (dp * dc);
            if (cross < 0.06 || cross > 0.74 || dot < 0.54)
              continue;
            const double cost = std::fabs(dc - dp) / dp + 0.35 * std::fabs(cross - 0.34);
            if (cost < bc) {
              bc = cost;
              bn = cand;
            }
          }
          if (bn < 0) {
            ok_chain = false;
            break;
          }
          chain[sc] = bn;
        }
        if (!ok_chain)
          continue;
        ++chain_tries;
        Vec2 q[5];
        for (int k = 0; k < 5; ++k)
          q[k] = rw->ppts[chain[k]];
        if (eval_5arc_and_ellipse(q, bi == 0))
          return finish_best();
      }
    }

    if (bi == 0 && best_ring_margin < 9.0 && n_p >= 6) {
      uint32_t rng_s = 0x5C221050u + uint32_t(n_p);
      auto next_u32 = [&]() noexcept -> uint32_t {
        rng_s ^= rng_s << 13;
        rng_s ^= rng_s >> 17;
        rng_s ^= rng_s << 5;
        return rng_s;
      };
      const int mp = std::min(n_p, 24);
      for (int tr = 0; tr < 14; ++tr) {
        int ix[5];
        bool dup = false;
        for (int k = 0; k < 5; ++k) {
          ix[k] = int(next_u32() % uint32_t(mp));
          for (int j = 0; j < k; ++j)
            if (ix[j] == ix[k])
              dup = true;
        }
        if (dup)
          continue;
        Vec2 q5[5];
        for (int k = 0; k < 5; ++k)
          q5[k] = rw->ppts[ix[k]];
        if (eval_5arc_and_ellipse(q5, true))
          return finish_best();
      }
    }
  }
  return finish_best();
}

SC2_NOINLINE bool run_path_b_micro(const uint8_t *gray, int W, int H,
                                   const Slice<RichBlob> &rle_blobs,
                                   const caracal_camera_t &cam, double side_m,
                                   Arena phase_arena,
                                   int &out_num_confirmed_bulls,
                                   Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
                                   Sc2Lock &out_lock) noexcept {
  out_num_confirmed_bulls = 0;
  const int nb = rle_blobs.size();
  if (nb < 6)
    return false;

  const int bgw = (W + 15) / 16 + 1, bgh = (H + 15) / 16 + 1;
  int32_t *bhead = phase_arena.alloc<int32_t>(size_t(bgw) * size_t(bgh));
  int32_t *bnext = phase_arena.alloc<int32_t>(size_t(nb));
  uint8_t *consumed = phase_arena.alloc<uint8_t>(size_t(nb));
  RichBlob *unified = phase_arena.alloc<RichBlob>(size_t(nb));
  RichBlob *confirmed = phase_arena.alloc<RichBlob>(size_t(nb));
  RichBlob *band = phase_arena.alloc<RichBlob>(1024);
  Vec2 *anc_pts = phase_arena.alloc<Vec2>(512);
  BullMicroWork *bw = phase_arena.alloc<BullMicroWork>(1);
  if (!bhead || !bnext || !consumed || !unified || !confirmed || !band ||
      !anc_pts || !bw)
    return false;

  std::memset(bhead, -1, size_t(bgw) * size_t(bgh) * sizeof(int32_t));
  std::memset(bnext, -1, size_t(nb) * sizeof(int32_t));
  std::memset(consumed, 0, size_t(nb));

  for (int ic = 0; ic < nb; ++ic) {
    if (rle_blobs[ic].border || rle_blobs[ic].elong > 3.2)
      continue;
    const int gx = std::clamp(int(rle_blobs[ic].x) / 16, 0, bgw - 1);
    const int gy = std::clamp(int(rle_blobs[ic].y) / 16, 0, bgh - 1);
    const int cell = gy * bgw + gx;
    bnext[ic] = bhead[cell];
    bhead[cell] = ic;
  }

  int n_conf = 0, n_uni = 0;
  for (int ir = 0; ir < nb; ++ir) {
    const auto &ring = rle_blobs[ir];
    if (ring.border || ring.area < 16.0 || ring.elong > 3.2)
      continue;
    const double r_rad = std::sqrt(ring.area);
    int best_ic = -1;
    double best_dc = 0.25 * r_rad + 1.2;
    const int gx0 = std::clamp(int(ring.x - best_dc - 1.0) / 16, 0, bgw - 1);
    const int gx1 = std::clamp(int(ring.x + best_dc + 1.0) / 16, 0, bgw - 1);
    const int gy0 = std::clamp(int(ring.y - best_dc - 1.0) / 16, 0, bgh - 1);
    const int gy1 = std::clamp(int(ring.y + best_dc + 1.0) / 16, 0, bgh - 1);
    for (int gy = gy0; gy <= gy1; ++gy) {
      for (int gx = gx0; gx <= gx1; ++gx) {
        for (int32_t ic = bhead[gy * bgw + gx]; ic >= 0; ic = bnext[ic]) {
          if (ic == ir || consumed[ic])
            continue;
          const auto &core = rle_blobs[ic];
          if (core.area < 0.08 * ring.area || core.area > 0.72 * ring.area)
            continue;
          if (core.x < ring.x0 || core.x > ring.x1 || core.y < ring.y0 ||
              core.y > ring.y1)
            continue;
          const double dc = std::hypot(core.x - ring.x, core.y - ring.y);
          if (dc < best_dc) {
            best_dc = dc;
            best_ic = ic;
          }
        }
      }
    }
    if (best_ic >= 0) {
      consumed[best_ic] = 1;
      consumed[ir] = 1;
      const auto &core = rle_blobs[best_ic];
      const double tot_m = ring.mass + core.mass;
      RichBlob bull = ring;
      bull.x = (ring.mass * ring.x + core.mass * core.x) / tot_m;
      bull.y = (ring.mass * ring.y + core.mass * core.y) / tot_m;
      bull.area = ring.area + core.area;
      bull.mass = tot_m;
      bull.is_bullseye = true;
      confirmed[n_conf++] = bull;
      unified[n_uni++] = bull;
    }
  }
  for (int i = 0; i < nb; ++i)
    if (!consumed[i] && !rle_blobs[i].border && rle_blobs[i].elong <= 3.0)
      unified[n_uni++] = rle_blobs[i];
  out_num_confirmed_bulls = n_conf;

  // B1: Confirmed concentric bullseyes (z = 0.03m .. 0.40m)
  if (n_conf >= 6) {
    sc2_sort(confirmed, confirmed + n_conf,
              [](const RichBlob &a, const RichBlob &b) { return a.area > b.area; });
    const int q_idx[3] = {n_conf / 6, n_conf / 2, (n_conf * 5) / 6};
    double prev_ref = -1.0;
    for (int split = 0; split < 3; ++split) {
      const double ref_a = confirmed[q_idx[split]].area;
      if (prev_ref > 0.0 && ref_a > 0.55 * prev_ref)
        continue;
      prev_ref = ref_a;
      int n_bpts = 0;
      for (int i = 0; i < n_conf && n_bpts < 512; ++i)
        if (confirmed[i].area >= 0.40 * ref_a && confirmed[i].area <= 2.50 * ref_a)
          anc_pts[n_bpts++] = {confirmed[i].x, confirmed[i].y};
      if (n_bpts >= 6 &&
          try_bullseye_anchor_set(gray, W, H, anc_pts, n_bpts, true, cam,
                                  side_m, *bw, out_uv, out_px, out_lock))
        return true;
    }
  }

  // B2: Merged bullseye anchor octaves with 0.56*P Spatial Mass-NMS (z = 2.00m .. 0.14m)
  const double u_bands[5][2] = {{3.0, 19.0}, {10.0, 56.0}, {36.0, 200.0}, {130.0, 750.0}, {480.0, 2800.0}};
  for (int b = 0; b < 5; ++b) {
    int n_band = 0;
    for (int i = 0; i < n_uni; ++i) {
      const auto &ub = unified[i];
      if (ub.area >= u_bands[b][0] && ub.area <= u_bands[b][1] &&
          (ub.is_bullseye || (ub.compact >= 0.31 && ub.elong <= 2.35))) {
        if (n_band < 1024)
          band[n_band++] = ub;
      }
    }
    if (n_band < 12)
      continue;
    sc2_sort(band, band + n_band,
              [](const RichBlob &a, const RichBlob &b2) { return a.mass > b2.mass; });
    if (n_band > 360)
      n_band = 360;

    const double top_area = band[n_band / 6].area;
    const double ref_el = clampd(band[n_band / 6].elong, 1.0, 2.4);
    const double s_est = clampd(3.75 * std::sqrt(top_area / ref_el), 5.0, 160.0);

    int n_anc = 0;
    for (int i = 0; i < n_band && n_anc < 160; ++i) {
      if (band[i].mass < 0.22 * band[n_band / 8].mass)
        break;
      bool suppressed = false;
      for (int k = 0; k < n_anc; ++k) {
        if (std::hypot(band[i].x - anc_pts[k].x, band[i].y - anc_pts[k].y) < 0.56 * s_est) {
          suppressed = true;
          break;
        }
      }
      if (!suppressed)
        anc_pts[n_anc++] = {band[i].x, band[i].y};
    }
    if (n_anc >= 6 &&
        try_bullseye_anchor_set(gray, W, H, anc_pts, n_anc, false, cam, side_m,
                                *bw, out_uv, out_px, out_lock))
      return true;
  }
  return false;
}

struct FRun {
  int32_t parent;
  int16_t rx0, rx1, y;
  int16_t bx0, bx1, by0, by1;
  int32_t area;
  uint8_t border;
  int max_drop;
};

struct Tile4 {
  int32_t parent = -1;
  int32_t count = 1;
  int32_t energy = 0;
  uint8_t lo = 255;
  uint8_t hi = 0;
};

SC2_NOINLINE bool run_path_c_frame(const uint8_t *gray, int W, int H,
                                   const uint32_t *sat, int n_rle_blobs,
                                   int num_confirmed_bulls,
                                   const caracal_camera_t &cam, double side_m,
                                   size_t max_runs, Arena phase_arena,
                                   Slice<Vec2> &out_uv, Slice<Vec2> &out_px,
                                   Sc2Lock &out_lock) noexcept {
  FrameDecodeWork *fw = phase_arena.alloc<FrameDecodeWork>(1);
  if (!fw)
    return false;

  auto box_bg_f = [&](int cx, int cy, int rad) noexcept -> int {
    int area = 1;
    const uint32_t s = sat_box_sum(sat, W, H, cx, cy, rad, area);
    return int(s / uint32_t(area));
  };

  // Pass 0 & 1: 1-pixel RLE scanline-endpoint closed-frame proposer
  {
    Arena sub1 = phase_arena;
    FRun *fruns = sub1.alloc<FRun>(max_runs);
    const int max_row = W / 2 + 8;
    int32_t *prev_r = sub1.alloc<int32_t>(size_t(max_row));
    int32_t *cur_r = sub1.alloc<int32_t>(size_t(max_row));
    int32_t *bglut = sub1.alloc<int32_t>(size_t(W / 4 + 8));
    int8_t *root_top_slot = sub1.alloc<int8_t>(max_runs);
    int16_t *rmin = sub1.alloc<int16_t>(size_t(6 * H));
    int16_t *rmax = sub1.alloc<int16_t>(size_t(6 * H));
    const int max_rpts = 2 * H + 8;
    Vec2 *row_pts = sub1.alloc<Vec2>(size_t(max_rpts));
    int *hull_idx_tmp = sub1.alloc<int>(size_t(max_rpts));
    int *hull_buf = sub1.alloc<int>(size_t(2 * max_rpts));
    Vec2 *hull_pts = sub1.alloc<Vec2>(size_t(max_rpts));

    if (fruns && prev_r && cur_r && bglut && root_top_slot && rmin && rmax &&
        row_pts && hull_idx_tmp && hull_buf && hull_pts) {
      for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1 && n_rle_blobs >= 900)
          break;
        const int thr_d = (pass == 0) ? 22 : 12;
        int32_t n_fruns = 0;
        int n_prev = 0, n_cur = 0;

        auto f_find = [&](int32_t x) noexcept {
          while (fruns[x].parent != x) {
            fruns[x].parent = fruns[fruns[x].parent].parent;
            x = fruns[x].parent;
          }
          return x;
        };
        auto f_union = [&](int32_t a, int32_t b) noexcept {
          a = f_find(a);
          b = f_find(b);
          if (a == b)
            return;
          if (a > b)
            std::swap(a, b);
          fruns[b].parent = a;
          fruns[a].area += fruns[b].area;
          fruns[a].border |= fruns[b].border;
          fruns[a].bx0 = std::min(fruns[a].bx0, fruns[b].bx0);
          fruns[a].bx1 = std::max(fruns[a].bx1, fruns[b].bx1);
          fruns[a].by0 = std::min(fruns[a].by0, fruns[b].by0);
          fruns[a].by1 = std::max(fruns[a].by1, fruns[b].by1);
          fruns[a].max_drop = std::max(fruns[a].max_drop, fruns[b].max_drop);
        };

        for (int y = 1; y < H - 1 && size_t(n_fruns) < max_runs; ++y) {
          n_cur = 0;
          const uint8_t *row = gray + size_t(y) * size_t(W);
          for (int bx = 0; bx < W; bx += 4) {
            const int cx = std::min(W - 1, bx + 2);
            bglut[bx >> 2] = (pass == 0)
                                 ? std::max(box_bg_f(cx, y, 14), box_bg_f(cx, y, 36))
                                 : std::max(box_bg_f(cx, y, 22), box_bg_f(cx, y, 48));
          }
          int x = 1;
          while (x < W - 1 && size_t(n_fruns) < max_runs && n_cur < max_row) {
            const int d0 = bglut[x >> 2] - int(row[x]);
            if (d0 < thr_d) {
              ++x;
              continue;
            }
            const int rx0 = x;
            uint8_t brd = (y <= 2 || y >= H - 3 || rx0 <= 2) ? 1 : 0;
            int mdrop = d0;
            while (x < W - 1) {
              const int d = bglut[x >> 2] - int(row[x]);
              if (d < thr_d)
                break;
              if (d > mdrop)
                mdrop = d;
              ++x;
            }
            const int rx1 = x - 1;
            if (rx1 >= W - 3)
              brd = 1;
            const int32_t rid = n_fruns++;
            fruns[rid] = {rid, int16_t(rx0), int16_t(rx1), int16_t(y),
                          int16_t(rx0), int16_t(rx1), int16_t(y), int16_t(y),
                          int32_t(rx1 - rx0 + 1), brd, mdrop};
            cur_r[n_cur++] = rid;
          }
          int ip = 0, ic = 0;
          while (ip < n_prev && ic < n_cur) {
            const int32_t rp = prev_r[ip], rc = cur_r[ic];
            if (fruns[rp].rx1 + 1 < fruns[rc].rx0)
              ++ip;
            else if (fruns[rc].rx1 + 1 < fruns[rp].rx0)
              ++ic;
            else {
              f_union(rp, rc);
              if (fruns[rp].rx1 < fruns[rc].rx1)
                ++ip;
              else
                ++ic;
            }
          }
          std::swap(prev_r, cur_r);
          n_prev = n_cur;
        }

        struct FCand { int32_t root; double score; bool clipped; };
        FCand fcands[6];
        int n_fc = 0;
        for (int32_t i = 0; i < n_fruns; ++i) {
          if (fruns[i].parent != i)
            continue;
          const int bbw = fruns[i].bx1 - fruns[i].bx0 + 1;
          const int bbh = fruns[i].by1 - fruns[i].by0 + 1;
          if (bbw < 18 || bbh < 12 || fruns[i].area < 36 || fruns[i].max_drop < 18)
            continue;
          if (num_confirmed_bulls >= 12 && bbw < 180 && bbh < 180)
            continue;
          if (fruns[i].border) {
            if ((bbw >= W - 8 && bbh >= H - 8) || (bbw < 170 && bbh < 170))
              continue;
          }
          const double fill = double(fruns[i].area) / double(bbw * bbh);
          const double sc = double(fruns[i].max_drop) *
                            std::sqrt(double(bbw) * double(bbh)) *
                            (1.25 - 0.55 * std::min(1.0, fill));
          const FCand cand{i, sc, fruns[i].border != 0};
          if (n_fc < 6) {
            fcands[n_fc++] = cand;
          } else {
            int min_k = 0;
            for (int k = 1; k < 6; ++k)
              if (fcands[k].score < fcands[min_k].score)
                min_k = k;
            if (cand.score > fcands[min_k].score)
              fcands[min_k] = cand;
          }
        }
        if (n_fc == 0)
          continue;
        small_sort(fcands, n_fc,
                  [](const FCand &a, const FCand &b) { return a.score > b.score; });

        std::memset(root_top_slot, -1, size_t(n_fruns));
        for (int sl = 0; sl < n_fc; ++sl)
          root_top_slot[fcands[sl].root] = int8_t(sl);

        for (int i = 0; i < 6 * H; ++i) {
          rmin[i] = 32767;
          rmax[i] = -1;
        }
        for (int32_t i = 0; i < n_fruns; ++i) {
          const int8_t sl = root_top_slot[f_find(i)];
          if (sl >= 0) {
            const int idx = int(sl) * H + fruns[i].y;
            if (fruns[i].rx0 < rmin[idx])
              rmin[idx] = fruns[i].rx0;
            if (fruns[i].rx1 > rmax[idx])
              rmax[idx] = fruns[i].rx1;
          }
        }

        int psf_pass_budget = 1;
        for (int sl = 0; sl < n_fc; ++sl) {
          int n_rpts = 0;
          const int y0 = fruns[fcands[sl].root].by0, y1 = fruns[fcands[sl].root].by1;
          for (int y = y0; y <= y1; ++y) {
            const int idx = sl * H + y;
            if (rmax[idx] >= 0) {
              row_pts[n_rpts++] = {double(rmin[idx]), double(y)};
              if (rmax[idx] > rmin[idx])
                row_pts[n_rpts++] = {double(rmax[idx]), double(y)};
            }
          }
          if (n_rpts < 12)
            continue;
          const int nh = convex_hull_pts_ccw(row_pts, n_rpts, nullptr,
                                             hull_idx_tmp, hull_buf);
          if (nh < 4)
            continue;
          for (int k = 0; k < nh; ++k)
            hull_pts[k] = row_pts[hull_buf[k]];
          Vec2 quad[4];
          if (hull_to_quad_allow_clip(hull_pts, nh, W, H, fcands[sl].clipped,
                                      *fw, quad) &&
              decode_v2_framed_from_quad(gray, W, H, quad, psf_pass_budget, cam,
                                         side_m, *fw, out_uv, out_px, out_lock))
            return true;
        }
      }
    }
  }

  // Pass 2: 4x4 Tile Contrast Fallback for 36-40 px motion blur & 45-60% dark interior blobs
  if (n_rle_blobs < 900 && W >= 32 && H >= 32) {
    const int nx = W / 4, ny = H / 4;
    const size_t ntiles = size_t(nx) * size_t(ny);
    Arena sub2 = phase_arena;
    Tile4 *tiles = sub2.alloc<Tile4>(ntiles);
    int8_t *comp_slot = sub2.alloc<int8_t>(ntiles);
    constexpr int kMaxBpts = 4096;
    Vec2 *bpts = sub2.alloc<Vec2>(kMaxBpts);
    int *hull_idx_tmp = sub2.alloc<int>(kMaxBpts);
    int *hull_buf = sub2.alloc<int>(2 * kMaxBpts);
    Vec2 *hull_pts = sub2.alloc<Vec2>(kMaxBpts);

    if (tiles && comp_slot && bpts && hull_idx_tmp && hull_buf && hull_pts) {
      for (int ty = 0; ty < ny; ++ty) {
        for (int tx = 0; tx < nx; ++tx) {
          uint8_t lo = 255, hi = 0;
          for (int dy = 0; dy < 4; ++dy) {
            const uint8_t *r = gray + size_t(4 * ty + dy) * size_t(W) + 4 * tx;
            for (int dx = 0; dx < 4; ++dx) {
              lo = std::min(lo, r[dx]);
              hi = std::max(hi, r[dx]);
            }
          }
          tiles[size_t(ty) * size_t(nx) + tx] = {-1, 1, 0, lo, hi};
        }
      }
      auto t_find = [&](int32_t i) noexcept {
        while (tiles[i].parent != i) {
          tiles[i].parent = tiles[tiles[i].parent].parent;
          i = tiles[i].parent;
        }
        return i;
      };
      auto t_link = [&](int32_t a, int32_t b) noexcept {
        if (tiles[b].parent < 0)
          return;
        a = t_find(a);
        b = t_find(b);
        if (a == b)
          return;
        if (tiles[a].count < tiles[b].count)
          std::swap(a, b);
        tiles[b].parent = a;
        tiles[a].count += tiles[b].count;
        tiles[a].energy += tiles[b].energy;
      };
      for (int ty = 1; ty < ny - 1; ++ty) {
        for (int tx = 1; tx < nx - 1; ++tx) {
          const int i = ty * nx + tx;
          auto &a = tiles[i];
          const uint8_t hi5 = std::max(
              std::max(a.hi, tiles[i - 1].hi),
              std::max(tiles[i + 1].hi, std::max(tiles[i - nx].hi, tiles[i + nx].hi)));
          if (!(a.lo < 156 && hi5 >= 164 && int(hi5) - int(a.lo) >= 30))
            continue;
          a.parent = i;
          a.energy = std::max(1, int(hi5) - int(a.lo));
          for (int nb : {i - 1, i - nx - 1, i - nx, i - nx + 1})
            t_link(i, nb);
        }
      }

      struct Comp { int32_t root; int32_t energy; };
      Comp comps[4];
      int n_comps = 0;
      for (int32_t i = 0; i < nx * ny; ++i) {
        if (tiles[i].parent == i && tiles[i].count >= 16 && tiles[i].energy >= 400) {
          const Comp c{i, tiles[i].energy};
          if (n_comps < 4) {
            comps[n_comps++] = c;
          } else {
            int min_k = 0;
            for (int k = 1; k < 4; ++k)
              if (comps[k].energy < comps[min_k].energy)
                min_k = k;
            if (c.energy > comps[min_k].energy)
              comps[min_k] = c;
          }
        }
      }
      small_sort(comps, n_comps,
                [](const Comp &a, const Comp &b) { return a.energy > b.energy; });

      if (n_comps > 0) {
        std::memset(comp_slot, -1, ntiles);
        for (int ci = 0; ci < n_comps; ++ci)
          comp_slot[comps[ci].root] = int8_t(ci);
        for (int32_t i = 0; i < nx * ny; ++i)
          if (tiles[i].parent >= 0)
            comp_slot[i] = comp_slot[t_find(i)];

        int psf_tile_budget = 1;
        for (int ci = 0; ci < n_comps; ++ci) {
          int n_bpts = 0;
          bool brd = false;
          int bx0 = nx, bx1 = 0, by0 = ny, by1 = 0;
          for (int32_t ti = 0; ti < nx * ny; ++ti) {
            if (comp_slot[ti] != ci)
              continue;
            const int tx = ti % nx, ty = ti / nx;
            bx0 = std::min(bx0, tx);
            bx1 = std::max(bx1, tx);
            by0 = std::min(by0, ty);
            by1 = std::max(by1, ty);
            if (tx <= 1 || ty <= 1 || tx >= nx - 2 || ty >= ny - 2)
              brd = true;
            if (!(comp_slot[ti - 1] != ci || comp_slot[ti + 1] != ci ||
                  comp_slot[ti - nx] != ci || comp_slot[ti + nx] != ci))
              continue;
            const uint8_t hi5 = std::max(
                std::max(tiles[ti].hi, tiles[ti - 1].hi),
                std::max(tiles[ti + 1].hi, std::max(tiles[ti - nx].hi, tiles[ti + nx].hi)));
            const int thr = (int(tiles[ti].lo) + int(hi5)) / 2;
            for (int dy = 0; dy < 4; ++dy) {
              for (int dx = 0; dx < 4; ++dx) {
                if (gray[size_t(4 * ty + dy) * size_t(W) + (4 * tx + dx)] <= thr) {
                  if (n_bpts < kMaxBpts)
                    bpts[n_bpts++] = {double(4 * tx + dx), double(4 * ty + dy)};
                }
              }
            }
          }
          if (n_bpts < 24)
            continue;
          if (num_confirmed_bulls >= 12 && (bx1 - bx0) < 45 && (by1 - by0) < 45)
            continue;
          if (brd && ((bx1 - bx0 >= nx - 4 && by1 - by0 >= ny - 4) ||
                      (bx1 - bx0 < 42 && by1 - by0 < 42)))
            continue;
          const int nh = convex_hull_pts_ccw(bpts, n_bpts, nullptr,
                                             hull_idx_tmp, hull_buf);
          if (nh < 4)
            continue;
          for (int k = 0; k < nh; ++k)
            hull_pts[k] = bpts[hull_buf[k]];
          Vec2 quad[4];
          if (hull_to_quad_allow_clip(hull_pts, nh, W, H, brd, *fw, quad) &&
              decode_v2_framed_from_quad(gray, W, H, quad, psf_tile_budget, cam,
                                         side_m, *fw, out_uv, out_px, out_lock))
            return true;
        }
      }
    }
  }
  return false;
}

// ============================================================================
// Pole-Polar Debiased Subpixel Feature Extractor & Metrology Pose Polisher
// ============================================================================
inline bool extract_spot_pole_polar(const uint8_t *gray, int w, int h,
                                    int stride, bool inv,
                                    const double h_mat[9], double fg_sign,
                                    double un, double vn, double r_disk_u,
                                    double r_iso_u, double dark_fl,
                                    double min_nm, double &out_u,
                                    double &out_v) noexcept {
  const double den = h_mat[6] * un + h_mat[7] * vn + h_mat[8];
  if (!(fg_sign * den > 1e-5 && std::isfinite(den)))
    return false;
  const double inv_den = 1.0 / den;
  const double up = (h_mat[0] * un + h_mat[1] * vn + h_mat[2]) * inv_den;
  const double vp = (h_mat[3] * un + h_mat[4] * vn + h_mat[5]) * inv_den;
  if (!std::isfinite(up) || !std::isfinite(vp))
    return false;

  const double j00 = (h_mat[0] - up * h_mat[6]) * inv_den;
  const double j01 = (h_mat[1] - up * h_mat[7]) * inv_den;
  const double j10 = (h_mat[3] - vp * h_mat[6]) * inv_den;
  const double j11 = (h_mat[4] - vp * h_mat[7]) * inv_den;
  const double jj_xx = j00 * j00 + j01 * j01;
  const double jj_xy = j00 * j10 + j01 * j11;
  const double jj_yy = j10 * j10 + j11 * j11;

  const double r_iso2 = r_iso_u * r_iso_u;
  constexpr double kPsfPad2 = 1.20 * 1.20;
  const double s_xx = r_iso2 * jj_xx + kPsfPad2;
  const double s_xy = r_iso2 * jj_xy;
  const double s_yy = r_iso2 * jj_yy + kPsfPad2;
  const double det_s = s_xx * s_yy - s_xy * s_xy;
  if (!(det_s > 1e-4 && std::isfinite(det_s)))
    return false;
  const double inv_det_s = 1.0 / det_s;

  const double rx_box = std::max(2.2, std::sqrt(s_xx));
  const double ry_box = std::max(2.2, std::sqrt(s_yy));
  if (up < rx_box + 1.0 || vp < ry_box + 1.0 ||
      up > double(w - 1) - rx_box - 1.0 ||
      vp > double(h - 1) - ry_box - 1.0)
    return false;

  const int x0 = int(std::floor(up - 1.28 * rx_box));
  const int x1 = int(std::ceil(up + 1.28 * rx_box));
  const int y0 = int(std::floor(vp - 1.28 * ry_box));
  const int y1 = int(std::ceil(vp + 1.28 * ry_box));
  if (x0 < 0 || y0 < 0 || x1 >= w || y1 >= h)
    return false;

  double bsum = 0.0;
  int bcnt = 0;
  for (int y = y0; y <= y1; ++y) {
    const uint8_t *grow = gray + ptrdiff_t(y) * stride;
    const double dy = double(y) - vp;
    for (int x = x0; x <= x1; ++x) {
      const double dx = double(x) - up;
      const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
      if (d2 >= 0.7225 && d2 <= 1.6384) {
        const double val = double(grow[x]) * (1.0 / 255.0);
        bsum += inv ? (1.0 - val) : val;
        ++bcnt;
      }
    }
  }
  if (bcnt < 4)
    return false;
  const double local_bg = bsum / bcnt;

  constexpr double kInvTaper = 1.0 / 0.25;
  const int ix0 = std::max(0, int(std::floor(up - rx_box)));
  const int ix1 = std::min(w - 1, int(std::ceil(up + rx_box)));
  const int iy0 = std::max(0, int(std::floor(vp - ry_box)));
  const int iy1 = std::min(h - 1, int(std::ceil(vp + ry_box)));

  double sw = 0.0, sdx = 0.0, sdy = 0.0;
  for (int y = iy0; y <= iy1; ++y) {
    const uint8_t *grow = gray + ptrdiff_t(y) * stride;
    const double dy = double(y) - vp;
    for (int x = ix0; x <= ix1; ++x) {
      const double dx = double(x) - up;
      const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
      if (d2 >= 1.0)
        continue;
      const double val = double(grow[x]) * (1.0 / 255.0);
      const double hp_norm = local_bg - (inv ? (1.0 - val) : val);
      if (hp_norm <= dark_fl)
        continue;
      const double wt = (hp_norm - dark_fl) *
                        taper_cos((1.0 - std::sqrt(std::max(0.0, d2))) * kInvTaper);
      sw += wt;
      sdx += wt * dx;
      sdy += wt * dy;
    }
  }
  if (!(sw >= min_nm))
    return false;

  double um = up + sdx / sw;
  double vm = vp + sdy / sw;

  const double m20 = h_mat[3] * h_mat[7] - h_mat[4] * h_mat[6];
  const double m21 = h_mat[1] * h_mat[6] - h_mat[0] * h_mat[7];
  const double m22 = h_mat[0] * h_mat[4] - h_mat[1] * h_mat[3];
  const double dm = m20 * um + m21 * vm + m22;
  if (std::isfinite(dm) && std::fabs(dm) > 1e-9) {
    const double c_scale = 0.25 * r_disk_u * r_disk_u;
    const double Cxx = c_scale * jj_xx;
    const double Cxy = c_scale * jj_xy;
    const double Cyy = c_scale * jj_yy;
    const double k = 4.0 / dm;
    um -= k * (Cxx * m20 + Cxy * m21);
    vm -= k * (Cxy * m20 + Cyy * m21);
  }
  out_u = um;
  out_v = vm;
  return true;
}

SC2_NOINLINE void polish_winning_correspondences(
    const uint8_t *gray, int W, int H, const caracal_camera_t &cam,
    double side_m, Slice<Vec2> &io_uv, Slice<Vec2> &io_px,
    Sc2Lock &io_lock) noexcept {
  for (int iter = 0; iter < 2; ++iter) {
    const double r00 = io_lock.R.m[0][0] * side_m, r01 = io_lock.R.m[0][1] * side_m, t0 = io_lock.t.x;
    const double r10 = io_lock.R.m[1][0] * side_m, r11 = io_lock.R.m[1][1] * side_m, t1 = io_lock.t.y;
    const double r20 = io_lock.R.m[2][0] * side_m, r21 = io_lock.R.m[2][1] * side_m, t2 = io_lock.t.z;
    const double h_mat[9] = {
        cam.fx * r00 + cam.cx * r20, cam.fx * r01 + cam.cx * r21, cam.fx * t0 + cam.cx * t2,
        cam.fy * r10 + cam.cy * r20, cam.fy * r11 + cam.cy * r21, cam.fy * t1 + cam.cy * t2,
        r20, r21, t2};
    const double det3 =
        h_mat[0] * (h_mat[4] * h_mat[8] - h_mat[5] * h_mat[7]) -
        h_mat[1] * (h_mat[3] * h_mat[8] - h_mat[5] * h_mat[6]) +
        h_mat[2] * (h_mat[3] * h_mat[7] - h_mat[4] * h_mat[6]);
    const double fg = (det3 >= 0.0) ? 1.0 : -1.0;
    const double f_mean = 0.5 * (cam.fx + cam.fy);

    Vec2 pol_uv[256], pol_px[256];
    int n_pol = 0;

    if (io_lock.tier == 1) {
      for (int j = 0; j < kNumRings && n_pol < 256; ++j) {
        const double ur = kRingUR[j];
        const double rp = 0.038 * ur, rd = 0.034 * ur;
        for (int k = 0; k < 18 && n_pol < 256; ++k) {
          const double un = kPrim18Pos[j][k][0], vn = kPrim18Pos[j][k][1];
          const double qz = r20 * un + r21 * vn + t2;
          if (!(qz > 1e-4))
            continue;
          const double s = ur * (f_mean * side_m / qz);
          if (s <= 13.0 || s >= 650.0)
            continue;
          double um = 0, vm = 0;
          if (extract_spot_pole_polar(gray, W, H, W, false, h_mat, fg, un, vn, rp,
                                      0.082 * ur, 0.048, 0.08 * s * s * 0.0008,
                                      um, vm)) {
            pol_uv[n_pol] = {un, vn};
            pol_px[n_pol] = {um, vm};
            ++n_pol;
          }
          const int b = (k + 3 * j) % 9;
          const uint8_t slot = kAlg.id_cw[io_lock.id & 0xFFF][b] ^ kAlg.ring_wh[j][k];
          const double dun = kRingSlotPos[j][k][slot][0], dvn = kRingSlotPos[j][k][slot][1];
          if (n_pol < 256 &&
              extract_spot_pole_polar(gray, W, H, W, false, h_mat, fg, dun, dvn,
                                      rd, 0.072 * ur, 0.048,
                                      0.08 * s * s * 0.0007, um, vm)) {
            pol_uv[n_pol] = {dun, dvn};
            pol_px[n_pol] = {um, vm};
            ++n_pol;
          }
        }
      }
    } else {
      const int tier = (io_lock.tier == 2) ? 0 : 1;
      const int Nc = (tier == 0) ? 64 : 256;
      const double uP = (tier == 0) ? kV21TierMPitchU : kV21TierFPitchU;
      const double r_max = (tier == 0) ? kV21TierMRadMaxU : kV21TierFRadMaxU;
      const double r_disk_u = kV21BullDebiasR * uP;
      const double r_iso_u = 0.215 * uP;

      // Bound index window around camera FOV to stay O(visible cells) on 256x256 Tier F
      int ix_lo = 0, ix_hi = Nc - 1, iy_lo = 0, iy_hi = Nc - 1;
      double Hinv[3][3];
      const double Hm3[3][3] = {{h_mat[0], h_mat[1], h_mat[2]},
                                {h_mat[3], h_mat[4], h_mat[5]},
                                {h_mat[6], h_mat[7], h_mat[8]}};
      if (tier == 1 && invert3x3(Hm3, Hinv)) {
        double umin = 1.0, umax = -1.0, vmin = 1.0, vmax = -1.0;
        for (int gy = 0; gy <= 4; ++gy) {
          for (int gx = 0; gx <= 4; ++gx) {
            const double px = (gx * (W - 1)) * 0.25, py = (gy * (H - 1)) * 0.25;
            const double dn = Hinv[2][0] * px + Hinv[2][1] * py + Hinv[2][2];
            if (std::fabs(dn) > 1e-8) {
              const double uu = (Hinv[0][0] * px + Hinv[0][1] * py + Hinv[0][2]) / dn;
              const double vv = (Hinv[1][0] * px + Hinv[1][1] * py + Hinv[1][2]) / dn;
              if (r20 * uu + r21 * vv + t2 > 1e-4) {
                umin = std::min(umin, uu);
                umax = std::max(umax, uu);
                vmin = std::min(vmin, vv);
                vmax = std::max(vmax, vv);
              }
            }
          }
        }
        if (umin <= umax) {
          ix_lo = std::clamp(int(std::floor(umin / uP + 0.5 * Nc)) - 3, 0, Nc - 1);
          ix_hi = std::clamp(int(std::ceil(umax / uP + 0.5 * Nc)) + 3, 0, Nc - 1);
          iy_lo = std::clamp(int(std::floor(vmin / uP + 0.5 * Nc)) - 3, 0, Nc - 1);
          iy_hi = std::clamp(int(std::ceil(vmax / uP + 0.5 * Nc)) + 3, 0, Nc - 1);
        }
      }

      for (int iy = iy_lo; iy <= iy_hi && n_pol < 256; ++iy) {
        const double vn = (double(iy) + 0.5 - 0.5 * Nc) * uP;
        for (int ix = ix_lo; ix <= ix_hi && n_pol < 256; ++ix) {
          const double un = (double(ix) + 0.5 - 0.5 * Nc) * uP;
          if (std::hypot(un, vn) + 0.47 * uP > r_max)
            continue;
          const double qz = r20 * un + r21 * vn + t2;
          if (!(qz > 1e-4))
            continue;
          const double s_cell = uP * (f_mean * side_m / qz);
          if (s_cell < 7.5 || s_cell > 280.0)
            continue;
          if (tier == 1 && tier_f_cell_punctured(io_lock.id, ix, iy, un, vn))
            continue;
          double um = 0, vm = 0;
          if (extract_spot_pole_polar(gray, W, H, W, false, h_mat, fg, un, vn,
                                      r_disk_u, r_iso_u, 0.040, 0.032, um, vm)) {
            pol_uv[n_pol] = {un, vn};
            pol_px[n_pol] = {um, vm};
            ++n_pol;
          }
        }
      }
    }

    if (n_pol < 8)
      break;
    Mat3 R_new;
    Vec3 t_new;
    double rmse_new = 0.0;
    if (!solve_planar_pose_pnp(pol_uv, pol_px, n_pol, cam, side_m, R_new, t_new,
                               rmse_new) ||
        !(rmse_new <= 1.25))
      break;

    io_lock.R = R_new;
    io_lock.t = t_new;
    io_lock.rmse = rmse_new;
    io_uv.clear();
    io_px.clear();
    for (int i = 0; i < n_pol; ++i) {
      io_uv.push_back(pol_uv[i]);
      io_px.push_back(pol_px[i]);
    }
    io_lock.n_pts = io_uv.size();
  }
}

SC2_NOINLINE bool detect_sc2_v21_core(
    const uint8_t *gray, int W, int H, const caracal_camera_t &cam,
    double side_m, const Mat3 *prior_R, const Vec3 *prior_t, uint32_t *sat,
    RichBlob *blob_mem, Vec2 *uv_mem, Vec2 *px_mem, size_t max_runs,
    Arena phase_arena, bool mirror_x, bool inverted,
    caracal_detection_t &out, double *out_obj_xy) noexcept {
  Slice<Vec2> win_uv, win_px;
  win_uv.init(uv_mem, 256);
  win_px.init(px_mem, 256);
  Sc2Lock lock{};

  // 0. Optional O5 Tracked Prior Fast Path
  if (prior_R && prior_t) {
    if (run_o5_tracked(gray, W, H, cam, side_m, *prior_R, *prior_t, phase_arena,
                       win_uv, win_px, lock)) {
      polish_winning_correspondences(gray, W, H, cam, side_m, win_uv, win_px, lock);
    }
  }

  if (!lock.detected) {
    // 1. 1-Pass Modular uint32_t Integral Image & 1-Pass Rich RLE Blobs
    const size_t st = size_t(W + 1);
    std::memset(sat, 0, st * sizeof(uint32_t));
    for (int y = 0; y < H; ++y) {
      uint32_t racc = 0;
      const uint8_t *row = gray + size_t(y) * size_t(W);
      uint32_t *s_prev = sat + size_t(y) * st;
      uint32_t *s_cur = s_prev + st;
      s_cur[0] = 0;
      for (int x = 0; x < W; ++x) {
        racc += uint32_t(row[x]);
        s_cur[x + 1] = s_prev[x + 1] + racc;
      }
    }

    Slice<RichBlob> rle_blobs;
    rle_blobs.init(blob_mem, 4096);
    extract_rich_blobs_rle(gray, W, H, sat, 20, 18, phase_arena, max_runs, rle_blobs);

    // 2. Path A: Disjoint 18-Primary [9, 4, 6]_8 Concentric-Ring Acquisition
    if (run_path_a_rings(gray, W, H, sat, rle_blobs, cam, side_m, max_runs,
                         phase_arena, win_uv, win_px, lock)) {
      polish_winning_correspondences(gray, W, H, cam, side_m, win_uv, win_px, lock);
    }

    // 3. Path B: Self-Indexing Concentric Bullseye Micro-Lattice Acquisition
    int num_confirmed_bulls = 0;
    if (!lock.detected) {
      if (run_path_b_micro(gray, W, H, rle_blobs, cam, side_m, phase_arena,
                           num_confirmed_bulls, win_uv, win_px, lock)) {
        polish_winning_correspondences(gray, W, H, cam, side_m, win_uv, win_px, lock);
      }
    }

    // 4. Path C: [24, 12, 8] + 8-Sync Outer Square Frame Fallback
    if (!lock.detected) {
      if (run_path_c_frame(gray, W, H, sat, rle_blobs.size(),
                           num_confirmed_bulls, cam, side_m, max_runs,
                           phase_arena, win_uv, win_px, lock)) {
        polish_winning_correspondences(gray, W, H, cam, side_m, win_uv, win_px, lock);
      }
    }
  }

  if (!lock.detected || win_uv.size() < 4)
    return false;

  // Populate caracal_detection_t in rectified sensor coordinates (unflipping x when mirror_x == true)
  caracal_detection_init(&out);
  out.profile = CARACAL_SC2;
  out.id = lock.id;
  out.mirrored = mirror_x ? 1 : 0;
  out.inverted = inverted ? 1 : 0;
  out.tier = lock.tier;
  out.vtc_bits = lock.score;
  out.margin = lock.score;
  out.confidence = lock.score;
  out.reproj_err_px = lock.rmse;

  const Vec3 r0{lock.R.m[0][0] * side_m, lock.R.m[1][0] * side_m, lock.R.m[2][0] * side_m};
  const Vec3 r1{lock.R.m[0][1] * side_m, lock.R.m[1][1] * side_m, lock.R.m[2][1] * side_m};
  const Vec3 t = lock.t;

  double H00 = cam.fx * r0.x + cam.cx * r0.z;
  double H01 = cam.fx * r1.x + cam.cx * r1.z;
  double H02 = cam.fx * t.x + cam.cx * t.z;
  const double H10 = cam.fy * r0.y + cam.cy * r0.z;
  const double H11 = cam.fy * r1.y + cam.cy * r1.z;
  const double H12 = cam.fy * t.y + cam.cy * t.z;
  const double H20 = r0.z;
  const double H21 = r1.z;
  const double H22 = t.z;

  if (mirror_x) {
    const double wm1 = double(W - 1);
    H00 = wm1 * H20 - H00;
    H01 = wm1 * H21 - H01;
    H02 = wm1 * H22 - H02;
  }
  const double inv_h22 =
      (std::fabs(H22) > 1e-6) ? (1.0 / H22) : ((H22 >= 0.0) ? 1e6 : -1e6);
  out.board_h[0] = H00 * inv_h22;
  out.board_h[1] = H01 * inv_h22;
  out.board_h[2] = H02 * inv_h22;
  out.board_h[3] = H10 * inv_h22;
  out.board_h[4] = H11 * inv_h22;
  out.board_h[5] = H12 * inv_h22;
  out.board_h[6] = H20 * inv_h22;
  out.board_h[7] = H21 * inv_h22;

  const double cu[4] = {-0.5, 0.5, 0.5, -0.5};
  const double cv[4] = {-0.5, -0.5, 0.5, 0.5};
  for (int i = 0; i < 4; ++i) {
    const Vec3 q{r0.x * cu[i] + r1.x * cv[i] + t.x,
                 r0.y * cu[i] + r1.y * cv[i] + t.y,
                 r0.z * cu[i] + r1.z * cv[i] + t.z};
    const double safe_z = std::max(1e-3, q.z);
    double px = cam.fx * (q.x / safe_z) + cam.cx;
    const double py = cam.fy * (q.y / safe_z) + cam.cy;
    if (mirror_x)
      px = double(W - 1) - px;
    out.corners[2 * i + 0] = clampd(px, -1e6, 1e6);
    out.corners[2 * i + 1] = clampd(py, -1e6, 1e6);
  }

  const int total_pts = win_uv.size();
  const int keep = total_pts < 225 ? total_pts : 225;
  out.mesh_count = keep;
  for (int i = 0; i < keep; ++i) {
    const int src_i = (total_pts <= 225) ? i : int((size_t(i) * size_t(total_pts)) / 225u);
    const double px = mirror_x ? (double(W - 1) - win_px[src_i].x) : win_px[src_i].x;
    out.mesh_xy[2 * i + 0] = px;
    out.mesh_xy[2 * i + 1] = win_px[src_i].y;
    if (out_obj_xy) {
      out_obj_xy[2 * i + 0] = win_uv[src_i].x * side_m;
      out_obj_xy[2 * i + 1] = win_uv[src_i].y * side_m;
    }
  }
  return true;
}

// ============================================================================
// Locale-Free Zero-Alloc SVG Writer
// ============================================================================
struct SvgWriter {
  char *data = nullptr;
  size_t cap = 0;
  size_t n = 0;
  void put(char c) noexcept {
    if (data && n < cap)
      data[n] = c;
    ++n;
  }
  void text(const char *s) noexcept {
    while (*s)
      put(*s++);
  }
  void number(unsigned v) noexcept {
    if (v >= 10)
      number(v / 10);
    put(char('0' + (v % 10)));
  }
  void decimal6(double v) noexcept {
    if (v < 0.0) {
      put('-');
      v = -v;
    }
    const uint64_t u = uint64_t(v * 1e6 + 0.5);
    number(unsigned(u / 1000000ULL));
    put('.');
    for (uint64_t d = 100000ULL; d > 0; d /= 10ULL)
      put(char('0' + int((u / d) % 10ULL)));
  }
  void color(unsigned v) noexcept {
    text("rgb(");
    number(v);
    put(',');
    number(v);
    put(',');
    number(v);
    put(')');
  }
  void rect_path(double x0, double y0, double x1, double y1) noexcept {
    put('M');
    decimal6(x0);
    put(' ');
    decimal6(y0);
    put('H');
    decimal6(x1);
    put('V');
    decimal6(y1);
    put('H');
    decimal6(x0);
    put('Z');
  }
  void circle_path(double cx, double cy, double r, bool hole = false) noexcept {
    const char sw = hole ? '0' : '1';
    put('M');
    decimal6(cx - r);
    put(' ');
    decimal6(cy);
    put('a');
    decimal6(r);
    put(' ');
    decimal6(r);
    text(" 0 1 ");
    put(sw);
    put(' ');
    decimal6(2.0 * r);
    text(" 0a");
    decimal6(r);
    put(' ');
    decimal6(r);
    text(" 0 1 ");
    put(sw);
    text(" -");
    decimal6(2.0 * r);
    text(" 0Z");
  }
};

} // namespace

// ============================================================================
// Public CARACAL_SC2 Entry Points
// ============================================================================
size_t sc2_workspace_size(int w, int h) noexcept {
  if (w < 32 || h < 32 || w > 16384 || h > 16384)
    return 0;
  const uint64_t npix = uint64_t(w) * uint64_t(h);
  const uint64_t max_runs = std::clamp<uint64_t>(npix / 6u, 4096u, 49152u);
  const uint64_t bg_cells =
      uint64_t((w + 15) / 16 + 2) * uint64_t((h + 15) / 16 + 2);
  const uint64_t persistent =
      npix + uint64_t(w + 1) * uint64_t(h + 1) * 4u + 350u * 1024u;
  const uint64_t ph_a = max_runs * 80u + 16u * uint64_t(w) + 640u * 1024u;
  const uint64_t ph_b = bg_cells * 4u + 700u * 1024u;
  const uint64_t ph_c1 =
      max_runs * 36u + 128u * uint64_t(h) + 16u * uint64_t(w) + 128u * 1024u;
  const uint64_t ph_c2 = (npix / 16u) * 18u + 384u * 1024u;
  const uint64_t ph_max = std::max(std::max(ph_a, ph_b), std::max(ph_c1, ph_c2));
  const uint64_t need = persistent + ph_max + 65536u;
  return (need > uint64_t(PTRDIFF_MAX)) ? 0 : size_t(need);
}

int sc2_ink(int id, double width, double u, double v) noexcept {
  if (!(width == 0.0 || width == 16.0) || id < 0 || id >= kMaxSc2Id ||
      !std::isfinite(u) || !std::isfinite(v) || std::fabs(u) > 0.5 ||
      std::fabs(v) > 0.5)
    return -1;
  return sample_sc2_v21_ink_frac(id, u, v, 0.0) >= 0.5 ? 0 : 1;
}

SC2_NOINLINE caracal_status_t sc2_render_gray(const caracal_render_options_t *o,
                                              uint8_t *gray, int stride,
                                              size_t bytes) noexcept {
  uint64_t mask = 0;
  const caracal_status_t st = caracal_logo_mask(o, &mask);
  if (st != CARACAL_OK)
    return st;
  const int n = int(o->pixels);
  if (!gray || stride < n)
    return CARACAL_INVALID_ARGUMENT;
  if (uint64_t(n - 1) * uint64_t(stride) + uint64_t(n) > bytes)
    return CARACAL_BUFFER_TOO_SMALL;

  const double step = (1.0 + 2.0 * o->quiet) / double(n);
  const double white = double(o->white);
  const double span = double(o->white - o->black);
  const int id = int(o->id);

  for (int y = 0; y < n; ++y) {
    uint8_t *row = gray + size_t(y) * size_t(stride);
    for (int x = 0; x < n; ++x) {
      double ink_sum = 0.0;
      for (int j = 0; j < 4; ++j) {
        const double v = (double(y) + (double(j) + 0.5) * 0.25 - double(n) * 0.5) * step;
        for (int i = 0; i < 4; ++i) {
          const double u = (double(x) + (double(i) + 0.5) * 0.25 - double(n) * 0.5) * step;
          if (!logo_blank(*o, u, v))
            ink_sum += sample_sc2_v21_ink_frac(id, u, v, step);
        }
      }
      const double dn = white - span * (ink_sum * 0.0625);
      row[x] = uint8_t(clampd(std::round(dn), 0.0, 255.0));
    }
  }
  return CARACAL_OK;
}

SC2_NOINLINE caracal_status_t sc2_render_svg(const caracal_render_options_t *o,
                                             char *buf, size_t bytes,
                                             size_t *required) noexcept {
  if (!required)
    return CARACAL_INVALID_ARGUMENT;
  *required = 0;
  if (!buf && bytes != 0)
    return CARACAL_INVALID_ARGUMENT;
  uint64_t mask = 0;
  const caracal_status_t st = caracal_logo_mask(o, &mask);
  if (st != CARACAL_OK)
    return st;

  SvgWriter a{buf, bytes, 0};
  constexpr double side = 1000.0;
  const double q = side * o->quiet;
  const double size_mm = o->side_mm * (1.0 + 2.0 * o->quiet);

  a.text("<svg xmlns='http://www.w3.org/2000/svg' width='");
  a.decimal6(size_mm);
  a.text("mm' height='");
  a.decimal6(size_mm);
  a.text("mm' viewBox='");
  for (double v : {-q, -q, side + 2.0 * q, side + 2.0 * q}) {
    a.decimal6(v);
    a.put(' ');
  }
  a.text("'>\n<!-- Caracal 2.0 profile ");
  a.number(o->profile);
  a.text(" id ");
  a.number(o->id);
  a.text(" side_mm ");
  a.decimal6(o->side_mm);
  a.text(" -->\n<rect x='");
  a.decimal6(-q);
  a.text("' y='");
  a.decimal6(-q);
  a.text("' width='100%' height='100%' fill='");
  a.color(o->white);
  a.text("'/><path fill='");
  a.color(o->black);
  a.text("' d='");

  const int id = int(o->id);

  // 1. Solid square outer border (0.442 < max(|u|,|v|) <= 0.496) as 4 disjoint bars
  a.rect_path(4.0, 4.0, 996.0, 58.0);
  a.rect_path(4.0, 942.0, 996.0, 996.0);
  a.rect_path(4.0, 58.0, 58.0, 942.0);
  a.rect_path(942.0, 58.0, 996.0, 942.0);

  // 2. 32 [24, 12, 8] Golay + 8-Sync spandrel tiles
  const uint32_t fcw = kAlg.frame_cw32[id & 0xFFF];
  for (int cidx = 0; cidx < 32; ++cidx) {
    if (!((fcw >> cidx) & 1u))
      continue;
    const double u0 = -0.436 + (kCells32[cidx][0] + 0.06) * 0.109;
    const double u1 = -0.436 + (kCells32[cidx][0] + 0.94) * 0.109;
    const double v0 = -0.436 + (kCells32[cidx][1] + 0.06) * 0.109;
    const double v1 = -0.436 + (kCells32[cidx][1] + 0.94) * 0.109;
    a.rect_path((u0 + 0.5) * side, (v0 + 0.5) * side,
                (u1 + 0.5) * side, (v1 + 0.5) * side);
  }

  // 3. 4 Disjoint [9, 4, 6]_8 + 18-Primary concentric rings
  for (int j = 0; j < kNumRings; ++j) {
    const double ur = kRingUR[j];
    const double rp = 0.038 * ur;
    const double rd = 0.034 * ur;
    if (2.0 * rp * o->side_mm < 0.04)
      continue;
    for (int k = 0; k < 18; ++k) {
      const double u = kPrim18Pos[j][k][0], v = kPrim18Pos[j][k][1];
      if (!logo_blank(*o, u, v))
        a.circle_path((u + 0.5) * side, (v + 0.5) * side, rp * side, false);
    }
    if (2.0 * rd * o->side_mm >= 0.04) {
      for (int k = 0; k < 18; ++k) {
        const int b = (k + 3 * j) % 9;
        const uint8_t slot = kAlg.id_cw[id & 0xFFF][b] ^ kAlg.ring_wh[j][k];
        const double u = kRingSlotPos[j][k][slot][0];
        const double v = kRingSlotPos[j][k][slot][1];
        if (!logo_blank(*o, u, v))
          a.circle_path((u + 0.5) * side, (v + 0.5) * side, rd * side, false);
      }
    }
  }

  // 4. Concentric bullseye micro-field (Tier M & physical large-pad Tier F)
  for (int tier = 0; tier < 2; ++tier) {
    const int Nc = (tier == 0) ? 64 : 256;
    const double uP = (tier == 0) ? kV21TierMPitchU : kV21TierFPitchU;
    const double r_max = (tier == 0) ? kV21TierMRadMaxU : kV21TierFRadMaxU;
    if (2.0 * kV21AddrDiscR * uP * o->side_mm < 0.10)
      continue;
    const int x_base = (tier == 0) ? 0 : 64;
    for (int iy = 0; iy < Nc; ++iy) {
      const double cy = (double(iy) + 0.5 - 0.5 * Nc) * uP;
      for (int ix = 0; ix < Nc; ++ix) {
        const double cx = (double(ix) + 0.5 - 0.5 * Nc) * uP;
        if (std::hypot(cx, cy) + 0.47 * uP > r_max)
          continue;
        if (logo_blank(*o, cx, cy))
          continue;
        if (tier == 1 && tier_f_cell_punctured(id, ix, iy, cx, cy))
          continue;
        const uint8_t symA = kAlg.address_sym(x_base + ix, iy);
        const int b = ((x_base + ix) % 3) + 3 * (iy % 3);
        const uint8_t symD = symA ^ kAlg.id_cw[id & 0xFFF][b];
        const double ax = cx + kV21AddrOrbitR * uP * kCos8[symA];
        const double ay = cy + kV21AddrOrbitR * uP * kSin8[symA];
        const double dx = cx + kV21PayOrbitR  * uP * kCos8Pay[symD];
        const double dy = cy + kV21PayOrbitR  * uP * kSin8Pay[symD];

        const double sx = (cx + 0.5) * side, sy = (cy + 0.5) * side;
        a.circle_path(sx, sy, kV21BullRingOutR * uP * side, false);
        a.circle_path(sx, sy, kV21BullMoatInR  * uP * side, true);
        a.circle_path(sx, sy, kV21BullCoreR    * uP * side, false);
        if (!logo_blank(*o, ax, ay))
          a.circle_path((ax + 0.5) * side, (ay + 0.5) * side,
                        kV21AddrDiscR * uP * side, false);
        if (!logo_blank(*o, dx, dy))
          a.circle_path((dx + 0.5) * side, (dy + 0.5) * side,
                        kV21PayDiscR * uP * side, false);
      }
    }
  }

  a.text("'/>\n");
  if (o->logo) {
    if (o->logo == 2) {
      a.text("<circle cx='");
      a.decimal6(side * 0.5);
      a.text("' cy='");
      a.decimal6(side * 0.5);
      a.text("' r='");
      a.decimal6(side * 0.5 * o->logo_width);
    } else {
      a.text("<rect x='");
      a.decimal6(side * 0.5 * (1.0 - o->logo_width));
      a.text("' y='");
      a.decimal6(side * 0.5 * (1.0 - o->logo_height));
      a.text("' width='");
      a.decimal6(side * o->logo_width);
      a.text("' height='");
      a.decimal6(side * o->logo_height);
    }
    a.text("' fill='");
    a.color(o->white);
    a.text("'/>\n");
  }
  a.text("</svg>\n");
  a.put(0);
  *required = a.n;
  return (buf && bytes < a.n) ? CARACAL_BUFFER_TOO_SMALL : CARACAL_OK;
}

SC2_NOINLINE int sc2_detect_one(const caracal_config_t &cfg,
                                const caracal_camera_t &rect_cam,
                                caracal_workspace_t ws, const uint8_t *gray,
                                int w, int h, int stride,
                                caracal_detection_t &out,
                                double *out_obj_xy) noexcept {
  if (w < 32 || h < 32 || stride < w || !gray)
    return 0;

  Arena arena(ws);
  const size_t npix = size_t(w) * size_t(h);
  const size_t max_runs = std::clamp<size_t>(npix / 6u, 4096u, 49152u);

  uint8_t *norm_gray = arena.alloc<uint8_t>(npix);
  uint32_t *sat = arena.alloc<uint32_t>(size_t(w + 1) * size_t(h + 1));
  RichBlob *blob_mem = arena.alloc<RichBlob>(4096);
  Vec2 *uv_mem = arena.alloc<Vec2>(256);
  Vec2 *px_mem = arena.alloc<Vec2>(256);
  if (!norm_gray || !sat || !blob_mem || !uv_mem || !px_mem ||
      arena.rem < 256 * 1024)
    return -1;

  const Arena phase_arena = arena;
  const bool allow_mir = (cfg.detect_flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  const bool allow_inv = (cfg.detect_flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
  const bool has_prior = cfg.pose_options.has_prior_pose != 0;

  auto run_pass = [&](bool inv, bool mir) noexcept -> bool {
    const uint8_t *img = gray;
    if (stride != w || inv || mir) {
      for (int y = 0; y < h; ++y) {
        const uint8_t *srow = gray + ptrdiff_t(y) * stride;
        uint8_t *drow = norm_gray + size_t(y) * size_t(w);
        if (!inv && !mir) {
          std::memcpy(drow, srow, size_t(w));
        } else if (mir && !inv) {
          for (int x = 0; x < w; ++x)
            drow[x] = srow[w - 1 - x];
        } else if (!mir && inv) {
          for (int x = 0; x < w; ++x)
            drow[x] = uint8_t(255u - srow[x]);
        } else {
          for (int x = 0; x < w; ++x)
            drow[x] = uint8_t(255u - srow[w - 1 - x]);
        }
      }
      img = norm_gray;
    }

    caracal_camera_t pcam = rect_cam;
    if (mir)
      pcam.cx = double(w - 1) - rect_cam.cx;

    Mat3 R_pr{};
    Vec3 t_pr{};
    const Mat3 *pR = nullptr;
    const Vec3 *pt = nullptr;
    if (has_prior) {
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
          R_pr.m[r][c] = cfg.pose_options.prior_rotation[3 * r + c];
      t_pr = {cfg.pose_options.prior_translation[0],
              cfg.pose_options.prior_translation[1],
              cfg.pose_options.prior_translation[2]};
      if (mir) {
        // Virtual mirrored image x_flip = (w - 1) - x_orig, object x_mir = -x_obj
        R_pr.m[0][1] = -R_pr.m[0][1];
        R_pr.m[0][2] = -R_pr.m[0][2];
        R_pr.m[1][0] = -R_pr.m[1][0];
        R_pr.m[2][0] = -R_pr.m[2][0];
        t_pr.x = -t_pr.x;
      }
      pR = &R_pr;
      pt = &t_pr;
    }

    return detect_sc2_v21_core(img, w, h, pcam, cfg.side_m, pR, pt, sat,
                               blob_mem, uv_mem, px_mem, max_runs, phase_arena,
                               mir, inv, out, out_obj_xy);
  };

  if (run_pass(false, false))
    return 1;
  if (allow_mir && run_pass(false, true))
    return 1;
  if (allow_inv && run_pass(true, false))
    return 1;
  if (allow_inv && allow_mir && run_pass(true, true))
    return 1;
  return 0;
}

SC2_NOINLINE int sc2_extract_points(const caracal_config_t &cfg,
                                    caracal_workspace_t ws, const uint8_t *gray,
                                    int w, int h, int stride,
                                    const caracal_detection_t &det,
                                    caracal_point_t *out, int cap) noexcept {
  (void)ws;
  if (det.id < 0 || det.id >= kMaxSc2Id || cap <= 0 || !gray || !out)
    return 0;

  const caracal_camera_t &c = cfg.camera;
  const bool use_lens = (cfg.detect_flags & CARACAL_FLAG_UNDISTORT) != 0 && c.model != 0;
  auto distort_px = [&](double px, double py, double &ox, double &oy) noexcept {
    if (!use_lens) {
      ox = px;
      oy = py;
      return;
    }
    const double x = (px - c.cx) / c.fx;
    const double y = (py - c.cy) / c.fy;
    const double r2 = x * x + y * y;
    double dx = x, dy = y;
    if (c.model == CARACAL_BROWN_CONRADY) {
      const double f = 1.0 + r2 * (c.k1 + r2 * (c.k2 + r2 * c.k3));
      dx = x * f + 2.0 * c.p1 * x * y + c.p2 * (r2 + 2.0 * x * x);
      dy = y * f + c.p1 * (r2 + 2.0 * y * y) + 2.0 * c.p2 * x * y;
    } else if (c.model == CARACAL_KANNALA_BRANDT && r2 > 1e-20) {
      const double a = std::sqrt(r2), t = std::atan2(a, 1.0), u = t * t;
      const double sc = (t / a) * (1.0 + u * (c.k1 + u * (c.k2 + u * (c.k3 + u * c.k4))));
      dx = x * sc;
      dy = y * sc;
    }
    ox = c.fx * dx + c.cx;
    oy = c.fy * dy + c.cy;
  };

  const bool inv = det.inverted != 0;
  const double mir_sign = det.mirrored ? -1.0 : 1.0;

  double h_mat[9]{};
  bool can_homog = !use_lens;
  if (det.pose_valid) {
    if (!(c.fx > 4.0 && c.fy > 4.0 && cfg.side_m > 0.0))
      can_homog = false;
    const double sx = mir_sign * cfg.side_m;
    const double sy = cfg.side_m;
    const double r00 = det.rotation[0] * sx, r01 = det.rotation[1] * sy, t0 = det.translation[0];
    const double r10 = det.rotation[3] * sx, r11 = det.rotation[4] * sy, t1 = det.translation[1];
    const double r20 = det.rotation[6] * sx, r21 = det.rotation[7] * sy, t2 = det.translation[2];
    h_mat[0] = c.fx * r00 + c.cx * r20;
    h_mat[1] = c.fx * r01 + c.cx * r21;
    h_mat[2] = c.fx * t0 + c.cx * t2;
    h_mat[3] = c.fy * r10 + c.cy * r20;
    h_mat[4] = c.fy * r11 + c.cy * r21;
    h_mat[5] = c.fy * t1 + c.cy * t2;
    h_mat[6] = r20;
    h_mat[7] = r21;
    h_mat[8] = t2;
  } else {
    for (int i = 0; i < 8; ++i)
      h_mat[i] = det.board_h[i];
    h_mat[8] = 1.0;
  }

  const double det3 =
      h_mat[0] * (h_mat[4] * h_mat[8] - h_mat[5] * h_mat[7]) -
      h_mat[1] * (h_mat[3] * h_mat[8] - h_mat[5] * h_mat[6]) +
      h_mat[2] * (h_mat[3] * h_mat[7] - h_mat[4] * h_mat[6]);
  if (!(std::isfinite(det3) && std::fabs(det3) > 1e-12))
    return 0;
  const double fg_sign = ((det.mirrored ? -det3 : det3) >= 0.0) ? 1.0 : -1.0;

  auto project_uv = [&](double u_norm, double v_norm, double &img_x,
                        double &img_y, double &scale_px) noexcept -> bool {
    const double den = h_mat[6] * u_norm + h_mat[7] * v_norm + h_mat[8];
    if (!(fg_sign * den > 1e-5 && std::isfinite(den)))
      return false;
    const double px = (h_mat[0] * u_norm + h_mat[1] * v_norm + h_mat[2]) / den;
    const double py = (h_mat[3] * u_norm + h_mat[4] * v_norm + h_mat[5]) / den;
    distort_px(px, py, img_x, img_y);
    const double inv_abs_den = 1.0 / std::abs(den);
    const double jx = std::hypot(h_mat[0] - px * h_mat[6], h_mat[3] - py * h_mat[6]) * inv_abs_den;
    const double jy = std::hypot(h_mat[1] - px * h_mat[7], h_mat[4] - py * h_mat[7]) * inv_abs_den;
    scale_px = 0.5 * (jx + jy);
    return std::isfinite(img_x) && std::isfinite(img_y);
  };

  auto extract_spot_distorted = [&](double un, double vn, double rad_px,
                                    double dark_fl, double min_nm,
                                    double &out_u, double &out_v) noexcept -> bool {
    double up = 0, vp = 0, sc_px = 0;
    if (!project_uv(un, vn, up, vp, sc_px))
      return false;
    const double r = std::max(2.2, rad_px);
    if (up < r + 1.0 || vp < r + 1.0 || up > w - 2.0 - r || vp > h - 2.0 - r)
      return false;
    const int x0 = std::max(0, int(std::floor(up - 1.3 * r)));
    const int x1 = std::min(w - 1, int(std::ceil(up + 1.3 * r)));
    const int y0 = std::max(0, int(std::floor(vp - 1.3 * r)));
    const int y1 = std::min(h - 1, int(std::ceil(vp + 1.3 * r)));
    const double r2 = r * r;
    double bsum = 0.0;
    int bcnt = 0;
    for (int y = y0; y <= y1; ++y) {
      const uint8_t *grow = gray + ptrdiff_t(y) * stride;
      for (int x = x0; x <= x1; ++x) {
        const double d2 = ((x - up) * (x - up) + (y - vp) * (y - vp)) / r2;
        if (d2 >= 0.7225 && d2 <= 1.6384) {
          const double val = double(grow[x]) * (1.0 / 255.0);
          bsum += inv ? (1.0 - val) : val;
          ++bcnt;
        }
      }
    }
    if (bcnt < 4)
      return false;
    const double local_bg = bsum / bcnt;
    double sw = 0.0, sdx = 0.0, sdy = 0.0;
    for (int y = y0; y <= y1; ++y) {
      const uint8_t *grow = gray + ptrdiff_t(y) * stride;
      for (int x = x0; x <= x1; ++x) {
        const double d2 = ((x - up) * (x - up) + (y - vp) * (y - vp)) / r2;
        if (d2 >= 1.0)
          continue;
        const double val = double(grow[x]) * (1.0 / 255.0);
        const double hp = local_bg - (inv ? (1.0 - val) : val);
        if (hp <= dark_fl)
          continue;
        const double wt = (hp - dark_fl) * taper_cos((1.0 - std::sqrt(d2)) * 4.0);
        sw += wt;
        sdx += wt * (x - up);
        sdy += wt * (y - vp);
      }
    }
    if (!(sw >= min_nm))
      return false;
    out_u = up + sdx / sw;
    out_v = vp + sdy / sw;
    return true;
  };

  auto extract_feature = [&](double un, double vn, double r_disk_u,
                             double r_iso_u, double fallback_r, double dark_fl,
                             double min_nm, double &out_u,
                             double &out_v) noexcept -> bool {
    if (can_homog)
      return extract_spot_pole_polar(gray, w, h, stride, inv, h_mat, fg_sign,
                                     un, vn, r_disk_u, r_iso_u, dark_fl, min_nm,
                                     out_u, out_v);
    return extract_spot_distorted(un, vn, fallback_r, dark_fl, min_nm, out_u,
                                  out_v);
  };

  int count = 0;
  if (det.tier <= 1) {
    for (int j = 0; j < kNumRings && count < cap; ++j) {
      const double ur = kRingUR[j];
      const double rp = 0.038 * ur, rd = 0.034 * ur;
      for (int k = 0; k < 18 && count < cap; ++k) {
        const double un = kPrim18Pos[j][k][0], vn = kPrim18Pos[j][k][1];
        double up = 0, vp = 0, pad_px = 0;
        if (!project_uv(un, vn, up, vp, pad_px))
          continue;
        const double s = ur * pad_px;
        if (s <= 12.0 || s >= 650.0)
          continue;
        double um = 0, vm = 0;
        if (extract_feature(un, vn, rp, 0.082 * ur, 0.082 * s + 1.2, 0.048,
                            0.08 * s * s * 0.0008, um, vm)) {
          out[count++] = {mir_sign * un * cfg.side_m, vn * cfg.side_m, um, vm};
        }
        if (count >= cap)
          break;
        const int b = (k + 3 * j) % 9;
        const uint8_t slot = kAlg.id_cw[det.id & 0xFFF][b] ^ kAlg.ring_wh[j][k];
        const double dun = kRingSlotPos[j][k][slot][0], dvn = kRingSlotPos[j][k][slot][1];
        if (extract_feature(dun, dvn, rd, 0.072 * ur, 0.072 * s + 1.2, 0.048,
                            0.08 * s * s * 0.0007, um, vm)) {
          out[count++] = {mir_sign * dun * cfg.side_m, dvn * cfg.side_m, um, vm};
        }
      }
    }

    // Fallback for tiny far cards (26-45 px) where rings are sub-Nyquist: extract subpixel outer-border transitions
    if (count < 8) {
      for (int side = 0; side < 4 && count < cap; ++side) {
        for (int s = 0; s < 5 && count < cap; ++s) {
          const double t = -0.32 + 0.16 * s;
          const double u_ed = (side == 0) ? t : (side == 1 ? 0.496 : (side == 2 ? -t : -0.496));
          const double v_ed = (side == 0) ? -0.496 : (side == 1 ? t : (side == 2 ? 0.496 : -t));
          const double du = (side == 1) ? 0.040 : (side == 3 ? -0.040 : 0.0);
          const double dv = (side == 2) ? 0.040 : (side == 0 ? -0.040 : 0.0);
          double x_in = 0, y_in = 0, x_out = 0, y_out = 0, sc1 = 0, sc2 = 0;
          if (!project_uv(u_ed - du, v_ed - dv, x_in, y_in, sc1) ||
              !project_uv(u_ed + du, v_ed + dv, x_out, y_out, sc2))
            continue;
          if (x_in < 2 || y_in < 2 || x_in > w - 3 || y_in > h - 3 ||
              x_out < 2 || y_out < 2 || x_out > w - 3 || y_out > h - 3)
            continue;
          auto samp = [&](double x, double y) noexcept -> double {
            const int ix = std::clamp(int(x), 0, w - 2), iy = std::clamp(int(y), 0, h - 2);
            const double fx = clampd(x - ix, 0.0, 1.0), fy = clampd(y - iy, 0.0, 1.0);
            const uint8_t *r0 = gray + ptrdiff_t(iy) * stride + ix;
            const uint8_t *r1 = r0 + stride;
            const double g = (1.0 - fy) * ((1.0 - fx) * r0[0] + fx * r0[1]) +
                             fy * ((1.0 - fx) * r1[0] + fx * r1[1]);
            return inv ? (255.0 - g) : g;
          };
          double prof[9];
          for (int k = 0; k <= 8; ++k) {
            const double a = k * 0.125;
            prof[k] = samp(x_in + a * (x_out - x_in), y_in + a * (y_out - y_in));
          }
          if (prof[8] - prof[0] < 18.0)
            continue;
          const double thr = 0.5 * (prof[0] + prof[8]);
          for (int k = 0; k < 8; ++k) {
            if (prof[k] <= thr && prof[k + 1] >= thr) {
              const double a = (k + (thr - prof[k]) / std::max(1e-3, prof[k + 1] - prof[k])) * 0.125;
              out[count++] = {mir_sign * u_ed * cfg.side_m, v_ed * cfg.side_m,
                              x_in + a * (x_out - x_in),
                              y_in + a * (y_out - y_in)};
              break;
            }
          }
        }
      }
    }
  } else {
    const int max_tier =
        (2.0 * kV21AddrDiscR * kV21TierFPitchU * (cfg.side_m * 1000.0) >= 0.10 ||
         det.tier >= 3)
            ? 2
            : 1;
    for (int tier = 0; tier < max_tier && count < cap; ++tier) {
      const int Nc = (tier == 0) ? 64 : 256;
      const double uP = (tier == 0) ? kV21TierMPitchU : kV21TierFPitchU;
      const double r_max = (tier == 0) ? kV21TierMRadMaxU : kV21TierFRadMaxU;
      const double r_disk_u = kV21BullDebiasR * uP;
      const double r_iso_u = 0.215 * uP;
      for (int iy = 0; iy < Nc && count < cap; ++iy) {
        const double vn = (double(iy) + 0.5 - 0.5 * Nc) * uP;
        for (int ix = 0; ix < Nc && count < cap; ++ix) {
          const double un = (double(ix) + 0.5 - 0.5 * Nc) * uP;
          if (std::hypot(un, vn) + 0.47 * uP > r_max)
            continue;
          double up = 0, vp = 0, pad_px = 0;
          if (!project_uv(un, vn, up, vp, pad_px))
            continue;
          if (up < 2.0 || vp < 2.0 || up > w - 3.0 || vp > h - 3.0)
            continue;
          const double s_cell = uP * pad_px;
          if (s_cell < 6.0 || s_cell > 280.0)
            continue;
          if (tier == 1 && tier_f_cell_punctured(det.id, ix, iy, un, vn))
            continue;
          double um = 0, vm = 0;
          if (extract_feature(un, vn, r_disk_u, r_iso_u,
                              std::max(2.2, 0.215 * s_cell + 1.1), 0.040, 0.032,
                              um, vm)) {
            out[count++] = {mir_sign * un * cfg.side_m, vn * cfg.side_m, um, vm};
          }
        }
      }
    }
  }
  return count;
}

} // namespace caracal
