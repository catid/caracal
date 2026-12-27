#pragma once
#include "internal.hpp"
namespace caracal::geo {
using Cam = caracal_camera_t;
using Point = caracal_point_t;
using View = caracal_view_t;
using Opt = caracal_pose_options_t;
using Tf = caracal_transform_t;
using Ws = caracal_workspace_t;
using Pose = caracal_pose_t;
constexpr double bad = 1e60;
struct Vec {
  double x, y, z;
  CARACAL_INLINE double &operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
  CARACAL_INLINE Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
  CARACAL_INLINE Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
  CARACAL_INLINE Vec operator*(double k) const { return {x * k, y * k, z * k}; }
  CARACAL_INLINE double dot(Vec b) const { return x * b.x + y * b.y + z * b.z; }
  CARACAL_INLINE Vec cross(Vec b) const {
    return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x};
  }
  CARACAL_INLINE double sq() const { return dot(*this); }
  CARACAL_INLINE double len() const { return sqrt(sq()); }
  CARACAL_INLINE Vec unit() const { return *this * (1 / max(1e-18, len())); }
};
inline Vec vec(const double *a) { return {a[0], a[1], a[2]}; }
// Column vectors. Exponential increments rotate the object axes around
// the object's origin. Translation increments are in camera coordinates.
struct Rot {
  Vec a{1, 0, 0}, b{0, 1, 0}, c{0, 0, 1};
  CARACAL_INLINE Vec operator*(Vec v) const { return a * v.x + b * v.y + c * v.z; }
  CARACAL_INLINE Rot operator*(Rot r) const { return {*this * r.a, *this * r.b, *this * r.c}; }
  CARACAL_INLINE Rot tr() const { return {{a.x, b.x, c.x}, {a.y, b.y, c.y}, {a.z, b.z, c.z}}; }
  CARACAL_INLINE bool valid() const {
    return abs(a.sq() - 1) < 1e-5 && abs(b.sq() - 1) < 1e-5 &&
           abs(a.dot(b)) < 1e-5 && (a.cross(b) - c).sq() < 1e-10;
  }
};
static inline Rot axes(Vec x, Vec y) {
  Vec z = x.cross(y).unit();
  return {x.unit(), z.cross(x.unit()), z};
}
static inline Rot rodrigues(Vec w, double a, double b) {
  auto f = [&](Vec x) {
    Vec y = w.cross(x);
    return x + y * a + w.cross(y) * b;
  };
  return {f({1, 0, 0}), f({0, 1, 0}), f({0, 0, 1})};
}
Rot expR(Vec w);
static inline Vec logR(Rot r) {
  Vec s = {r.b.z - r.c.y, r.c.x - r.a.z, r.a.y - r.b.x};
  double d = r.a.x + r.b.y + r.c.z - 1, t = atan2(s.len(), d);
  if (t < 1e-8)
    return s * .5;
  if (t > pi - 1e-5) {
    Vec a = r.a + Vec{1, 0, 0}, b = r.b + Vec{0, 1, 0}, c = r.c + Vec{0, 0, 1};
    if (b.sq() > a.sq())
      a = b;
    if (c.sq() > a.sq())
      a = c;
    return a.unit() * (s.dot(a) < 0 ? -t : t);
  }
  return s.unit() * t;
}
struct T {
  Rot r{};
  Vec t{};
  CARACAL_INLINE Vec operator*(Vec v) const { return r * v + t; }
  CARACAL_INLINE T operator*(T b) const { return {r * b.r, *this * b.t}; }
  CARACAL_INLINE T inv() const { return {r.tr(), r.tr() * (t * (-1))}; }
  CARACAL_INLINE T plus(const double *d) const { return {expR(vec(d)) * r, t + vec(d + 3)}; }
  CARACAL_INLINE bool valid() const { return r.valid() && t.sq() < 1e14; }
  CARACAL_INLINE Tf save() const {
    return {{r.a.x, r.b.x, r.c.x, r.a.y, r.b.y, r.c.y, r.a.z, r.b.z, r.c.z},
            {t.x, t.y, t.z}};
  }
};
inline T load(const double *r, const double *t) {
  return {Rot{vec(r), vec(r + 3), vec(r + 6)}.tr(), vec(t)};
}
inline T load(const Tf &f) { return load(f.rotation, f.translation); }
inline Vec obj(Point p) { return {p.obj_x, p.obj_y, 0}; }
inline P img(Point p) { return {p.img_x, p.img_y}; }
static inline bool good(View v, int minpts = 4) {
  if (!v.points || v.count < minpts || v.count > 65536)
    return false;
  for (int i = 0; i < v.count; i++)
    if (!(obj(v.points[i]).sq() < 1e12 && img(v.points[i]).sq() < 1e16))
      return false;
  return true;
}
static inline bool camera(const Cam &c) {
  if (c.abi_version != 1 || c.struct_size != sizeof(Cam))
    return false;
  double u, v;
  return caracal_undistort_point(&c, c.cx, c.cy, &u, &v) == CARACAL_OK;
}
static inline bool options(const Opt &o) {
  return (o.has_prior_pose == 0 ||
          (o.has_prior_pose == 1 &&
           load(o.prior_rotation, o.prior_translation).valid())) &&
         o.sigma_px >= 0 && o.sigma_px < 1e4 && o.readout_time_s >= 0 &&
         o.readout_time_s <= 1 &&
         (!o.readout_time_s ||
          (o.image_height > 0 && vec(o.ang_vel_rad_s).sq() < 1e8 &&
           vec(o.lin_vel_m_s).sq() < 1e10));
}
inline unsigned char *aligned(Ws ws) {
  return reinterpret_cast<unsigned char *>((uintptr_t(ws.data) + 63) &
                                           ~uintptr_t(63));
}
inline double sigma(const Opt &o) { return o.sigma_px ? o.sigma_px : .25; }
P project(const Cam &, P);
inline P pixel(const Cam &c, Vec q) {
  if (!(q.z > 1e-9))
    return {bad, bad};
  return project(c, {q.x / q.z, q.y / q.z});
}
inline P unproject(const Cam &c, P p) {
  if (c.model && caracal_undistort_point(&c, p.x, p.y, &p.x, &p.y))
    return {bad, bad};
  return {(p.x - c.cx) / c.fx, (p.y - c.cy) / c.fy};
}
// Small symmetric normal blocks. Diagonal scaling makes the rank test
// invariant to parameter units. Covariances always use lambda == 0.
namespace {
template <int N> struct Block {
  double a[N][N]{}, b[N]{};
  void add(const double *j, double y, double w = 1) {
    for (int i = 0; i < N; i++) {
      b[i] += w * j[i] * y;
      for (int k = 0; k < N; k++)
        a[i][k] += w * j[i] * j[k];
    }
  }
  bool inverse(double (&out)[N][N], double lambda = 0, int n = N) const {
    double l[N][N]{}, s[N];
    for (int i = 0; i < n; i++) {
      if (!(a[i][i] > 0 && a[i][i] < bad))
        return false;
      s[i] = 1 / sqrt(a[i][i]);
      for (int k = 0; k <= i; k++) {
        double v = a[i][k] * s[i] * s[k];
        for (int h = 0; h < k; h++)
          v -= l[i][h] * l[k][h];
        if (i == k) {
          if (!(v + lambda > 1e-12))
            return false;
          l[i][i] = sqrt(v + lambda);
        } else
          l[i][k] = v / l[k][k];
      }
    }
    for (int j = 0; j < n; j++) {
      for (int i = 0; i < n; i++) {
        double z = i == j ? s[j] : 0;
        for (int k = 0; k < i; k++)
          z -= l[i][k] * out[k][j];
        out[i][j] = z / l[i][i];
      }
      for (int i = n - 1; i >= 0; i--) {
        double z = out[i][j];
        for (int k = i + 1; k < n; k++)
          z -= l[k][i] * out[k][j];
        out[i][j] = z / l[i][i];
      }
      for (int i = 0; i < n; i++)
        out[i][j] *= s[i];
    }
    return true;
  }
  bool solve(double *x, double lambda = 0, int n = N) const {
    double m[N][N];
    if (!inverse(m, lambda, n))
      return false;
    for (int i = 0; i < n; i++) {
      x[i] = 0;
      for (int j = 0; j < n; j++)
        x[i] += m[i][j] * b[j];
      if (!isfinite(x[i]))
        return false;
    }
    return true;
  }
};
inline bool covariance(const Block<6> &b, double variance, double *out) {
  double a[6][6];
  fill_n(out, 36, 0.);
  if (!b.inverse(a))
    return false;
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      out[6 * i + j] = variance * a[i][j];
  return true;
}
} // namespace
bool homography(View, const Cam *, H &);
bool seeds(View, const Cam &, T &, T &);
void finishPose(const caracal_config_t &, Ws, Image, caracal_detection_t &);
} // namespace caracal::geo
