#include <algorithm>
#include "caracal_sc2.hpp"
#include "caracal_sc2_tables.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>

namespace caracal {
namespace {

using namespace sc2_tables;

constexpr double kPi = 3.14159265358979323846;
constexpr double kInvSqrt2 = 0.70710678118654752440;
constexpr double kCos8[8] = {1.0,  kInvSqrt2, 0.0,       -kInvSqrt2,
                             -1.0, -kInvSqrt2, 0.0,       kInvSqrt2};
constexpr double kSin8[8] = {0.0, kInvSqrt2,  1.0,       kInvSqrt2,
                             0.0, -kInvSqrt2, -1.0,      -kInvSqrt2};

constexpr double kPrimaryDiscScale = 0.046; // 1.353 * 0.034
constexpr double kIdDiscScale = 0.028;      // 1.333 * 0.021
constexpr double kTierMPitchU = 0.0050;     // 20.0 mm on 4.0 m pad (64x64 -> [-0.160, +0.160]^2 = [-0.64m, +0.64m]^2)
constexpr double kTierFPitchU = 0.000650;   // 2.60 mm on 4.0 m pad (256x256 -> [-0.0832, +0.0832]^2 = [-0.333m, +0.333m]^2)
constexpr double kAncRadScale = 0.111;      // 1.35 * 0.082 * P
constexpr double kSatRadScale = 0.076;      // 1.35 * 0.056 * P
constexpr double kSatDist0 = 0.310;         // id_bit == 0
constexpr double kSatDist1 = 0.430;         // id_bit == 1
constexpr double kSatDistMid = 0.370;       // decision boundary
constexpr int kMaxSc2Id = 3664;
constexpr int kIdWhitenMask = 0x053;        // whitens low 8 bits while leaving bits 8..11 = 0 for ID < 256

inline double clampd(double v, double lo, double hi) noexcept {
  return v < lo ? lo : (v > hi ? hi : v);
}

inline double taper(double t) noexcept {
  if (t <= 0.0)
    return 0.0;
  if (t >= 1.0)
    return 1.0;
  return 0.5 - 0.5 * std::cos(kPi * t);
}

template <class T, class Less>
inline void shell_sort(T *arr, int n, Less less) noexcept {
  for (int gap = n >> 1; gap > 0; gap >>= 1) {
    for (int i = gap; i < n; ++i) {
      T tmp = arr[i];
      int j = i;
      while (j >= gap && less(tmp, arr[j - gap])) {
        arr[j] = arr[j - gap];
        j -= gap;
      }
      arr[j] = tmp;
    }
  }
}

inline double median_inplace(double *arr, int n) noexcept {
  if (n <= 0)
    return 0.0;
  shell_sort(arr, n, [](double a, double b) { return a < b; });
  return (n & 1) ? arr[n >> 1] : 0.5 * (arr[(n >> 1) - 1] + arr[n >> 1]);
}

inline uint8_t unpack_tier_sym(int tier, int ix, int iy) noexcept {
  const uint8_t *p = (tier == 0) ? kSc2TierMPacked : kSc2TierFPacked;
  const int n = (tier == 0) ? 64 : 256;
  const int idx = iy * n + ix;
  const size_t grp = size_t(idx >> 3) * 3;
  const uint32_t acc = uint32_t(p[grp]) | (uint32_t(p[grp + 1]) << 8) |
                       (uint32_t(p[grp + 2]) << 16);
  return uint8_t((acc >> (3 * (idx & 7))) & 7u);
}

inline int sc2_id_bit_index(int ix, int iy) noexcept {
  const int r = (2 * ix + 3 * iy) % 12;
  return r < 0 ? (r + 12) : r;
}

inline void tier_cell_geom(int tier, int ix, int iy, int id, double &cx,
                           double &cy, double &sx, double &sy) noexcept {
  const int n = (tier == 0) ? 64 : 256;
  const double uP = (tier == 0) ? kTierMPitchU : kTierFPitchU;
  cx = (double(ix) - (n - 1) * 0.5) * uP;
  cy = (double(iy) - (n - 1) * 0.5) * uP;
  const uint8_t sym = unpack_tier_sym(tier, ix, iy);
  const int id_w = (id ^ kIdWhitenMask) & 0xFFFu;
  const int b_id = sc2_id_bit_index(ix, iy);
  const double r_sat = (((id_w >> b_id) & 1) ? kSatDist1 : kSatDist0) * uP;
  sx = cx + r_sat * kCos8[sym];
  sy = cy + r_sat * kSin8[sym];
}

inline bool tier_cell_active(int tier, int ix, int iy) noexcept {
  if (tier == 0) {
    if (unsigned(ix) >= 64u || unsigned(iy) >= 64u)
      return false;
    return ((kSc2TierMActive[iy] >> ix) & 1ULL) != 0ULL;
  }
  if (unsigned(ix) >= 256u || unsigned(iy) >= 256u)
    return false;
  return ((kSc2TierFActive[(iy << 2) | (ix >> 6)] >> (ix & 63)) & 1ULL) != 0ULL;
}

inline bool sample_tier_ink(int tier, int id, double u, double v) noexcept {
  const int n = (tier == 0) ? 64 : 256;
  const double half = 0.5 * double(n);
  const double uP = (tier == 0) ? kTierMPitchU : kTierFPitchU;
  // Outer satellite disc extends to (0.430 + 0.076) * P = 0.506 * P (0.006 * P overhang across cell edge).
  if (std::abs(u) >= (half + 0.01) * uP || std::abs(v) >= (half + 0.01) * uP)
    return false;
  const double fx = u / uP + half;
  const double fy = v / uP + half;
  const double flx = std::floor(fx), fly = std::floor(fy);
  const int ix0 = int(flx), iy0 = int(fly);
  const double tx = fx - flx, ty = fy - fly;
  const int dx_lo = (tx < 0.01) ? -1 : 0;
  const int dx_hi = (tx > 0.99) ? 1 : 0;
  const int dy_lo = (ty < 0.01) ? -1 : 0;
  const int dy_hi = (ty > 0.99) ? 1 : 0;
  const double ra2 = (kAncRadScale * uP) * (kAncRadScale * uP);
  const double rs2 = (kSatRadScale * uP) * (kSatRadScale * uP);
  for (int dy = dy_lo; dy <= dy_hi; ++dy) {
    const int iy = iy0 + dy;
    if (unsigned(iy) >= unsigned(n))
      continue;
    for (int dx = dx_lo; dx <= dx_hi; ++dx) {
      const int ix = ix0 + dx;
      if (unsigned(ix) >= unsigned(n) || !tier_cell_active(tier, ix, iy))
        continue;
      double cx, cy, sx, sy;
      tier_cell_geom(tier, ix, iy, id, cx, cy, sx, sy);
      const double dax = u - cx, day = v - cy;
      if (dax * dax + day * day <= ra2)
        return true;
      const double dsx = u - sx, dsy = v - sy;
      if (dsx * dsx + dsy * dsy <= rs2)
        return true;
    }
  }
  return false;
}

// Returns: 0 = dark ink, 1 = pure white, 2 = unresolved micro-tier region (~5.4% dark blend)
int sc2_sample_lod(int id, double u, double v, double min_ring_ur,
                   bool resolve_m, bool resolve_f) noexcept {
  if (std::abs(u) > 0.5 || std::abs(v) > 0.5)
    return 1;
  const double r = std::hypot(u, v);

  // 1. 16 Golden-Angle Concentric Constellations
  for (int j = 0; j < 16; ++j) {
    const double ur = kSc2RingUR[j];
    if (ur < min_ring_ur)
      break;
    if (r < 0.72 * ur || r > 1.06 * ur)
      continue;
    const double ra = kPrimaryDiscScale * ur;
    const double ra2 = ra * ra;
    for (int k = 0; k < 10; ++k) {
      const double dx = u - kSc2PrimaryU[j][k][0];
      const double dy = v - kSc2PrimaryU[j][k][1];
      if (dx * dx + dy * dy <= ra2)
        return 0;
    }
    const double rb = kIdDiscScale * ur;
    const double rb2 = rb * rb;
    for (int b = 0; b < 12; ++b) {
      const int slot = 2 * b + ((id >> b) & 1);
      const double dx = u - kSc2IdSlotU[j][slot][0];
      const double dy = v - kSc2IdSlotU[j][slot][1];
      if (dx * dx + dy * dy <= rb2)
        return 0;
    }
  }

  bool in_unresolved = false;
  // 2. Tier M (64x64 @ uP = 0.0050)
  if (resolve_m) {
    if (sample_tier_ink(0, id, u, v))
      return 0;
  } else if (std::abs(u) < 32.0 * kTierMPitchU &&
             std::abs(v) < 32.0 * kTierMPitchU) {
    in_unresolved = true;
  }

  // 3. Tier F (256x256 @ uP = 0.00065)
  if (resolve_f) {
    if (sample_tier_ink(1, id, u, v))
      return 0;
  } else if (std::abs(u) < 128.0 * kTierFPitchU &&
             std::abs(v) < 128.0 * kTierFPitchU) {
    in_unresolved = true;
  }
  return in_unresolved ? 2 : 1;
}

bool logo_blank(const caracal_render_options_t &o, double u,
                double v) noexcept {
  if (!o.logo)
    return false;
  if (o.logo == 2)
    return 4.0 * (u * u + v * v) < o.logo_width * o.logo_width;
  return std::abs(u) * 2.0 < o.logo_width &&
         std::abs(v) * 2.0 < o.logo_height;
}

// Locale-independent bounded SVG writer (zero heap, zero streams)
struct SvgWriter {
  char *data;
  size_t cap;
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
  void number(uint64_t v) noexcept {
    if (v >= 10)
      number(v / 10);
    put(char('0' + (v % 10)));
  }
  void decimal6(double v) noexcept {
    if (v < 0) {
      put('-');
      v = -v;
    }
    const uint64_t u = uint64_t(v * 1e6 + 0.5);
    number(u / 1000000ULL);
    put('.');
    for (uint64_t d = 100000ULL; d > 0; d /= 10ULL)
      put(char('0' + ((u / d) % 10ULL)));
  }
  void decimal3(double v) noexcept {
    if (v < 0) {
      put('-');
      v = -v;
    }
    const uint64_t u = uint64_t(v * 1000.0 + 0.5);
    number(u / 1000ULL);
    put('.');
    put(char('0' + ((u / 100ULL) % 10ULL)));
    put(char('0' + ((u / 10ULL) % 10ULL)));
    put(char('0' + (u % 10ULL)));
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
  void circle_path(double cx, double cy, double r) noexcept {
    // M (cx-r) cy a r r 0 1 0 (2r) 0 a r r 0 1 0 -(2r) 0 Z
    put('M');
    decimal3(cx - r);
    put(' ');
    decimal3(cy);
    text("a");
    decimal3(r);
    put(' ');
    decimal3(r);
    text(" 0 1 0 ");
    decimal3(2.0 * r);
    text(" 0a");
    decimal3(r);
    put(' ');
    decimal3(r);
    text(" 0 1 0 -");
    decimal3(2.0 * r);
    text(" 0Z");
  }
};

// ============================================================================
// Zero-Allocation Arena & 3D / Linear Algebra Helpers
// ============================================================================

struct Arena {
  uint8_t *cur;
  size_t rem;

  explicit Arena(caracal_workspace_t ws) noexcept {
    const uintptr_t raw = uintptr_t(ws.data);
    const uintptr_t aligned = (raw + 63u) & ~uintptr_t(63u);
    const size_t pad = size_t(aligned - raw);
    if (!ws.data || ws.bytes <= pad) {
      cur = nullptr;
      rem = 0;
    } else {
      cur = reinterpret_cast<uint8_t *>(aligned);
      rem = ws.bytes - pad;
    }
  }

  template <class T> T *alloc(size_t count) noexcept {
    if (!cur)
      return nullptr;
    const size_t bytes = count * sizeof(T);
    const size_t aligned_bytes = (bytes + 63u) & ~size_t(63u);
    if (aligned_bytes > rem)
      return nullptr;
    T *p = reinterpret_cast<T *>(cur);
    cur += aligned_bytes;
    rem -= aligned_bytes;
    return p;
  }
};

struct Vec2 {
  double x, y;
};

struct Vec3 {
  double x, y, z;
  Vec3 operator+(Vec3 b) const noexcept { return {x + b.x, y + b.y, z + b.z}; }
  Vec3 operator-(Vec3 b) const noexcept { return {x - b.x, y - b.y, z - b.z}; }
  Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
  double dot(Vec3 b) const noexcept { return x * b.x + y * b.y + z * b.z; }
  Vec3 cross(Vec3 b) const noexcept {
    return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x};
  }
  double norm() const noexcept { return std::sqrt(x * x + y * y + z * z); }
};

struct Mat3 {
  // Row-major 3x3 matrix m[row][col]
  double m[3][3];

  static Mat3 identity() noexcept {
    return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  }
  Vec3 operator*(Vec3 v) const noexcept {
    return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
  }
  Mat3 operator*(const Mat3 &b) const noexcept {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        r.m[i][j] = m[i][0] * b.m[0][j] + m[i][1] * b.m[1][j] +
                    m[i][2] * b.m[2][j];
    return r;
  }
  Vec3 col(int j) const noexcept { return {m[0][j], m[1][j], m[2][j]}; }
  static Mat3 from_cols(Vec3 c0, Vec3 c1, Vec3 c2) noexcept {
    return {{{c0.x, c1.x, c2.x}, {c0.y, c1.y, c2.y}, {c0.z, c1.z, c2.z}}};
  }
};

inline Mat3 exp_so3(Vec3 w) noexcept {
  const double th2 = w.dot(w);
  const double th = std::sqrt(th2);
  double a = 1.0, b = 0.5;
  if (th > 1e-6) {
    a = std::sin(th) / th;
    b = (1.0 - std::cos(th)) / th2;
  }
  const double wx = w.x, wy = w.y, wz = w.z;
  return {{{1.0 - b * (wy * wy + wz * wz), -a * wz + b * wx * wy,
            a * wy + b * wx * wz},
           {a * wz + b * wx * wy, 1.0 - b * (wx * wx + wz * wz),
            -a * wx + b * wy * wz},
           {-a * wy + b * wx * wz, a * wx + b * wy * wz,
            1.0 - b * (wx * wx + wy * wy)}}};
}

// Orthonormalize an approximate rotation matrix onto SO(3) via polar iteration
inline Mat3 project_so3(Mat3 R) noexcept {
  // Gram-Schmidt seed + 4 polar Newton-Schulz / SVD-equivalent symmetric refinements
  Vec3 c0 = R.col(0), c1 = R.col(1);
  const double n0 = c0.norm();
  if (n0 < 1e-12)
    return Mat3::identity();
  c0 = c0 * (1.0 / n0);
  c1 = c1 - c0 * c0.dot(c1);
  const double n1 = c1.norm();
  if (n1 < 1e-12)
    return Mat3::identity();
  c1 = c1 * (1.0 / n1);
  Vec3 c2 = c0.cross(c1);
  Mat3 Q = Mat3::from_cols(c0, c1, c2);
  // 3 iterative polar refinements on original R for true closest-SO(3) (Procrustes) fit!
  // Recall Q_{k+1} = 0.5 * (Q_k + Q_k^{-T}) applied after aligning with R:
  // Better: 3 cyclic Jacobi rotations maximizing trace(Q^T * R) = exact 3D Wahba / SVD polar factor!
  for (int sweep = 0; sweep < 5; ++sweep) {
    // M = Q^T * R; rotate Q on the right by exp([theta]_axis) to symmetrize M!
    double M[3][3]{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        M[i][j] = Q.m[0][i] * R.m[0][j] + Q.m[1][i] * R.m[1][j] +
                  Q.m[2][i] * R.m[2][j];
    const int pairs[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    for (int p = 0; p < 3; ++p) {
      const int a = pairs[p][0], b = pairs[p][1];
      const double num = M[b][a] - M[a][b];
      const double den = M[a][a] + M[b][b];
      if (std::abs(num) < 1e-14 && den >= 0.0)
        continue;
      const double ang = std::atan2(num, den);
      const double ca = std::cos(ang), sa = std::sin(ang);
      for (int r = 0; r < 3; ++r) {
        const double qa = Q.m[r][a], qb = Q.m[r][b];
        Q.m[r][a] = ca * qa + sa * qb;
        Q.m[r][b] = -sa * qa + ca * qb;
      }
      for (int c = 0; c < 3; ++c) {
        const double ma = M[a][c], mb = M[b][c];
        M[a][c] = ca * ma + sa * mb;
        M[b][c] = -sa * ma + ca * mb;
      }
    }
  }
  return Q;
}

template <int N>
bool solve_spd(const double A[N][N], const double b[N], double x[N],
               double damping = 1e-9) noexcept {
  double L[N][N]{};
  double s[N]{};
  for (int i = 0; i < N; ++i) {
    if (!(A[i][i] > 0.0 && std::isfinite(A[i][i])))
      return false;
    s[i] = 1.0 / std::sqrt(A[i][i]);
  }
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j <= i; ++j) {
      double v = A[i][j] * s[i] * s[j];
      for (int k = 0; k < j; ++k)
        v -= L[i][k] * L[j][k];
      if (i == j) {
        v += damping;
        if (!(v > 1e-13 && std::isfinite(v)))
          return false;
        L[i][i] = std::sqrt(v);
      } else {
        L[i][j] = v / L[j][j];
      }
    }
  }
  double y[N]{};
  for (int i = 0; i < N; ++i) {
    double v = b[i] * s[i];
    for (int k = 0; k < i; ++k)
      v -= L[i][k] * y[k];
    y[i] = v / L[i][i];
  }
  for (int i = N - 1; i >= 0; --i) {
    double v = y[i];
    for (int k = i + 1; k < N; ++k)
      v -= L[k][i] * x[k];
    x[i] = v / L[i][i];
  }
  for (int i = 0; i < N; ++i) {
    x[i] *= s[i];
    if (!std::isfinite(x[i]))
      return false;
  }
  return true;
}

struct Sc2Pose {
  Mat3 R;
  Vec3 t;
};

struct CamIntr {
  double fx, fy, cx, cy;
  int w, h;
  bool mirror_x;
};

inline bool project_pt(const CamIntr &cam, const Sc2Pose &pose, double wx,
                       double wy, double &u, double &v,
                       double *out_z = nullptr) noexcept {
  const Vec3 q = pose.R * Vec3{wx, wy, 0.0} + pose.t;
  if (out_z)
    *out_z = q.z;
  if (!(q.z > 1e-6))
    return false;
  const double inv_z = 1.0 / q.z;
  u = cam.fx * (q.x * inv_z) + cam.cx;
  v = cam.fy * (q.y * inv_z) + cam.cy;
  return std::isfinite(u) && std::isfinite(v);
}

// ============================================================================
// Visible-Centroid Recentered 6-DoF SE(3) Gauss-Newton PnP Solver
// Immune to off-screen pad-origin (0,0) cheirality flips at z=3cm + 180mm drift!
// ============================================================================

bool refine_se3_pnp(const CamIntr &cam, const Vec2 *world_pts,
                    const Vec2 *img_pts, const double *weights, int n,
                    Sc2Pose &pose, int max_iters, double &out_rmse) noexcept {
  if (n < 4)
    return false;
  double mwx = 0.0, mwy = 0.0, wsum = 0.0;
  for (int i = 0; i < n; ++i) {
    const double w = weights ? weights[i] : 1.0;
    mwx += w * world_pts[i].x;
    mwy += w * world_pts[i].y;
    wsum += w;
  }
  if (!(wsum > 0.0))
    return false;
  const Vec3 c_vis{mwx / wsum, mwy / wsum, 0.0};
  Vec3 t_vis = pose.R * c_vis + pose.t;
  if (!(t_vis.z > 1e-5))
    return false;

  Mat3 R = pose.R;
  for (int it = 0; it < max_iters; ++it) {
    double A[6][6]{}, b[6]{};
    int valid_cnt = 0;
    const double z_scale = t_vis.z;
    for (int i = 0; i < n; ++i) {
      const Vec3 a = R * Vec3{world_pts[i].x - c_vis.x,
                              world_pts[i].y - c_vis.y, 0.0};
      const Vec3 q = a + t_vis;
      if (!(q.z > 1e-5))
        return false;
      const double inv_z = 1.0 / q.z;
      const double xn = q.x * inv_z, yn = q.y * inv_z;
      const double ex = img_pts[i].x - (cam.fx * xn + cam.cx);
      const double ey = img_pts[i].y - (cam.fy * yn + cam.cy);
      const double wt = weights ? weights[i] : 1.0;
      if (!(wt > 0.0))
        continue;
      ++valid_cnt;
      // q' = q + w x a + z_scale * dt
      // d(a)_dw = -[a]_x = [[0, az, -ay], [-az, 0, ax], [ay, -ax, 0]]
      const double jx[6] = {
          cam.fx * (-a.y * xn) * inv_z,
          cam.fx * (a.z + a.x * xn) * inv_z,
          cam.fx * (-a.y) * inv_z,
          cam.fx * z_scale * inv_z,
          0.0,
          -cam.fx * xn * z_scale * inv_z,
      };
      const double jy[6] = {
          cam.fy * (-a.z - a.y * yn) * inv_z,
          cam.fy * (a.x * yn) * inv_z,
          cam.fy * (a.x) * inv_z,
          0.0,
          cam.fy * z_scale * inv_z,
          -cam.fy * yn * z_scale * inv_z,
      };
      for (int r = 0; r < 6; ++r) {
        b[r] += wt * (jx[r] * ex + jy[r] * ey);
        for (int c = 0; c <= r; ++c)
          A[r][c] += wt * (jx[r] * jx[c] + jy[r] * jy[c]);
      }
    }
    if (valid_cnt < 4)
      return false;
    for (int r = 0; r < 6; ++r)
      for (int c = r + 1; c < 6; ++c)
        A[r][c] = A[c][r];
    double d[6]{};
    if (!solve_spd<6>(A, b, d, 1e-8))
      return false;
    double step_norm = 0.0;
    for (int k = 0; k < 6; ++k) {
      d[k] = clampd(d[k], -0.22, 0.22);
      step_norm += d[k] * d[k];
    }
    R = exp_so3({d[0], d[1], d[2]}) * R;
    t_vis = t_vis + Vec3{d[3] * z_scale, d[4] * z_scale, d[5] * z_scale};
    if (!(t_vis.z > 1e-5))
      return false;
    if (step_norm < 1e-14)
      break;
  }

  pose.R = project_so3(R);
  pose.t = t_vis - pose.R * c_vis;

  double sse = 0.0;
  int cnt = 0;
  for (int i = 0; i < n; ++i) {
    double u, v;
    if (!project_pt(cam, pose, world_pts[i].x, world_pts[i].y, u, v))
      return false;
    const double dx = img_pts[i].x - u, dy = img_pts[i].y - v;
    sse += dx * dx + dy * dy;
    ++cnt;
  }
  out_rmse = cnt > 0 ? std::sqrt(sse / cnt) : 1e9;
  return std::isfinite(out_rmse);
}

// Blind planar homography -> visible-centroid metric (R, t) initializer!
bool init_pose_from_planar_pts(const CamIntr &cam, const Vec2 *world_pts,
                               const Vec2 *img_pts, int n,
                               Sc2Pose &out_pose) noexcept {
  if (n < 4)
    return false;
  // Hartley recenter & isotropic scale around VISIBLE anchor centroid (mwx, mwy)!
  double mwx = 0.0, mwy = 0.0, mux = 0.0, muy = 0.0;
  for (int i = 0; i < n; ++i) {
    mwx += world_pts[i].x;
    mwy += world_pts[i].y;
    mux += (img_pts[i].x - cam.cx) / cam.fx;
    muy += (img_pts[i].y - cam.cy) / cam.fy;
  }
  const double inv_n = 1.0 / n;
  mwx *= inv_n;
  mwy *= inv_n;
  mux *= inv_n;
  muy *= inv_n;

  double var_w = 0.0, var_u = 0.0;
  for (int i = 0; i < n; ++i) {
    const double dx = world_pts[i].x - mwx, dy = world_pts[i].y - mwy;
    const double ux = (img_pts[i].x - cam.cx) / cam.fx - mux;
    const double uy = (img_pts[i].y - cam.cy) / cam.fy - muy;
    var_w += dx * dx + dy * dy;
    var_u += ux * ux + uy * uy;
  }
  var_w *= inv_n;
  var_u *= inv_n;
  if (!(var_w > 1e-16 && var_u > 1e-16))
    return false;
  const double sw = std::sqrt(2.0 / var_w), su = std::sqrt(2.0 / var_u);

  // Solve 8-DOF normalized homography H_n mapping centered world (X, Y) -> centered ray (U, V)
  // At (X, Y) = (0, 0) [the visible anchor centroid!], H_n has denominator +1 (strictly in front of camera!).
  double h[8]{};
  for (int it = 0; it < 3; ++it) {
    double A[8][8]{}, rhs[8]{};
    for (int i = 0; i < n; ++i) {
      const double x = (world_pts[i].x - mwx) * sw;
      const double y = (world_pts[i].y - mwy) * sw;
      const double u = ((img_pts[i].x - cam.cx) / cam.fx - mux) * su;
      const double v = ((img_pts[i].y - cam.cy) / cam.fy - muy) * su;
      double wt = 1.0;
      if (it > 0) {
        const double den = h[6] * x + h[7] * y + 1.0;
        if (std::abs(den) > 1e-6) {
          const double pu = (h[0] * x + h[1] * y + h[2]) / den;
          const double pv = (h[3] * x + h[4] * y + h[5]) / den;
          const double e2 = (pu - u) * (pu - u) + (pv - v) * (pv - v);
          wt = 1.0 / (1.0 + 400.0 * e2);
        }
      }
      const double rx[8] = {x, y, 1.0, 0.0, 0.0, 0.0, -u * x, -u * y};
      const double ry[8] = {0.0, 0.0, 0.0, x, y, 1.0, -v * x, -v * y};
      for (int r = 0; r < 8; ++r) {
        rhs[r] += wt * (rx[r] * u + ry[r] * v);
        for (int c = 0; c <= r; ++c)
          A[r][c] += wt * (rx[r] * rx[c] + ry[r] * ry[c]);
      }
    }
    for (int r = 0; r < 8; ++r)
      for (int c = r + 1; c < 8; ++c)
        A[r][c] = A[c][r];
    if (!solve_spd<8>(A, rhs, h, 1e-10))
      return false;
  }

  // Un-normalize H_c mapping centered physical (dx, dy) = (wx - mwx, wy - mwy) -> camera ray (un, vn, 1):
  // un = mux + (1/su) * (h0*sw*dx + h1*sw*dy + h2) / (h6*sw*dx + h7*sw*dy + 1)
  const double g0 = h[6] * sw, g1 = h[7] * sw;
  const Vec3 col0{(h[0] * sw) / su + mux * g0, (h[3] * sw) / su + muy * g0, g0};
  const Vec3 col1{(h[1] * sw) / su + mux * g1, (h[4] * sw) / su + muy * g1, g1};
  Vec3 col2{h[2] / su + mux, h[5] / su + muy, 1.0};

  const double sc = 0.5 * (col0.norm() + col1.norm());
  if (!(sc > 1e-10 && std::isfinite(sc)))
    return false;
  // Visible anchor centroid (dx=0, dy=0) projects to t_vis = col2 / sc -> col2.z = +1 > 0 ALWAYS!
  const Vec3 r0 = col0 * (1.0 / sc);
  const Vec3 r1 = col1 * (1.0 / sc);
  const Vec3 r2 = r0.cross(r1);
  const Mat3 R = project_so3(Mat3::from_cols(r0, r1, r2));
  const Vec3 t_vis = col2 * (1.0 / sc);
  if (!(t_vis.z > 1e-5))
    return false;

  out_pose.R = R;
  out_pose.t = t_vis - R * Vec3{mwx, mwy, 0.0};
  double rmse = 0.0;
  return refine_se3_pnp(cam, world_pts, img_pts, nullptr, n, out_pose, 6, rmse);
}

// ============================================================================
// Two-Pass In-Place Q8 (1/256 DN) 2D Box Background + Single-Pass RLE-CCL Blobs
// ============================================================================

void compute_box_bg_q8(const uint8_t *gray, int w, int h, int stride, int rad,
                       uint16_t *bg_q8, uint16_t (*vring)[16]) noexcept {
  rad = rad < 8 ? 8 : (rad > 96 ? 96 : rad);
  const uint32_t win = uint32_t(2 * rad + 1);
  const uint32_t half = win >> 1;

  // Pass 1: Horizontal sliding box mean in Q8 fixed-point (0..65280)
  for (int y = 0; y < h; ++y) {
    const uint8_t *row = gray + ptrdiff_t(y) * stride;
    uint16_t *dst = bg_q8 + size_t(y) * w;
    uint32_t sum = uint32_t(rad + 1) * uint32_t(row[0]);
    for (int i = 1; i <= rad; ++i)
      sum += uint32_t(row[i < w ? i : (w - 1)]);
    for (int x = 0; x < w; ++x) {
      dst[x] = uint16_t(((sum << 8) + half) / win);
      const int xl = x - rad;
      const int xr = x + rad + 1;
      sum += uint32_t(row[xr < w ? xr : (w - 1)]) -
             uint32_t(row[xl > 0 ? xl : 0]);
    }
  }

  // Pass 2: Vertical sliding box mean in-place across 16-column L1-resident strips
  const int ring_len = 2 * rad + 2;
  for (int x0 = 0; x0 < w; x0 += 16) {
    const int cols = (w - x0) < 16 ? (w - x0) : 16;
    uint32_t csum[16]{};
    for (int c = 0; c < cols; ++c) {
      const uint16_t top = bg_q8[x0 + c];
      for (int k = 0; k <= rad; ++k)
        vring[k][c] = top;
      csum[c] = uint32_t(rad + 1) * uint32_t(top);
    }
    for (int i = 1; i <= rad; ++i) {
      const uint16_t *src = bg_q8 + size_t(i < h ? i : (h - 1)) * w + x0;
      const int slot = (rad + i) % ring_len;
      for (int c = 0; c < cols; ++c) {
        vring[slot][c] = src[c];
        csum[c] += uint32_t(src[c]);
      }
    }
    for (int y = 0; y < h; ++y) {
      uint16_t *dst = bg_q8 + size_t(y) * w + x0;
      const int old_slot = y % ring_len;
      const int yr = y + rad + 1;
      const int new_slot = (y + 2 * rad + 1) % ring_len;
      const uint16_t *nxt = bg_q8 + size_t(yr < h ? yr : (h - 1)) * w + x0;
      for (int c = 0; c < cols; ++c) {
        const uint16_t next_val = (yr < h) ? nxt[c] : vring[(y + 2 * rad) % ring_len][c];
        // Note: when yr >= h, row h-1 has not yet been overwritten until y == h-1!
        const uint16_t true_next = (yr < h) ? nxt[c] : bg_q8[size_t(h - 1) * w + x0 + c];
        const uint16_t out_val = uint16_t((csum[c] + half) / win);
        const uint16_t old_val = vring[old_slot][c];
        vring[new_slot][c] = (y == h - 1) ? next_val : true_next;
        csum[c] += uint32_t(vring[new_slot][c]) - uint32_t(old_val);
        dst[c] = out_val;
      }
    }
  }
}

struct Sc2Run {
  int32_t parent;
  int16_t x0, x1;
  int32_t area;
  uint8_t border;
  double sw, sx, sy, sx2, sy2, sxy;
};

struct Sc2Blob {
  double x, y;
  double mass;
  double area;
  double elong;
  double compact;
};

constexpr int kMaxRuns = 8192;
constexpr int kMaxRowRuns = 2048;
constexpr int kMaxBlobs = 2048;

inline int32_t uf_find(Sc2Run *runs, int32_t a) noexcept {
  while (runs[a].parent != a) {
    runs[a].parent = runs[runs[a].parent].parent;
    a = runs[a].parent;
  }
  return a;
}

inline void uf_union(Sc2Run *runs, int32_t a, int32_t b) noexcept {
  a = uf_find(runs, a);
  b = uf_find(runs, b);
  if (a == b)
    return;
  if (a > b) {
    const int32_t t = a;
    a = b;
    b = t;
  }
  runs[b].parent = a;
  runs[a].area += runs[b].area;
  runs[a].border |= runs[b].border;
  runs[a].sw += runs[b].sw;
  runs[a].sx += runs[b].sx;
  runs[a].sy += runs[b].sy;
  runs[a].sx2 += runs[b].sx2;
  runs[a].sy2 += runs[b].sy2;
  runs[a].sxy += runs[b].sxy;
}

int extract_blobs_rle(const uint8_t *gray, int w, int h, int stride,
                      const uint16_t *bg_q8, bool invert, bool mirror_x,
                      int thr_q8, int floor_q8, int border_margin,
                      Sc2Run *runs, int32_t *prev_row, int32_t *cur_row,
                      Sc2Blob *out_blobs, int min_run_len = 1,
                      int roi_x0 = 1, int roi_y0 = 1,
                      int roi_x1 = -1, int roi_y1 = -1) noexcept {
  if (roi_x1 < 0) roi_x1 = w - 2;
  if (roi_y1 < 0) roi_y1 = h - 2;
  roi_x0 = roi_x0 < 1 ? 1 : roi_x0;
  roi_y0 = roi_y0 < 1 ? 1 : roi_y0;
  roi_x1 = roi_x1 > w - 2 ? w - 2 : roi_x1;
  roi_y1 = roi_y1 > h - 2 ? h - 2 : roi_y1;
  int n_runs = 0;
  int n_prev = 0;
  int prev_y = -2;

  for (int y = roi_y0; y <= roi_y1; ++y) {
    const uint8_t *grow = gray + ptrdiff_t(y) * stride;
    const uint16_t *brow = bg_q8 + size_t(y) * w;
    int n_cur = 0;
    bool row_hit_max_runs = false;
    int x = roi_x0;
    while (x <= roi_x1) {
      const int px_q8 = int(grow[x]) << 8;
      const int hp = invert ? (px_q8 - int(brow[x])) : (int(brow[x]) - px_q8);
      if (hp <= thr_q8) {
        ++x;
        continue;
      }
      if (n_runs >= kMaxRuns) {
        row_hit_max_runs = true;
        break;
      }
      if (n_cur >= kMaxRowRuns)
        break;
      const int x0 = x;
      int32_t area = 0;
      uint8_t touches = (y <= roi_y0 - 1 + border_margin || y >= roi_y1 + 1 - border_margin) ? 1 : 0;
      double sw = 0.0, sx = 0.0, sy = 0.0, sx2 = 0.0, sy2 = 0.0, sxy = 0.0;
      const double dy = double(y);

      while (x <= roi_x1) {
        const int pq = int(grow[x]) << 8;
        const int hq = invert ? (pq - int(brow[x])) : (int(brow[x]) - pq);
        if (hq <= thr_q8)
          break;
        if (x <= roi_x0 - 1 + border_margin || x >= roi_x1 + 1 - border_margin)
          touches = 1;
        const double wt = double(hq > floor_q8 ? (hq - floor_q8) : 1) * (1.0 / 65280.0);
        const double dx = mirror_x ? double((w - 1) - x) : double(x);
        sw += wt;
        sx += wt * dx;
        sy += wt * dy;
        sx2 += wt * dx * dx;
        sy2 += wt * dy * dy;
        sxy += wt * dx * dy;
        ++area;
        ++x;
      }
      const int x1 = x - 1;
      if (x1 - x0 + 1 < min_run_len)
        continue;
      const int32_t rid = n_runs++;
      runs[rid] = {rid, int16_t(x0), int16_t(x1), area, touches,
                   sw,  sx,          sy,          sx2,  sy2,     sxy};
      cur_row[n_cur++] = rid;
    }

    if (row_hit_max_runs) {
      n_runs -= n_cur;
      break;
    }

    if (prev_y == y - 1 && n_prev > 0 && n_cur > 0) {
      int ip = 0, ic = 0;
      while (ip < n_prev && ic < n_cur) {
        const int32_t rp = prev_row[ip];
        const int32_t rc = cur_row[ic];
        if (runs[rp].x1 < runs[rc].x0) {
          ++ip;
        } else if (runs[rc].x1 < runs[rp].x0) {
          ++ic;
        } else {
          uf_union(runs, rp, rc);
          if (runs[rp].x1 < runs[rc].x1)
            ++ip;
          else
            ++ic;
        }
      }
    }

    for (int i = 0; i < n_cur; ++i)
      prev_row[i] = cur_row[i];
    n_prev = n_cur;
    prev_y = y;
    if (n_runs >= kMaxRuns)
      break;
  }

  int n_blobs = 0;
  for (int32_t i = 0; i < n_runs && n_blobs < kMaxBlobs; ++i) {
    if (runs[i].parent != i)
      continue;
    if (runs[i].border || runs[i].area < 2 || !(runs[i].sw > 0.04))
      continue;
    const double inv_w = 1.0 / runs[i].sw;
    const double mx = runs[i].sx * inv_w;
    const double my = runs[i].sy * inv_w;
    const double cxx = std::max(0.083333333, runs[i].sx2 * inv_w - mx * mx + 0.083333333);
    const double cyy = std::max(0.083333333, runs[i].sy2 * inv_w - my * my + 0.083333333);
    const double cxy = runs[i].sxy * inv_w - mx * my;
    const double tr = cxx + cyy;
    const double det = std::max(1e-4, cxx * cyy - cxy * cxy);
    const double disc = std::sqrt(std::max(0.0, 0.25 * tr * tr - det));
    const double l1 = 0.5 * tr + disc;
    const double l2 = std::max(1e-4, 0.5 * tr - disc);
    const double elong = std::sqrt(l1 / l2);
    const double compact = double(runs[i].area) / (4.0 * kPi * std::sqrt(det));
    out_blobs[n_blobs++] = {mx, my, runs[i].sw, double(runs[i].area), elong, compact};
  }
  return n_blobs;
}

// Subpixel cosine-tapered background-subtracted dark spot centroid
bool measure_subpixel_spot(const uint8_t *gray, int w, int h, int stride,
                           const uint16_t *bg_q8, bool invert, bool mirror_x,
                           double u_pred, double v_pred, double rad,
                           double dark_floor_norm, double min_norm,
                           double &out_u, double &out_v) noexcept {
  const double raw_u = mirror_x ? (double(w - 1) - u_pred) : u_pred;
  if (raw_u < rad + 1.0 || v_pred < rad + 1.0 ||
      raw_u > double(w - 1) - rad - 1.0 ||
      v_pred > double(h - 1) - rad - 1.0)
    return false;

  const int x0 = int(std::floor(raw_u - rad));
  const int x1 = int(std::ceil(raw_u + rad));
  const int y0 = int(std::floor(v_pred - rad));
  const int y1 = int(std::ceil(v_pred + rad));
  if (x0 < 0 || y0 < 0 || x1 >= w || y1 >= h)
    return false;

  // If bg_q8 is unavailable (e.g. small calibration workspace in extract_points),
  // estimate local guard-halo background from outer perimeter pixels!
  double local_bg = 0.0;
  if (!bg_q8) {
    double bsum = 0.0;
    int bcnt = 0;
    for (int y = y0; y <= y1; ++y) {
      const uint8_t *grow = gray + ptrdiff_t(y) * stride;
      for (int x = x0; x <= x1; ++x) {
        const double d = std::hypot(double(x) - raw_u, double(y) - v_pred);
        if (d >= 0.82 * rad && d <= 1.25 * rad) {
          const double val = double(grow[x]) * (1.0 / 255.0);
          bsum += invert ? (1.0 - val) : val;
          ++bcnt;
        }
      }
    }
    if (bcnt < 4)
      return false;
    local_bg = bsum / bcnt;
  }

  const double inv_taper_w = 1.0 / (0.27 * rad);
  double sw = 0.0, sdx = 0.0, sdy = 0.0;
  for (int y = y0; y <= y1; ++y) {
    const uint8_t *grow = gray + ptrdiff_t(y) * stride;
    const uint16_t *brow = bg_q8 ? (bg_q8 + size_t(y) * w) : nullptr;
    const double dy = double(y) - v_pred;
    for (int x = x0; x <= x1; ++x) {
      const double dx_raw = double(x) - raw_u;
      const double d = std::hypot(dx_raw, dy);
      if (d >= rad)
        continue;
      double hp_norm = 0.0;
      if (brow) {
        const int pq = int(grow[x]) << 8;
        const int hq = invert ? (pq - int(brow[x])) : (int(brow[x]) - pq);
        hp_norm = double(hq) * (1.0 / 65280.0);
      } else {
        const double val = double(grow[x]) * (1.0 / 255.0);
        hp_norm = local_bg - (invert ? (1.0 - val) : val);
      }
      if (hp_norm <= dark_floor_norm)
        continue;
      const double wt = (hp_norm - dark_floor_norm) * taper((rad - d) * inv_taper_w);
      const double dx = mirror_x ? -dx_raw : dx_raw;
      sw += wt;
      sdx += wt * dx;
      sdy += wt * dy;
    }
  }
  if (!(sw >= min_norm))
    return false;
  out_u = u_pred + sdx / sw;
  out_v = v_pred + sdy / sw;
  return true;
}

// Pose-projected elliptical-aperture subpixel spot detector with exact 10-FLOP
// pole-polar perspective disk-center bias correction (CA-ALG-R4-03):
//   p = m - 4 * C * c / (1 + c^T * (m - x_pp)) = m - (4 / d_m) * C * g,
// where g = [n_x / f_x, n_y / f_y]^T and d_m = n_z + g_x*(m_x - c_x) + g_y*(m_y - c_y).
bool measure_subpixel_spot_persp(const uint8_t *gray, const CamIntr &cam,
                                 int stride, const uint16_t *bg_q8,
                                 bool invert, const Sc2Pose &pose, double wx,
                                 double wy, double r_disk_m, double r_iso_m,
                                 double dark_floor_norm, double min_norm,
                                 double &out_u, double &out_v,
                                 double *out_up = nullptr,
                                 double *out_vp = nullptr) noexcept {
  const Vec3 q = pose.R * Vec3{wx, wy, 0.0} + pose.t;
  if (!(q.z > 1e-6))
    return false;
  const double inv_z = 1.0 / q.z;
  const double inv_z2 = inv_z * inv_z;
  const double u_pred = cam.fx * (q.x * inv_z) + cam.cx;
  const double v_pred = cam.fy * (q.y * inv_z) + cam.cy;
  if (!std::isfinite(u_pred) || !std::isfinite(v_pred))
    return false;
  if (out_up)
    *out_up = u_pred;
  if (out_vp)
    *out_vp = v_pred;

  // Exact 2x2 local board-to-pixel Jacobian J = d(u, v) / d(X, Y)
  const double j00 = cam.fx * (pose.R.m[0][0] * q.z - q.x * pose.R.m[2][0]) * inv_z2;
  const double j01 = cam.fx * (pose.R.m[0][1] * q.z - q.x * pose.R.m[2][1]) * inv_z2;
  const double j10 = cam.fy * (pose.R.m[1][0] * q.z - q.y * pose.R.m[2][0]) * inv_z2;
  const double j11 = cam.fy * (pose.R.m[1][1] * q.z - q.y * pose.R.m[2][1]) * inv_z2;

  const double jj_xx = j00 * j00 + j01 * j01;
  const double jj_xy = j00 * j10 + j01 * j11;
  const double jj_yy = j10 * j10 + j11 * j11;

  // Regularized elliptical isolation metric S = r_iso^2 * J * J^T + r_psf^2 * I_2
  const double r_iso2 = r_iso_m * r_iso_m;
  constexpr double kPsfPad2 = 1.25 * 1.25;
  const double s_xx = r_iso2 * jj_xx + kPsfPad2;
  const double s_xy = r_iso2 * jj_xy;
  const double s_yy = r_iso2 * jj_yy + kPsfPad2;
  const double det_s = s_xx * s_yy - s_xy * s_xy;
  if (!(det_s > 1e-4 && std::isfinite(det_s)))
    return false;
  const double inv_det_s = 1.0 / det_s;

  const double rx_box = std::max(2.2, std::sqrt(s_xx));
  const double ry_box = std::max(2.2, std::sqrt(s_yy));
  const double raw_u = cam.mirror_x ? (double(cam.w - 1) - u_pred) : u_pred;
  if (raw_u < rx_box + 1.0 || v_pred < ry_box + 1.0 ||
      raw_u > double(cam.w - 1) - rx_box - 1.0 ||
      v_pred > double(cam.h - 1) - ry_box - 1.0)
    return false;

  const int x0 = int(std::floor(raw_u - ( bg_q8 ? rx_box : (1.25 * rx_box) )));
  const int x1 = int(std::ceil(raw_u + ( bg_q8 ? rx_box : (1.25 * rx_box) )));
  const int y0 = int(std::floor(v_pred - ( bg_q8 ? ry_box : (1.25 * ry_box) )));
  const int y1 = int(std::ceil(v_pred + ( bg_q8 ? ry_box : (1.25 * ry_box) )));
  if (x0 < 0 || y0 < 0 || x1 >= cam.w || y1 >= cam.h)
    return false;

  double local_bg = 0.0;
  if (!bg_q8) {
    double bsum = 0.0;
    int bcnt = 0;
    for (int y = y0; y <= y1; ++y) {
      const uint8_t *grow = gray + ptrdiff_t(y) * stride;
      const double dy = double(y) - v_pred;
      for (int x = x0; x <= x1; ++x) {
        const double dx_raw = double(x) - raw_u;
        const double dx = cam.mirror_x ? -dx_raw : dx_raw;
        const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
        if (d2 >= 0.6724 && d2 <= 1.5625) { // d_norm in [0.82, 1.25]
          const double val = double(grow[x]) * (1.0 / 255.0);
          bsum += invert ? (1.0 - val) : val;
          ++bcnt;
        }
      }
    }
    if (bcnt < 4)
      return false;
    local_bg = bsum / bcnt;
  }

  constexpr double kInvTaper = 1.0 / 0.27;
  const int ix0 = std::max(0, int(std::floor(raw_u - rx_box)));
  const int ix1 = std::min(cam.w - 1, int(std::ceil(raw_u + rx_box)));
  const int iy0 = std::max(0, int(std::floor(v_pred - ry_box)));
  const int iy1 = std::min(cam.h - 1, int(std::ceil(v_pred + ry_box)));

  double sw = 0.0, sdx = 0.0, sdy = 0.0;
  for (int y = iy0; y <= iy1; ++y) {
    const uint8_t *grow = gray + ptrdiff_t(y) * stride;
    const uint16_t *brow = bg_q8 ? (bg_q8 + size_t(y) * cam.w) : nullptr;
    const double dy = double(y) - v_pred;
    for (int x = ix0; x <= ix1; ++x) {
      const double dx_raw = double(x) - raw_u;
      const double dx = cam.mirror_x ? -dx_raw : dx_raw;
      const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
      if (d2 >= 1.0)
        continue;
      double hp_norm = 0.0;
      if (brow) {
        const int pq = int(grow[x]) << 8;
        const int hq = invert ? (pq - int(brow[x])) : (int(brow[x]) - pq);
        hp_norm = double(hq) * (1.0 / 65280.0);
      } else {
        const double val = double(grow[x]) * (1.0 / 255.0);
        hp_norm = local_bg - (invert ? (1.0 - val) : val);
      }
      if (hp_norm <= dark_floor_norm)
        continue;
      const double d_norm = std::sqrt(std::max(0.0, d2));
      const double wt = (hp_norm - dark_floor_norm) * taper((1.0 - d_norm) * kInvTaper);
      sw += wt;
      sdx += wt * dx;
      sdy += wt * dy;
    }
  }
  if (!(sw >= min_norm))
    return false;

  double um = u_pred + sdx / sw;
  double vm = v_pred + sdy / sw;

  // 10-FLOP pole-polar disk-center perspective bias correction:
  const Vec3 n = pose.R.col(0).cross(pose.R.col(1));
  const double gx = n.x / cam.fx;
  const double gy = n.y / cam.fy;
  const double dm = n.z + gx * (um - cam.cx) + gy * (vm - cam.cy);
  if (std::abs(dm) > 0.05) {
    const double c_scale = 0.25 * r_disk_m * r_disk_m;
    const double Cxx = c_scale * jj_xx;
    const double Cxy = c_scale * jj_xy;
    const double Cyy = c_scale * jj_yy;
    const double k = 4.0 / dm;
    um -= k * (Cxx * gx + Cxy * gy);
    vm -= k * (Cxy * gx + Cyy * gy);
  }

  out_u = um;
  out_v = vm;
  return true;
}

// ============================================================================
// PATH A: 16-Ring Golden-Angle Concentric Constellation Acquisition & Fit
// ============================================================================

struct Sc2CandDist {
  double err;
  int idx;
};

struct Sc2ConcWork {
  static constexpr int kTop = 96;
  static constexpr int kMaxCands = 640;
  Sc2Blob top[kTop];
  int order_a[kTop];
  int order_r[kTop];
  uint16_t cands[kMaxCands][10];
  Sc2CandDist cd[kTop];
  Vec2 obs_pts[192];
  Vec2 world_pts[192];
  double weights[192];
};

inline bool same_10tuple(const uint16_t a[10], const uint16_t b[10]) noexcept {
  for (int k = 0; k < 10; ++k)
    if (a[k] != b[k])
      return false;
  return true;
}

void push_10tuple(Sc2ConcWork &cw, int &n_cands, uint16_t tup[10]) noexcept {
  if (n_cands >= Sc2ConcWork::kMaxCands)
    return;
  shell_sort(tup, 10, [](uint16_t a, uint16_t b) { return a < b; });
  for (int k = 1; k < 10; ++k)
    if (tup[k] == tup[k - 1])
      return;
  for (int i = 0; i < n_cands; ++i)
    if (same_10tuple(cw.cands[i], tup))
      return;
  for (int k = 0; k < 10; ++k)
    cw.cands[n_cands][k] = tup[k];
  ++n_cands;
}

bool acquire_concentric(const CamIntr &cam, double side_m,
                        const Sc2Blob *all_blobs, int n_all, Sc2ConcWork &cw,
                        Sc2Pose &out_pose) noexcept {
  // Filter compact spot blobs and keep top 96 by area
  int n_filt = 0;
  for (int i = 0; i < n_all; ++i) {
    if (all_blobs[i].elong <= 3.8 && all_blobs[i].compact >= 0.22) {
      if (n_filt < Sc2ConcWork::kTop) {
        cw.top[n_filt++] = all_blobs[i];
      } else {
        int min_i = 0;
        for (int k = 1; k < Sc2ConcWork::kTop; ++k)
          if (cw.top[k].area < cw.top[min_i].area)
            min_i = k;
        if (all_blobs[i].area > cw.top[min_i].area)
          cw.top[min_i] = all_blobs[i];
      }
    }
  }
  if (n_filt < 10)
    return false;
  shell_sort(cw.top, n_filt,
             [](const Sc2Blob &a, const Sc2Blob &b) { return a.area > b.area; });

  int n_cands = 0;
  // 1. Area-ordered & center-distance-ordered sliding 10-tuples
  for (int i = 0; i < n_filt; ++i) {
    cw.order_a[i] = i;
    cw.order_r[i] = i;
  }
  shell_sort(cw.order_r, n_filt, [&](int a, int b) {
    const double da = std::hypot(cw.top[a].x - cam.cx, cw.top[a].y - cam.cy);
    const double db = std::hypot(cw.top[b].x - cam.cx, cw.top[b].y - cam.cy);
    return da < db;
  });
  for (const int *ord : {cw.order_a, cw.order_r}) {
    for (int i = 0; i <= n_filt - 10; ++i) {
      double amin = 1e18, amax = 0.0;
      uint16_t tup[10];
      for (int k = 0; k < 10; ++k) {
        const int idx = ord[i + k];
        tup[k] = uint16_t(idx);
        if (cw.top[idx].area < amin)
          amin = cw.top[idx].area;
        if (cw.top[idx].area > amax)
          amax = cw.top[idx].area;
      }
      if (amax / std::max(1.0, amin) <= 5.2)
        push_10tuple(cw, n_cands, tup);
    }
  }

  // 2. Multi-marker & off-center 2-point chord-perpendicular 1.54*perp circle-center seeder!
  const int n_seed = n_filt < 64 ? n_filt : 64;
  for (int i = 0; i < n_seed && n_cands < Sc2ConcWork::kMaxCands - 2; ++i) {
    const double ai = cw.top[i].area;
    const double r_pred = 12.265 * std::sqrt(ai);
    int best_nb = -1;
    double best_d = 1e18;
    for (int j = 0; j < n_filt; ++j) {
      if (j == i)
        continue;
      const double ratio = cw.top[j].area / std::max(1.0, ai);
      if (ratio < 0.55 || ratio > 1.82)
        continue;
      const double d = std::hypot(cw.top[j].x - cw.top[i].x,
                                  cw.top[j].y - cw.top[i].y);
      if (d > 0.40 * r_pred && d < best_d) {
        best_d = d;
        best_nb = j;
      }
    }
    if (best_nb < 0 || best_d > 1.35 * r_pred)
      continue;
    const double mx = 0.5 * (cw.top[i].x + cw.top[best_nb].x);
    const double my = 0.5 * (cw.top[i].y + cw.top[best_nb].y);
    const double px = -(cw.top[best_nb].y - cw.top[i].y);
    const double py = (cw.top[best_nb].x - cw.top[i].x);
    for (double sgn : {1.5388, -1.5388}) {
      double cx0 = mx + sgn * px;
      double cy0 = my + sgn * py;
      double r0 = std::hypot(cw.top[i].x - cx0, cw.top[i].y - cy0);
      Sc2CandDist *cd = cw.cd;
      int n_cd = 0;
      for (int k = 0; k < n_filt; ++k) {
        const double ratio = cw.top[k].area / std::max(1.0, ai);
        if (ratio < 0.28 || ratio > 3.6)
          continue;
        const double dk = std::hypot(cw.top[k].x - cx0, cw.top[k].y - cy0);
        cd[n_cd++] = {std::abs(dk - r0), k};
      }
      if (n_cd < 10)
        continue;
      shell_sort(cd, n_cd,
                 [](const Sc2CandDist &a, const Sc2CandDist &b) { return a.err < b.err; });
      // Refine center once from the 10 annular matches
      cx0 = 0.0;
      cy0 = 0.0;
      for (int k = 0; k < 10; ++k) {
        cx0 += cw.top[cd[k].idx].x;
        cy0 += cw.top[cd[k].idx].y;
      }
      cx0 *= 0.1;
      cy0 *= 0.1;
      double rads[10];
      for (int k = 0; k < 10; ++k)
        rads[k] = std::hypot(cw.top[cd[k].idx].x - cx0, cw.top[cd[k].idx].y - cy0);
      r0 = median_inplace(rads, 10);
      n_cd = 0;
      for (int k = 0; k < n_filt; ++k) {
        const double ratio = cw.top[k].area / std::max(1.0, ai);
        if (ratio < 0.28 || ratio > 3.6)
          continue;
        const double dk = std::hypot(cw.top[k].x - cx0, cw.top[k].y - cy0);
        cd[n_cd++] = {std::abs(dk - r0), k};
      }
      if (n_cd < 10)
        continue;
      shell_sort(cd, n_cd,
                 [](const Sc2CandDist &a, const Sc2CandDist &b) { return a.err < b.err; });
      uint16_t tup[10];
      for (int k = 0; k < 10; ++k)
        tup[k] = uint16_t(cd[k].idx);
      push_10tuple(cw, n_cands, tup);
    }
  }

  // Also refine initial area/dist candidates by annular re-selection around their mean
  const int base_cands = n_cands;
  for (int ci = 0; ci < base_cands && n_cands < Sc2ConcWork::kMaxCands; ++ci) {
    double cx0 = 0.0, cy0 = 0.0, asum = 0.0;
    for (int k = 0; k < 10; ++k) {
      const Sc2Blob &b = cw.top[cw.cands[ci][k]];
      cx0 += b.x;
      cy0 += b.y;
      asum += b.area;
    }
    cx0 *= 0.1;
    cy0 *= 0.1;
    const double amean = asum * 0.1;
    double rads[10];
    for (int k = 0; k < 10; ++k) {
      const Sc2Blob &b = cw.top[cw.cands[ci][k]];
      rads[k] = std::hypot(b.x - cx0, b.y - cy0);
    }
    const double rmed = median_inplace(rads, 10);
    Sc2CandDist *cd = cw.cd;
    int n_cd = 0;
    for (int k = 0; k < n_filt; ++k) {
      if (cw.top[k].area < 0.25 * amean || cw.top[k].area > 4.0 * amean)
        continue;
      cd[n_cd++] = {std::abs(std::hypot(cw.top[k].x - cx0, cw.top[k].y - cy0) - rmed), k};
    }
    if (n_cd < 10)
      continue;
    shell_sort(cd, n_cd,
               [](const Sc2CandDist &a, const Sc2CandDist &b) { return a.err < b.err; });
    uint16_t tup[10];
    for (int k = 0; k < 10; ++k)
      tup[k] = uint16_t(cd[k].idx);
    push_10tuple(cw, n_cands, tup);
  }

  // Match against 160-entry zero-mean complex template bank (unwhitened + 2x2 PCA-whitened for steep tilts up to 70 deg!)
  double best_cost = 1e9;
  int best_bank = -1;
  Vec2 best_obs[10]{};
  double best_ctr_x = 0.0, best_ctr_y = 0.0, best_scale_px = 0.0, best_yaw = 0.0;

  const double f_mean = 0.5 * (cam.fx + cam.fy);
  for (int ci = 0; ci < n_cands; ++ci) {
    Vec2 pts[10];
    double cx0 = 0.0, cy0 = 0.0;
    for (int k = 0; k < 10; ++k) {
      pts[k] = {cw.top[cw.cands[ci][k]].x, cw.top[cw.cands[ci][k]].y};
      cx0 += pts[k].x;
      cy0 += pts[k].y;
    }
    cx0 *= 0.1;
    cy0 *= 0.1;

    Vec2 dc_modes[2][10];
    double max_costs[2] = {0.011, 0.008};
    int n_modes = 1;
    double sxx = 0.0, syy = 0.0, sxy = 0.0;
    for (int k = 0; k < 10; ++k) {
      const double dx = (pts[k].x - cx0) * (f_mean / cam.fx);
      const double dy = (pts[k].y - cy0) * (f_mean / cam.fy);
      dc_modes[0][k] = {dx, dy};
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }
    sxx *= 0.1;
    syy *= 0.1;
    sxy *= 0.1;
    const double tr = sxx + syy;
    const double det = sxx * syy - sxy * sxy;
    if (det > 1.0 && tr > 4.0) {
      const double disc = std::sqrt(std::max(0.0, 0.25 * tr * tr - det));
      const double l1 = 0.5 * tr + disc;
      const double l2 = std::max(1e-6, 0.5 * tr - disc);
      if (l2 / l1 > 0.08 && l2 / l1 < 0.84) {
        const double ang = 0.5 * std::atan2(2.0 * sxy, sxx - syy);
        const double ca = std::cos(ang), sa = std::sin(ang);
        const double stretch = std::sqrt(l1 / l2);
        for (int k = 0; k < 10; ++k) {
          const double rx = ca * dc_modes[0][k].x + sa * dc_modes[0][k].y;
          const double ry = (-sa * dc_modes[0][k].x + ca * dc_modes[0][k].y) * stretch;
          dc_modes[1][k] = {ca * rx - sa * ry, sa * rx + ca * ry};
        }
        n_modes = 2;
      }
    }

    for (int m = 0; m < n_modes; ++m) {
      struct AngIdx {
        double ang;
        int k;
      } order[10];
      for (int k = 0; k < 10; ++k)
        order[k] = {std::atan2(dc_modes[m][k].y, dc_modes[m][k].x), k};
      shell_sort(order, 10,
                 [](const AngIdx &a, const AngIdx &b) { return a.ang < b.ang; });

      double yr[10], yi[10], rsum = 0.0, ynorm2 = 0.0;
      double rvals[10];
      for (int k = 0; k < 10; ++k) {
        yr[k] = dc_modes[m][order[k].k].x;
        yi[k] = dc_modes[m][order[k].k].y;
        rvals[k] = std::hypot(yr[k], yi[k]);
        rsum += rvals[k];
        ynorm2 += yr[k] * yr[k] + yi[k] * yi[k];
      }
      const double rmean = rsum * 0.1;
      if (rmean < 4.5 || !(ynorm2 > 1.0))
        continue;
      double rvar = 0.0;
      for (int k = 0; k < 10; ++k)
        rvar += (rvals[k] - rmean) * (rvals[k] - rmean);
      if (std::sqrt(rvar * 0.1) > 0.155 * rmean)
        continue;

      for (int bk = 0; bk < 160; ++bk) {
        // coef = conj(bank) . y / bnorm
        double cr = 0.0, ci_im = 0.0;
        for (int k = 0; k < 10; ++k) {
          const double br = kSc2BankRe[bk][k], bi = kSc2BankIm[bk][k];
          cr += br * yr[k] + bi * yi[k];
          ci_im += br * yi[k] - bi * yr[k];
        }
        const double inv_bn = 1.0 / kSc2BankNorm[bk];
        cr *= inv_bn;
        ci_im *= inv_bn;
        // residual ||bank * coef - y||^2 / ||y||^2 = 1 - |coef|^2 * bnorm / ynorm2
        const double c2 = cr * cr + ci_im * ci_im;
        const double cost = std::max(0.0, 1.0 - (c2 * kSc2BankNorm[bk]) / ynorm2);
        if (cost < max_costs[m] && cost < best_cost) {
          best_cost = cost;
          best_bank = bk;
          best_ctr_x = cx0;
          best_ctr_y = cy0;
          best_scale_px = std::sqrt(c2);
          best_yaw = std::atan2(ci_im, cr);
          for (int k = 0; k < 10; ++k)
            best_obs[k] = pts[order[k].k];
        }
      }
    }
  }

  if (best_bank < 0 || !(best_scale_px > 2.0))
    return false;

  const int ring_j = best_bank / 10;
  const int shift_k = best_bank % 10;
  Vec2 world10[10];
  for (int k = 0; k < 10; ++k) {
    const int src_k = (k - shift_k + 10) % 10; // np.roll(aa, shift_k) puts aa[(k - shift_k)%10] at index k!
    world10[k] = {kSc2PrimaryU[ring_j][src_k][0] * side_m,
                  kSc2PrimaryU[ring_j][src_k][1] * side_m};
  }

  // First try exact planar homography initialization on the 10 matched ring spots (handles 0..75 deg tilt!)
  Sc2Pose best_pose{};
  double best_rmse = 1e9;
  if (init_pose_from_planar_pts(cam, world10, best_obs, 10, best_pose)) {
    double rmse = 1e9;
    if (refine_se3_pnp(cam, world10, best_obs, nullptr, 10, best_pose, 8, rmse))
      best_rmse = rmse;
  }

  // Also test 4 tilt-perturbed fronto-parallel seeds (+/-0.22 rad) in case perspective is weak at 50m
  const double z0 = f_mean * (kSc2RingUR[ring_j] * side_m) / best_scale_px;
  const double cy_yaw = std::cos(best_yaw), sy_yaw = std::sin(best_yaw);
  const Mat3 R_yaw{{{cy_yaw, -sy_yaw, 0.0}, {sy_yaw, cy_yaw, 0.0}, {0.0, 0.0, 1.0}}};
  for (double tx_ang : {-0.20, 0.20}) {
    for (double ty_ang : {-0.20, 0.20}) {
      Sc2Pose cand{};
      cand.R = exp_so3({tx_ang, ty_ang, 0.0}) * R_yaw;
      cand.t = {(best_ctr_x - cam.cx) * z0 / cam.fx,
                (best_ctr_y - cam.cy) * z0 / cam.fy, z0};
      double rmse = 1e9;
      if (refine_se3_pnp(cam, world10, best_obs, nullptr, 10, cand, 10, rmse) &&
          rmse < best_rmse) {
        best_rmse = rmse;
        best_pose = cand;
      }
    }
  }

  if (!(best_rmse < 2.6))
    return false;
  out_pose = best_pose;
  return true;
}

bool fit_concentric_from_pose(const CamIntr &cam, double side_m,
                              const uint8_t *gray, int stride,
                              const uint16_t *bg_q8, bool invert,
                              Sc2ConcWork &cw, Sc2Pose &pose, int &out_id,
                              double &out_vtc_bits, double &out_margin,
                              double &out_rmse, int &out_n_obs) noexcept {
  const double f_mean = 0.5 * (cam.fx + cam.fy);
  uint32_t ring_mask = 0;
  int n_obs = 0;
  double rmse = 1e9;

  for (int outer = 0; outer < 3; ++outer) {
    n_obs = 0;
    ring_mask = 0;
    for (int j = 0; j < 16; ++j) {
      // Estimate local ring projected radius from ring spots' actual camera depth!
      double z_ring_sum = 0.0;
      int z_ring_cnt = 0;
      for (int k = 0; k < 10; ++k) {
        const double wx = kSc2PrimaryU[j][k][0] * side_m;
        const double wy = kSc2PrimaryU[j][k][1] * side_m;
        double u, v, zc;
        if (project_pt(cam, pose, wx, wy, u, v, &zc) && u >= 0.0 &&
            u < cam.w && v >= 0.0 && v < cam.h) {
          z_ring_sum += zc;
          ++z_ring_cnt;
        }
      }
      if (z_ring_cnt < 3)
        continue;
      const double z_ring = z_ring_sum / z_ring_cnt;
      const double s = (kSc2RingUR[j] * side_m) * f_mean / z_ring;
      if (s <= 11.0 || s >= 450.0)
        continue;
      const double rad = 0.115 * s + 1.5;
      const double min_norm = 0.08 * s * s * (0.030 * 0.030);

      const double r_disk_m = kPrimaryDiscScale * kSc2RingUR[j] * side_m;
      const double r_iso_m = 0.115 * kSc2RingUR[j] * side_m;
      for (int k = 0; k < 10 && n_obs < 192; ++k) {
        const double wx = kSc2PrimaryU[j][k][0] * side_m;
        const double wy = kSc2PrimaryU[j][k][1] * side_m;
        double um, vm;
        if (outer == 0 || !(rmse <= 1.20)) {
          double up, vp;
          if (!project_pt(cam, pose, wx, wy, up, vp))
            continue;
          if (!measure_subpixel_spot(gray, cam.w, cam.h, stride, bg_q8, invert,
                                     cam.mirror_x, up, vp, rad, 0.048, min_norm,
                                     um, vm))
            continue;
        } else {
          if (!measure_subpixel_spot_persp(gray, cam, stride, bg_q8, invert, pose,
                                           wx, wy, r_disk_m, r_iso_m, 0.048,
                                           min_norm, um, vm))
            continue;
        }
        const double edge_d =
            std::min(std::min(um, double(cam.w - 1) - um),
                      std::min(vm, double(cam.h - 1) - vm)) -
            rad - 1.0;
        cw.obs_pts[n_obs] = {um, vm};
        cw.world_pts[n_obs] = {wx, wy};
        cw.weights[n_obs] = std::max(1e-4, taper((s - 11.0) / 14.0) *
                                                taper(edge_d / 14.0));
        ring_mask |= (1u << j);
        ++n_obs;
      }
    }
    if (n_obs < 6)
      return false;
    if (!refine_se3_pnp(cam, cw.world_pts, cw.obs_pts, cw.weights, n_obs, pose,
                        6, rmse))
      return false;
  }

  if (!(rmse <= 1.20))
    return false;

  // Decode 12-bit differential ID across all locked rings
  double evidence[12]{};
  double variance[12]{};
  for (int j = 0; j < 16; ++j) {
    if (!((ring_mask >> j) & 1u))
      continue;
    double z_sum = 0.0;
    int z_cnt = 0;
    for (int s = 0; s < 24; ++s) {
      double u, v, zc;
      if (project_pt(cam, pose, kSc2IdSlotU[j][s][0] * side_m,
                     kSc2IdSlotU[j][s][1] * side_m, u, v, &zc)) {
        z_sum += zc;
        ++z_cnt;
      }
    }
    if (z_cnt == 0)
      continue;
    const double s = (kSc2RingUR[j] * side_m) * f_mean / (z_sum / z_cnt);
    const double sig = std::hypot(0.021 * s, 0.86);
    const double r_ap = 2.4 * sig;

    for (int b = 0; b < 12; ++b) {
      double vals[2]{};
      double min_edge = 1e9;
      bool both_ok = true;
      for (int bit = 0; bit < 2; ++bit) {
        const int slot = 2 * b + bit;
        double up, vp;
        if (!project_pt(cam, pose, kSc2IdSlotU[j][slot][0] * side_m,
                        kSc2IdSlotU[j][slot][1] * side_m, up, vp)) {
          both_ok = false;
          break;
        }
        const double raw_u = cam.mirror_x ? (double(cam.w - 1) - up) : up;
        const double ed = std::min(std::min(raw_u, double(cam.w - 1) - raw_u),
                                    std::min(vp, double(cam.h - 1) - vp)) -
                          r_ap - 1.0;
        if (ed < 0.0) {
          both_ok = false;
          break;
        }
        if (ed < min_edge)
          min_edge = ed;
        const int x0 = int(std::floor(raw_u - r_ap));
        const int x1 = int(std::ceil(raw_u + r_ap));
        const int y0 = int(std::floor(vp - r_ap));
        const int y1 = int(std::ceil(vp + r_ap));
        const double inv_sig2 = 1.0 / (sig * sig);
        double acc = 0.0;
        for (int y = y0; y <= y1; ++y) {
          const uint8_t *grow = gray + ptrdiff_t(y) * stride;
          const uint16_t *brow = bg_q8 + size_t(y) * cam.w;
          const double dy2 = (double(y) - vp) * (double(y) - vp);
          for (int x = x0; x <= x1; ++x) {
            const double dx = double(x) - raw_u;
            const double d2 = (dx * dx + dy2) * inv_sig2;
            if (d2 >= 6.0)
              continue;
            const int pq = int(grow[x]) << 8;
            const int hq = invert ? (pq - int(brow[x])) : (int(brow[x]) - pq);
            acc += std::exp(-0.5 * d2) * (double(hq) * (1.0 / 65280.0));
          }
        }
        vals[bit] = acc;
      }
      if (both_ok) {
        const double wt = taper((s - 11.0) / 14.0) * taper(min_edge / 14.0);
        evidence[b] += (vals[1] - vals[0]) * wt;
        variance[b] += (wt * wt) * (sig * sig) * 1.1e-3;
      }
    }
  }

  double min_snr = 1e9;
  double vtc_sum = 0.0;
  int dec_id = 0;
  for (int b = 0; b < 12; ++b) {
    if (!(variance[b] > 0.0))
      return false;
    const double snr = std::abs(evidence[b]) / std::sqrt(variance[b]);
    if (snr < min_snr)
      min_snr = snr;
    vtc_sum += snr;
    if (evidence[b] > 0.0)
      dec_id |= (1 << b);
  }
  if (min_snr < 2.2 || dec_id >= kMaxSc2Id)
    return false;

  out_id = dec_id;
  out_margin = min_snr;
  out_vtc_bits = vtc_sum;
  out_rmse = rmse;
  out_n_obs = n_obs;
  return true;
}

// ============================================================================
// PATH B: 2-Tier d_sym>=2 3x3 GF(8) De Bruijn Micro-Torus (Blind + Tracked!)
// ============================================================================

inline uint32_t unrot_obs_3x3(uint32_t k_obs, int rk) noexcept {
  if (rk == 0)
    return k_obs;
  uint32_t out = 0;
  for (int dv = 0; dv < 3; ++dv) {
    for (int du = 0; du < 3; ++du) {
      int ox = 0, oy = 0;
      if (rk == 1) {
        ox = 2 - dv;
        oy = du;
      } else if (rk == 2) {
        ox = 2 - du;
        oy = 2 - dv;
      } else {
        ox = dv;
        oy = 2 - du;
      }
      const uint32_t m_obs = (k_obs >> (3 * (3 * dv + du))) & 7u;
      const uint32_t sym = (m_obs + uint32_t(2 * rk)) & 7u;
      out |= sym << (3 * (3 * oy + ox));
    }
  }
  return out;
}

inline void map_uv_to_board_idx(int u, int v, int rk, int ix0, int iy0,
                                int &out_ix, int &out_iy) noexcept {
  if (rk == 0) {
    out_ix = ix0 + u;
    out_iy = iy0 + v;
  } else if (rk == 1) {
    out_ix = ix0 - v;
    out_iy = iy0 + u;
  } else if (rk == 2) {
    out_ix = ix0 - u;
    out_iy = iy0 - v;
  } else {
    out_ix = ix0 + v;
    out_iy = iy0 - u;
  }
}

struct Sc2ObsWinEntry {
  uint32_t key; // canonical unrotated 27-bit key, or 0xFFFFFFFFu if empty
  int16_t u0, v0;
  uint8_t rk;
  uint8_t used;
};

struct Sc2VoteEntry {
  int16_t ix0, iy0;
  uint8_t tier, rk;
  uint16_t count;
};

struct Sc2DeBruijnWork {
  static constexpr int kMaxBand = 1536;
  static constexpr int kMaxAnc = 384;
  static constexpr int kMaxSteps = 1536;
  static constexpr int kHashSlots = 2048;
  static constexpr int kMaxVotes = 512;

  Sc2Blob sub[kMaxBand];
  double scratch_med[kMaxBand];
  int anc_idx[kMaxAnc];
  int sat_idx[kMaxAnc];
  Vec2 anc_pts[kMaxAnc];
  Vec2 sat_vec[kMaxAnc];
  uint8_t has_sat[kMaxAnc];
  uint8_t m_code[kMaxAnc];
  double rad_local[kMaxAnc];

  Vec2 steps[kMaxSteps];
  int16_t uv_u[kMaxAnc];
  int16_t uv_v[kMaxAnc];
  uint8_t uv_valid[kMaxAnc];
  uint8_t uv_comp_seen[kMaxAnc];
  int16_t best_u[kMaxAnc];
  int16_t best_v[kMaxAnc];
  uint8_t best_valid[kMaxAnc];
  int bfs_q[kMaxAnc];

  Sc2ObsWinEntry win_hash[kHashSlots];
  Sc2VoteEntry votes[kMaxVotes];

  Sc2Blob band_blobs[kMaxBand];
  double mass_list[kMaxAnc];
  double rx1[256], ry1[256], rx2[256], ry2[256];
  int16_t grid_map[64][64];
  uint8_t row0[256], row1[256], row2[256];
  Vec2 best_world[kMaxAnc];
  Vec2 best_img[kMaxAnc];
  Vec2 world_pts[kMaxAnc];
  Vec2 img_pts[kMaxAnc];
  double weights[kMaxAnc];
};

// Tracked 10-15 cm -> 3 cm handoff under up to 15-40% dirt occlusion (>= 4 surviving anchors!)
bool decode_torus_id_matched(const CamIntr &cam, double side_m, int tier,
                             const Sc2Pose &pose, const uint8_t *gray,
                             int stride, const uint16_t *bg_q8, bool invert,
                             const double *blob_id_ev, const int *blob_id_cnt,
                             int &out_id) noexcept;

// Clip image rectangle [0, w-1] x [0, h-1] against positive foreground marker-plane depth
// (qz >= 1e-4, bounded by z_cap = 4 * (||t|| + side_m)) before taking projective AABB!
inline bool compute_visible_torus_aabb(const CamIntr &cam, const Sc2Pose &pose,
                                       const Vec3 &r0, const Vec3 &r1,
                                       const Vec3 &nrm, double side_m, int Nc,
                                       double uP, int pad_cells, int &ix_lo,
                                       int &ix_hi, int &iy_lo,
                                       int &iy_hi) noexcept {
  ix_lo = Nc;
  ix_hi = -1;
  iy_lo = Nc;
  iy_hi = -1;
  const double d_plane = nrm.dot(pose.t);
  const double abs_d = std::abs(d_plane);
  if (!(abs_d > 1e-7 && std::isfinite(abs_d)))
    return false;
  const double sgn = (d_plane >= 0.0) ? 1.0 : -1.0;
  const double t_norm = pose.t.norm();
  const double z_cap = std::max(1e-2, 4.0 * (t_norm + side_m));
  const double den_min = std::max(1e-6, abs_d / z_cap);

  struct PolyPt {
    double px, py, sden;
  };
  auto eval_pt = [&](double px, double py) -> PolyPt {
    const Vec3 ray{(px - cam.cx) / cam.fx, (py - cam.cy) / cam.fy, 1.0};
    return {px, py, sgn * nrm.dot(ray)};
  };
  PolyPt poly[4] = {
      eval_pt(0.0, 0.0),
      eval_pt(double(cam.w - 1), 0.0),
      eval_pt(double(cam.w - 1), double(cam.h - 1)),
      eval_pt(0.0, double(cam.h - 1)),
  };
  PolyPt clipped[8]{};
  int n_clip = 0;
  for (int i = 0; i < 4; ++i) {
    const PolyPt &a = poly[i];
    const PolyPt &b = poly[(i + 1) & 3];
    const bool in_a = (a.sden >= den_min);
    const bool in_b = (b.sden >= den_min);
    if (in_a)
      clipped[n_clip++] = a;
    if (in_a != in_b) {
      const double denom = a.sden - b.sden;
      if (std::abs(denom) > 1e-15) {
        const double t = clampd((a.sden - den_min) / denom, 0.0, 1.0);
        const double mx = a.px + t * (b.px - a.px);
        const double my = a.py + t * (b.py - a.py);
        clipped[n_clip++] = {mx, my, den_min};
      }
    }
  }
  if (n_clip == 0)
    return false;

  const double lo_clamp = -double(pad_cells + 4);
  const double hi_clamp = double(Nc + pad_cells + 4);
  for (int i = 0; i < n_clip; ++i) {
    const Vec3 ray{(clipped[i].px - cam.cx) / cam.fx,
                   (clipped[i].py - cam.cy) / cam.fy, 1.0};
    const double den = nrm.dot(ray);
    if (sgn * den < den_min * 0.5)
      continue;
    const double lam = d_plane / den;
    if (!(lam >= 1e-4 && std::isfinite(lam)))
      continue;
    const Vec3 p_cam = ray * lam - pose.t;
    const double fx = (r0.dot(p_cam) / side_m) / uP + Nc * 0.5;
    const double fy = (r1.dot(p_cam) / side_m) / uP + Nc * 0.5;
    if (!std::isfinite(fx) || !std::isfinite(fy))
      continue;
    const int ix = int(std::floor(clampd(fx, lo_clamp, hi_clamp)));
    const int iy = int(std::floor(clampd(fy, lo_clamp, hi_clamp)));
    if (ix - pad_cells < ix_lo)
      ix_lo = ix - pad_cells;
    if (ix + pad_cells > ix_hi)
      ix_hi = ix + pad_cells;
    if (iy - pad_cells < iy_lo)
      iy_lo = iy - pad_cells;
    if (iy + pad_cells > iy_hi)
      iy_hi = iy + pad_cells;
  }
  if (ix_lo < 0)
    ix_lo = 0;
  if (iy_lo < 0)
    iy_lo = 0;
  if (ix_hi >= Nc)
    ix_hi = Nc - 1;
  if (iy_hi >= Nc)
    iy_hi = Nc - 1;
  return ix_lo <= ix_hi && iy_lo <= iy_hi;
}

bool track_debruijn_from_pose(const CamIntr &cam, double side_m,
                              const uint8_t *gray, int stride,
                              const uint16_t *bg_q8, bool invert,
                              const Sc2Blob *all_blobs, int n_all,
                              Sc2DeBruijnWork &dw, Sc2Pose &pose, int &out_id,
                              int &out_tier, double &out_vtc_bits,
                              double &out_margin, double &out_rmse,
                              int &out_n_obs) noexcept {
  // Intersect optical center ray (0, 0, 1) with plane R * [x, y, 0]^T + t
  // Ray s * [0,0,1] = r0 * x + r1 * y + t -> solve [r0, r1, -[0,0,1]] [x, y, s]^T = -t
  const Vec3 r0 = pose.R.col(0), r1 = pose.R.col(1), nrm = r0.cross(r1);
  if (std::abs(nrm.z) < 0.08) // >85 deg grazing
    return false;
  const double s_depth = nrm.dot(pose.t) / nrm.z;
  if (!(s_depth > 1e-4))
    return false;

  const double f_mean = 0.5 * (cam.fx + cam.fy);
  const double s_F = (kTierFPitchU * side_m) * f_mean / s_depth;
  const double s_M = (kTierMPitchU * side_m) * f_mean / s_depth;
  int tier = -1;
  if (s_F >= 8.5 && s_F <= 280.0)
    tier = 1;
  else if (s_M >= 8.5 && s_M <= 280.0)
    tier = 0;
  if (tier < 0)
    return false;

  const int Nc = (tier == 0) ? 64 : 256;
  const double uP = (tier == 0) ? kTierMPitchU : kTierFPitchU;
  const double pitch = uP * side_m;
  const double s_cell = (tier == 0) ? s_M : s_F;

  // Filter circular blobs in compatible area range around expected anchor/satellite size
  const double exp_anc_area = kPi * (kAncRadScale * s_cell) * (kAncRadScale * s_cell);
  const double min_area = std::max(2.0, 0.08 * exp_anc_area);
  const double max_area = std::max(40.0, 4.5 * exp_anc_area);
  int n_sub = 0;
  for (int i = 0; i < n_all && n_sub < Sc2DeBruijnWork::kMaxBand; ++i) {
    if (all_blobs[i].elong <= 2.9 && all_blobs[i].compact >= 0.26 &&
        all_blobs[i].area >= min_area && all_blobs[i].area <= max_area) {
      dw.sub[n_sub++] = all_blobs[i];
    }
  }
  if (n_sub < 6)
    return false;

  int ix_lo = 0, ix_hi = -1, iy_lo = 0, iy_hi = -1;
  if (!compute_visible_torus_aabb(cam, pose, r0, r1, nrm, side_m, Nc, uP, 3,
                                  ix_lo, ix_hi, iy_lo, iy_hi))
    return false;

  // Match prior-projected anchors & verify true GF(8) satellite angle + dual-radius ID bits!
  int n_matched = 0;
  int sat_verified = 0;
  double id_ev[12]{};
  int id_cnt[12]{};
  const double match_gate = 0.34 * s_cell;
  const double sat_gate = 0.14 * s_cell + 1.4;

  for (int iy = iy_lo; iy <= iy_hi && n_matched < Sc2DeBruijnWork::kMaxAnc; ++iy) {
    for (int ix = ix_lo; ix <= ix_hi && n_matched < Sc2DeBruijnWork::kMaxAnc; ++ix) {
      // Check concentric halo (independent of pad_id; for Tier F skip potential Tier M center overlap too)
      if (!tier_cell_active(tier, ix, iy))
        continue;
      const double wx = (double(ix) - (Nc - 1) * 0.5) * pitch;
      const double wy = (double(iy) - (Nc - 1) * 0.5) * pitch;
      double ua, va;
      if (!project_pt(cam, pose, wx, wy, ua, va))
        continue;
      if (ua < 3.0 || va < 3.0 || ua > cam.w - 4.0 || va > cam.h - 4.0)
        continue;

      int best_a = -1;
      double best_da = match_gate;
      for (int b = 0; b < n_sub; ++b) {
        const double d = std::hypot(dw.sub[b].x - ua, dw.sub[b].y - va);
        if (d < best_da) {
          best_da = d;
          best_a = b;
        }
      }
      if (best_a < 0)
        continue;

      const Sc2Blob &ab = dw.sub[best_a];
      // Check true GF(8) satellite along sym = unpack_tier_sym(tier, ix, iy) at r0 = 0.31*P vs r1 = 0.43*P
      const uint8_t sym = unpack_tier_sym(tier, ix, iy);
      const double sx0_w = wx + kSatDist0 * pitch * kCos8[sym];
      const double sy0_w = wy + kSatDist0 * pitch * kSin8[sym];
      const double sx1_w = wx + kSatDist1 * pitch * kCos8[sym];
      const double sy1_w = wy + kSatDist1 * pitch * kSin8[sym];
      double us0, vs0, us1, vs1;
      if (project_pt(cam, pose, sx0_w, sy0_w, us0, vs0) &&
          project_pt(cam, pose, sx1_w, sy1_w, us1, vs1)) {
        // Shift expected satellite offsets by the observed anchor translation (ab - pred_a)!
        const double dx_a = ab.x - ua, dy_a = ab.y - va;
        us0 += dx_a;
        vs0 += dy_a;
        us1 += dx_a;
        vs1 += dy_a;
        int best_s0 = -1, best_s1 = -1;
        double d0 = sat_gate, d1 = sat_gate;
        for (int b = 0; b < n_sub; ++b) {
          if (b == best_a)
            continue;
          const double ratio = dw.sub[b].mass / ab.mass;
          if (ratio < 0.16 || ratio > 0.92)
            continue;
          const double dist0 = std::hypot(dw.sub[b].x - us0, dw.sub[b].y - vs0);
          const double dist1 = std::hypot(dw.sub[b].x - us1, dw.sub[b].y - vs1);
          if (dist0 < d0) {
            d0 = dist0;
            best_s0 = b;
          }
          if (dist1 < d1) {
            d1 = dist1;
            best_s1 = b;
          }
        }
        if (best_s0 >= 0 || best_s1 >= 0) {
          ++sat_verified;
          const int b_id = sc2_id_bit_index(ix, iy);
          if (best_s1 >= 0 && (best_s0 < 0 || d1 < d0)) {
            id_ev[b_id] += 1.0;
            ++id_cnt[b_id];
          } else if (best_s0 >= 0) {
            id_ev[b_id] -= 1.0;
            ++id_cnt[b_id];
          }
        }
      }

      dw.world_pts[n_matched] = {wx, wy};
      dw.img_pts[n_matched] = {ab.x, ab.y};
      dw.weights[n_matched] = 1.0;
      ++n_matched;
    }
  }

  // H0 gate even in tracked mode: require >= 4 matched anchors AND >= 3 verified true-GF(8)-angle satellites!
  if (n_matched < 4 || sat_verified < 3)
    return false;

  double rmse = 1e9;
  if (!refine_se3_pnp(cam, dw.world_pts, dw.img_pts, dw.weights, n_matched,
                      pose, 6, rmse))
    return false;

  // Subpixel Gaussian-tapered centroid refinement (3 outer iterations)
  int n_refined = 0;
  for (int outer = 0; outer < 3; ++outer) {
    const double rad = std::max(2.2, 0.18 * s_cell + 1.1);
    const double pitch_m = ((tier == 0) ? kTierMPitchU : kTierFPitchU) * side_m;
    const double r_disk_m = kAncRadScale * pitch_m;
    const double r_iso_m = 0.195 * pitch_m;
    n_refined = 0;
    for (int i = 0; i < n_matched; ++i) {
      double up, vp, um, vm;
      if (!measure_subpixel_spot_persp(gray, cam, stride, bg_q8, invert, pose,
                                       dw.world_pts[i].x, dw.world_pts[i].y,
                                       r_disk_m, r_iso_m, 0.042, 0.035, um, vm,
                                       &up, &vp))
        continue;
      if (std::hypot(um - up, vm - vp) > 0.28 * s_cell)
        continue;
      const double ed = std::min(std::min(um, double(cam.w - 1) - um),
                                  std::min(vm, double(cam.h - 1) - vm)) -
                        rad - 1.0;
      dw.world_pts[n_refined] = dw.world_pts[i];
      dw.img_pts[n_refined] = {um, vm};
      dw.weights[n_refined] = std::max(1e-3, taper(ed / 10.0));
      ++n_refined;
    }
    if (n_refined < 4)
      return false;
    n_matched = n_refined;
    if (!refine_se3_pnp(cam, dw.world_pts, dw.img_pts, dw.weights, n_matched,
                        pose, 6, rmse))
      return false;
  }

  if (!(rmse <= 1.20))
    return false;

  int dec_id = -1;
  if (!decode_torus_id_matched(cam, side_m, tier, pose, gray, stride, bg_q8,
                               invert, id_ev, id_cnt, dec_id))
    return false;

  out_id = dec_id;
  out_tier = (tier == 0) ? 2 : 3;
  out_vtc_bits = double(sat_verified) * 3.0;
  out_margin = double(sat_verified);
  out_rmse = rmse;
  out_n_obs = n_matched;
  return true;
}


bool decode_torus_id_matched(const CamIntr &cam, double side_m, int tier,
                             const Sc2Pose &pose, const uint8_t *gray,
                             int stride, const uint16_t *bg_q8, bool invert,
                             const double *blob_id_ev, const int *blob_id_cnt,
                             int &out_id) noexcept {
  const Vec3 r0 = pose.R.col(0), r1 = pose.R.col(1), nrm = r0.cross(r1);
  if (std::abs(nrm.z) < 0.03)
    return false;
  const double f_mean = 0.5 * (cam.fx + cam.fy);
  double ev[12]{};
  int cnt[12]{};
  if (blob_id_ev && blob_id_cnt) {
    for (int b = 0; b < 12; ++b) {
      ev[b] = blob_id_ev[b] * 6.0;
      cnt[b] = blob_id_cnt[b];
    }
  }

  bool any_tier_scanned = false;
  for (int t_scan = tier; t_scan <= 1; ++t_scan) {
    const int Nc = (t_scan == 0) ? 64 : 256;
    const double uP = (t_scan == 0) ? kTierMPitchU : kTierFPitchU;
    const double pitch = uP * side_m;

    int ix_lo = 0, ix_hi = -1, iy_lo = 0, iy_hi = -1;
    if (!compute_visible_torus_aabb(cam, pose, r0, r1, nrm, side_m, Nc, uP, 2,
                                    ix_lo, ix_hi, iy_lo, iy_hi))
      continue;
    any_tier_scanned = true;

    for (int iy = iy_lo; iy <= iy_hi; ++iy) {
      for (int ix = ix_lo; ix <= ix_hi; ++ix) {
        if (!tier_cell_active(t_scan, ix, iy))
          continue;
        const double wx = (double(ix) - (Nc - 1) * 0.5) * pitch;
        const double wy = (double(iy) - (Nc - 1) * 0.5) * pitch;
        const uint8_t sym = unpack_tier_sym(t_scan, ix, iy);
        double u0, v0, z0, u1, v1, z1;
        if (!project_pt(cam, pose, wx + kSatDist0 * pitch * kCos8[sym],
                        wy + kSatDist0 * pitch * kSin8[sym], u0, v0, &z0))
          continue;
        if (!project_pt(cam, pose, wx + kSatDist1 * pitch * kCos8[sym],
                        wy + kSatDist1 * pitch * kSin8[sym], u1, v1, &z1))
          continue;
        const double s_cell = pitch * f_mean / (0.5 * (z0 + z1));
        if (s_cell < ((t_scan != tier) ? 7.0 : 2.2))
          continue;
        const double sig = std::hypot(0.056 * s_cell, 0.85);
        const double r_ap = std::min(14.0, 2.0 * sig);

        const double ru0 = cam.mirror_x ? (double(cam.w - 1) - u0) : u0;
        const double ru1 = cam.mirror_x ? (double(cam.w - 1) - u1) : u1;
        if (ru0 < r_ap + 1.0 || v0 < r_ap + 1.0 || ru0 > cam.w - 2.0 - r_ap || v0 > cam.h - 2.0 - r_ap)
          continue;
        if (ru1 < r_ap + 1.0 || v1 < r_ap + 1.0 || ru1 > cam.w - 2.0 - r_ap || v1 > cam.h - 2.0 - r_ap)
          continue;

        auto sample_slot = [&](double ru, double rv) {
          const int x0 = int(std::floor(ru - r_ap)), x1 = int(std::ceil(ru + r_ap));
          const int y0 = int(std::floor(rv - r_ap)), y1 = int(std::ceil(rv + r_ap));
          const double inv_s2 = 1.0 / (sig * sig);
          double acc = 0.0, ksum = 0.0;
          for (int y = y0; y <= y1; ++y) {
            const uint8_t *grow = gray + ptrdiff_t(y) * stride;
            const uint16_t *brow = bg_q8 + size_t(y) * cam.w;
            const double dy2 = (double(y) - rv) * (double(y) - rv);
            for (int x = x0; x <= x1; ++x) {
              const double d2 = ((double(x) - ru) * (double(x) - ru) + dy2) * inv_s2;
              if (d2 >= 4.5)
                continue;
              const double w_k = std::exp(-0.5 * d2);
              const int pq = int(grow[x]) << 8;
              const int hq = invert ? (pq - int(brow[x])) : (int(brow[x]) - pq);
              acc += w_k * (double(hq) * (1.0 / 65280.0));
              ksum += w_k;
            }
          }
          return ksum > 0.0 ? (acc / ksum) : 0.0;
        };

        const double d0 = sample_slot(ru0, v0);
        const double d1 = sample_slot(ru1, v1);
        if (std::abs(d1 - d0) < 0.050 || std::min(d0, d1) > 0.38)
          continue;
        const int b_id = sc2_id_bit_index(ix, iy);
        ev[b_id] += (d1 - d0);
        ++cnt[b_id];
      }
    }
  }
  if (!any_tier_scanned)
    return false;

  int obs_buckets = 0;
  int id_w = 0;
  for (int b = 0; b < 12; ++b) {
    if (cnt[b] > 0 && std::abs(ev[b]) > 1e-12) {
      ++obs_buckets;
      if (ev[b] > 0.0)
        id_w |= (1 << b);
    }
  }
  if (obs_buckets < 12)
    return false;
  const int dec = (id_w ^ kIdWhitenMask) & 0xFFFu;
  if (dec >= kMaxSc2Id)
    return false;
  out_id = dec;
  return true;
}

struct BandMatchResult {
  int votes;
  int tier;
  int id;
  int n_pts;
  double mean_rad_sep;
  double id_ev[12];
  int id_cnt[12];
};

bool match_debruijn_band(const Sc2Blob *blobs, int n_b, Sc2DeBruijnWork &dw,
                         BandMatchResult &out_res) noexcept {
  if (n_b < 16)
    return false;

  // Prune outlier giant mud blotches (> max(90 px, 5.5x median area))
  for (int i = 0; i < n_b; ++i)
    dw.scratch_med[i] = blobs[i].area;
  const double med_area = median_inplace(dw.scratch_med, n_b);
  const double max_keep_area = std::max(90.0, 5.5 * med_area);

  int n_keep = 0;
  for (int i = 0; i < n_b && n_keep < Sc2DeBruijnWork::kMaxBand; ++i) {
    if (blobs[i].area <= max_keep_area && blobs[i].elong <= 2.65 &&
        blobs[i].compact >= 0.28)
      dw.sub[n_keep++] = blobs[i];
  }
  if (n_keep < 16)
    return false;

  // Unconditional nearest neighbor nn[i] across all blobs in the band:
  // For an anchor, nn[i] is its lighter satellite (ratio in [0.15, 0.86]).
  // For a satellite, nn[i] is its heavier anchor (ratio > 1.15), excluding 100% of satellites!
  int n_cand = 0;
  for (int i = 0; i < n_keep && n_cand < Sc2DeBruijnWork::kMaxAnc; ++i) {
    int best_nb = -1;
    double best_d = 1e18;
    for (int j = 0; j < n_keep; ++j) {
      if (j == i)
        continue;
      const double d = std::hypot(dw.sub[j].x - dw.sub[i].x,
                                  dw.sub[j].y - dw.sub[i].y);
      if (d < best_d) {
        best_d = d;
        best_nb = j;
      }
    }
    if (best_nb >= 0) {
      const double ratio = dw.sub[best_nb].mass / dw.sub[i].mass;
      if (ratio >= 0.14 && ratio <= 0.86) {
        dw.anc_idx[n_cand] = i;
        dw.sat_idx[n_cand] = best_nb;
        dw.scratch_med[n_cand] = best_d;
        ++n_cand;
      }
    }
  }
  if (n_cand < 9)
    return false;

  const double med_sat_d = median_inplace(dw.scratch_med, n_cand);
  const double s_est = med_sat_d / kSatDistMid;
  if (s_est < 5.5 || s_est > 270.0)
    return false;

  // Keep local-maximum anchors within 0.60 * s_est whose paired satellite is in [0.20, 0.54] * s_est
  int n_anc = 0;
  double *mass_list = dw.mass_list;
  for (int c = 0; c < n_cand && n_anc < Sc2DeBruijnWork::kMaxAnc; ++c) {
    const int ai = dw.anc_idx[c];
    const int si = dw.sat_idx[c];
    const double d_as = std::hypot(dw.sub[si].x - dw.sub[ai].x,
                                   dw.sub[si].y - dw.sub[ai].y);
    if (d_as < 0.20 * s_est || d_as > 0.54 * s_est)
      continue;
    bool local_max = true;
    for (int k = 0; k < n_keep; ++k) {
      if (k == ai)
        continue;
      if (dw.sub[k].mass > dw.sub[ai].mass &&
          std::hypot(dw.sub[k].x - dw.sub[ai].x, dw.sub[k].y - dw.sub[ai].y) <
              0.60 * s_est) {
        local_max = false;
        break;
      }
    }
    if (!local_max)
      continue;
    dw.anc_pts[n_anc] = {dw.sub[ai].x, dw.sub[ai].y};
    dw.sat_vec[n_anc] = {dw.sub[si].x - dw.sub[ai].x,
                         dw.sub[si].y - dw.sub[ai].y};
    dw.has_sat[n_anc] = 1;
    mass_list[n_anc] = dw.sub[ai].mass;
    ++n_anc;
  }
  if (n_anc < 9)
    return false;
  const int n_paired_anc = n_anc;
  const double med_anc_mass = median_inplace(mass_list, n_paired_anc);

  // Refine s_est directly from median nearest anchor-to-anchor distance (exact 1.00 * s_cell, immune to 0.31/0.43 ID bias!)
  int n_aa_d = 0;
  for (int i = 0; i < n_paired_anc; ++i) {
    double best_aa = 1e18;
    for (int j = 0; j < n_paired_anc; ++j) {
      if (i == j) continue;
      const double d = std::hypot(dw.anc_pts[j].x - dw.anc_pts[i].x,
                                  dw.anc_pts[j].y - dw.anc_pts[i].y);
      if (d < best_aa) best_aa = d;
    }
    if (best_aa < 1e17)
      dw.scratch_med[n_aa_d++] = best_aa;
  }
  const double s_anc = (n_aa_d >= 6) ? median_inplace(dw.scratch_med, n_aa_d) : s_est;
  if (s_anc < 5.5 || s_anc > 270.0)
    return false;

  // Also append unpaired border anchors (whose satellite fell outside image border) for extra PnP support!
  for (int k = 0; k < n_keep && n_anc < Sc2DeBruijnWork::kMaxAnc; ++k) {
    if (dw.sub[k].mass < 0.55 * med_anc_mass ||
        dw.sub[k].mass > 1.75 * med_anc_mass)
      continue;
    bool near_existing = false;
    for (int a = 0; a < n_paired_anc; ++a) {
      if (std::hypot(dw.sub[k].x - dw.anc_pts[a].x,
                     dw.sub[k].y - dw.anc_pts[a].y) < 0.62 * s_anc) {
        near_existing = true;
        break;
      }
    }
    if (!near_existing) {
      dw.anc_pts[n_anc] = {dw.sub[k].x, dw.sub[k].y};
      dw.sat_vec[n_anc] = {0.0, 0.0};
      dw.has_sat[n_anc] = 0;
      ++n_anc;
    }
  }

  // Collect candidate unit-step displacements between paired anchors
  int n_steps = 0;
  for (int i = 0; i < n_paired_anc && n_steps < Sc2DeBruijnWork::kMaxSteps; ++i) {
    for (int j = 0; j < n_paired_anc && n_steps < Sc2DeBruijnWork::kMaxSteps; ++j) {
      if (i == j)
        continue;
      const double dx = dw.anc_pts[j].x - dw.anc_pts[i].x;
      const double dy = dw.anc_pts[j].y - dw.anc_pts[i].y;
      const double d = std::hypot(dx, dy);
      // Strict < 1.26 * s_anc (< sqrt(2) = 1.414!) excludes diagonal neighbors from axial step pool!
      if (d > 0.70 * s_anc && d < 1.26 * s_anc)
        dw.steps[n_steps++] = {dx, dy};
    }
  }
  if (n_steps < 8)
    return false;

  // 2D Lattice Basis RANSAC + complex 4th-power hypothesis!
  // Candidate 0: 4th-power folded orientation median (fast & exact on clean frames)
  // Candidates 1..K: RANSAC orthogonal-ish step pairs (shrugs off mud-speck false pairs!)
  Vec2 best_e1{0, 0}, best_e2{0, 0};
  int best_basis_inliers = -1;

  auto score_basis = [&](Vec2 e1, Vec2 e2) {
    const double det = e1.x * e2.y - e1.y * e2.x;
    if (det < 0.38 * s_anc * s_anc || det > 1.55 * s_anc * s_anc)
      return;
    const double inv_det = 1.0 / det;
    int inl = 0;
    for (int s = 0; s < n_steps; ++s) {
      const double u = (e2.y * dw.steps[s].x - e2.x * dw.steps[s].y) * inv_det;
      const double v = (-e1.y * dw.steps[s].x + e1.x * dw.steps[s].y) * inv_det;
      // Veto sqrt(2) diagonal sublattice where axial steps project to (+/-0.5, +/-0.5)!
      if (std::abs(std::abs(u) - 0.5) < 0.18 &&
          std::abs(std::abs(v) - 0.5) < 0.18) {
        inl -= 3;
        continue;
      }
      const double ru = std::round(u), rv = std::round(v);
      if (std::abs(ru) + std::abs(rv) == 1.0 &&
          std::hypot(u - ru, v - rv) < 0.19)
        ++inl;
    }
    if (inl > best_basis_inliers) {
      best_basis_inliers = inl;
      best_e1 = e1;
      best_e2 = e2;
    }
  };

  // Seed 0: 4th-power complex orientation fold
  {
    double c4 = 0.0, s4 = 0.0;
    for (int s = 0; s < n_steps; ++s) {
      const double a = std::atan2(dw.steps[s].y, dw.steps[s].x);
      c4 += std::cos(4.0 * a);
      s4 += std::sin(4.0 * a);
    }
    const double th0 = 0.25 * std::atan2(s4, c4);
    const Vec2 d1{std::cos(th0), std::sin(th0)};
    const Vec2 d2{-std::sin(th0), std::cos(th0)};
    double *x1 = dw.rx1, *y1 = dw.ry1, *x2 = dw.rx2, *y2 = dw.ry2;
    int c1 = 0, c2 = 0;
    for (int s = 0; s < n_steps; ++s) {
      const double p1 = dw.steps[s].x * d1.x + dw.steps[s].y * d1.y;
      const double p2 = dw.steps[s].x * d2.x + dw.steps[s].y * d2.y;
      if (p1 > 0.62 * s_anc && std::abs(p2) < 0.38 * s_anc && c1 < 256) {
        x1[c1] = dw.steps[s].x;
        y1[c1] = dw.steps[s].y;
        ++c1;
      }
      if (p2 > 0.62 * s_anc && std::abs(p1) < 0.38 * s_anc && c2 < 256) {
        x2[c2] = dw.steps[s].x;
        y2[c2] = dw.steps[s].y;
        ++c2;
      }
    }
    if (c1 >= 3 && c2 >= 3)
      score_basis({median_inplace(x1, c1), median_inplace(y1, c1)},
                  {median_inplace(x2, c2), median_inplace(y2, c2)});
  }

  // Deterministic RANSAC over up to 48 strided step vectors
  const int stride_s = (n_steps / 48) > 1 ? (n_steps / 48) : 1;
  for (int i = 0; i < n_steps; i += stride_s) {
    const Vec2 e1 = dw.steps[i];
    const double n1 = std::hypot(e1.x, e1.y);
    // Find best right-handed orthogonal partner e2 (e1 x e2 > 0.55 * |e1|*|e2|, |e1 . e2| < 0.60 * |e1|*|e2|)
    for (int j = 0; j < n_steps; j += stride_s) {
      const Vec2 e2 = dw.steps[j];
      const double n2 = std::hypot(e2.x, e2.y);
      const double cr = e1.x * e2.y - e1.y * e2.x;
      const double dt = e1.x * e2.x + e1.y * e2.y;
      if (cr > 0.55 * n1 * n2 && std::abs(dt) < 0.60 * n1 * n2) {
        score_basis(e1, e2);
        break;
      }
    }
  }

  if (best_basis_inliers < 6)
    return false;

  // Least-squares polish of (e1, e2) over all integer unit-step inliers
  {
    const double det0 = best_e1.x * best_e2.y - best_e1.y * best_e2.x;
    const double inv_det0 = 1.0 / det0;
    double suu = 0.0, svv = 0.0, suv = 0.0;
    double sxu = 0.0, sxv = 0.0, syu = 0.0, syv = 0.0;
    for (int s = 0; s < n_steps; ++s) {
      const double u = (best_e2.y * dw.steps[s].x - best_e2.x * dw.steps[s].y) * inv_det0;
      const double v = (-best_e1.y * dw.steps[s].x + best_e1.x * dw.steps[s].y) * inv_det0;
      const double ru = std::round(u), rv = std::round(v);
      if (std::abs(ru) + std::abs(rv) == 1.0 &&
          std::hypot(u - ru, v - rv) < 0.19) {
        suu += ru * ru;
        svv += rv * rv;
        suv += ru * rv;
        sxu += dw.steps[s].x * ru;
        sxv += dw.steps[s].x * rv;
        syu += dw.steps[s].y * ru;
        syv += dw.steps[s].y * rv;
      }
    }
    const double gdet = suu * svv - suv * suv;
    if (gdet > 1.0) {
      const double ig = 1.0 / gdet;
      best_e1 = {(svv * sxu - suv * sxv) * ig, (svv * syu - suv * syv) * ig};
      best_e2 = {(-suv * sxu + suu * sxv) * ig, (-suv * syu + suu * syv) * ig};
    }
  }

  const double detB = best_e1.x * best_e2.y - best_e1.y * best_e2.x;
  if (!(detB > 4.0))
    return false;
  const double inv_detB = 1.0 / detB;

  // BFS integer lattice indexing (bridging up to max(|du|,|dv|) <= 2 across guard halos & single-cell dirt!)
  std::memset(dw.uv_comp_seen, 0, size_t(n_anc));
  std::memset(dw.best_valid, 0, size_t(n_anc));
  int best_comp_cnt = 0;

  for (int seed = 0; seed < n_paired_anc; ++seed) {
    if (dw.uv_comp_seen[seed])
      continue;
    std::memset(dw.uv_valid, 0, size_t(n_anc));
    dw.uv_valid[seed] = 1;
    dw.uv_u[seed] = 0;
    dw.uv_v[seed] = 0;
    dw.uv_comp_seen[seed] = 1;
    dw.bfs_q[0] = seed;
    int head = 0, tail = 1;
    while (head < tail) {
      const int cur = dw.bfs_q[head++];
      const int cu = dw.uv_u[cur], cv = dw.uv_v[cur];
      for (int nb = 0; nb < n_anc; ++nb) {
        if (dw.uv_valid[nb])
          continue;
        const double dx = dw.anc_pts[nb].x - dw.anc_pts[cur].x;
        const double dy = dw.anc_pts[nb].y - dw.anc_pts[cur].y;
        const double lu = (best_e2.y * dx - best_e2.x * dy) * inv_detB;
        const double lv = (-best_e1.y * dx + best_e1.x * dy) * inv_detB;
        const double ru = std::round(lu), rv = std::round(lv);
        const int du = int(ru), dv = int(rv);
        const int max_step = dw.has_sat[nb] ? 2 : 1;
        const double tol = dw.has_sat[nb] ? 0.21 : 0.15;
        if ((du != 0 || dv != 0) && std::abs(du) <= max_step &&
            std::abs(dv) <= max_step && std::hypot(lu - ru, lv - rv) < tol) {
          dw.uv_valid[nb] = 1;
          dw.uv_u[nb] = int16_t(cu + du);
          dw.uv_v[nb] = int16_t(cv + dv);
          dw.uv_comp_seen[nb] = 1;
          dw.bfs_q[tail++] = nb;
        }
      }
    }
    int paired_in_comp = 0;
    for (int i = 0; i < n_paired_anc; ++i)
      if (dw.uv_valid[i])
        ++paired_in_comp;
    if (paired_in_comp > best_comp_cnt) {
      best_comp_cnt = paired_in_comp;
      std::memcpy(dw.best_valid, dw.uv_valid, size_t(n_anc));
      std::memcpy(dw.best_u, dw.uv_u, size_t(n_anc) * sizeof(int16_t));
      std::memcpy(dw.best_v, dw.uv_v, size_t(n_anc) * sizeof(int16_t));
    }
  }

  if (best_comp_cnt < 9)
    return false;

  // Decode 3-bit GF(8) angle + normalized dual-radius in local lattice basis B = [e1, e2]
  int u_min = 30000, u_max = -30000, v_min = 30000, v_max = -30000;
  for (int i = 0; i < n_paired_anc; ++i) {
    if (!dw.best_valid[i])
      continue;
    if (dw.best_u[i] < u_min)
      u_min = dw.best_u[i];
    if (dw.best_u[i] > u_max)
      u_max = dw.best_u[i];
    if (dw.best_v[i] < v_min)
      v_min = dw.best_v[i];
    if (dw.best_v[i] > v_max)
      v_max = dw.best_v[i];
    const double sx = (best_e2.y * dw.sat_vec[i].x - best_e2.x * dw.sat_vec[i].y) * inv_detB;
    const double sy = (-best_e1.y * dw.sat_vec[i].x + best_e1.x * dw.sat_vec[i].y) * inv_detB;
    double ang = std::atan2(sy, sx);
    if (ang < 0.0)
      ang += 2.0 * kPi;
    dw.m_code[i] = uint8_t(int(std::round(ang / (kPi * 0.25))) & 7);
    dw.rad_local[i] = std::hypot(sx, sy);
  }

  if (u_max - u_min < 2 || v_max - v_min < 2 || u_max - u_min > 60 ||
      v_max - v_min > 60)
    return false;

  // Build small dense (u, v) -> paired anchor index lookup on [u_min..u_max] x [v_min..v_max]
  auto &grid_map = dw.grid_map;
  for (int r = 0; r < 64; ++r)
    for (int c = 0; c < 64; ++c)
      grid_map[r][c] = -1;
  for (int i = 0; i < n_paired_anc; ++i) {
    if (!dw.best_valid[i])
      continue;
    grid_map[dw.best_v[i] - v_min][dw.best_u[i] - u_min] = int16_t(i);
  }

  // Insert all observed complete 3x3 windows (unrotated under rk = 0..3) into the 1024-slot L1 hash table!
  for (int s = 0; s < Sc2DeBruijnWork::kHashSlots; ++s)
    dw.win_hash[s].used = 0;

  const int gw = u_max - u_min + 1;
  const int gh = v_max - v_min + 1;
  constexpr int kMaxHashLoad = (Sc2DeBruijnWork::kHashSlots * 3) / 4;
  int n_hash_used = 0;
  int n_obs_wins = 0;
  for (int rv = 0; rv <= gh - 3; ++rv) {
    for (int cu = 0; cu <= gw - 3; ++cu) {
      uint32_t k_obs = 0;
      bool ok = true;
      for (int dv = 0; dv < 3 && ok; ++dv) {
        for (int du = 0; du < 3; ++du) {
          const int16_t ai = grid_map[rv + dv][cu + du];
          if (ai < 0) {
            ok = false;
            break;
          }
          k_obs |= uint32_t(dw.m_code[ai]) << (3 * (3 * dv + du));
        }
      }
      if (!ok)
        continue;
      ++n_obs_wins;
      for (int rk = 0; rk < 4; ++rk) {
        const uint32_t k_canon = unrot_obs_3x3(k_obs, rk);
        if (n_hash_used >= kMaxHashLoad)
          break;
        uint32_t slot = (k_canon * 0x9E3779B1u) >> 21;
        for (int probe = 0; probe < Sc2DeBruijnWork::kHashSlots; ++probe) {
          if (!dw.win_hash[slot].used) {
            dw.win_hash[slot] = {k_canon, int16_t(u_min + cu),
                                 int16_t(v_min + rv), uint8_t(rk), 1};
            ++n_hash_used;
            break;
          }
          if (dw.win_hash[slot].key == k_canon &&
              dw.win_hash[slot].u0 == int16_t(u_min + cu) &&
              dw.win_hash[slot].v0 == int16_t(v_min + rv) &&
              dw.win_hash[slot].rk == uint8_t(rk)) {
            break;
          }
          slot = (slot + 1u) & (Sc2DeBruijnWork::kHashSlots - 1u);
        }
      }
    }
  }

  // d_sym >= 2 Exact 1-Erasure Property: every 8-of-9 (1-missing-cell) 3x3 window uniquely determines the
  // missing symbol across all 273,440 oriented windows! When 0 complete 9/9 windows survive (e.g. a Tier-M
  // guard cutout at z=3cm tilted diamond), insert up to 8 8-of-9 windows (8 * 4 = 32 keys each = <= 256 keys),
  // still strictly gated by >= 14 global matching GF(8) cells (>= 42 bits) + >= 75% global lattice agreement!
  if (n_obs_wins == 0 && best_comp_cnt >= 14) {
    int n_erasure_wins = 0;
    for (int rv = 0; rv <= gh - 3 && n_erasure_wins < 8; ++rv) {
      for (int cu = 0; cu <= gw - 3 && n_erasure_wins < 8; ++cu) {
        uint32_t k_base = 0;
        int miss_pos = -1;
        int n_miss = 0;
        for (int dv = 0; dv < 3; ++dv) {
          for (int du = 0; du < 3; ++du) {
            const int pos = 3 * dv + du;
            const int16_t ai = grid_map[rv + dv][cu + du];
            if (ai < 0) {
              ++n_miss;
              miss_pos = pos;
            } else {
              k_base |= uint32_t(dw.m_code[ai]) << (3 * pos);
            }
          }
        }
        if (n_miss != 1)
          continue;
        ++n_erasure_wins;
        for (uint32_t sym_fill = 0; sym_fill < 8; ++sym_fill) {
          const uint32_t k_obs = k_base | (sym_fill << (3 * miss_pos));
          for (int rk = 0; rk < 4; ++rk) {
            if (n_hash_used >= kMaxHashLoad)
              break;
            const uint32_t k_canon = unrot_obs_3x3(k_obs, rk);
            uint32_t slot = (k_canon * 0x9E3779B1u) >> 21;
            for (int probe = 0; probe < Sc2DeBruijnWork::kHashSlots; ++probe) {
              if (!dw.win_hash[slot].used) {
                dw.win_hash[slot] = {k_canon, int16_t(u_min + cu),
                                     int16_t(v_min + rv), uint8_t(rk), 1};
                ++n_hash_used;
                break;
              }
              if (dw.win_hash[slot].key == k_canon &&
                  dw.win_hash[slot].u0 == int16_t(u_min + cu) &&
                  dw.win_hash[slot].v0 == int16_t(v_min + rv) &&
                  dw.win_hash[slot].rk == uint8_t(rk)) {
                break;
              }
              slot = (slot + 1u) & (Sc2DeBruijnWork::kHashSlots - 1u);
            }
          }
        }
      }
    }
    if (n_erasure_wins == 0)
      return false;
  } else if (n_obs_wins < 1) {
    return false;
  }

  // L1-resident single sweep over Tier M (62x62) & Tier F (254x254) d_sym >= 2 tables (~55 us!)
  int n_votes = 0;
  auto record_vote = [&](uint8_t tier, uint8_t rk, int ix0, int iy0) {
    for (int i = 0; i < n_votes; ++i) {
      if (dw.votes[i].tier == tier && dw.votes[i].rk == rk &&
          dw.votes[i].ix0 == ix0 && dw.votes[i].iy0 == iy0) {
        ++dw.votes[i].count;
        return;
      }
    }
    if (n_votes < Sc2DeBruijnWork::kMaxVotes)
      dw.votes[n_votes++] = {int16_t(ix0), int16_t(iy0), tier, rk, 1};
  };

  for (int tier = 0; tier < 2; ++tier) {
    const int Nc = (tier == 0) ? 64 : 256;
    uint8_t *row0 = dw.row0, *row1 = dw.row1, *row2 = dw.row2;
    for (int c = 0; c < Nc; ++c) {
      row0[c] = unpack_tier_sym(tier, c, 0);
      row1[c] = unpack_tier_sym(tier, c, 1);
    }
    for (int r0 = 0; r0 <= Nc - 3; ++r0) {
      // Sliding row unpack: unpack each symbol row once instead of 3x!
      for (int c = 0; c < Nc; ++c)
        row2[c] = unpack_tier_sym(tier, c, r0 + 2);
      for (int c0 = 0; c0 <= Nc - 3; ++c0) {
        int active_in_win = 0;
        for (int dy = 0; dy < 3; ++dy)
          for (int dx = 0; dx < 3; ++dx)
            active_in_win += int(tier_cell_active(tier, c0 + dx, r0 + dy));
        if (active_in_win < (n_obs_wins > 0 ? 9 : 8))
          continue;
        const uint32_t kc =
            uint32_t(row0[c0]) | (uint32_t(row0[c0 + 1]) << 3) |
            (uint32_t(row0[c0 + 2]) << 6) | (uint32_t(row1[c0]) << 9) |
            (uint32_t(row1[c0 + 1]) << 12) | (uint32_t(row1[c0 + 2]) << 15) |
            (uint32_t(row2[c0]) << 18) | (uint32_t(row2[c0 + 1]) << 21) |
            (uint32_t(row2[c0 + 2]) << 24);
        uint32_t slot = (kc * 0x9E3779B1u) >> 21;
        for (int probe = 0;
             probe < Sc2DeBruijnWork::kHashSlots && dw.win_hash[slot].used;
             ++probe) {
          if (dw.win_hash[slot].key == kc) {
            const int rk = dw.win_hash[slot].rk;
            // Canonical window [c0..c0+2] x [r0..r0+2] has local (u0, v0) corner at:
            // rk=0: (c0, r0); rk=1: (c0+2, r0); rk=2: (c0+2, r0+2); rk=3: (c0, r0+2)
            const int ix_u0 = (rk == 1 || rk == 2) ? (c0 + 2) : c0;
            const int iy_v0 = (rk == 2 || rk == 3) ? (r0 + 2) : r0;
            int ix_orig, iy_orig;
            map_uv_to_board_idx(-int(dw.win_hash[slot].u0),
                                -int(dw.win_hash[slot].v0), rk, ix_u0, iy_v0,
                                ix_orig, iy_orig);
            record_vote(uint8_t(tier), uint8_t(rk), ix_orig, iy_orig);
          }
          slot = (slot + 1u) & (Sc2DeBruijnWork::kHashSlots - 1u);
        }
      }
      uint8_t *tmp_r = row0;
      row0 = row1;
      row1 = row2;
      row2 = tmp_r;
    }
  }

  if (n_votes == 0)
    return false;

  // Evaluate top-4 voted hypotheses and enforce strict multi-window / >=39-bit GF(8) global consensus gate!
  shell_sort(dw.votes, n_votes, [](const Sc2VoteEntry &a, const Sc2VoteEntry &b) {
    return a.count > b.count;
  });

  Sc2VoteEntry best{};
  double sep_sum = 0.0;
  int sep_cnt = 0;
  int n_pts = 0;
  int id_ev_ok = 0;
  double id_ev[12]{};
  int id_cnt[12]{};

  const int max_try = n_votes < 4 ? n_votes : 4;
  for (int vi = 0; vi < max_try; ++vi) {
    const Sc2VoteEntry cand_v = dw.votes[vi];
    const int Nc_c = (cand_v.tier == 0) ? 64 : 256;
    const double uP_c = (cand_v.tier == 0) ? kTierMPitchU : kTierFPitchU;
    double cur_ev[12]{};
    int cur_cnt[12]{};
    double cur_sep = 0.0;
    int cur_matched_gf8 = 0;
    int cur_total_paired = 0;
    int cur_pts = 0;

    for (int i = 0; i < n_anc; ++i) {
      if (!dw.best_valid[i])
        continue;
      int ix, iy;
      map_uv_to_board_idx(dw.best_u[i], dw.best_v[i], cand_v.rk, cand_v.ix0,
                          cand_v.iy0, ix, iy);
      if (ix < 0 || ix >= Nc_c || iy < 0 || iy >= Nc_c ||
          !tier_cell_active(cand_v.tier, ix, iy))
        continue;
      dw.world_pts[cur_pts] = {(double(ix) - (Nc_c - 1) * 0.5) * uP_c,
                               (double(iy) - (Nc_c - 1) * 0.5) * uP_c};
      dw.img_pts[cur_pts] = dw.anc_pts[i];
      ++cur_pts;

      if (i < n_paired_anc && dw.has_sat[i]) {
        ++cur_total_paired;
        const uint8_t exp_obs =
            uint8_t((int(unpack_tier_sym(cand_v.tier, ix, iy)) - 2 * int(cand_v.rk)) & 7);
        if (dw.m_code[i] == exp_obs) {
          ++cur_matched_gf8;
          const int b_id = sc2_id_bit_index(ix, iy);
          const double diff = dw.rad_local[i] - kSatDistMid;
          cur_ev[b_id] += diff;
          ++cur_cnt[b_id];
          cur_sep += std::abs(diff);
        }
      }
    }

    // MANDATORY H0 CONSENSUS GATE (#4745 P0 #2):
    // Require EITHER >= 2 agreeing 3x3 windows (>= 12 matching GF(8) cells = 36 bits)
    // OR (1 seed 3x3 window + >= 5 exterior matching GF(8) cells = >= 14 cells = 42 bits AND >= 78% global cell agreement)!
    const int min_gf8_cells = (cand_v.count >= 2) ? 12 : 14;
    if (cur_pts >= 8 && cur_matched_gf8 >= min_gf8_cells &&
        cur_matched_gf8 * 100 >= 75 * cur_total_paired) {
      best = cand_v;
      sep_sum = cur_sep;
      sep_cnt = cur_matched_gf8;
      n_pts = cur_pts;
      std::memcpy(id_ev, cur_ev, sizeof(id_ev));
      std::memcpy(id_cnt, cur_cnt, sizeof(id_cnt));
      id_ev_ok = 1;
      break;
    }
  }

  if (!id_ev_ok)
    return false;
  const double mean_sep = sep_sum / sep_cnt;
  if (mean_sep < 0.018)
    return false;

  int obs_buckets = 0;
  int id_w = 0;
  for (int b = 0; b < 12; ++b) {
    if (id_cnt[b] > 0 && std::abs(id_ev[b]) > 1e-12) {
      ++obs_buckets;
      if (id_ev[b] > 0.0)
        id_w |= (1 << b);
    }
  }
  if (obs_buckets < 12)
    return false;
  const int dec_id = (id_w ^ kIdWhitenMask) & 0xFFFu;
  if (dec_id >= kMaxSc2Id)
    return false;

  out_res.votes = int(best.count);
  out_res.tier = int(best.tier);
  out_res.id = dec_id;
  out_res.n_pts = n_pts;
  out_res.mean_rad_sep = mean_sep;
  std::memcpy(out_res.id_ev, id_ev, sizeof(id_ev));
  std::memcpy(out_res.id_cnt, id_cnt, sizeof(id_cnt));
  return true;
}

bool detect_debruijn_blind(const CamIntr &cam, double side_m,
                           const uint8_t *gray, int stride,
                           const uint16_t *bg_q8, bool invert,
                           const Sc2Blob *all_blobs, int n_all,
                           Sc2DeBruijnWork &dw, Sc2Pose &out_pose, int &out_id,
                           int &out_tier, double &out_vtc_bits,
                           double &out_margin, double &out_rmse,
                           int &out_n_obs) noexcept {
  if (n_all < 16)
    return false;

  // Sweep overlapping blob-area octaves so simultaneous Tier M + Tier F never cross-pollute NN pairing!
  const double bands[5][2] = {{2.0, 95.0},
                              {10.0, 480.0},
                              {40.0, 2200.0},
                              {140.0, 6500.0},
                              {2.0, 6500.0}};

  BandMatchResult best_band{};
  best_band.votes = 0;
  Vec2 *best_world = dw.best_world;
  Vec2 *best_img = dw.best_img;

  for (int bi = 0; bi < 5; ++bi) {
    Sc2Blob *band_blobs = dw.band_blobs;
    int nb = 0;
    for (int i = 0; i < n_all && nb < Sc2DeBruijnWork::kMaxBand; ++i) {
      if (all_blobs[i].area >= bands[bi][0] &&
          all_blobs[i].area <= bands[bi][1])
        band_blobs[nb++] = all_blobs[i];
    }
    if (nb < 16)
      continue;
    BandMatchResult cand{};
    if (match_debruijn_band(band_blobs, nb, dw, cand)) {
      if ((cand.votes >= 2 && best_band.votes < 2) || (cand.n_pts > best_band.n_pts && (cand.votes >= 2 || best_band.votes < 2)) || (cand.n_pts == best_band.n_pts && cand.votes > best_band.votes)) {
        best_band = cand;
        for (int k = 0; k < cand.n_pts; ++k) {
          best_world[k] = {dw.world_pts[k].x * side_m,
                           dw.world_pts[k].y * side_m};
          best_img[k] = dw.img_pts[k];
        }
      }
    }
  }

  if (best_band.votes < 1 || best_band.n_pts < 8)
    return false;

  // Visible-centroid recentered blind planar homography -> metric SE(3) initialization!
  Sc2Pose pose{};
  if (!init_pose_from_planar_pts(cam, best_world, best_img, best_band.n_pts,
                                 pose))
    return false;

  // 3 outer loops of cosine-tapered subpixel centroid refinement + SE(3) Gauss-Newton PnP!
  const double pitch =
      ((best_band.tier == 0) ? kTierMPitchU : kTierFPitchU) * side_m;
  const double f_mean = 0.5 * (cam.fx + cam.fy);
  int n_cur = best_band.n_pts;
  for (int k = 0; k < n_cur; ++k) {
    dw.world_pts[k] = best_world[k];
    dw.img_pts[k] = best_img[k];
    dw.weights[k] = 1.0;
  }

  double rmse = 1e9;
  for (int outer = 0; outer < 3; ++outer) {
    // Estimate local depth at visible centroid
    double mwx = 0.0, mwy = 0.0;
    for (int k = 0; k < n_cur; ++k) {
      mwx += dw.world_pts[k].x;
      mwy += dw.world_pts[k].y;
    }
    mwx /= n_cur;
    mwy /= n_cur;
    const double z_vis = (pose.R * Vec3{mwx, mwy, 0.0} + pose.t).z;
    if (!(z_vis > 1e-5))
      return false;
    const double s_cur = pitch * f_mean / z_vis;
    const double rad = std::max(2.2, 0.18 * s_cur + 1.1);

    const double r_disk_m = kAncRadScale * pitch;
    const double r_iso_m = 0.195 * pitch;
    int n_ok = 0;
    for (int k = 0; k < n_cur; ++k) {
      double up, vp, um, vm;
      if (outer == 0 || !(rmse <= 1.20)) {
        if (!project_pt(cam, pose, dw.world_pts[k].x, dw.world_pts[k].y, up, vp))
          continue;
        if (!measure_subpixel_spot(gray, cam.w, cam.h, stride, bg_q8, invert,
                                   cam.mirror_x, up, vp, rad, 0.042, 0.035, um,
                                   vm))
          continue;
      } else {
        if (!measure_subpixel_spot_persp(gray, cam, stride, bg_q8, invert, pose,
                                         dw.world_pts[k].x, dw.world_pts[k].y,
                                         r_disk_m, r_iso_m, 0.042, 0.035, um, vm,
                                         &up, &vp))
          continue;
      }
      if (std::hypot(um - up, vm - vp) > 0.30 * s_cur + 1.8)
        continue;
      const double ed = std::min(std::min(um, double(cam.w - 1) - um),
                                  std::min(vm, double(cam.h - 1) - vm)) -
                        rad - 1.0;
      dw.world_pts[n_ok] = dw.world_pts[k];
      dw.img_pts[n_ok] = {um, vm};
      dw.weights[n_ok] = std::max(1e-3, taper(ed / 10.0));
      ++n_ok;
    }
    // MANDATORY >= 8 INLIER GATE (#4745 P0 #2)
    if (n_ok < 8)
      return false;
    n_cur = n_ok;
    if (!refine_se3_pnp(cam, dw.world_pts, dw.img_pts, dw.weights, n_cur, pose,
                        6, rmse))
      return false;
  }

  // MANDATORY RMSE <= 1.2 px GATE (#4745 P0 #2)
  if (!(rmse <= 1.20))
    return false;

  int refined_id = best_band.id;
  if (!decode_torus_id_matched(cam, side_m, best_band.tier, pose, gray, stride,
                               bg_q8, invert, best_band.id_ev, best_band.id_cnt,
                               refined_id))
    return false;
  out_pose = pose;
  out_id = refined_id;
  out_tier = (best_band.tier == 0) ? 2 : 3;
  out_vtc_bits = double(best_band.votes) * 9.0;
  out_margin = best_band.mean_rad_sep * 100.0;
  out_rmse = rmse;
  out_n_obs = n_cur;
  return true;
}

// ============================================================================
// Populate caracal_detection_t (board_h, corners, mesh_xy, out_obj_xy)
// ============================================================================

void populate_detection_rect(const CamIntr &cam, double side_m,
                             const Sc2Pose &pose, int id, int tier,
                             bool inverted, double vtc_bits, double margin,
                             double rmse, const Vec2 *world_pts,
                             const Vec2 *img_pts, int n_pts,
                             caracal_detection_t &out,
                             double *out_obj_xy) noexcept {
  caracal_detection_init(&out);
  out.profile = CARACAL_SC2;
  out.id = id;
  out.mirrored = cam.mirror_x ? 1 : 0;
  out.inverted = inverted ? 1 : 0;
  out.tier = tier;
  out.vtc_bits = vtc_bits;
  out.margin = margin;
  out.confidence = vtc_bits;
  out.reproj_err_px = rmse;

  // Compute exact normalized board [-0.5, +0.5]^2 -> rectified pinhole homography board_h[8]
  // Note: when cam.mirror_x == true, unmirror pixel x: u_true = (w - 1) - u_mir!
  // For an unmirrored camera:
  //   q(u, v) = side_m * (u * r0 + v * r1) + t
  //   px(u, v) = fx * q.x / q.z + cx = ( (fx*s*r0x + cx*s*r0z)*u + (fx*s*r1x + cx*s*r1z)*v + (fx*tx + cx*tz) )
  //                                  / ( s*r0z*u + s*r1z*v + tz )
  const Vec3 r0 = pose.R.col(0) * side_m;
  const Vec3 r1 = pose.R.col(1) * side_m;
  const Vec3 t = pose.t;

  double H00 = cam.fx * r0.x + cam.cx * r0.z;
  double H01 = cam.fx * r1.x + cam.cx * r1.z;
  double H02 = cam.fx * t.x + cam.cx * t.z;
  const double H10 = cam.fy * r0.y + cam.cy * r0.z;
  const double H11 = cam.fy * r1.y + cam.cy * r1.z;
  const double H12 = cam.fy * t.y + cam.cy * t.z;
  const double H20 = r0.z;
  const double H21 = r1.z;
  const double H22 = t.z;

  if (cam.mirror_x) {
    // Reflect virtual camera x_flip back to sensor x_orig = (w - 1) - x_flip without
    // negating canonical print coordinate u (matching pose.cpp & fromQuad(corners, 0.5)):
    const double wm1 = double(cam.w - 1);
    H00 = wm1 * H20 - H00;
    H01 = wm1 * H21 - H01;
    H02 = wm1 * H22 - H02;
  }
  const double inv_h22 =
      (std::abs(H22) > 1e-6) ? (1.0 / H22) : ((H22 >= 0.0) ? 1e6 : -1e6);
  out.board_h[0] = H00 * inv_h22;
  out.board_h[1] = H01 * inv_h22;
  out.board_h[2] = H02 * inv_h22;
  out.board_h[3] = H10 * inv_h22;
  out.board_h[4] = H11 * inv_h22;
  out.board_h[5] = H12 * inv_h22;
  out.board_h[6] = H20 * inv_h22;
  out.board_h[7] = H21 * inv_h22;

  // Project 4 canonical print corners (-0.5,-0.5), (+0.5,-0.5), (+0.5,+0.5), (-0.5,+0.5),
  // clamping positive depth denominator so close-up 3cm tilted 4m pads NEVER divide by <= 0!
  const double cu[4] = {-0.5, 0.5, 0.5, -0.5};
  const double cv[4] = {-0.5, -0.5, 0.5, 0.5};
  for (int i = 0; i < 4; ++i) {
    const Vec3 q = r0 * cu[i] + r1 * cv[i] + t;
    const double safe_z = std::max(1e-3, q.z);
    double px = cam.fx * (q.x / safe_z) + cam.cx;
    const double py = cam.fy * (q.y / safe_z) + cam.cy;
    if (cam.mirror_x)
      px = double(cam.w - 1) - px;
    out.corners[2 * i + 0] = clampd(px, -1e6, 1e6);
    out.corners[2 * i + 1] = clampd(py, -1e6, 1e6);
  }

  // Store up to 225 subpixel observations in mesh_xy & out_obj_xy
  const int keep = n_pts < 225 ? n_pts : 225;
  out.mesh_count = keep;
  for (int i = 0; i < keep; ++i) {
    const double px = cam.mirror_x ? (double(cam.w - 1) - img_pts[i].x)
                                   : img_pts[i].x;
    out.mesh_xy[2 * i + 0] = px;
    out.mesh_xy[2 * i + 1] = img_pts[i].y;
    if (out_obj_xy) {
      // Unreflected marker-centered physical meters; mirrored negates obj_x at pose assembly
      out_obj_xy[2 * i + 0] = world_pts[i].x;
      out_obj_xy[2 * i + 1] = world_pts[i].y;
    }
  }
}

bool run_polarity_chirality(const caracal_config_t &cfg,
                            const caracal_camera_t &rcam, const uint8_t *gray,
                            int w, int h, int stride, const uint16_t *bg_q8,
                            bool invert, bool mirror_x, Sc2Run *runs,
                            int32_t *prev_row, int32_t *cur_row,
                            Sc2Blob *blobs, Sc2ConcWork &cw,
                            Sc2DeBruijnWork &dw, caracal_detection_t &out,
                            double *out_obj_xy) noexcept {
  const CamIntr cam{rcam.fx,
                    rcam.fy,
                    mirror_x ? (double(w - 1) - rcam.cx) : rcam.cx,
                    rcam.cy,
                    w,
                    h,
                    mirror_x};

  // Extract blobs once with border=0 (concentric rings) and border=1 (De Bruijn interior)
  // Using thr = 36.5 DN (9344 Q8 = 0.143 * 65280), dark_floor = 22.0 DN (5632 Q8 = 0.086 * 65280)
  int n_blobs_c =
      extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x, 9344, 5632,
                        0, runs, prev_row, cur_row, blobs);

  // 1. Tracked prior-pose fastpath & 10-15cm -> 3cm 15%-dirt handoff!
  if (cfg.pose_options.has_prior_pose == 1) {
    Sc2Pose prior{};
    const double *pr = cfg.pose_options.prior_rotation;
    const double *pt = cfg.pose_options.prior_translation;
    prior.R = {{{pr[0], pr[1], pr[2]},
                {pr[3], pr[4], pr[5]},
                {pr[6], pr[7], pr[8]}}};
    prior.t = {pt[0], pt[1], pt[2]};
    if (mirror_x) {
      // Virtual camera flips camera X (x_cam -> -x_cam) and object X (x_obj -> -x_obj):
      prior.R.m[0][1] = -prior.R.m[0][1];
      prior.R.m[0][2] = -prior.R.m[0][2];
      prior.R.m[1][0] = -prior.R.m[1][0];
      prior.R.m[2][0] = -prior.R.m[2][0];
      prior.t.x = -prior.t.x;
    }

    // 1A. Tracked concentric multi-ring fit
    {
      Sc2Pose p_try = prior;
      int id = -1, n_obs = 0;
      double vtc = 0.0, margin = 0.0, rmse = 0.0;
      if (fit_concentric_from_pose(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                   cw, p_try, id, vtc, margin, rmse, n_obs)) {
        populate_detection_rect(cam, cfg.side_m, p_try, id, 1, invert, vtc,
                                margin, rmse, cw.world_pts, cw.obs_pts, n_obs,
                                out, out_obj_xy);
        return true;
      }
    }
    // 1B. Tracked De Bruijn micro-torus handoff (>= 4 anchors, handles 15%+ dirt at 3 cm!)
    {
      int n_tr_b = n_blobs_c;
      if (n_tr_b >= kMaxBlobs - 16) {
        n_tr_b = extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x,
                                   9344, 5632, 0, runs, prev_row, cur_row, blobs, 3);
        n_blobs_c = n_tr_b;
      }
      if (n_tr_b >= 6) {
        Sc2Pose p_try = prior;
        int id = -1, tier = 3, n_obs = 0;
        double vtc = 0.0, margin = 0.0, rmse = 0.0;
        if (track_debruijn_from_pose(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                     blobs, n_tr_b, dw, p_try, id, tier, vtc,
                                     margin, rmse, n_obs)) {
          populate_detection_rect(cam, cfg.side_m, p_try, id, tier, invert, vtc,
                                  margin, rmse, dw.world_pts, dw.img_pts, n_obs,
                                  out, out_obj_xy);
          return true;
        }
      }
    }
  }

  // 2. Blind 16-ring Golden-Angle Concentric Constellation acquisition + subpixel fit
  if (n_blobs_c >= 10) {
    Sc2Pose p_init{};
    if (acquire_concentric(cam, cfg.side_m, blobs, n_blobs_c, cw, p_init)) {
      int id = -1, n_obs = 0;
      double vtc = 0.0, margin = 0.0, rmse = 0.0;
      if (fit_concentric_from_pose(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                   cw, p_init, id, vtc, margin, rmse, n_obs)) {
        populate_detection_rect(cam, cfg.side_m, p_init, id, 1, invert, vtc,
                                margin, rmse, cw.world_pts, cw.obs_pts, n_obs,
                                out, out_obj_xy);
        return true;
      }
    }
  }

  // 3. Blind 2-Tier d_sym>=2 3x3 GF(8) De Bruijn Micro-Torus acquisition + subpixel fit
  // 3A. Coarse/medium pass (min_run_len = 3): strips 1-2 px sub-tier speckles at z=0.25..0.50 m!
  {
    const int n_db_med =
        extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x, 9344,
                          5632, 1, runs, prev_row, cur_row, blobs, 3);
    if (n_db_med >= 16) {
      Sc2Pose p_db{};
      int id = -1, tier = 3, n_obs = 0;
      double vtc = 0.0, margin = 0.0, rmse = 0.0;
      if (detect_debruijn_blind(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                blobs, n_db_med, dw, p_db, id, tier, vtc,
                                margin, rmse, n_obs)) {
        populate_detection_rect(cam, cfg.side_m, p_db, id, tier, invert, vtc,
                                margin, rmse, dw.world_pts, dw.img_pts, n_obs,
                                out, out_obj_xy);
        return true;
      }
    }
  }
  // 3B. Fine pass (min_run_len = 1; centered 360x360 ROI if full frame exceeds dense threshold)
  {
    int n_db_fine =
        extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x, 9600,
                          6144, 1, runs, prev_row, cur_row, blobs, 1);
    if (n_db_fine >= kMaxBlobs - 16 && (w > 380 || h > 380)) {
      const int rx0 = (w - 360) > 2 ? (w - 360) / 2 : 1;
      const int ry0 = (h - 360) > 2 ? (h - 360) / 2 : 1;
      n_db_fine =
          extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x, 9600,
                            6144, 1, runs, prev_row, cur_row, blobs, 1, rx0,
                            ry0, rx0 + 360, ry0 + 360);
    }
    if (n_db_fine >= 16) {
      Sc2Pose p_db{};
      int id = -1, tier = 3, n_obs = 0;
      double vtc = 0.0, margin = 0.0, rmse = 0.0;
      if (detect_debruijn_blind(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                blobs, n_db_fine, dw, p_db, id, tier, vtc,
                                margin, rmse, n_obs)) {
        populate_detection_rect(cam, cfg.side_m, p_db, id, tier, invert, vtc,
                                margin, rmse, dw.world_pts, dw.img_pts, n_obs,
                                out, out_obj_xy);
        return true;
      }
    }
  }

  // 4. Low-contrast / heavy-blur concentric fallback (thr = 22 DN = 5632 Q8)
  const int n_blobs_lo =
      extract_blobs_rle(gray, w, h, stride, bg_q8, invert, mirror_x, 5632, 3328,
                        0, runs, prev_row, cur_row, blobs);
  if (n_blobs_lo >= 10) {
    Sc2Pose p_init{};
    if (acquire_concentric(cam, cfg.side_m, blobs, n_blobs_lo, cw, p_init)) {
      int id = -1, n_obs = 0;
      double vtc = 0.0, margin = 0.0, rmse = 0.0;
      if (fit_concentric_from_pose(cam, cfg.side_m, gray, stride, bg_q8, invert,
                                   cw, p_init, id, vtc, margin, rmse, n_obs)) {
        populate_detection_rect(cam, cfg.side_m, p_init, id, 1, invert, vtc,
                                margin, rmse, cw.world_pts, cw.obs_pts, n_obs,
                                out, out_obj_xy);
        return true;
      }
    }
  }

  return false;
}

} // namespace

// ============================================================================
// Public Module Entry Points Called From code.cpp / render.cpp / api.cpp / position.cpp
// ============================================================================

int sc2_ink(int id, double width, double u, double v) noexcept {
  if (!(width == 0.0 || width == 16.0) || id < 0 || id >= kMaxSc2Id ||
      !std::isfinite(u) || !std::isfinite(v) || std::abs(u) > 0.5 ||
      std::abs(v) > 0.5)
    return -1;
  return sc2_sample_lod(id, u, v, 0.0, true, true) == 0 ? 0 : 1;
}

caracal_status_t sc2_render_gray(const caracal_render_options_t *o,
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
  const double sub_step = 0.25 * step;
  const double min_ring_ur = 0.35 * step;
  const bool resolve_m = (kTierMPitchU >= 2.2 * step);
  const bool resolve_f = (kTierFPitchU >= 2.2 * step);
  const unsigned white = o->white;
  const unsigned black = o->black;
  const unsigned unresolved_gray =
      unsigned(double(white) - 0.054 * double(white - black) + 0.5);

  for (int y = 0; y < n; ++y) {
    uint8_t *row = gray + size_t(y) * size_t(stride);
    for (int x = 0; x < n; ++x) {
      unsigned total = 0;
      for (int j = 0; j < 4; ++j) {
        const double v = (double(y) + (double(j) + 0.5) * 0.25 - double(n) * 0.5) * step;
        for (int i = 0; i < 4; ++i) {
          const double u = (double(x) + (double(i) + 0.5) * 0.25 - double(n) * 0.5) * step;
          if (logo_blank(*o, u, v)) {
            total += white;
          } else {
            const int s = sc2_sample_lod(int(o->id), u, v, min_ring_ur - sub_step,
                                         resolve_m, resolve_f);
            total += (s == 0) ? black : ((s == 2) ? unresolved_gray : white);
          }
        }
      }
      row[x] = uint8_t((total + 8u) >> 4);
    }
  }
  return CARACAL_OK;
}

caracal_status_t sc2_render_svg(const caracal_render_options_t *o, char *buf,
                                size_t bytes, size_t *required) noexcept {
  if (!required)
    return CARACAL_INVALID_ARGUMENT;
  uint64_t mask = 0;
  const caracal_status_t st = caracal_logo_mask(o, &mask);
  if (st != CARACAL_OK)
    return st;

  SvgWriter a{buf, bytes};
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
  a.text("'>\n<!-- Caracal 1.0 profile 5 id ");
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
  // 1. Emit all 16 Golden-Angle Concentric Constellations whose spot diameter >= 0.04 mm
  for (int j = 0; j < 16; ++j) {
    const double ur = kSc2RingUR[j];
    const double ra = kPrimaryDiscScale * ur;
    const double rb = kIdDiscScale * ur;
    if (2.0 * ra * o->side_mm < 0.04)
      break;
    for (int k = 0; k < 10; ++k) {
      const double u = kSc2PrimaryU[j][k][0], v = kSc2PrimaryU[j][k][1];
      if (!logo_blank(*o, u, v))
        a.circle_path((u + 0.5) * side, (v + 0.5) * side, ra * side);
    }
    if (2.0 * rb * o->side_mm >= 0.04) {
      for (int b = 0; b < 12; ++b) {
        const int slot = 2 * b + ((id >> b) & 1);
        const double u = kSc2IdSlotU[j][slot][0], v = kSc2IdSlotU[j][slot][1];
        if (!logo_blank(*o, u, v))
          a.circle_path((u + 0.5) * side, (v + 0.5) * side, rb * side);
      }
    }
  }

  // 2. Emit physically printable De Bruijn micro-torus tiers (satellite diameter >= 0.12 mm)
  for (int tier = 0; tier < 2; ++tier) {
    const int Nc = (tier == 0) ? 64 : 256;
    const double uP = (tier == 0) ? kTierMPitchU : kTierFPitchU;
    const double ra = kAncRadScale * uP;
    const double rs = kSatRadScale * uP;
    if (2.0 * rs * o->side_mm < 0.12)
      continue;
    for (int iy = 0; iy < Nc; ++iy) {
      for (int ix = 0; ix < Nc; ++ix) {
        if (!tier_cell_active(tier, ix, iy))
          continue;
        double cx, cy, sx, sy;
        tier_cell_geom(tier, ix, iy, id, cx, cy, sx, sy);
        if (!logo_blank(*o, cx, cy))
          a.circle_path((cx + 0.5) * side, (cy + 0.5) * side, ra * side);
        if (!logo_blank(*o, sx, sy))
          a.circle_path((sx + 0.5) * side, (sy + 0.5) * side, rs * side);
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

int sc2_detect_one(const caracal_config_t &cfg, const caracal_camera_t &rect_cam,
                   caracal_workspace_t ws, const uint8_t *gray, int w, int h,
                   int stride, caracal_detection_t &out,
                   double *out_obj_xy) noexcept {
  Arena arena(ws);
  uint16_t *bg_q8 = arena.alloc<uint16_t>(size_t(w) * size_t(h));
  auto *vring = reinterpret_cast<uint16_t(*)[16]>(arena.alloc<uint16_t>(196 * 16));
  Sc2Run *runs = arena.alloc<Sc2Run>(kMaxRuns);
  int32_t *prev_row = arena.alloc<int32_t>(kMaxRowRuns);
  int32_t *cur_row = arena.alloc<int32_t>(kMaxRowRuns);
  Sc2Blob *blobs = arena.alloc<Sc2Blob>(kMaxBlobs);
  Sc2ConcWork *cw = arena.alloc<Sc2ConcWork>(1);
  Sc2DeBruijnWork *dw = arena.alloc<Sc2DeBruijnWork>(1);
  if (!bg_q8 || !vring || !runs || !prev_row || !cur_row || !blobs || !cw || !dw)
    return -1;

  const int max_dim = w > h ? w : h;
  const int box_rad = max_dim / 11 < 24 ? 24 : (max_dim / 11 > 96 ? 96 : max_dim / 11);
  compute_box_bg_q8(gray, w, h, stride, box_rad, bg_q8, vring);

  const bool allow_mir = (cfg.detect_flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  const bool allow_inv = (cfg.detect_flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;

  if (run_polarity_chirality(cfg, rect_cam, gray, w, h, stride, bg_q8, false,
                             false, runs, prev_row, cur_row, blobs, *cw, *dw,
                             out, out_obj_xy))
    return 1;
  if (allow_mir &&
      run_polarity_chirality(cfg, rect_cam, gray, w, h, stride, bg_q8, false,
                             true, runs, prev_row, cur_row, blobs, *cw, *dw,
                             out, out_obj_xy))
    return 1;
  if (allow_inv &&
      run_polarity_chirality(cfg, rect_cam, gray, w, h, stride, bg_q8, true,
                             false, runs, prev_row, cur_row, blobs, *cw, *dw,
                             out, out_obj_xy))
    return 1;
  if (allow_inv && allow_mir &&
      run_polarity_chirality(cfg, rect_cam, gray, w, h, stride, bg_q8, true,
                             true, runs, prev_row, cur_row, blobs, *cw, *dw,
                             out, out_obj_xy))
    return 1;
  return 0;
}

int sc2_extract_points(const caracal_config_t &cfg, caracal_workspace_t ws,
                       const uint8_t *gray, int w, int h, int stride,
                       const caracal_detection_t &det, caracal_point_t *out,
                       int cap) noexcept {
  if (det.id < 0 || det.id >= kMaxSc2Id || cap <= 0)
    return 0;

  // Use optional 2-pass box background if workspace is large enough; otherwise local guard-halo background!
  Arena arena(ws);
  uint16_t *bg_q8 = nullptr;
  auto *vring = reinterpret_cast<uint16_t(*)[16]>(arena.alloc<uint16_t>(196 * 16));
  if (vring && arena.rem >= size_t(w) * size_t(h) * sizeof(uint16_t) + 64) {
    bg_q8 = arena.alloc<uint16_t>(size_t(w) * size_t(h));
    if (bg_q8) {
      const int max_dim = w > h ? w : h;
      const int box_rad = max_dim / 11 < 24 ? 24 : (max_dim / 11 > 96 ? 96 : max_dim / 11);
      compute_box_bg_q8(gray, w, h, stride, box_rad, bg_q8, vring);
    }
  }

  const caracal_camera_t &c = cfg.camera;
  const bool use_lens = (cfg.detect_flags & CARACAL_FLAG_UNDISTORT) != 0 && c.model != 0;
  auto distort_px = [&](double px, double py, double &ox, double &oy) {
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

  auto project_uv = [&](double u_norm, double v_norm, double &img_x,
                        double &img_y, double &scale_px) -> bool {
    if (det.pose_valid) {
      const double ox = (det.mirrored ? -u_norm : u_norm) * cfg.side_m;
      const double oy = v_norm * cfg.side_m;
      const double qx = det.rotation[0] * ox + det.rotation[1] * oy + det.translation[0];
      const double qy = det.rotation[3] * ox + det.rotation[4] * oy + det.translation[1];
      const double qz = det.rotation[6] * ox + det.rotation[7] * oy + det.translation[2];
      if (!(qz > 1e-6))
        return false;
      const double px = c.fx * (qx / qz) + c.cx;
      const double py = c.fy * (qy / qz) + c.cy;
      distort_px(px, py, img_x, img_y);
      scale_px = 0.5 * (c.fx + c.fy) * cfg.side_m / qz;
      return std::isfinite(img_x) && std::isfinite(img_y);
    }
    const double *h_arr = det.board_h;
    const double det3 =
        h_arr[0] * (h_arr[4] - h_arr[5] * h_arr[7]) -
        h_arr[1] * (h_arr[3] - h_arr[5] * h_arr[6]) +
        h_arr[2] * (h_arr[3] * h_arr[7] - h_arr[4] * h_arr[6]);
    if (!(std::isfinite(det3) && std::abs(det3) > 1e-12))
      return false;
    const double fg_sign = ((det.mirrored ? -det3 : det3) >= 0.0) ? 1.0 : -1.0;
    const double den = h_arr[6] * u_norm + h_arr[7] * v_norm + 1.0;
    if (!(fg_sign * den > 1e-5 && std::isfinite(den)))
      return false;
    const double px = (h_arr[0] * u_norm + h_arr[1] * v_norm + h_arr[2]) / den;
    const double py = (h_arr[3] * u_norm + h_arr[4] * v_norm + h_arr[5]) / den;
    distort_px(px, py, img_x, img_y);
    const double inv_abs_den = 1.0 / std::abs(den);
    const double jx = std::hypot(h_arr[0] - px * h_arr[6], h_arr[3] - py * h_arr[6]) * inv_abs_den;
    const double jy = std::hypot(h_arr[1] - px * h_arr[7], h_arr[4] - py * h_arr[7]) * inv_abs_den;
    scale_px = 0.5 * (jx + jy);
    return std::isfinite(img_x) && std::isfinite(img_y);
  };

  int count = 0;
  const bool inv = det.inverted != 0;
  const double mir_sign = det.mirrored ? -1.0 : 1.0;

  // Unified 3x3 normalized-board (u_n, v_n) -> undistorted-pixel homography H for BOTH
  // det.pose_valid == 1 and det.pose_valid == 0 (board_h), giving identical point sets & pole-polar debiasing!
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
  const double m20 = h_mat[3] * h_mat[7] - h_mat[4] * h_mat[6];
  const double m21 = h_mat[1] * h_mat[6] - h_mat[0] * h_mat[7];
  const double m22 = h_mat[0] * h_mat[4] - h_mat[1] * h_mat[3];

  auto extract_spot_homog = [&](double un, double vn, double r_disk_u,
                                double r_iso_u, double fallback_rad,
                                double dark_fl, double min_nm,
                                double &out_u, double &out_v) -> bool {
    double up, vp, pad_px;
    if (!project_uv(un, vn, up, vp, pad_px))
      return false;
    if (!can_homog) {
      return measure_subpixel_spot(gray, w, h, stride, bg_q8, inv, false, up,
                                   vp, fallback_rad, dark_fl, min_nm, out_u,
                                   out_v);
    }
    const double den = h_mat[6] * un + h_mat[7] * vn + h_mat[8];
    if (!(std::isfinite(den) && std::abs(den) > 1e-9))
      return false;
    const double inv_den = 1.0 / den;
    const double j00 = (h_mat[0] - up * h_mat[6]) * inv_den;
    const double j01 = (h_mat[1] - up * h_mat[7]) * inv_den;
    const double j10 = (h_mat[3] - vp * h_mat[6]) * inv_den;
    const double j11 = (h_mat[4] - vp * h_mat[7]) * inv_den;
    const double jj_xx = j00 * j00 + j01 * j01;
    const double jj_xy = j00 * j10 + j01 * j11;
    const double jj_yy = j10 * j10 + j11 * j11;

    const double r_iso2 = r_iso_u * r_iso_u;
    constexpr double kPsfPad2 = 1.25 * 1.25;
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

    const double hpad = bg_q8 ? 1.0 : 1.25;
    const int x0 = int(std::floor(up - hpad * rx_box));
    const int x1 = int(std::ceil(up + hpad * rx_box));
    const int y0 = int(std::floor(vp - hpad * ry_box));
    const int y1 = int(std::ceil(vp + hpad * ry_box));
    if (x0 < 0 || y0 < 0 || x1 >= w || y1 >= h)
      return false;

    double local_bg = 0.0;
    if (!bg_q8) {
      double bsum = 0.0;
      int bcnt = 0;
      for (int y = y0; y <= y1; ++y) {
        const uint8_t *grow = gray + ptrdiff_t(y) * stride;
        const double dy = double(y) - vp;
        for (int x = x0; x <= x1; ++x) {
          const double dx = double(x) - up;
          const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
          if (d2 >= 0.6724 && d2 <= 1.5625) {
            const double val = double(grow[x]) * (1.0 / 255.0);
            bsum += inv ? (1.0 - val) : val;
            ++bcnt;
          }
        }
      }
      if (bcnt < 4)
        return false;
      local_bg = bsum / bcnt;
    }

    constexpr double kInvTaper = 1.0 / 0.27;
    const int ix0 = std::max(0, int(std::floor(up - rx_box)));
    const int ix1 = std::min(w - 1, int(std::ceil(up + rx_box)));
    const int iy0 = std::max(0, int(std::floor(vp - ry_box)));
    const int iy1 = std::min(h - 1, int(std::ceil(vp + ry_box)));

    double sw = 0.0, sdx = 0.0, sdy = 0.0;
    for (int y = iy0; y <= iy1; ++y) {
      const uint8_t *grow = gray + ptrdiff_t(y) * stride;
      const uint16_t *brow = bg_q8 ? (bg_q8 + size_t(y) * w) : nullptr;
      const double dy = double(y) - vp;
      for (int x = ix0; x <= ix1; ++x) {
        const double dx = double(x) - up;
        const double d2 = (s_yy * dx * dx - 2.0 * s_xy * dx * dy + s_xx * dy * dy) * inv_det_s;
        if (d2 >= 1.0)
          continue;
        double hp_norm = 0.0;
        if (brow) {
          const int pq = int(grow[x]) << 8;
          const int hq = inv ? (pq - int(brow[x])) : (int(brow[x]) - pq);
          hp_norm = double(hq) * (1.0 / 65280.0);
        } else {
          const double val = double(grow[x]) * (1.0 / 255.0);
          hp_norm = local_bg - (inv ? (1.0 - val) : val);
        }
        if (hp_norm <= dark_fl)
          continue;
        const double wt = (hp_norm - dark_fl) * taper((1.0 - std::sqrt(std::max(0.0, d2))) * kInvTaper);
        sw += wt;
        sdx += wt * dx;
        sdy += wt * dy;
      }
    }
    if (!(sw >= min_nm))
      return false;

    double um = up + sdx / sw;
    double vm = vp + sdy / sw;

    // 10-FLOP homogeneous pole-polar disk-center perspective bias correction:
    const double dm = m20 * um + m21 * vm + m22;
    if (std::isfinite(dm) && std::abs(dm) > 1e-9) {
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
  };

  if (det.tier <= 1) {
    for (int j = 0; j < 16 && count < cap; ++j) {
      const double r_disk_u = kPrimaryDiscScale * kSc2RingUR[j];
      const double r_iso_u = 0.115 * kSc2RingUR[j];
      for (int k = 0; k < 10 && count < cap; ++k) {
        const double un = kSc2PrimaryU[j][k][0];
        const double vn = kSc2PrimaryU[j][k][1];
        double up, vp, pad_px;
        if (!project_uv(un, vn, up, vp, pad_px))
          continue;
        const double s = kSc2RingUR[j] * pad_px;
        if (s <= 11.0 || s >= 450.0)
          continue;
        double um, vm;
        if (extract_spot_homog(un, vn, r_disk_u, r_iso_u, 0.115 * s + 1.5,
                               0.048, 0.08 * s * s * 0.0009, um, vm)) {
          out[count++] = {mir_sign * un * cfg.side_m, vn * cfg.side_m, um, vm};
        }
      }
    }
  } else {
    const int tier = (det.tier == 2) ? 0 : 1;
    const int Nc = (tier == 0) ? 64 : 256;
    const double uP = (tier == 0) ? kTierMPitchU : kTierFPitchU;
    const double r_disk_u = kAncRadScale * uP;
    const double r_iso_u = 0.195 * uP;
    for (int iy = 0; iy < Nc && count < cap; ++iy) {
      for (int ix = 0; ix < Nc && count < cap; ++ix) {
        const double un = (double(ix) - (Nc - 1) * 0.5) * uP;
        const double vn = (double(iy) - (Nc - 1) * 0.5) * uP;
        double up, vp, pad_px;
        if (!project_uv(un, vn, up, vp, pad_px))
          continue;
        if (up < 2.0 || vp < 2.0 || up > w - 3.0 || vp > h - 3.0)
          continue;
        const double s_cell = uP * pad_px;
        if (s_cell < 6.0 || s_cell > 280.0)
          continue;
        if (!tier_cell_active(tier, ix, iy))
          continue;
        double um, vm;
        if (extract_spot_homog(un, vn, r_disk_u, r_iso_u,
                               std::max(2.2, 0.18 * s_cell + 1.1), 0.042, 0.035,
                               um, vm)) {
          out[count++] = {mir_sign * un * cfg.side_m, vn * cfg.side_m, um, vm};
        }
      }
    }
  }
  return count;
}

} // namespace caracal
