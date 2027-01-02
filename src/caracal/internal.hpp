#pragma once
#include "caracal/caracal.h"
#define CARACAL_EXPORT extern "C" CARACAL_API
// Shared value types keep external type identity. Force their hot
// arithmetic into the caller to avoid link-selected weak text bodies.
#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_INLINE inline __attribute__((always_inline))
#else
#define CARACAL_INLINE inline
#endif
struct ReaderConfig {
  caracal_profile_t profile;
  double fx, fy, cx, cy, side_m, print_width;
  int multiple;
  uint64_t erasure_mask = 0;
  uint32_t detect_flags = 0;
  caracal_backend_t backend = CARACAL_AUTO;
  bool refine = true, pose = true;
};
size_t frameBytes(int, int);
int readFrame(const ReaderConfig *, caracal_workspace_t, const uint8_t *, int,
              int, int, caracal_detection_t *, int);
#include "d4_codebook.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <new>
#include <numbers>
namespace caracal {
using namespace std;
using U = uint64_t;
constexpr U syncMask = 0x7a8b91494275410cULL;
inline constexpr double pi = numbers::pi;
struct P {
  double x, y;
  P operator+(P b) const { return {x + b.x, y + b.y}; }
  P operator-(P b) const { return {x - b.x, y - b.y}; }
  P operator*(double t) const { return {x * t, y * t}; }
  P perp() const { return {-y, x}; }
  double dot(P b) const { return x * b.x + y * b.y; }
  double cross(P b) const { return x * b.y - y * b.x; }
  double sq() const { return dot(*this); }
  double len() const { return sqrt(sq()); }
  P unit() const { return *this * (1 / max(1e-9, len())); }
};
using Quad = array<P, 4>;
struct HInv {
  double m00, m01, m02, m10, m11, m12, m20, m21, m22;
  bool valid() const { return isfinite(m00); }
  CARACAL_INLINE P operator()(double x = 0, double y = 0) const {
    double z = 1.0 / (m20 * x + m21 * y + m22);
    return {(m00 * x + m01 * y + m02) * z, (m10 * x + m11 * y + m12) * z};
  }
};
struct H {
  double a, b, c, d, e, f, g = 0, h = 0;
  CARACAL_INLINE P operator()(double x = 0, double y = 0) const {
    double z = 1 / (1 + g * x + h * y);
    return {(a * x + b * y + c) * z, (d * x + e * y + f) * z};
  }
  H turn() const { return {b, -a, c, e, -d, f, h, -g}; }
  H flipX() const { return {-a, b, c, -d, e, f, -g, h}; }
  H scale(double k) const {
    return {a * k, b * k, c, d * k, e * k, f, g * k, h * k};
  }
  CARACAL_INLINE H shift(double x, double y) const {
    double z = 1 / (1 + g * x + h * y);
    P p = (*this)(x, y);
    return {a * z, b * z, p.x, d * z, e * z, p.y, g * z, h * z};
  }
  HInv inv() const {
    double m00 = e - f * h, m01 = c * h - b, m02 = b * f - c * e;
    double m10 = f * g - d, m11 = a - c * g, m12 = c * d - a * f;
    double m20 = d * h - e * g, m21 = b * g - a * h, m22 = a * e - b * d;
    double det = a * m00 + b * m10 + c * m20;
    if (!(isfinite(det) && abs(det) > 1e-18))
      return {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
    return {m00, m01, m02, m10, m11, m12, m20, m21, m22};
  }
  CARACAL_INLINE Quad corners(double r) const {
    return {(*this)(-r, -r), (*this)(r, -r), (*this)(r, r), (*this)(-r, r)};
  }
};
static inline H fromQuad(Quad q, double r) {
  P b = q[1] - q[2], d = q[3] - q[2], v = q[0] - q[1] + q[2] - q[3];
  double z = 1 / b.cross(d), g = v.cross(d) * z, h = b.cross(v) * z;
  P x = q[1] * (1 + g) - q[0], y = q[3] * (1 + h) - q[0];
  return H{x.x, y.x, q[0].x, x.y, y.y, q[0].y, g, h}.shift(.5, .5).scale(.5 /
                                                                         r);
}
struct Image {
  const uint8_t *data;
  int w, h, stride;
  bool hflip = false;
  bool invert = false;
  CARACAL_INLINE int at(int x, int y) const {
    if (!hflip && !invert) [[likely]]
      return data[ptrdiff_t(y) * stride + x];
    int rx = hflip ? (w - 1 - x) : x;
    int v = data[ptrdiff_t(y) * stride + rx];
    return invert ? min(245, 255 - v) : v;
  }
  CARACAL_INLINE double operator()(P p) const {
    if (!(p.x >= 0 && p.x < w - 1 && p.y >= 0 && p.y < h - 1))
      return -1;
    int x = int(p.x), y = int(p.y);
    double u = p.x - x, v = p.y - y;
    if (!hflip && !invert) [[likely]] {
      const ptrdiff_t s = stride;
      auto a = data + ptrdiff_t(y) * s + x;
      return (a[0] + u * (a[1] - a[0])) * (1 - v) +
             v * (a[s] + u * (a[s + 1] - a[s]));
    }
    double a00 = at(x, y), a10 = at(x + 1, y);
    double a01 = at(x, y + 1), a11 = at(x + 1, y + 1);
    return (a00 + u * (a10 - a00)) * (1 - v) + v * (a01 + u * (a11 - a01));
  }
};
struct Layout {
  bool grid, sheet;
  double width, edge;
  U mask = 0;
  uint32_t flags = 0;
  uint8_t *asym_lut = nullptr;
  uint8_t *scratch = nullptr;
  caracal_backend_t backend = CARACAL_AUTO;
  int cells() const { return sheet ? 16 : 8; }
  bool valid() const {
    return sheet ? width == 16 : width >= 10 && width <= 12;
  }
};
inline Layout layout(caracal_profile_t p, double w) {
  if (!w)
    w = caracal_print_width(p);
  bool sheet = p == CARACAL_ARRAY16;
  return {p != CARACAL_FAR, sheet, w, sheet ? 8 : w == 12 ? 5 : (w - 1) * .5};
}
extern const array<array<uint16_t, 64>, 3> columns;
extern const array<array<uint16_t, 64>, 2> gridFineColumns;
extern const array<array<U, 8>, 2> gridFineCosetWords;

inline int maxIdCount(caracal_profile_t p) {
  return p >= CARACAL_ARRAY16 ? 4096 : kD4OrbitCount;
}
U word(int id, int plane = 0);
int micro(int id, int x, int y, bool sheet = false);
caracal_score_t transform(int16_t *scores, caracal_backend_t b = CARACAL_AUTO);
void transformRaw(int16_t *scores, caracal_backend_t b = CARACAL_AUTO);
inline int sign(U a, int i) { return (a >> i & 1) ? -1 : 1; }
inline int slot(int p) { return p < 4 ? p : p ^ 3; }

// ARRAY16 repeats a 4x4 restriction of the linear generator. Independent
// affine offsets break the resulting translation symmetry of the payload.
constexpr U offsets[4][4] = {{0x4ea5bcec114795f2, 0x54266fec691dc881,
                              0x63e8f3d5ae173b04, 0xfba5467bef08c3f7},
                             {0x642bc71719d85e6b, 0xe561f27ac173bc81,
                              0x370483cd3743ae90, 0x8bd92cfda9846b61},
                             {0x8f196f847b93603c, 0x741a8c553694ce51,
                              0x12d817ce72fab38a, 0x60abf3cce71e6c21},
                             {0xeebd0dab468ee2d7, 0x8e303455ae04802c,
                              0x48e4c811413dc14e, 0x30c4017d8989f20a}};
inline int column(bool sheet, int plane, int i) {
  if (sheet)
    return columns[plane][(i & 3) + ((i >> 1) & 24)];
  return plane == 0 ? kD4Col[i] : gridFineColumns[plane - 1][i];
}
inline int cosetOffset(int q, int plane, int i) {
  if (plane == 3)
    return sign(syncMask, i);
  if (plane == 0)
    return sign(kD4Coset[q], i);
  return sign(gridFineCosetWords[plane - 1][q], i);
}
static inline int carrier_sign(bool sheet, int plane, int i) {
  if (sheet)
    return sign(offsets[plane][i / 64], i % 64);
  return cosetOffset(0, plane, i);
}
static inline int symbol(bool sheet, int id, int plane, int i) {
  if (sheet) {
    int s = sign(offsets[plane][i / 64], i % 64);
    return plane < 3 && (popcount(unsigned(id & column(true, plane, i))) & 1)
               ? -s
               : s;
  }
  if (plane == 3)
    return sign(syncMask, i);
  if (plane == 0)
    return sign(kD4Words[id], i);
  unsigned u15 = kD4IdU15[id];
  int q = int(u15 >> 12);
  unsigned u12 = u15 & 4095u;
  int s = cosetOffset(q, plane, i);
  return (popcount(u12 & unsigned(gridFineColumns[plane - 1][i])) & 1) ? -s : s;
}
inline int rotCell8(int i) { return (i % 8) * 8 + 7 - (i / 8); }
inline U rotMask8(U m) {
  U v = 0;
  for (; m; m &= m - 1)
    v |= (U(1) << rotCell8(countr_zero(m)));
  return v;
}
inline U mirrorMask8(U m) {
  U v = 0;
  for (int i = 0; i < 64; ++i)
    if (m & (U(1) << i))
      v |= (U(1) << (i - (i % 8) + 7 - (i % 8)));
  return v;
}
struct Levels {
  double black, white, range, shade = 255;
};
Levels measure(Image im, Layout l, H h);
struct Hit {
  H h{};
  int id = -1;
  double bits = -100, margin = 0;
  int count = 0;
  P mesh[225]{};
  uint8_t mirrored = 0, inverted = 0;
  bool payload_inverted_only = false;
};
static inline double logEvidence(double x) {
  return 1 - log1p(exp(-2 * x)) / numbers::ln2;
}
namespace {
template <int N> struct Normal {
  double a[N][N + 1]{};
  void add(const double (&v)[N], double r, double w = 1) {
    for (int i = 0; i < N; i++) {
      double q = w * v[i];
      for (int j = i; j < N; j++)
        a[i][j] += q * v[j];
      a[i][N] += q * r;
    }
  }
  bool solve(double (&x)[N], double damp = 1e-8) {
    for (int i = 0; i < N; i++) {
      a[i][i] += damp * (a[i][i] + 1);
      for (int j = i + 1; j < N; j++)
        a[j][i] = a[i][j];
    }
    for (int i = 0; i < N; i++) {
      if (!(a[i][i] > 1e-13))
        return false;
      for (int j = i + 1; j < N; j++) {
        double m = a[j][i] / a[i][i];
        for (int k = i + 1; k <= N; k++)
          a[j][k] -= a[i][k] * m;
      }
    }
    for (int i = N - 1; i >= 0; i--) {
      double t = a[i][N];
      for (int j = i + 1; j < N; j++)
        t -= a[i][j] * x[j];
      x[i] = t / a[i][i];
      if (!isfinite(x[i]))
        return false;
    }
    return true;
  }
};
inline void fitPoint(Normal<8> &eq, double u, double v, P p, double w = 1) {
  double a[] = {u, v, 1., 0., 0., 0., -p.x * u, -p.x * v},
         b[] = {0., 0., 0., u, v, 1., -p.y * u, -p.y * v};
  eq.add(a, p.x, w);
  eq.add(b, p.y, w);
}
inline bool fitH(Normal<8> &eq, H &h) {
  double x[8];
  if (!eq.solve(x, 1e-14))
    return false;
  h = {x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]};
  return true;
}
} // namespace
Hit scoreWindow(Image, H, uint8_t *, uint32_t flags = 0);
Hit mesh(Image im, Layout l, const caracal_detection_t *known = nullptr,
         int count = 0);
bool verifySmall(Image im, Layout l, Hit &hit);
void refine(Image im, Layout l, Hit &hit);
void pose(const ReaderConfig &cfg, Layout l, const Hit &hit,
          caracal_detection_t &out);
double estimateMotionBlurLength(Image im, double &theta_out);
Hit detectMotionBlur(Image im, Layout l, uint8_t *arena, size_t arena_bytes,
                     const caracal_detection_t *known = nullptr,
                     int known_count = 0, bool reuse_pass_sat = false,
                     double pre_blur_len = -1.0, double pre_blur_theta = 0.0);
bool superResolveHitMotionBlur(Image im, Layout l, uint8_t *arena,
                               size_t arena_bytes, Hit &hit);
#if defined(CARACAL_WASM_SIMD128_ENABLED)
void wasm_segment_4tiles(const uint8_t *r0, const uint8_t *r1,
                         const uint8_t *r2, const uint8_t *r3, bool invert,
                         uint32_t &lo_pack, uint32_t &hi_pack,
                         uint32_t &sat_mask4);
uint32_t wasm_edges_4x4_mask(const uint8_t *p, ptrdiff_t stride, int th,
                             int pass, int hi);
int wasm_skip_ge_u8(const uint8_t *row, int x, int w, uint8_t th, bool invert);
int wasm_skip_lt_u8(const uint8_t *row, int x, int w, uint8_t th, bool invert);
void wasm_tile_grad_tensor(const uint8_t *r0, ptrdiff_t stride, int &a, int &b,
                           int &c);
uint32_t wasm_fine_saddle_mask8(const uint8_t *rm1, const uint8_t *r0,
                                const uint8_t *rp1, int x);
uint32_t wasm_coarse_vertex_mask8_s1(const uint8_t *rm3, const uint8_t *rm2,
                                     const uint8_t *r0, const uint8_t *rp2,
                                     const uint8_t *rp3, int x);
uint32_t wasm_coarse_vertex_mask8_s2(const uint8_t *rm6, const uint8_t *rm4,
                                     const uint8_t *r0, const uint8_t *rp4,
                                     const uint8_t *rp6, int x);
int wasm_segment_row(const uint8_t *r0, const uint8_t *r1, const uint8_t *r2,
                     const uint8_t *r3, int nx, bool invert, uint8_t *lo_out,
                     uint8_t *hi_out, int8_t *energy_out);
int wasm_fine_saddle_row(const uint8_t *rm1, const uint8_t *r0,
                         const uint8_t *rp1, int x_start, int x_limit,
                         uint16_t *out_xs);
int wasm_coarse_vertex_row_s1(const uint8_t *rm3, const uint8_t *rm2,
                              const uint8_t *r0, const uint8_t *rp2,
                              const uint8_t *rp3, int x_start, int x_limit,
                              uint16_t *out_xs);
int wasm_coarse_vertex_row_s2(const uint8_t *rm6, const uint8_t *rm4,
                              const uint8_t *r0, const uint8_t *rp4,
                              const uint8_t *rp6, int x_start, int x_limit,
                              uint16_t *out_xs);
bool wasm_read_cell_16(const Image &im, const H &h, int x, int y, double *z,
                       double &lo, double &hi);
int16_t wasm_max_s16_4096(const int16_t *t);
#endif
} // namespace caracal
