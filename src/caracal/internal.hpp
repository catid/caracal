#pragma once
#include "caracal/caracal.h"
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
constexpr double pi = numbers::pi;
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
struct H {
  double a, b, c, d, e, f, g = 0, h = 0;
  P operator()(double x = 0, double y = 0) const {
    double z = 1 / (1 + g * x + h * y);
    return {(a * x + b * y + c) * z, (d * x + e * y + f) * z};
  }
  H turn() const { return {b, -a, c, e, -d, f, h, -g}; }
  H scale(double k) const {
    return {a * k, b * k, c, d * k, e * k, f, g * k, h * k};
  }
  H shift(double x, double y) const {
    double z = 1 / (1 + g * x + h * y);
    P p = (*this)(x, y);
    return {a * z, b * z, p.x, d * z, e * z, p.y, g * z, h * z};
  }
  H inv() const {
    double z = 1 / (a * e - b * d);
    return {(e - f * h) * z,     (c * h - b) * z,    (b * f - c * e) * z,
            (f * g - d) * z,     (a - c * g) * z,    (c * d - a * f) * z,
            (d * h - e * g) * z, (b * g - a * h) * z};
  }
  Quad corners(double r) const {
    return {(*this)(-r, -r), (*this)(r, -r), (*this)(r, r), (*this)(-r, r)};
  }
};
inline H fromQuad(Quad q, double r) {
  P b = q[1] - q[2], d = q[3] - q[2], v = q[0] - q[1] + q[2] - q[3];
  double z = 1 / b.cross(d), g = v.cross(d) * z, h = b.cross(v) * z;
  P x = q[1] * (1 + g) - q[0], y = q[3] * (1 + h) - q[0];
  return H{x.x, y.x, q[0].x, x.y, y.y, q[0].y, g, h}.shift(.5, .5).scale(.5 /
                                                                         r);
}
struct Image {
  const uint8_t *data;
  int w, h, stride;
  int at(int x, int y) const { return data[ptrdiff_t(y) * stride + x]; }
  double operator()(P p) const {
    if (!(p.x >= 0 && p.x < w - 1 && p.y >= 0 && p.y < h - 1))
      return -1;
    int x = int(p.x), y = int(p.y);
    auto a = data + ptrdiff_t(y) * stride + x;
    double u = p.x - x, v = p.y - y;
    return (a[0] + u * (a[1] - a[0])) * (1 - v) +
           v * (a[stride] + u * (a[stride + 1] - a[stride]));
  }
};
struct Layout {
  bool grid, sheet;
  double width, edge;
  U mask = 0;
  bool linear = false;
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
extern const U generator[3][12];
extern const array<array<uint16_t, 64>, 3> columns;
U word(int id, int plane = 0);
int micro(int id, int x, int y, bool sheet = false);
caracal_score_t transform(int16_t *scores, caracal_backend_t b = CARACAL_AUTO);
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
  return columns[plane][sheet ? ((i & 3) + ((i >> 1) & 24)) : i];
}
inline int phase(bool sheet, int plane, int i) {
  if (sheet)
    return sign(offsets[plane][i / 64], i % 64);
  return sign(plane == 3 ? syncMask : plane ? 0 : 0xe7c61ad554a79c18ULL, i);
}
inline int symbol(bool sheet, int id, int plane, int i) {
  int s = phase(sheet, plane, i);
  return plane < 3 && (popcount(unsigned(id & column(sheet, plane, i))) & 1)
             ? -s
             : s;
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
};
inline double logEvidence(double x) {
  return 1 - log1p(exp(-2 * x)) / numbers::ln2;
}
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
int saddleCount(Image im);
int linearDetect(const caracal_config_t *, caracal_workspace_t, Image,
                 caracal_detection_t *);
int latticeBases(Image im, H *bases); // caller supplies 24 homographies
Hit scoreWindow(Image im, H h);
Hit mesh(Image im, Layout l, const caracal_detection_t *known = nullptr,
         int count = 0);
bool verifySmall(Image im, Layout l, Hit &hit);
void refine(Image im, Layout l, Hit &hit);
void pose(const caracal_config_t &cfg, Layout l, const Hit &hit,
          caracal_detection_t &out);
} // namespace caracal
