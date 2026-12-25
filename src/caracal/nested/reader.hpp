#pragma once
#include "code.hpp"
#include <cstring>
namespace ms {
using namespace std;
struct P {
  double x = 0, y = 0;
  P operator+(P b) const { return {x + b.x, y + b.y}; }
  P operator-(P b) const { return {x - b.x, y - b.y}; }
  P operator*(double s) const { return {x * s, y * s}; }
  P perp() const { return {-y, x}; }
  double dot(P b) const { return x * b.x + y * b.y; }
  double sq() const { return dot(*this); }
  double len() const { return sqrt(sq()); }
};
struct Grid {
  P o, a, axis{};
  P b() const { return axis.sq() > 0 ? axis : a.perp(); }
  Grid quarter() const { return {o, b(), a * (-1)}; }
  Grid scale(double f) const { return {o, a * f, axis * f}; }
  P operator()(double u = 0, double v = 0) const { return o + a * u + b() * v; }
  Grid shift(double x, double y) const { return {(*this)(x, y), a, axis}; }
  Grid up(double f) const {
    return {(o + P{.5, .5}) * f - P{.5, .5}, a * f, axis * f};
  }
};
struct Image {
  const uint8_t *data;
  int w,h,stride; unsigned char *scratch=nullptr;
  int at(int x, int y) const { return data[ptrdiff_t(y) * stride + x]; }
  double operator()(P p) const {
    if (!(p.x >= 0 && p.y >= 0 && p.x < w - 1 && p.y < h - 1))
      return NAN;
    int x = int(p.x), y = int(p.y);
    const ptrdiff_t s_row = stride;
    auto r = data + ptrdiff_t(y) * s_row + x;
    double u = p.x - x, v = p.y - y;
    if (max({r[0], r[1], r[s_row], r[s_row + 1]}) >= 246) {
      double s = 0, w = 0;
      auto add = [&](int dn, double f) {
        if (dn < 246) {
          s += dn * f;
          w += f;
        }
      };
      add(r[0], (1 - u) * (1 - v));
      add(r[1], u * (1 - v));
      add(r[s_row], (1 - u) * v);
      add(r[s_row + 1], u * v);
      return w > 0 ? s / w : NAN;
    }
    return (r[0] + (r[1] - r[0]) * u) * (1 - v) +
           (r[s_row] + (r[s_row + 1] - r[s_row]) * u) * v;
  }
  bool inside(P p, double r) const {
    return p.x >= r && p.x < w - 1 - r && p.y >= r && p.y < h - 1 - r;
  }
};
struct Pyramid {
  Image im[4];
  double area(int level, P p) const {
    double f = 1. / (1 << level);
    return im[level]((p + P{.5, .5}) * f - P{.5, .5});
  }
};
struct Hit {
  int id = -1, band = 0, g = 0;
  Grid h{}; // observed axis and center in full print widths
  double quality = 0;
};
struct ProjPatch {
  Grid h{};
  double gu = 0, gv = 0, u = 0, v = 0;
  bool valid = false;
};
namespace quadfit {
bool meshPose(const Pyramid &, const cms_config &, const Hit &,
              cms_detection &, const ProjPatch *proj = nullptr);
}
bool admit(const int8_t *, cms_score);
bool projective(const Pyramid &, const cms_config &, void *, cms_detection &);
Hit coarse(const Pyramid &p, cms_print d, void *scratch, bool partial);
Hit mesh(const Pyramid &p, const cms_config &cfg, void *scratch,
         ProjPatch *out_proj = nullptr);
#if defined(CARACAL_WASM_SIMD128_ENABLED)
void wasm_ms_reduce(Image src, uint8_t *dst);
void wasm_ms_fft_line128(float *re, float *im);
void wasm_ms_extract_row(const uint8_t *a, uint8_t *out, int width, int threshold, bool inv);
void wasm_ms_tiny_radial_accum(const uint8_t *a, const uint8_t *b, const uint8_t *c,
                               int16_t *scores, int n);
int wasm_ms_skip_ge_u8(const uint8_t *row, int x, int w, uint8_t th);
int wasm_ms_skip_lt_u8(const uint8_t *row, int x, int w, uint8_t th);
int wasm_ms_joint_prefix_hits(const uint8_t *t, int nn, const int *off6,
                              const uint8_t *hard6, uint16_t *out_hits);
#endif
struct Read {
  int x, y;
  int s[8], p[8], hard, reliability, gap, fill;
};
struct PatternView {
  int n;
  const uint8_t *rows[8];
  const int (*perm)[8];
};
inline PatternView pattern(int n) {
  const int (*pm)[8] = kMsPermFine;
  if (n == 66)
    return {66,
            {kMsPat66[0], kMsPat66[1], kMsPat66[2], kMsPat66[3], kMsPat66[4],
             kMsPat66[5], kMsPat66[6], kMsPat66[7]},
            pm};
  return {88,
          {kMsPat88[0], kMsPat88[1], kMsPat88[2], kMsPat88[3], kMsPat88[4],
           kMsPat88[5], kMsPat88[6], kMsPat88[7]},
          pm};
}
Hit joint(const PatternView &pat, Grid h, Read *z, int count, cms_print d,
          uint8_t *scratch);
bool pose(const cms_config &c, Hit hit, cms_detection &out);
} // namespace ms
