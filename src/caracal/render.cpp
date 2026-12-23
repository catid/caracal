#include "../caracal_sc2.hpp"
#include "caracal/caracal.h"
#include <algorithm>
#include <bit>
#include <cmath>
using Options = caracal_render_options_t;
void caracal_render_options_init(Options *o) {
  if (!o)
    return;
  *o = {1, sizeof(*o), 0, 0, 1024, 12, 235, 0, 100, .125, 0, 0};
}
caracal_status_t caracal_logo_mask(const Options *o, uint64_t *mask) {
  if (!o || !mask)
    return CARACAL_INVALID_ARGUMENT;
  if (o->abi_version != 1 || o->struct_size != sizeof(*o))
    return CARACAL_ABI_MISMATCH;
  if (o->profile > CARACAL_SC2 || o->id >= (o->profile == 2 ? 4096u : 3664u) ||
      o->pixels < 16 || o->pixels > 16384 || o->white > 255 ||
      o->black >= o->white ||
      !(o->side_mm >= .001 && o->side_mm <= 100000 && o->quiet >= 0 &&
        o->quiet <= 1) ||
      o->logo > 2)
    return CARACAL_INVALID_ARGUMENT;
  *mask = 0;
  double w = o->logo_width, h = o->logo_height;
  if (!o->logo)
    return w == 0 && h == 0 ? CARACAL_OK : CARACAL_INVALID_ARGUMENT;
  if (!(w > 0 && h > 0 && w <= .32 && h <= .32) || (o->logo == 2 && w != h))
    return CARACAL_INVALID_ARGUMENT;
  // Account for every touched payload cell, excluding zero-area contact.
  double pitch = caracal_print_width(o->profile);
  for (int j = 0; j < 64; j++) {
    double x = std::max(0., std::abs(j % 8 - 3.5) - .5) * 2 / (pitch * w);
    double y = std::max(0., std::abs(j / 8 - 3.5) - .5) * 2 / (pitch * h);
    if (o->logo == 2 ? x * x + y * y < 1 : std::max(x, y) < 1)
      *mask |= uint64_t(1) << j;
  }
  if (o->profile >= 2) {
    *mask =
        0; // No payload puncturing for local decoders. Bound lost area instead.
    return w <= .125 && h <= .125 ? CARACAL_OK : CARACAL_INVALID_ARGUMENT;
  }
  return std::popcount(*mask) <= 16 ? CARACAL_OK : CARACAL_INVALID_ARGUMENT;
}
namespace {
bool blank(const Options &o, double x, double y) {
  if (!o.logo)
    return false;
  if (o.logo == 2)
    return 4 * (x * x + y * y) < o.logo_width * o.logo_width;
  return std::abs(x) * 2 < o.logo_width && std::abs(y) * 2 < o.logo_height;
}
// No locale, streams or heap-backed strings. Counting and writing use
// identical operations, including six-place physical dimensions.
struct Writer {
  char *data;
  size_t cap, n = 0;
  void put(char c) {
    if (data && n < cap)
      data[n] = c;
    n++;
  }
  void text(const char *s) {
    while (*s)
      put(*s++);
  }
  void number(unsigned v) {
    if (v >= 10)
      number(v / 10);
    put('0' + v % 10);
  }
  void decimal(double v) {
    if (v < 0) {
      put('-');
      v = -v;
    }
    uint64_t u = uint64_t(v * 1e6 + .5);
    number(unsigned(u / 1000000));
    put('.');
    for (int i = 100000; i; i /= 10)
      put('0' + int((u / i) % 10));
  }
  void color(unsigned v) {
    text("rgb(");
    number(v);
    put(',');
    number(v);
    put(',');
    number(v);
    put(')');
  }
};
// Exact boundaries in units of 1/40 microcell, including the central
// compensation stripe of M1. Other profiles use uniform square cells.
int boundary(int p, int i, bool vertical) {
  if (p < 3)
    return i;
  constexpr int edge[] = {0, 10, 15, 20, 25, 30};
  constexpr int compensated[] = {0, 10, 15, 19, 20, 21, 25, 30};
  if (p == 3 && vertical)
    return 40 * (i / 8) + compensated[i % 8];
  return 40 * (i / 6) + edge[i % 6];
}
} // namespace
caracal_status_t caracal_render_gray(const Options *o, uint8_t *gray,
                                     int stride, size_t bytes) {
  if (o && o->profile == CARACAL_SC2)
    return caracal::sc2_render_gray(o, gray, stride, bytes);
  uint64_t mask;
  auto status = caracal_logo_mask(o, &mask);
  if (status)
    return status;
  int n = o->pixels;
  if (!gray || stride < n)
    return CARACAL_INVALID_ARGUMENT;
  if (uint64_t(n - 1) * stride + n > bytes)
    return CARACAL_BUFFER_TOO_SMALL;
  double step = (1 + 2 * o->quiet) / n;
  for (int y = 0; y < n; y++)
    for (int x = 0; x < n; x++) {
      unsigned total = 0;
      for (int j = 0; j < 4; j++)
        for (int i = 0; i < 4; i++) {
          double u = (x + (i + .5) * .25 - n * .5) * step,
                 v = (y + (j + .5) * .25 - n * .5) * step;
          total +=
              blank(*o, u, v) || caracal_ink(o->profile, o->id, 0, u, v) != 0
                  ? o->white
                  : o->black;
        }
      gray[size_t(y) * stride + x] = uint8_t((total + 8) / 16);
    }
  return CARACAL_OK;
}
caracal_status_t caracal_render_svg(const Options *o, char *buf, size_t bytes,
                                    size_t *required) {
  if (!required)
    return CARACAL_INVALID_ARGUMENT;
  if (o && o->profile == CARACAL_SC2)
    return caracal::sc2_render_svg(o, buf, bytes, required);
  uint64_t mask;
  auto status = caracal_logo_mask(o, &mask);
  if (status)
    return status;
  Writer a{buf, bytes};
  int p = o->profile;
  constexpr int widths[] = {12, 44, 64, 528, 396};
  int nx = widths[p], ny = p == 3 ? 704 : nx, side = boundary(p, nx, false);
  double q = side * o->quiet, size = o->side_mm * (1 + 2 * o->quiet);
  a.text("<svg xmlns='http://www.w3.org/2000/svg' width='");
  a.decimal(size);
  a.text("mm' height='");
  a.decimal(size);
  a.text("mm' viewBox='");
  for (double v : {-q, -q, side + 2 * q, side + 2 * q}) {
    a.decimal(v);
    a.put(' ');
  }
  a.text("'>\n<!-- Caracal 1.0 profile ");
  a.number(p);
  a.text(" id ");
  a.number(o->id);
  a.text(" side_mm ");
  a.decimal(o->side_mm);
  a.text(" -->\n");
  a.text("<rect x='");
  a.decimal(-q);
  a.text("' y='");
  a.decimal(-q);
  a.text("' width='100%' height='100%' fill='");
  a.color(o->white);
  a.text("'/><path fill='");
  a.color(o->black);
  a.text("' d='");
  for (int y = 0; y < ny; y++) {
    int t = boundary(p, y, true), b = boundary(p, y + 1, true), start = -1;
    for (int x = 0; x <= nx; x++) {
      int l = boundary(p, x, false), r = boundary(p, x + 1, false);
      bool dark = x < nx && !caracal_ink(p, o->id, 0, (l + r) * .5 / side - .5,
                                         (t + b) * .5 / side - .5);
      if (dark && start < 0)
        start = l;
      if (!dark && start >= 0) {
        a.put('M');
        a.number(start);
        a.put(' ');
        a.number(t);
        a.put('H');
        a.number(l);
        a.put('V');
        a.number(b);
        a.put('H');
        a.number(start);
        a.put('Z');
        start = -1;
      }
    }
  }
  a.text("'/>\n");
  if (o->logo) {
    if (o->logo == 2) {
      a.text("<circle cx='");
      a.decimal(side * .5);
      a.text("' cy='");
      a.decimal(side * .5);
      a.text("' r='");
      a.decimal(side * .5 * o->logo_width);
    } else {
      a.text("<rect x='");
      a.decimal(side * .5 * (1 - o->logo_width));
      a.text("' y='");
      a.decimal(side * .5 * (1 - o->logo_height));
      a.text("' width='");
      a.decimal(side * o->logo_width);
      a.text("' height='");
      a.decimal(side * o->logo_height);
    }
    a.text("' fill='");
    a.color(o->white);
    a.text("'/>\n");
  }
  a.text("</svg>\n");
  a.put(0);
  *required = a.n;
  return buf && bytes < a.n ? CARACAL_BUFFER_TOO_SMALL : CARACAL_OK;
}
