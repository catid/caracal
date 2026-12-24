#pragma once
#include "ms_tables.hpp"
#include "types.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
namespace ms {
[[maybe_unused]] static inline int ms_lut_lookup(int idx) {
  uint16_t v = kMsLut[idx];
  return v == 0xFFFFu ? -1 : int(v);
}
using U = uint64_t;
constexpr int ids = 3664;
[[maybe_unused]] static inline U hash(U n) {
  n += 0x9e3779b97f4a7c15ULL;
  n = (n ^ (n >> 30)) * 0xbf58476d1ce4e5b9ULL;
  n = (n ^ (n >> 27)) * 0x94d049bb133111ebULL;
  return n ^ (n >> 31);
}
struct XY {
  int x, y;
};
constexpr XY act(int x, int y, int size, int g) {
  if (g & 4)
    x = size - 1 - x;
  for (int t = 0; t < (g & 3); t++) {
    int v = x;
    x = size - 1 - y;
    y = v;
  }
  return {x, y};
}
constexpr int inverse(int g) { return g & 4 ? g & 7 : (-g) & 3; }
[[maybe_unused]] static inline U action(U w, int g) {
  U a = 0;
  for (int i = 0; i < 64; i++) {
    auto [x, y] = act(i % 8, i / 8, 8, g);
    a |= ((w >> i) & 1) << (x + 8 * y);
  }
  return g & 8 ? ~a : a;
}
// Orbit tables live in constexpr .rodata (ms_tables.hpp)
[[maybe_unused]] static inline int side(cms_print d) { return d.design == CMS_M3 ? 66 : 88; }
[[maybe_unused]] static inline int coarseSide(cms_print) { return 11; }
[[maybe_unused]] static inline bool valid(cms_print d) {
  return (d.design == CMS_M1 || d.design == CMS_M3) &&
         (!d.fill || (d.design == CMS_M1 && d.fill == 80));
}
[[maybe_unused]] static inline int width(int n) { return n == 66 ? 3 : 4; }

[[maybe_unused]] static inline int sync(int n, int x, int y) {
  // Greedy repairs to remove all 3x3 sync pairs at distance below two symbols.
  if (n == 66)
    switch (x + 66 * y) {
    case 193:
      return 7;
    case 305:
      return 5;
    case 315:
      return 4;
    case 453:
      return 1;
    case 457:
      return 4;
    case 568:
      return 7;
    case 611:
      return 0;
    case 741:
      return 7;
    case 760:
      return 6;
    case 815:
      return 0;
    case 993:
      return 5;
    case 997:
      return 1;
    case 1026:
      return 3;
    case 1050:
      return 3;
    case 1157:
      return 3;
    case 1199:
      return 7;
    case 1296:
      return 0;
    case 1434:
      return 1;
    case 1519:
      return 3;
    case 1531:
      return 4;
    case 1554:
      return 2;
    case 1599:
      return 1;
    case 1638:
      return 5;
    case 1652:
      return 5;
    case 1692:
      return 5;
    case 1838:
      return 6;
    case 1861:
      return 2;
    case 1862:
      return 0;
    case 1885:
      return 4;
    case 1892:
      return 3;
    case 2013:
      return 7;
    case 2138:
      return 3;
    case 2261:
      return 1;
    case 2550:
      return 7;
    case 2551:
      return 0;
    case 2616:
      return 6;
    case 3133:
      return 4;
    case 3172:
      return 6;
    case 3422:
      return 6;
    case 3499:
      return 4;
    case 3578:
      return 4;
    case 3657:
      return 3;
    case 3721:
      return 0;
    case 3748:
      return 5;
    case 3813:
      return 3;
    case 3861:
      return 0;
    case 4011:
      return 0;
    }
  return hash(n * 100000 + x + 128 * y) & 7;
}
[[maybe_unused]] static inline int bias(int n, int x, int y) {
  return (hash(n * 100000 + x + 128 * y) >> 8) & ((1 << 3) - 1);
}
[[maybe_unused]] static inline int column(int n, int x, int y, int bit) {
  int w = width(n);
  return 1 + hash((x % w + w * (y % w)) * 3 + bit + 5000 * n) % 4095;
}
[[maybe_unused]] static inline int payload(int n, int id, int x, int y) {
  int p = bias(n, x, y);
  for (int b = 0; b < 3; b++)
    p ^= (std::popcount(unsigned(column(n, x, y, b) & id)) & 1) << b;
  return p;
}
// Fine cell on a 6x6 lattice. X marks fixed alternating corners.
// X s p . . X     s and p each run through a separate D4 orbit.
// . . . . . .     One sync dot and one payload dot flip the DC fill.
// X . . . . X
constexpr XY slot(bool data, int v) { return act(data ? 2 : 1, 0, 6, v); }
[[maybe_unused]] static inline bool dot(int x, int y, bool fill, int s, int p) {
  constexpr int a = 5;
  if ((x == 0 || x == a) && (y == 0 || y == a))
    return x == y;
  XY u = slot(false, s), v = slot(true, p);
  return fill ^ ((x == u.x && y == u.y) || (x == v.x && y == v.y));
}
[[maybe_unused]] static inline bool base(cms_print d, int id, int x, int y) {
  int n = side(d), q = n / coarseSide(d);
  int i = x - (n / 2 - 4 * q), j = y - (n / 2 - 4 * q);
  bool white;
  if (unsigned(i) < unsigned(8 * q) && unsigned(j) < unsigned(8 * q))
    white = !(kMsRep[id] >> (i / q + 8 * (j / q)) & 1);
  else
    white = std::min({x, y, n - 1 - x, n - 1 - y}) < (n - 10 * q) / 2;
  return white;
}
struct Axis {
  int dot;
  bool center;
};
[[maybe_unused]] static inline Axis coordinate(cms_print d, double v, bool vertical) {
  double c = .25;
  int a = v < c        ? 0
          : v >= 1 - c ? 5
                       : std::min(4, 1 + int((v - c) * 4 / (1 - 2 * c)));
  // The central compensation rectangle adjusts M1's DC fill to 80%.
  return {a, d.design == CMS_M1 && std::abs(v - .5) < (vertical ? .025 : .125)};
}
// mask selects closed cosets. With early termination next is a certified upper
// bound.
cms_score search(const int8_t *, cms_backend, unsigned mask, bool early,
                 int *visited = nullptr);
struct Coset {
  int index, best, next;
};
Coset coset512(const int16_t *pixels, int16_t *work, int q);
void broadcast512(const int8_t *y, int16_t *pixels);
Coset coset256(const int16_t *pixels, int16_t *work, int q);
void broadcast256(const int8_t *y, int16_t *pixels);
Coset coset128_neon(const int16_t *pixels, int16_t *work, int q);
void broadcast128_neon(const int8_t *y, int16_t *pixels);
Coset coset128_wasm(const int16_t *pixels, int16_t *work, int q);
void broadcast128_wasm(const int8_t *y, int16_t *pixels);
using Kernel = void (*)(int16_t *, int);
Kernel kernel(cms_backend b = CARACAL_AUTO);
} // namespace ms
