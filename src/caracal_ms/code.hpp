#pragma once
#include "caracal_ms/caracal_ms.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include "ms_tables.hpp"
#include <cstdint>
#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_MS_EXPORT extern "C" __attribute__((visibility("default")))
#else
#define CARACAL_MS_EXPORT extern "C"
#endif
namespace ms {
inline int ms_lut_lookup(int idx) {
  uint16_t v = kMsLut[idx];
  return v == 0xFFFFu ? -1 : int(v);
}
using U = uint64_t;
constexpr int ids = 3664;
inline U hash(U n) {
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
inline U action(U w, int g) {
  U a = 0;
  for (int i = 0; i < 64; i++) {
    auto [x, y] = act(i % 8, i / 8, 8, g);
    a |= ((w >> i) & 1) << (x + 8 * y);
  }
  return g & 8 ? ~a : a;
}
// Orbit tables live in constexpr .rodata (ms_tables.hpp)
inline bool rs(cms_print d) {
  return d.design == CMS_RS8 || d.design == CMS_RS6;
}
inline bool sparse(cms_print d) {
  return d.design == CMS_CSHC64 || d.design == CMS_CSHC12;
}
inline int side(cms_print d) {
  if (rs(d))
    return d.design == CMS_RS8 ? 96 : 72;
  if (d.design == CMS_CSHC12)
    return 96;
  return d.design == CMS_M3 ? 66 : d.design == CMS_M2_10 ? 80 : 88;
}
inline bool triple(cms_print d) {
  return d.design == CMS_M2 || d.design == CMS_M2_10;
}
inline int coarseSide(cms_print d) {
  return rs(d) || d.design == CMS_CSHC12 ? 12 : d.design == CMS_M2_10 ? 10 : 11;
}
inline bool valid(cms_print d) {
  return unsigned(d.design) <= CMS_CSHC12 &&
         (d.fill == 0 || (d.design == CMS_M1 && d.fill >= 65 && d.fill <= 80 &&
                          d.fill % 5 == 0));
}
inline int width(int n) { return n == 66 ? 3 : 4; }
inline int bits(int n) { return n <= 22 ? 2 : 3; }
inline int sync(int n, int x, int y) {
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
inline int bias(int n, int x, int y) {
  return (hash(n * 100000 + x + 128 * y) >> 8) & ((1 << bits(n)) - 1);
}
inline int column(int n, int x, int y, int bit) {
  int w = width(n);
  return 1 + hash((x % w + w * (y % w)) * 3 + bit + 5000 * n) % 4095;
}
inline int payload(int n, int id, int x, int y) {
  int p = bias(n, x, y);
  for (int b = 0; b < bits(n); b++)
    p ^= __builtin_parity(unsigned(column(n, x, y, b) & id)) << b;
  return p;
}
// A free D4 orbit of rim positions, or the four central mid positions.
constexpr XY slot(bool mid, bool data, int v) {
  if (mid && data)
    return {1 + (v & 1), 1 + (v >> 1)};
  return act(data ? 2 : 1, 0, mid ? 4 : 6, v);
}
inline bool dot(bool mid, int x, int y, bool fill, int s, int p) {
  int a = mid ? 3 : 5;
  if ((x == 0 || x == a) && (y == 0 || y == a))
    return x == y;
  XY u = slot(mid, false, s), v = slot(mid, true, p);
  return fill ^ ((x == u.x && y == u.y) || (x == v.x && y == v.y));
}
inline bool base(cms_print d, int id, int x, int y) {
  int n = side(d), q = n / coarseSide(d);
  int i = x - (n / 2 - 4 * q), j = y - (n / 2 - 4 * q);
  bool white;
  if (unsigned(i) < unsigned(8 * q) && unsigned(j) < unsigned(8 * q))
    white = !(kMsRep[id] >> (i / q + 8 * (j / q)) & 1);
  else
    white = std::min({x, y, n - 1 - x, n - 1 - y}) < (n - 10 * q) / 2;
  if (!triple(d))
    return white;
  return dot(true, x % 4, y % 4, white, sync(n / 4, x / 4, y / 4),
             payload(n / 4, id, x / 4, y / 4));
}
// F16 with t^4+t+1 and F64 with t^6+t+1.
constexpr int product(int a, int b, int order) {
  int z = 0;
  for (; b; b >>= 1) {
    if (b & 1)
      z ^= a;
    a <<= 1;
    if (a & order)
      a ^= order + 3;
  }
  return z;
}
constexpr int eval16(int id, int beta) {
  return (id & 15) ^
         product(beta, ((id >> 4) & 15) ^ product(beta, id >> 8, 16), 16);
}
inline int repair(int k) {
  switch (k) {
#include "repair.inc"
  default:
    return 0;
  }
}
inline int offset16(int n, int x, int y, int salt = -1) {
  if (salt < 0)
    return offset16(n, x, y, n == 96 ? 0 : 2) ^ repair(n * 10000 + x + n * y);
  return hash(1000000ULL * n + 128 * y + x + U(salt) * 1000000000) & 15;
}
inline int rsSymbol(int n, int id, int x, int y) {
  return eval16(id, (x & 3) + 4 * (y & 3)) ^ offset16(n, x, y);
}
inline XY rim(int i) { return act(i < 8 ? 1 : 2, 0, 6, i); }
inline XY sparseSlot(int k, int i) {
  return act(k == 3 ? 2 : k + 1, k == 3 ? 1 : 0, 8, i);
}
inline int sparseSync(int n, int x, int y) {
  return hash(100000 * n + 64 * y + x) & 63;
}
inline int sparseData(int n, int id, int x, int y) {
  return (id & 63) ^ product(id >> 6, (x & 1) + 2 * (y & 1), 64) ^
         int((hash(100000 * n + 64 * y + x) >> 6) & 63);
}
inline int sparseMaskIndex(int n, int x) {
  return n == 11 ? (x + 8 * n - 4) % (8 * n) : x;
}
inline bool special(cms_print d, int id, int x, int y) {
  int n = side(d);
  if (rs(d)) {
    int u = x / 6, v = y / 6, i = x % 6, j = y % 6;
    if ((i == 0 || i == 5) && (j == 0 || j == 5))
      return i == j;
    auto a = rim(rsSymbol(n, id, u, v));
    return base(d, id, u, v) ^ ((a.x == i) && (a.y == j));
  }
  // For width 11 the quiet strip is a single periodic macro cell
  // split evenly between opposite edges. The frame stays centered.
  int m = coarseSide(d), a = sparseMaskIndex(m, x), b = sparseMaskIndex(m, y);
  int i = a % 8, j = b % 8;
  if ((i == 0 || i == 7) && (j == 0 || j == 7))
    return i == j;
  int w = sparseSync(m, a / 8, b / 8) + 64 * sparseData(m, id, a / 8, b / 8);
  for (int k = 0; k < 4; k++) {
    auto pos = sparseSlot(k, (w >> (3 * k)) & 7);
    if (pos.x == i && pos.y == j)
      return !base(d, id, x, y);
  }
  return base(d, id, x, y);
}
struct Axis {
  int dot;
  bool center;
};
inline Axis coordinate(cms_print d, double v, bool vertical) {
  double c = triple(d) ? .20 : .25;
  int a = v < c        ? 0
          : v >= 1 - c ? 5
                       : std::min(4, 1 + int((v - c) * 4 / (1 - 2 * c)));
  int f = d.fill ? d.fill : 80;
  // Symmetric central compensation rectangle gives the requested binary area.
  double width = f == 80 ? .25 : .4;
  double height = (.8125 - .01 * f) / width;
  return {a, d.design == CMS_M1 &&
                 std::abs(v - .5) < (vertical ? height : width) * .5};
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
Coset coset128_neon(const int16_t *pixels, int16_t *work, int q);
void broadcast128_neon(const int8_t *y, int16_t *pixels);
Coset coset128_wasm(const int16_t *pixels, int16_t *work, int q);
void broadcast128_wasm(const int8_t *y, int16_t *pixels);
using Kernel = void (*)(int16_t *, int);
Kernel kernel(cms_backend b = CMS_AUTO);
bool verifyMsRowWrapAndAdditiveBound();
} // namespace ms
