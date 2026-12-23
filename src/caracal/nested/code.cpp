#include "code.hpp"
int cms_ink(cms_print d, int id, double u, double v) {
  using namespace ms;
  if (!valid(d) || unsigned(id) >= unsigned(ids) ||
      !(std::abs(u) <= .5 && std::abs(v) <= .5))
    return -1;
  int n = side(d);
  u = (u + .5) * n;
  v = (v + .5) * n;
  int x = std::min(int(u), n - 1), y = std::min(int(v), n - 1);
  auto a = coordinate(d, u - x, false), b = coordinate(d, v - y, true);
  return dot(a.dot, b.dot, base(d, id, x, y), sync(n, x, y),
             payload(n, id, x, y)) ^
         (a.center && b.center);
}
