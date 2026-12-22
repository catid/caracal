#include "code.hpp"
CARACAL_MS_EXPORT int cms_ink(cms_print d, int id, double u, double v) {
  using namespace ms;
  if (!valid(d) || unsigned(id) >= unsigned(ids) ||
      !(std::abs(u) <= .5 && std::abs(v) <= .5))
    return -1;
  int n = side(d);
  if (rs(d) || sparse(d)) {
    int dots = rs(d) ? 6 * n : n;
    return special(d, id, std::min(dots - 1, int((u + .5) * dots)),
                   std::min(dots - 1, int((v + .5) * dots)));
  }
  u = (u + .5) * n;
  v = (v + .5) * n;
  int x = std::min(int(u), n - 1), y = std::min(int(v), n - 1);
  auto a = coordinate(d, u - x, false), b = coordinate(d, v - y, true);
  return dot(false, a.dot, b.dot, base(d, id, x, y), sync(n, x, y),
             payload(n, id, x, y)) ^
         (a.center && b.center);
}
