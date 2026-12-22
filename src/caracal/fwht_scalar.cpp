#include "fwht.hpp"
namespace caracal {
caracal_score_t fwht_scalar(int16_t *t, const int8_t *y) {
  if (y)
    seed(t, y);
  for (int d = 1; d < 4096; d *= 4)
    for (int j = 0; j < 4096; j += 4 * d)
      for (int i = j; i < j + d; i++) {
        int a = t[i] + t[i + d], b = t[i] - t[i + d];
        int c = t[i + 2 * d] + t[i + 3 * d], e = t[i + 2 * d] - t[i + 3 * d];
        t[i] = a + c;
        t[i + d] = b + e;
        t[i + 2 * d] = a - c;
        t[i + 3 * d] = b - e;
      }
  caracal_score_t r{-1, -32768, -32768};
  for (int i = 0; i < 4096; i++)
    if (t[i] > r.best)
      r = {i, t[i], r.best};
    else if (t[i] > r.next)
      r.next = t[i];
  return r;
}
} // namespace caracal
