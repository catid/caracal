#include "fwht.hpp"
#include <cstdlib>
namespace caracal {
namespace {
inline void fwht4096_scalar_raw(int16_t *t) {
  for (int d = 1; d < 4096; d *= 4)
    for (int j = 0; j < 4096; j += 4 * d)
      for (int i = j; i < j + d; i++) {
        int a = t[i] + t[i + d], b = t[i] - t[i + d];
        int c = t[i + 2 * d] + t[i + 3 * d], e = t[i + 2 * d] - t[i + 3 * d];
        t[i] = int16_t(a + c);
        t[i + d] = int16_t(b + e);
        t[i + 2 * d] = int16_t(a - c);
        t[i + 3 * d] = int16_t(b - e);
      }
}
} // namespace

caracal_score_t fwht_scalar(int16_t *t, const int8_t *y) {
  if (y == kRawTransformTag) {
    fwht4096_scalar_raw(t);
    return {0, 0, 0, 0, 0, 0};
  }
  if (!y) {
    fwht4096_scalar_raw(t);
    caracal_score_t r{-1, -32768, -32768, 0, 0, 0};
    for (int i = 0; i < 4096; i++)
      if (t[i] > r.best)
        r = {i, t[i], r.best, 0, 0, 0};
      else if (t[i] > r.next)
        r.next = t[i];
    return r;
  }
  int best = -1, next = -1, win_id = -1, win_st = 0;
  for (int q = 0; q < 8; ++q) {
    seedD4Coset(t, y, q);
    fwht4096_scalar_raw(t);
    for (int i = 0; i < 4096; ++i) {
      int sc = std::abs(int(t[i]));
      if (sc > next || sc == best)
        updateD4Top(sc, i, q, t[i], best, next, win_id, win_st);
    }
  }
  return {win_id, best, next, win_st & 3, uint8_t((win_st >> 2) & 1),
          uint8_t((win_st >> 3) & 1)};
}

caracal_score_t fwht_asym_scalar(uint8_t *asym_lut,
                                 const int8_t y_orient[8][64]) {
  int best = -20000, next = -20000, win_id = -1, win_rot = 0;
  uint8_t win_mir = 0, win_inv = 0;
  int16_t lut16[16][16];
  for (int o = 0; o < 8; ++o) {
    const int8_t *yc = y_orient[o];
    for (int g = 0; g < 16; ++g) {
      const int y0 = yc[4 * g + 0], y1 = yc[4 * g + 1],
                y2 = yc[4 * g + 2], y3 = yc[4 * g + 3];
      for (int nib = 0; nib < 16; ++nib) {
        lut16[g][nib] = int16_t(((nib & 1) ? -y0 : y0) + ((nib & 2) ? -y1 : y1) +
                                ((nib & 4) ? -y2 : y2) + ((nib & 8) ? -y3 : y3));
      }
    }
    for (int cid = 0; cid < kD4OrbitCount; ++cid) {
      int s = 0;
      for (int g = 0; g < 16; ++g)
        s += lut16[g][asym_lut[size_t(g) * kAsymD4Stride + cid]];
      const int sc = s < 0 ? -s : s;
      if (sc > next || sc == best || win_id < 0)
        updateAsymD4Top(cid, int16_t(s), o, best, next, win_id, win_rot,
                        win_mir, win_inv);
    }
  }
  return {win_id, best, next, win_rot, win_mir, win_inv};
}
} // namespace caracal
