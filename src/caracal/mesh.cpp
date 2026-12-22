#include "internal.hpp"
namespace caracal {
namespace {
struct Vertex {
  P p;
  int strength;
};
int crossScore(Image im, int x, int y, int s) {
  auto contrast = [](int a, int b, int c, int d) {
    return max(min(a, c) - max(b, d), min(b, d) - max(a, c));
  };
  int r = 2 * s, d = 3 * s;
  return max(contrast(im.at(x - r, y - r), im.at(x + r, y - r),
                      im.at(x + r, y + r), im.at(x - r, y + r)),
             contrast(im.at(x - d, y), im.at(x, y - d), im.at(x + d, y),
                      im.at(x, y + d)));
}
int response(Image im, int x, int y, int s) {
  int q = crossScore(im, x, y, s);
  if (q < 64)
    return 0;
  int z = 2 * im.at(x, y), a = im.at(x - s, y) + im.at(x + s, y) - z,
      b = im.at(x, y - s) + im.at(x, y + s) - z;
  int c = im.at(x - s, y - s) + im.at(x + s, y + s) - im.at(x + s, y - s) -
          im.at(x - s, y + s);
  int det = c * c - 16 * a * b;
  if (det > 0)
    return q + int(.16 * sqrt(double(det)));
  // On a binary step the centered finite difference can straddle only
  // one quadrant. The staggered mixed derivative still resolves the X.
  return abs(c) > 380 ? q : 0;
}
P subpixel(Image im, int x, int y, int radius) {
  // Gradient lines intersect at the checkerboard vertex.
  P p{double(x), double(y)};
  for (int k = 0; k < 4; k++) {
    double xx = 0, xy = 0, yy = 0, u = 0, v = 0;
    int x0 = round(p.x), y0 = round(p.y);
    if (min({x0, y0, im.w - 1 - x0, im.h - 1 - y0}) <= radius)
      break;
    for (int j = y0 - radius; j <= y0 + radius; j++)
      for (int i = x0 - radius; i <= x0 + radius; i++) {
        double a = im.at(i + 1, j) - im.at(i - 1, j),
               b = im.at(i, j + 1) - im.at(i, j - 1);
        double dx = i - p.x, dy = j - p.y;
        double w =
            max(0., 1 - (dx * dx + dy * dy) / ((radius + .6) * (radius + .6)));
        double t = w * (a * dx + b * dy);
        xx += w * a * a;
        xy += w * a * b;
        yy += w * b * b;
        u += t * a;
        v += t * b;
      }
    double det = xx * yy - xy * xy;
    if (det < 1)
      break;
    P d{(yy * u - xy * v) / det, (xx * v - xy * u) / det};
    if (d.sq() > 2)
      break;
    p = p + d;
    if (d.sq() < 1e-4)
      break;
  }
  return p;
}
// At two pixels per microcell a wider stencil reaches the next pip.
// Fit a quadratic on the 3x3 sample and solve for its stationary point.
int fine(Image im, Vertex *v, bool sharpOnly = false) {
  int n = 0;
  for (int y = 3; y < im.h - 3; y++)
    for (int x = 3; x < im.w - 3; x++) {
      int A = im.at(x - 1, y - 1), C = im.at(x + 1, y - 1),
          G = im.at(x - 1, y + 1), I = im.at(x + 1, y + 1);
      int B = im.at(x, y - 1), D = im.at(x - 1, y), F = im.at(x + 1, y),
          H = im.at(x, y + 1);
      int s = A + I - G - C, t = D + F - B - H;
      if (abs(s) + abs(t) < 154)
        continue;
      int E = im.at(x, y);
      // A discontinuous (unblurred) crossing has no stationary point on
      // the integer grid. Locate it between four opposite-polarity pixels.
      int step = max(min(A, E) - max(B, D), min(B, D) - max(A, E));
      if (sharpOnly && step <= 140)
        continue;
      if (step > 140 && n < 384) {
        v[n++] = {{x - .5, y - .5}, step * 4};
        continue;
      }
      double a = (A + D + G + C + F + I - 2 * (B + E + H)) / 3.,
             b = (A + B + C + G + H + I - 2 * (D + E + F)) / 3., c = s * .25;
      double det = c * c - a * b;
      if (det < 780)
        continue;
      double gx = (C + F + I - A - D - G) / 6.,
             gy = (G + H + I - A - B - C) / 6.;
      double dx = (gx * b - gy * c) / det, dy = (gy * a - gx * c) / det;
      if (abs(dx) > .88 || abs(dy) > .88)
        continue;
      P p{x + dx, y + dy};
      int best = int(sqrt(det) * 2.5 - 30 * (abs(dx) + abs(dy)));
      if (best < 68)
        continue;
      int near = n;
      for (int j = n - 1; j >= 0; j--) {
        if (p.y - v[j].p.y > 5)
          break;
        if ((v[j].p - p).sq() < 5) {
          near = j;
          break;
        }
      }
      if (near == n) {
        if (n >= 384)
          continue;
        n++;
      } else if (v[near].strength >= best)
        continue;
      v[near] = {p, best};
    }
  int k = min(n, 240);
  partial_sort(v, v + k, v + n,
               [](auto a, auto b) { return a.strength > b.strength; });
  if (k >= 4 && v[3].strength > 560) {
    int c = 4;
    while (c < k && v[c].strength > 560)
      c++;
    return c;
  }
  return k;
}

int vertices(Image im, Vertex *v) {
  int n = 0;
  // Sample the three octaves directly. Only refine coarse positive tests.
  for (int s : {1, 2, 4}) {
    int pad = 4 * s;
    for (int y = pad; y < im.h - pad; y += 2 * s)
      for (int x = pad; x < im.w - pad; x += 2 * s) {
        if (crossScore(im, x, y, s) < 50)
          continue;
        int best = 0, a = x, b = y;
        for (int j = y - s; j <= y + s; j += s)
          for (int i = x - s; i <= x + s; i += s) {
            int q = response(im, i, j, s);
            if (q > best)
              best = q, a = i, b = j;
          }
        if (best < 100)
          continue;
        P p{double(a), double(b)};
        int near = n;
        for (int j = n - 1; j >= 0; j--)
          if ((v[j].p - p).sq() < 9 * s * s) {
            near = j;
            break;
          }
        if (near == n) {
          if (n >= 384)
            continue;
          n++;
        } else if (v[near].strength >= best)
          continue;
        v[near] = {p, best};
      }
  }
  int k = min(n, 240);
  partial_sort(v, v + k, v + n,
               [](auto a, auto b) { return a.strength > b.strength; });
  for (int i = 0; i < k; i++)
    v[i].p = subpixel(im, int(v[i].p.x), int(v[i].p.y), 2);
  return k;
}
double polarity(Image im, P p, P a, P b) {
  a = a * .12;
  b = b * .12;
  return min(im(p - a - b), im(p + a + b)) - max(im(p - a + b), im(p + a - b));
}
struct CellRead {
  int x, y;
  double soft[4];
};
bool read(Image im, H h, int x, int y, CellRead &cell) {
  double z[16], lo = 255, hi = 0;
  for (int i = 0; i < 16; i++) {
    double v = im(h(x + .125 + .25 * (i % 4), y + .125 + .25 * (i / 4)));
    if (v < 0)
      return false;
    z[i] = v;
    lo = min(lo, v);
    hi = max(hi, v);
  }
  if (hi - lo < 35)
    return false;
  for (double &v : z)
    v = (2 * v - lo - hi) / (hi - lo);
  if (min(z[0], z[15]) - max(z[3], z[12]) < .28)
    return false;
  constexpr int edge[] = {1, 2, 7, 11, 14, 13, 8, 4};
  double sum = z[5] + z[6] + z[9] + z[10];
  for (int i : edge)
    sum += z[i];
  double sg = sum < 0 ? -1 : 1;
  double best[3][2] = {{-2, -2}, {-2, -2}, {-2, -2}}, pip = -2;
  for (int i = 0; i < 8; i++) {
    double v = -sg * z[edge[slot(i)]];
    pip = max(pip, v);
    for (int j = 0; j < 3; j++) {
      auto &t = best[j][(i >> j) & 1];
      t = max(t, v);
    }
  }
  if (abs(sum) + 2 * pip < 5 || pip < -.15)
    return false;
  cell.x = x;
  cell.y = y;
  cell.soft[0] = sg * min(1., (abs(sum) + 2 * pip) / 10.);
  for (int j = 0; j < 3; j++)
    cell.soft[j == 2 ? 3 : 2 - j] = .5 * (best[j][0] - best[j][1]);
  return true;
}
struct Mapping {
  int x, y, r;
  double score;
  int index(const CellRead &c, int side) const {
    int i = c.x + x + side * (c.y + y);
    return r ? side * side - 1 - i : i;
  }
};
Hit local(Image im, Layout l, H h, int xmin, int xmax, int ymin, int ymax) {
  const int side = l.cells();
  CellRead cells[256];
  int n = 0;
  int x0 = 20, y0 = 20, x1 = -20, y1 = -20;
  // Include cells spanning gaps, not only a preselected rectangular window.
  for (int y = ymin - 1; y <= ymax; y++)
    for (int x = xmin - 1; x <= xmax; x++) {

      if (!read(im, h, x, y, cells[n]))
        continue;
      n++;
      x0 = min(x0, x);
      x1 = max(x1, x);
      y0 = min(y0, y);
      y1 = max(y1, y);
    }
  if (n < 8)
    return {};
  if (x1 - x0 >= side || y1 - y0 >= side) {
    int bx = 0, by = 0, best = 0;
    for (int x = x0; x <= max(x0, x1 - side + 1); x++)
      for (int y = y0; y <= max(y0, y1 - side + 1); y++) {
        int score = 0;
        for (int i = 0; i < n; i++)
          score += unsigned(cells[i].x - x) < unsigned(side) &&
                   unsigned(cells[i].y - y) < unsigned(side);
        if (score > best)
          best = score, bx = x, by = y;
      }
    int k = 0;
    x0 = y0 = 20;
    x1 = y1 = -20;
    for (int i = 0; i < n; i++) {
      int x = cells[i].x, y = cells[i].y;
      if (unsigned(x - bx) < unsigned(side) &&
          unsigned(y - by) < unsigned(side)) {
        cells[k++] = cells[i];
        x0 = min(x0, x);
        x1 = max(x1, x);
        y0 = min(y0, y);
        y1 = max(y1, y);
      }
    }
    n = k;
    if (n < 8)
      return {};
  }
  // At most 256 * 3 * 40 = 30720 in any butterfly. Keep sync
  // in a separate 32-bit accumulator and bound offsets in the same units.
  constexpr int scale = 40;
  int limit = 0;
  for (int i = 0; i < n; i++)
    for (double &v : cells[i].soft) {
      v = round(scale * clamp(v, -1., 1.));
      limit += abs(int(v));
    }
  Mapping maps[512];
  int count = 0;
  for (int r : {0, 1})
    for (int y = -y0; y <= side - 1 - y1; y++)
      for (int x = -x0; x <= side - 1 - x1; x++) {
        Mapping a{x, y, r, 0};
        for (int i = 0; i < n; i++)
          a.score += cells[i].soft[3] *
                     phase(l.sheet, 3, a.index(cells[i], side)) * (r ? -1 : 1);
        maps[count++] = a;
      }
  sort(maps, maps + count, [](auto a, auto b) { return a.score > b.score; });
  int id = -1;
  Mapping win{};
  double best = -1e6, next = -1e6;
  double payload = limit;
  for (int i = 0; i < n; i++)
    payload -= abs(cells[i].soft[3]);
  // Exact top two. The maximum possible payload bounds all remaining offsets.
  for (int k = 0; k < count; k++) {
    auto a = maps[k];
    if (a.score + payload <= next)
      break;
    alignas(64) int16_t t[4096]{};
    for (int i = 0; i < n; i++) {
      int b = a.index(cells[i], side);
      for (int j = 0; j < 3; j++)
        t[column(l.sheet, j, b)] +=
            int(cells[i].soft[j]) * phase(l.sheet, j, b) * (j && a.r ? -1 : 1);
    }
    auto top = transform(t);
    double s = top.best + a.score;
    if (s > best) {
      next = max(best, top.next + a.score);
      best = s;
      id = top.id;
      win = a;
    } else
      next = max(next, s);
  }
  double margin = (best - next) / (scale * sqrt(4. * n));
  if (id < 0 || best < .92 * limit || margin < .53)
    return {};
  double vtc = l.sheet ? -21 : -19;
  for (int i = 0; i < n; i++) {
    int b = win.index(cells[i], side);
    for (int j = 0; j < 4; j++) {
      int sg = symbol(l.sheet, id, j, b) * (j && win.r ? -1 : 1);
      vtc += logEvidence(3 * cells[i].soft[j] * sg / scale);
    }
  }
  if (vtc < 10)
    return {};
  H out = h.shift(side / 2 - win.x, side / 2 - win.y);
  if (win.r)
    out = out.turn().turn();
  return {out, id, vtc, margin};
}
struct Grid {
  int n = 0;
  int ids[80], x[80], y[80];
  double score = 0;
  H h{};
};
bool consensus(Image im, const Vertex *v, int n, Grid &g, P a, P b) {
  H inv = g.h.inv();
  g.n = 0;
  g.score = 0;
  int used[13][13]{};
  for (int j = 0; j < n; j++) {
    auto p = v[j].p, u = inv(p.x, p.y);
    if (!(abs(u.x) < 6.2 && abs(u.y) < 6.2))
      continue;
    int x = round(u.x), y = round(u.y);
    if (used[x + 6][y + 6] || abs(x - u.x) > .128 || abs(y - u.y) > .128)
      continue;
    double s = polarity(im, p, a, b);
    if (s < 31)
      continue;
    used[x + 6][y + 6] = 1;
    g.ids[g.n] = j;
    g.x[g.n] = x;
    g.y[g.n++] = y;
    g.score += .5 + min(s / 160., 1.);
    if (g.n == 80)
      break;
  }
  if (g.n < 4 || (!used[7][7] && g.n < 5))
    return false;
  Normal<8> eq;
  for (int i = 0; i < g.n; i++)
    fitPoint(eq, g.x[i], g.y[i], v[g.ids[i]].p);
  H out;
  if (fitH(eq, out) && abs(out.g) + abs(out.h) < .085)
    g.h = out;
  return true;
}
} // namespace
// Diagnostic entry point for timing the primary saddle extractor.
int saddleCount(Image im) {
  Vertex v[384];
  return fine(im, v);
}
static Hit linkMesh(Image im, Layout layout, const Vertex *v, int n,
                    H *bases = nullptr, int *size = nullptr) {
  Grid keep[12];
  int count = 0;
  // Sample positive-polarity four-neighbor bases. Refit projective inliers.
  for (int i = 0; i < min(n, 96); i++) {
    P p = v[i].p;
    struct Neighbor {
      double sq;
      P d;
    };
    Neighbor list[240];
    int m = 0;
    for (int j = 0; j < n; j++) {
      P d = v[j].p - p;
      double q = d.sq();
      if (q > 42 && q < 46000)
        list[m++] = {q, d};
    }
    int k = min(18, m);
    partial_sort(list, list + k, list + m,
                 [](auto a, auto b) { return a.sq < b.sq; });
    for (int j = 0; j < k; j++)
      for (int l = 0; l < k; l++) {
        auto [aa, a] = list[j];
        auto [bb, b] = list[l];
        if (bb < .54 * aa || bb > 1.85 * aa || a.cross(b) <= 0 ||
            abs(a.dot(b)) > .36 * aa)
          continue;
        if (polarity(im, p, a, b) < 35 || polarity(im, p + a, a, b) < 35 ||
            polarity(im, p + b, a, b) < 35)
          continue;
        Grid g;
        g.h = {a.x, b.x, p.x, a.y, b.y, p.y};
        if (!consensus(im, v, n, g, a, b))
          continue;
        if (g.n > 4 && !consensus(im, v, n, g, a, b))
          continue;
        int r = count;
        for (int z = 0; z < count; z++) {
          int same = 0;
          for (int u = 0; u < g.n && same < 4; u++)
            for (int w = 0; w < keep[z].n; w++)
              if (g.ids[u] == keep[z].ids[w]) {
                same++;
                break;
              }
          if (same >= 4) {
            r = z;
            break;
          }
        }
        if (r == count && count < 12)
          count++;
        if (r == 12)
          r = min_element(keep, keep + 12,
                          [](auto &a, auto &b) { return a.score < b.score; }) -
              keep;
        if (g.score > keep[r].score)
          keep[r] = g;
        if (!bases && g.n >= 20 && i < 8 && j < 6 && g.score >= keep[r].score) {
          auto hit =
              local(im, layout, g.h, *min_element(g.x, g.x + g.n),
                    *max_element(g.x, g.x + g.n), *min_element(g.y, g.y + g.n),
                    *max_element(g.y, g.y + g.n));
          if (hit.id >= 0) {
            hit.count = min(layout.sheet ? 225 : 49, g.n);
            for (int z = 0; z < hit.count; z++)
              hit.mesh[z] = v[g.ids[z]].p;
            return hit;
          }
        }
      }
  }
  for (int i = 1; i < count; i++)
    for (int j = i; j > 0 && keep[j].score > keep[j - 1].score; j--)
      swap(keep[j], keep[j - 1]);
  if (bases) {
    *size = count;
    for (int j = 0; j < count; j++)
      bases[j] = keep[j].h;
    return {};
  }
  for (int j = 0; j < count; j++) {
    auto &g = keep[j];
    int x0 = *min_element(g.x, g.x + g.n), x1 = *max_element(g.x, g.x + g.n),
        y0 = *min_element(g.y, g.y + g.n), y1 = *max_element(g.y, g.y + g.n);
    if (x1 == x0 || y1 == y0)
      continue;
    auto hit = local(im, layout, g.h, x0, x1, y0, y1);
    if (hit.id >= 0) {
      hit.count = min(layout.sheet ? 225 : 49, g.n);
      for (int i = 0; i < hit.count; i++)
        hit.mesh[i] = v[g.ids[i]].p;
      return hit;
    }
  }
  return {};
}
Hit mesh(Image im, Layout l, const caracal_detection_t *known, int count) {
  Vertex v[384];
  // Suppress the support of completed prints before linking another
  // sheet. Use the observed quadrilateral, never an expected position.
  auto remaining = [&](int n) {
    for (int i = 0; i < count; i++) {
      Quad q;
      for (int k = 0; k < 4; k++)
        q[k] = {known[i].corners[2 * k], known[i].corners[2 * k + 1]};
      auto inv = fromQuad(q, 1).inv();
      int keep = 0;
      for (int k = 0; k < n; k++) {
        auto x = inv(v[k].p.x, v[k].p.y);
        if (max(abs(x.x), abs(x.y)) > 1.01)
          v[keep++] = v[k];
      }
      n = keep;
    }
    return n;
  };
  auto hit = linkMesh(im, l, v, remaining(fine(im, v)));
  if (hit.id >= 0)
    return hit;
  hit = linkMesh(im, l, v, remaining(vertices(im, v)));
  if (known && hit.id < 0) {
    // Multiple sharply sampled sheets can fill the bounded candidate
    // list with weak, off-grid crossings in the first few raster rows.
    // Give discontinuous crossings a separate pass over the full image.
    hit = linkMesh(im, l, v, remaining(fine(im, v, true)));
  }
  return hit;
}
} // namespace caracal

namespace caracal {
int latticeBases(Image im, H *bases) {
  Vertex v[384];
  int n = 0, m = 0;
  auto l = layout(CARACAL_ARRAY16, 0);
  linkMesh(im, l, v, vertices(im, v), bases, &n);
  linkMesh(im, l, v, fine(im, v), bases + n, &m);
  return n + m;
}
Hit scoreWindow(Image im, H h) {
  return local(im, layout(CARACAL_GRID, 0), h, 1, 3, 1, 3);
}
} // namespace caracal
