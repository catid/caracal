// Included in the private mesh namespace. O(1) lookup on the four row
// parities of a 4x4 sample. The quadratic ID polynomial is binary affine,
// so the ID cancels on each row, even after a D4 slot permutation.
int turnSlot(int s, int g) {
  auto a = rim(s), b = act(a.x, a.y, 6, g);
  for (int i = 0; i < 16; i++) {
    auto c = rim(i);
    if (c.x == b.x && c.y == b.y)
      return i;
  }
  return -1;
}
struct RsIndex {
  int head[65536]{};
  int chain[8 * 93 * 93]{};
  uint8_t transform[8][16]{};
  uint8_t off[96 * 96]{};
  explicit RsIndex(int n) {
    fill_n(head, 65536, -1);
    for (int y = 0; y < n; y++)
      for (int x = 0; x < n; x++)
        off[x + n * y] = offset16(n, x, y);
    for (int g = 0; g < 8; g++) {
      for (int k = 0; k < 16; k++)
        transform[g][k] = turnSlot(k, g);
      for (int y = 0; y < n - 3; y++)
        for (int x = 0; x < n - 3; x++) {
          int key = 0;
          for (int j = 0; j < 4; j++)
            for (int i = 0; i < 4; i++) {
              auto [a, b] = act(i, j, 4, inverse(g));
              key ^= transform[g][off[x + a + n * (y + b)]] << (4 * j);
            }
          int idx = (g * (n - 3) + y) * (n - 3) + x;
          chain[idx] = head[key];
          head[key] = idx;
        }
    }
  }
};
int divideField(int v, int d, int order) {
  int a = 1;
  for (int j = 1; j < order - 1; j *= 2) {
    if (j > 1)
      a = product(a, d, order);
    d = product(d, d, order);
  }
  // Multiply by the inverse d^(order-2).
  return product(v, a, order);
}
struct Pip {
  int x, y, hard, gap, fill;
};
bool rsRead(Image im, Grid h, Pip &r) {
  auto sample = [&](int x, int y) { return im(h((x + .5) / 6, (y + .5) / 6)); };
  double saddle = sample(0, 0) + sample(5, 5) - sample(0, 5) - sample(5, 0);
  if (!(saddle > (h.a.len() < 9 ? 4 : 35)))
    return false;
  double mean = 0, val[16];
  for (int j = 0; j < 16; j++) {
    auto t = rim(j);
    mean += val[j] = sample(t.x, t.y);
  }
  if (!isfinite(mean))
    return false;
  r.fill = mean > 16 * 124;
  double best = -1e6, next = best;
  for (int j = 0; j < 16; j++) {
    double s = r.fill ? -val[j] : val[j];
    if (s > best) {
      next = best;
      best = s;
      r.hard = j;
    } else
      next = max(next, s);
  }
  r.gap = int(best - next);
  return true;
}
Hit decodeRS(const Pyramid &p, Grid h, cms_print d, const RsIndex &db) {
  const int n = side(d);
  Pip z[8][8]{};
  int count = 0;
  for (int j = 0; j < 8; j++)
    for (int i = 0; i < 8; i++) {
      auto &r = z[j][i];
      r.x = i;
      r.y = j;
      if (!rsRead(p.im[0], h.shift(i - 4, j - 4), r)) {
        r.hard = -1;
        continue;
      }
      count += r.gap >= 5;
    }
  if (count < 12)
    return {};
  (void)db;
  int best = -1, next = -1;
  Hit winner{};
  int vx = -1, vy = -1;
  struct Block {
    int x, y, weight;
  };
  Block blocks[25];
  int nb = 0;
  for (int j = 0; j <= 4; j++)
    for (int i = 0; i <= 4; i++) {
      int w = 0, m = 0;
      for (int b = 0; b < 4; b++)
        for (int a = 0; a < 4; a++) {
          auto &r = z[j + b][i + a];
          w += min(r.gap, 45);
          m += r.hard < 0;
        }
      if (m <= 1)
        blocks[nb++] = {i, j, w - 500 * m};
    }
  sort(blocks, blocks + nb,
       [](Block a, Block b) { return a.weight > b.weight; });
  for (int trial = 0; trial < min(nb, 4); trial++) {
    auto [i, j, weight] = blocks[trial];
    int key = 0;
    for (int k = 0; k < 16; k++)
      key ^= max(0, z[j + k / 4][i + k % 4].hard) << (k / 4 * 4);
    auto visit = [&](int code) {
      for (int t = db.head[code]; t >= 0; t = db.chain[t]) {
        int x = t % (n - 3), y = t / (n - 3) % (n - 3),
            g = t / ((n - 3) * (n - 3));
        int inv = inverse(g), pol = (g ^ (g >> 2)) & 1;
        // Recover three GF(16) coefficients. Each disjoint triple
        // supplies an independent interpolation in case of a bad pip.
        for (int start : {0, 3, 6}) {
          int beta[3], val[3];
          bool bad = false;
          for (int l = 0; l < 3; l++) {
            int k = start + l;
            auto &r = z[j + k / 4][i + k % 4];
            if (r.hard < 0) {
              bad = true;
              break;
            }
            auto [u, v] = act(k % 4, k / 4, 4, inv);
            u += x;
            v += y;
            beta[l] = (u & 3) + 4 * (v & 3);
            val[l] = db.transform[inv][r.hard] ^ db.off[u + v * n];
          }
          if (bad)
            continue;
          int s = divideField(val[0] ^ val[1], beta[0] ^ beta[1], 16);
          int r = divideField(val[0] ^ val[2], beta[0] ^ beta[2], 16);
          int c = divideField(s ^ r, beta[1] ^ beta[2], 16);
          int b = s ^ product(c, beta[0] ^ beta[1], 16);
          int id = (c << 8) | (b << 4) |
                   (val[0] ^ product(beta[0], b ^ product(c, beta[0], 16), 16));
          if (id >= ids)
            continue;
          int match = 0, errors = 0;
          for (int k = 0; k < 16; k++) {
            int v = z[j + k / 4][i + k % 4].hard;
            auto [u, w] = act(k % 4, k / 4, 4, inv);
            int pred = rsSymbol(n, id, u + x, w + y);
            errors += v < 0 || db.transform[inv][v] != pred;
            if (errors > 3)
              break;
          }
          if (errors > 3)
            continue;
          int fillErrors = 0;
          for (auto &row : z)
            for (auto &v : row) {
              if (v.hard < 0 || v.gap < 5)
                continue;
              auto [u, w] = act(v.x - i, v.y - j, 4, inv);
              u += x;
              w += y;
              if (unsigned(u) >= unsigned(n) || unsigned(w) >= unsigned(n))
                continue;
              match += db.transform[inv][v.hard] == rsSymbol(n, id, u, w);
              fillErrors += (base(d, id, u, w) ^ pol) != v.fill;
            }
          if (match < max(12, count * 3 / 4) || fillErrors > count / 8)
            continue;
          auto [u, v] = act(x, y, n - 3, g);
          u -= i - 4;
          v -= j - 4;
          if (winner.id == id && (winner.g & 7) == g && u == vx && v == vy)
            continue;
          if (match > best) {
            next = best;
            best = match;
            vx = u;
            vy = v;
            winner = {id, 3, g + 8 * pol,
                      h.shift(n * .5 - u, n * .5 - v).scale(n),
                      double(match) / count};
          } else
            next = max(next, match);
          break;
        }
      }
    };
    visit(key);
    for (int k = 0; k < 4; k++)
      for (int l = 1; l < 16; l++)
        visit(key ^ (l << (4 * k)));
    if (best >= count - 1)
      break;
  }
  // A blurred partial lattice may have no intact 4x4. Coordinates
  // four cells apart have identical ID contributions. Use these
  // differences to shortlist translations before interpolation.
  if (best < 0 && count >= 19 && h.a.len() < 14 &&
      cross(p.im[0], h, 3, .083) > 31) {
    Pip obs[64];
    int m = 0;
    for (auto &row : z)
      for (auto &r : row)
        if (r.hard >= 0 && r.gap >= 10)
          obs[m++] = r;
    if (m < 16)
      return {};
    sort(obs, obs + m, [](Pip a, Pip b) { return a.gap > b.gap; });
    int first[16];
    fill_n(first, 16, -1);
    int from[64], to[64], pairs = 0;
    for (int k = 0; k < m; k++) {
      int v = (obs[k].x & 3) + 4 * (obs[k].y & 3);
      if (first[v] < 0)
        first[v] = k;
      else {
        from[pairs] = first[v];
        to[pairs++] = k;
      }
    }
    if (pairs < 6)
      return {};
    for (int g = 0; g < 8; g++) {
      int inv = inverse(g), pol = (g ^ (g >> 2)) & 1;
      Pip r[64];
      int index[64];
      for (int k = 0; k < m; k++) {
        auto [u, v] = act(obs[k].x, obs[k].y, 8, inv);
        r[k] = {u, v, db.transform[inv][obs[k].hard], 0, obs[k].fill ^ pol};
        index[k] = u + n * v;
      }
      for (int y = 0; y <= n - 8; y++)
        for (int x = 0; x <= n - 8; x++) {
          auto off = db.off + x + n * y;
          auto at = [&](int i) { return off[index[i]] ^ r[i].hard; };
          int hits = 0;
          for (int k = 0; k < 6; k++)
            hits += at(from[k]) == at(to[k]);
          if (hits < 3)
            continue;
          for (int k = 6; k < pairs; k++)
            hits += at(from[k]) == at(to[k]);
          if (hits * 2 < pairs)
            continue;
          int pts[3], data[3], l = 0;
          for (int k = 0; k < m && l < 3; k++) {
            int beta = ((x + r[k].x) & 3) + 4 * ((y + r[k].y) & 3);
            if (l && pts[0] == beta)
              continue;
            if (l == 2 && pts[1] == beta)
              continue;
            pts[l] = beta;
            data[l++] = at(k);
          }
          if (l < 3)
            continue;
          int s = divideField(data[0] ^ data[1], pts[0] ^ pts[1], 16);
          int t = divideField(data[0] ^ data[2], pts[0] ^ pts[2], 16);
          int c = divideField(s ^ t, pts[1] ^ pts[2], 16),
              b = s ^ product(c, pts[0] ^ pts[1], 16);
          int id = (c << 8) | (b << 4) |
                   (data[0] ^ product(pts[0], b ^ product(c, pts[0], 16), 16));
          if (id >= ids)
            continue;
          int matched = 0, errors = 0;
          for (int k = 0; k < m; k++) {
            int u = x + r[k].x, v = y + r[k].y;
            matched += rsSymbol(n, id, u, v) == r[k].hard;
            errors += base(d, id, u, v) != r[k].fill;
          }
          if (matched < max(15, (m * 3 + 3) / 4) || errors > m / 8)
            continue;
          if (matched > best) {
            next = best;
            best = matched;
            auto [u, v] = act(x, y, n - 7, g);
            winner = {id, 3, g + 8 * pol,
                      h.shift(n * .5 - u - 4, n * .5 - v - 4).scale(n),
                      double(matched) / m};
          } else
            next = max(next, matched);
        }
    }
  }
  return best > next + 1 ? winner : Hit{};
}
// Each resolved 8x8 macro cell yields two independent six-bit symbols.
// Two distinct GF(64) evaluations interpolate the shared twelve-bit ID.
Hit decodeSparse(const Pyramid &p, Grid h, cms_print d) {
  int n = coarseSide(d);
  struct Cell {
    int i, j, s, p, fill;
  };
  Cell cells[36];
  int m = 0;
  for (int y = -3; y < 3; y++)
    for (int x = -3; x < 3; x++) {
      auto t = h.shift(x, y);
      auto get = [&](int u, int v) {
        return p.im[0](t((u + .5) / 8, (v + .5) / 8));
      };
      if (!(get(0, 0) + get(7, 7) - get(0, 7) - get(7, 0) > 125))
        continue;
      double val[4][8], mean = 0;
      for (int k = 0; k < 4; k++)
        for (int l = 0; l < 8; l++) {
          auto a = sparseSlot(k, l);
          mean += val[k][l] = get(a.x, a.y);
        }
      if (!isfinite(mean))
        continue;
      int f = mean > 124 * 32, w = 0;
      bool ok = true;
      for (int k = 0; k < 4; k++) {
        double best = -1e6, next = best;
        int j = 0;
        for (int l = 0; l < 8; l++) {
          double s = f ? -val[k][l] : val[k][l];
          if (s > best) {
            next = best;
            best = s;
            j = l;
          } else
            next = max(next, s);
        }
        if (best - next < 15)
          ok = false;
        w |= j << (3 * k);
      }
      if (ok)
        cells[m++] = {x, y, w & 63, w >> 6, f};
    }
  if (m < 3)
    return {};
  int high = -1, runner = -1;
  Hit best{};
  for (int g = 0; g < 8; g++) {
    int inv = inverse(g), pol = (g ^ (g >> 2)) & 1;
    Cell r[36];
    auto conv = [&](int u) {
      return turnSlot(u & 7, inv) + 8 * turnSlot(u >> 3, inv);
    };
    for (int k = 0; k < m; k++) {
      auto c = cells[k];
      auto [u, v] = act(c.i, c.j, 0, inv);
      r[k] = {u, v, conv(c.s), conv(c.p), c.fill ^ pol};
    }
    int edge = n == 11 ? 0 : 1;
    for (int y = 0; y <= n; y++)
      for (int x = 0; x <= n; x++) {
        int a = -1, b = 0, id = -1, score = 0;
        for (int k = 0; k < m; k++) {
          auto c = r[k];
          int i = x + c.i, j = y + c.j;
          if (unsigned(i) >= unsigned(n - 1 + edge) ||
              unsigned(j) >= unsigned(n - 1 + edge))
            continue;
          if (sparseSync(n, i, j) != c.s)
            continue;
          int z = (i & 1) + 2 * (j & 1), v = c.p ^ sparseData(n, 0, i, j);
          if (a < 0) {
            a = z;
            b = v;
            continue;
          }
          if (a == z)
            continue;
          int slope = divideField(b ^ v, a ^ z, 64);
          id = (slope << 6) | (b ^ product(a, slope, 64));
          break;
        }
        if (unsigned(id) >= unsigned(ids))
          continue;
        for (int k = 0; k < m; k++) {
          auto c = r[k];
          int i = x + c.i, j = y + c.j;
          if (unsigned(i) >= unsigned(n - 1 + edge) ||
              unsigned(j) >= unsigned(n - 1 + edge))
            continue;
          if (sparseSync(n, i, j) == c.s && sparseData(n, id, i, j) == c.p &&
              base(d, id, 8 * i + (n == 11 ? 4 : 0),
                   8 * j + (n == 11 ? 4 : 0)) == c.fill)
            score++;
        }
        if (score > high) {
          runner = high;
          high = score;
          auto [u, v] = act(x, y, n + edge, g);
          best = {id, 3, g + 8 * pol,
                  h.shift((n - 1 + edge) * .5 - u, (n - 1 + edge) * .5 - v)
                      .scale(n),
                  double(score) / m};
        } else
          runner = max(runner, score);
      }
  }
  return high >= max(3, (m * 4 + 4) / 5) && high > runner ? best : Hit{};
}
