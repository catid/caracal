#include "codec.hpp"

namespace caracal::xr {
namespace {
// The separated pairs of the Track B UUID layout, in encoder order.
// Each consecutive pair is separated by at least sqrt(128) cells.
constexpr uint8_t pairs[] = {
  15, 135, 185, 6, 102, 253, 255, 119, 10, 179, 141, 35, 99, 250, 243, 89,
  65, 142, 234, 54, 4, 155, 231, 38, 19, 170, 245, 72, 21, 200, 167, 13,
  118, 239, 242, 105, 28, 165, 152, 16, 3, 186, 146, 77, 39, 191, 251, 100,
  94, 180, 151, 31, 114, 205, 209, 123, 26, 214, 159, 34, 40, 213, 195, 23,
  80, 139, 212, 75, 122, 208, 149, 29, 44, 181, 187, 8, 56, 210, 129, 126,
  87, 223, 240, 120, 42, 162, 227, 107, 9, 182, 254, 103, 45, 147, 252, 86,
  7, 203, 176, 109, 66, 175, 241, 104, 71, 222, 232, 41, 78, 198, 225, 88,
  67, 248, 143, 51, 49, 201, 235, 84, 12, 166, 218, 52, 82, 219, 236, 115,
  81, 140, 220, 69, 33, 156, 174, 5, 47, 150, 217, 50, 108, 194, 211, 59,
  85, 221, 249, 70, 43, 196, 136, 0, 73, 192, 130, 62, 96, 173, 164, 95,
  111, 148, 215, 36, 127, 128, 247, 74, 91, 228, 132, 46, 27, 199, 144, 125,
  116, 207, 134, 14, 63, 183, 190, 98, 76, 160, 157, 113, 11, 184, 138, 17,
  20, 189, 193, 24, 30, 133, 238, 117, 60, 177, 131, 79, 64, 171, 168, 2,
  121, 224, 216, 37, 106, 226, 188, 112, 101, 237, 137, 1, 48, 169, 229, 57,
  55, 206, 161, 124, 32, 153, 204, 68, 18, 154, 244, 90, 61, 178, 246, 93,
};

constexpr void pilots(Profile &p) {
  if (p.letter == 'C') {
    // One global field. Each center is a checker saddle with two
    // auxiliary fixed samples on the selected diagonal.
    constexpr uint64_t signs = 0x65951fe54456ULL;
    for (int i = 0; i < 16; ++i) {
      int x = i % 4, y = i / 4, o = 4 * x + 64 * y;
      auto sign = [i](int b) { return int((signs >> (3 * i + b)) & 1) * 2 - 1; };
      p.paint[o + 17] = p.paint[o + 34] = sign(0);
      p.paint[o + 18] = p.paint[o + 33] = -sign(0);
      int dx = ((x > 1) != (y > 1)) ? 3 : 0;
      p.paint[o + dx] = sign(1);
      p.paint[o + 51 - dx] = sign(2);
    }
    return;
  }
  int signs = p.letter == 'A' ? 0x13a7 : 0x05ed;
  for (int y = 0; y < p.n; ++y) {
    for (int x = 0; x < p.n; ++x) {
      int u = x < p.n / 2 ? x : p.n - 1 - x;
      int v = y < p.n / 2 ? y : p.n - 1 - y;
      if (u > v) {
        int t = u;
        u = v;
        v = t;
      }
      if (p.letter == 'A' ? (u / 2 == 1 && v / 2 == 1)
                          : ((u == 1 && v == 6) || (u == 3 && v == 5))) {
        p.paint[p.n * y + x] = 2 * (signs & 1) - 1;
        signs >>= 1;
      }
    }
  }
}

constexpr Profile make(int n, int payload, int coded, char letter,
                       const Bits *rows) {
  Profile p{n, payload, coded, letter, {}, {}, {}, rows, {}, coded, 0};
  if (letter != 'B')
    for (int j = payload; j < payload + 40; ++j)
      p.labelMix = p.labelMix ^ rows[j];
  for (int j = payload; j < payload + 40; ++j) {
    int distance = p.checkChange(j).count();
    if (distance < p.minCheckWeight)
      p.minCheckWeight = distance;
    int weight = rows[j].count();
    if (weight > p.maxRowWeight)
      p.maxRowWeight = weight;
  }
  pilots(p);
  if (letter == 'B') {
    for (int i = 0; i < coded; ++i)
      p.place[i] = pairs[i];
  } else {
    // det = 29, a unit in both Z/12 and Z/16. Filter fixed sites
    // after applying the permutation to the complete active square.
    int j = 0;
    for (int v = 0; v < n; ++v)
      for (int u = 0; u < n; ++u) {
        int cell = (5 * u + 2 * v) % n + n * ((3 * u + 7 * v) % n);
        if (!p.paint[cell])
          p.place[j++] = uint8_t(cell);
      }
  }
  uint8_t order[240]{};
  for (int i = 0; i < coded; ++i)
    order[i] = uint8_t(i);
  uint64_t seed = 1000 + letter;
  for (int i = coded - 1; i > 0; --i) {
    seed = seed * 16807 % 2147483647;
    int j = int(seed % (i + 1));
    auto tmp = order[i];
    order[i] = order[j];
    order[j] = tmp;
  }
  for (int i = 0; i < coded / 2; ++i)
    p.coset.set(order[i]);
  return p;
}

constexpr bool valid(const Profile &p) {
  Bits seen{};
  for (int i = 0; i < p.coded; ++i) {
    int j = p.place[i];
    if (j >= p.n * p.n || p.paint[j] || seen.bit(j))
      return false;
    seen.set(j);
    if (p.letter == 'B' && i % 2) {
      int a = p.place[i - 1];
      int dx = a % 16 - j % 16, dy = a / 16 - j / 16;
      if (dx * dx + dy * dy < 128)
        return false;
    }
  }
  for (int i = 0; i < p.n * p.n; ++i)
    if (!p.paint[i] && !seen.bit(i))
      return false;
  return p.coset.count() == p.coded / 2 && p.minCheckWeight > 2 * kMaxErrors;
}

template <int K> struct Matrix {
  Bits row[K];
};

// Generate the systematic shortened BCH rows. The generator is the
// degree-68 product over the binary conjugates of roots 1..18 in
// GF(256) with modulus 0x11d. Three residue-class checks precede the
// remainder calculation, and bit 239 makes the total weight even.
constexpr Matrix<168> bch() {
  constexpr uint64_t low = 0x7b5976000b493ce9ULL;
  constexpr uint64_t high = 0x15;
  Bits rem[171]{};
  rem[0] = {{low, high ^ 16, 0, 0}};
  for (int i = 1; i < 171; ++i) {
    uint64_t a = rem[i - 1].w[0], b = rem[i - 1].w[1];
    uint64_t mask = 0 - (b >> 3);
    rem[i].w[0] = (a << 1) ^ (low & mask);
    rem[i].w[1] = ((b << 1) | (a >> 63)) ^ (high & mask);
  }
  Matrix<168> m{};
  for (int i = 0; i < 168; ++i) {
    Bits &r = m.row[i];
    r = rem[i] ^ rem[168 + i % 3];
    r.set(68 + i);
    r.set(236 + i % 3);
    r.set(239, r.count() & 1);
  }
  return m;
}

template <int K> constexpr Matrix<K> convolution() {
  Matrix<K> m{};
  int j = 0;
  for (int t = 0; t < K + 5; ++t) {
    for (int s = 0; s < 3; ++s) {
      if (!transmitted(K, t, s))
        continue;
      for (int d = 0; d <= 5; ++d)
        if (t >= d && t - d < K)
          m.row[t - d].set(j, (kTaps[s] >> d) & 1);
      ++j;
    }
  }
  return m;
}
constexpr auto anchorRows = convolution<55>();
constexpr auto tagRows = convolution<72>();
constexpr auto uuidRows = bch();
constexpr auto anchor = make(16, 15, 160, 'C', anchorRows.row);
constexpr auto tag = make(12, 32, 128, 'A', tagRows.row);
constexpr auto uuid = make(16, 128, 240, 'B', uuidRows.row);
static_assert(valid(anchor) && valid(tag) && valid(uuid));
} // namespace

const Profile &profile(unsigned print) {
  return print == CARACAL_XR_ANCHOR ? anchor
       : print == CARACAL_XR_TAG32 ? tag : uuid;
}

Bits encode(const Profile &p, const Bits &message) {
  Bits word{};
  for (int j = 0; j < (p.k() + 63) / 64; ++j) {
    for (auto m = message.w[j]; m; m &= m - 1)
      word = word ^ p.rows[64 * j + std::countr_zero(m)];
  }
  return word;
}

void activeGrid(const Profile &p, const Bits &word, uint8_t *active) {
  for (int i = 0; i < p.n * p.n; ++i)
    active[i] = p.paint[i] > 0;
  for (int i = 0; i < p.coded; ++i)
    active[p.place[i]] = word.bit(i) ^ p.coset.bit(i);
}
} // namespace caracal::xr
