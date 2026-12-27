#include "codec.hpp"

namespace caracal::xr {
namespace {
constexpr void pilots(Profile &p) {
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
}

struct Matrix {
  Bits row[kMessageBits];
};

constexpr Matrix convolution() {
  Matrix m{};
  int j = 0;
  for (int t = 0; t < kTrellisClocks; ++t) {
    for (int s = 0; s < 3; ++s) {
      if (!transmitted(t, s))
        continue;
      for (int d = 0; d <= 5; ++d)
        if (t >= d && t - d < kMessageBits)
          m.row[t - d].set(j, (kTaps[s] >> d) & 1);
      ++j;
    }
  }
  return m;
}

constexpr Profile make(const Bits *rows) {
  Profile p{kGridCells, kPayloadBits, kCodedBits, 'C', {}, {}, {}, rows, {}, kCodedBits, 0};
  for (int j = kPayloadBits; j < kMessageBits; ++j)
    p.labelMix = p.labelMix ^ rows[j];
  for (int j = kPayloadBits; j < kMessageBits; ++j) {
    int distance = p.checkChange(j).count();
    if (distance < p.minCheckWeight)
      p.minCheckWeight = distance;
    int weight = rows[j].count();
    if (weight > p.maxRowWeight)
      p.maxRowWeight = weight;
  }
  pilots(p);
  // det = 29, a unit in Z/16. Filter fixed pilot sites after applying
  // the toroidal affine permutation to the complete 16x16 square.
  int j = 0;
  for (int v = 0; v < kGridCells; ++v)
    for (int u = 0; u < kGridCells; ++u) {
      int cell = (5 * u + 2 * v) % kGridCells + kGridCells * ((3 * u + 7 * v) % kGridCells);
      if (!p.paint[cell])
        p.place[j++] = uint8_t(cell);
    }
  uint8_t order[kCodedBits]{};
  for (int i = 0; i < kCodedBits; ++i)
    order[i] = uint8_t(i);
  uint64_t seed = 1000 + uint64_t(p.letter);
  for (int i = kCodedBits - 1; i > 0; --i) {
    seed = seed * 16807 % 2147483647;
    int k = int(seed % (i + 1));
    auto tmp = order[i];
    order[i] = order[k];
    order[k] = tmp;
  }
  for (int i = 0; i < kCodedBits / 2; ++i)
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
  }
  for (int i = 0; i < p.n * p.n; ++i)
    if (!p.paint[i] && !seen.bit(i))
      return false;
  return p.coset.count() == p.coded / 2 && p.minCheckWeight > 2 * kMaxErrors;
}

constexpr auto anchorRows = convolution();
constexpr auto anchor = make(anchorRows.row);
static_assert(valid(anchor));
} // namespace

const Profile &profile() { return anchor; }

Bits encode(const Profile &p, const Bits &message) {
  Bits word{};
  for (auto m = message.w[0]; m; m &= m - 1)
    word = word ^ p.rows[std::countr_zero(m)];
  return word;
}

void activeGrid(const Profile &p, const Bits &word, uint8_t *active) {
  for (int i = 0; i < p.n * p.n; ++i)
    active[i] = p.paint[i] > 0;
  for (int i = 0; i < p.coded; ++i)
    active[p.place[i]] = word.bit(i) ^ p.coset.bit(i);
}
} // namespace caracal::xr
