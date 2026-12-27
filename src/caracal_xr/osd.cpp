#include "codec.hpp"
#include <algorithm>

namespace caracal::xr {
namespace {
// Reduce [G | I] in descending reliability order, breaking ties by
// ascending encoder index. Each resulting row is still a legal codeword
// with its exact information vector alongside.
bool basis(const Profile &p, const Channel &c, const Kernels &ops, Osd &s) {
  std::fill_n(s.head, 64, -1);
  for (int i = 239; i >= 0; --i) {
    int w = c.weights.value[i];
    s.next[i] = s.head[w];
    s.head[w] = i;
  }
  for (int i = 0; i < 168; ++i) {
    s.basis[i] = {p.rows[i], {}};
    s.basis[i].message.set(i);
  }
  int r = 0;
  for (int w = 63; w > 0; --w) {
    for (int col = s.head[w]; col >= 0; col = s.next[col]) {
      int j = r;
      while (j < 168 && !s.basis[j].code.bit(col))
        ++j;
      if (j == 168)
        continue;
      if (j != r)
        std::swap(s.basis[j], s.basis[r]);
      ops.eliminate(s.basis, r, col);
      s.pivot[r++] = col;
      if (r == 168)
        return true;
    }
  }
  return false;
}

struct Trial {
  uint32_t distance;
  int serial, a, b, c;
};

template <bool Hard, int N> void insert(Trial (&top)[N], Trial t) {
  auto key = [](Trial x) {
    return Hard ? x.distance : x.distance & 65535u;
  };
  if (key(t) >= key(top[N - 1]))
    return;
  int j = N - 1;
  while (j && key(t) < key(top[j - 1])) {
    top[j] = top[j - 1];
    --j;
  }
  top[j] = t;
}
} // namespace

bool decodeUuid(const Profile &p, const Check &check, const Kernels &ops,
                const Channel &c, Osd &s, Budget &budget, Result &out) {
  int visible = c.visible.count();
  // The systematic coordinates are 68..235. With fewer than 20-4
  // erasures an exact projection has full rank and no other admissible
  // word, even if every erased coordinate distinguished the two words.
  // The order-zero result is then independent of the reliability order.
  if (240 - visible < 20 - kMaxErrors) {
    const auto &w = c.observed.w;
    Bits m{{(w[1] >> 4) | (w[2] << 60), (w[2] >> 4) | (w[3] << 60),
            (w[3] >> 4) & ((uint64_t(1) << 40) - 1), 0}};
    Bits word = encode(p, m);
    if (!((word ^ c.observed) & c.visible).count()) {
      ++budget.used;
      if (!check.matches(m))
        return false;
      out = {m, word, 0};
      return true;
    }
  }
  if (visible < 168 || !basis(p, c, ops, s))
    return false;
  Row base{};
  for (int i = 0; i < 168; ++i) {
    Row &row = s.basis[i];
    row.code = row.code & c.visible;
    if (c.observed.bit(s.pivot[i])) {
      base.code = base.code ^ row.code;
      base.message = base.message ^ row.message;
    }
  }
  Bits residual = base.code ^ c.observed;
  Trial hard[3], soft[8];
  constexpr Trial empty{UINT32_MAX, -1, -1, -1, -1};
  std::fill_n(hard, 3, empty);
  std::fill_n(soft, 8, empty);
  int serial = 0;
  auto score = [&](Bits v, int i, int j, int k) {
    Trial t{ops.distance(v, c.weights), serial++, i, j, k};
    insert<true>(hard, t);
    insert<false>(soft, t);
  };
  // Fixed projection set. Score complete words, never trial changes to
  // received symbols. Keep the first serial on ties in either ranking.
  score(residual, -1, -1, -1);
  for (int i = 0; i < 168; ++i)
    score(residual ^ s.basis[i].code, i, -1, -1);
  for (int i = 128; i < 168; ++i)
    for (int j = i + 1; j < 168; ++j)
      score(residual ^ s.basis[i].code ^ s.basis[j].code, i, j, -1);
  for (int i = 158; i < 168; ++i)
    for (int j = i + 1; j < 168; ++j)
      for (int k = j + 1; k < 168; ++k)
        score(residual ^ s.basis[i].code ^ s.basis[j].code ^ s.basis[k].code,
              i, j, k);

  Trial choice[8];
  std::copy_n(hard, 3, choice);
  int n = 3;
  for (auto &t : soft) {
    if (n == 8)
      break;
    if (t.serial != hard[0].serial && t.serial != hard[1].serial &&
        t.serial != hard[2].serial)
      choice[n++] = t;
  }
  bool found = false;
  for (int i = 0; i < n; ++i) {
    const auto &t = choice[i];
    int errors = int(t.distance >> 16);
    if (errors > kMaxErrors)
      continue;
    if (budget.exhausted())
      return false;
    Bits m = base.message;
    for (int j : {t.a, t.b, t.c})
      if (j >= 0)
        m = m ^ s.basis[j].message;
    ++budget.used;
    if (!check.matches(m))
      continue;
    if (found) {
      budget.ambiguous = true;
      return false;
    }
    out = {m, encode(p, m), errors};
    found = true;
  }
  return found;
}
} // namespace caracal::xr
