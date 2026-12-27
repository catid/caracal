#include "codec.hpp"
#include <algorithm>
#include <cstdlib>
#include <new>

namespace caracal::xr {
namespace {
// Index the punctures into one extra, zero-valued observation.
template <int K, int N> struct Schedule {
  uint8_t index[K + 5][3]{};
  int count = 0;
  constexpr Schedule() {
    for (int t = 0; t < K + 5; ++t)
      for (int j = 0; j < 3; ++j)
        index[t][j] = uint8_t(transmitted(K, t, j) ? count++ : N);
  }
};
constexpr Schedule<55, 160> anchorSteps{};
constexpr Schedule<72, 128> tagSteps{};
static_assert(anchorSteps.count == 160 && tagSteps.count == 128);

// State immediately after discarding bit i. Two packed words include
// the zero guards needed even at the last TAG32 information bit.
unsigned after(const Path &p, int i) {
  int pos = i + 1;
  uint64_t x = p.word[pos >> 6] >> (pos & 63);
  if (pos > 59 && pos < 64)
    x |= p.word[1] << (64 - pos);
  return unsigned(x) & 31;
}

uint32_t point(const Gaps &gaps, const Path &p, int i) {
  int d = gaps.row[i][after(p, i)];
  return (uint32_t(std::abs(d)) << 8) | unsigned(i);
}

// Minima are needed only before the most recent forced deviation. Repair
// just the blocks intersecting the patch, including its leading block.
void repair(const Gaps &gaps, Path &p, int first, int end) {
  for (int i = first & ~7; i < end; i += 8) {
    uint32_t best = UINT32_MAX;
    for (int j = i; j < std::min(i + 8, end); ++j)
      best = std::min(best, point(gaps, p, j));
    p.minima[i >> 3] = best;
  }
}

uint32_t minimum(const Gaps &gaps, const Path &p, int l, int r) {
  uint32_t best = UINT32_MAX;
  while (l < r && (l & 7))
    best = std::min(best, point(gaps, p, l++));
  for (; l + 8 <= r; l += 8)
    best = std::min(best, p.minima[l >> 3]);
  for (; l < r; ++l)
    best = std::min(best, point(gaps, p, l));
  return best;
}

// A hard-admissible word costs at most 4*63. Excess costs are
// nonnegative, so no bucket beyond 252 can contain a valid descendant.
// Each interval represents a disjoint set of possible next deviations.
// Ties use the lowest bit in an interval, then newest interval first.
constexpr int limit = kMaxErrors * kMaxWeight;
static_assert(limit < 256);
void offer(Trellis &s, int parent, int cost, int l, int r) {
  if (l >= r)
    return;
  uint32_t v = minimum(s.gaps, s.paths[parent], l, r);
  cost += int(v >> 8);
  if (cost > limit)
    return;
  uint64_t bit = uint64_t(1) << (cost & 63);
  uint64_t &mask = s.occupied[cost >> 6];
  uint8_t next = (mask & bit) ? s.head[cost] : UINT8_MAX;
  mask |= bit;
  s.head[cost] = uint8_t(s.used);
  s.pending[s.used++] = {uint8_t(parent), uint8_t(l), uint8_t(r),
                         uint8_t(v), next};
}

int firstCost(const Trellis &s) {
  for (int i = 0; i < 4; ++i)
    if (s.occupied[i])
      return 64 * i + std::countr_zero(s.occupied[i]);
  return limit + 1;
}

Interval pop(Trellis &s, int cost) {
  Interval v = s.pending[s.head[cost]];
  if (v.next == UINT8_MAX)
    s.occupied[cost >> 6] &= ~(uint64_t(1) << (cost & 63));
  else
    s.head[cost] = v.next;
  return v;
}

int patch(const Gaps &gaps, const Path &p, Path &child, int split) {
  child = p;
  child.word[split >> 6] ^= uint64_t(1) << (split & 63);
  int first = split;
  unsigned state = after(child, split - 1);
  for (int i = split - 1; i >= 0 && state != after(p, i); --i) {
    unsigned b = gaps.row[i][state] < 0;
    uint64_t bit = uint64_t(1) << (i & 63);
    auto &word = child.word[i >> 6];
    word = (word & ~bit) | (uint64_t(b) << (i & 63));
    first = i;
    state = (2 * state + b) & 31;
  }
  return first;
}

// In addition to logical check changes, reject a tie or closer print
// differing from the accepted word at one post-label trellis input.
bool checkMargin(const Profile &p, const Channel &c, const Bits &errors) {
  for (int j = p.payload; j < p.k(); ++j) {
    Bits delta = p.rows[j] & c.visible;
    if (2 * (errors & delta).count() >= delta.count())
      return false;
  }
  return true;
}

// A single logical check change must remain farther than twice the
// hard limit, even after erasures. This both separates the radius-four
// balls and implies a strict positive discrepancy margin. The first two
// bounds can prove this for all 40 changes without testing individual rows.
bool separated(const Profile &p,const Bits &visible,int count) {
  constexpr int limit = 2*kMaxErrors;
  if (p.minCheckWeight - (p.coded-count)>limit ||
      (p.labelMix & visible).count() - p.maxRowWeight>limit)
    return true;
  for (int j = p.payload; j < p.k(); ++j)
    if ((p.checkChange(j) & visible).count()<=limit)
      return false;
  return true;
}

bool verify(const Profile &p, const Check &check, const Kernels &ops,
            const Channel &c, const Path &path, Budget &budget, Result &out) {
  Bits message{{path.word[0], path.word[1], 0, 0}};
  ++budget.used;
  if (!check.matches(message))
    return false;
  Bits word = encode(p, message);
  Bits errors = (word ^ c.observed) & c.visible;
  int hard = int(ops.distance(errors, c.weights) >> 16);
  if (hard > kMaxErrors)
    return false;
  if (hard && !checkMargin(p, c, errors))
    return false;
  out = {message, word, hard};
  return true;
}

bool search(const Profile &p, const Check &check, const Kernels &ops,
            const Channel &c, Trellis &s, int cost, Budget &budget, Result &out) {
  if (cost > limit)
    return false;
  int k = p.k();
  Path &root = s.paths[0];
  root.word[0] = root.word[1] = 0;
  unsigned state = 0;
  bool tied = false;
  for (int i = k - 1; i >= 0; --i) {
    int d = s.gaps.row[i][state];
    unsigned b = d < 0;
    tied |= d == 0;
    root.word[i >> 6] |= uint64_t(b) << (i & 63);
    state = (2 * state + b) & 31;
  }
  bool found = verify(p, check, ops, c, root, budget, out);
  if (found && !tied)
    return true;
  if (budget.exhausted())
    return false;
  s.used = 0;
  for (auto &mask : s.occupied)
    mask = 0;
  std::fill_n(root.minima, 9, UINT32_MAX);
  repair(s.gaps, root, 0, k);
  offer(s, 0, cost, 0, k);
  for (int i = 1;; ++i) {
    int next = firstCost(s);
    if (next > limit || (found && next > cost))
      return found;
    if (budget.exhausted())
      return false;
    Interval task = pop(s, next);
    Path &child = s.paths[i];
    int first = patch(s.gaps, s.paths[task.parent], child, task.split);
    if (verify(p, check, ops, c, child, budget, out)) {
      if (found) {
        budget.ambiguous = true;
        return false;
      }
      found = true;
      cost = next;
    }
    repair(s.gaps, child, first, task.split);
    // Only the split's excess was paid by the child. Siblings still
    // extend the original parent at its original absolute cost.
    int parentCost = next - int(point(s.gaps, s.paths[task.parent], task.split) >> 8);
    offer(s, task.parent, parentCost, task.start, task.split);
    offer(s, task.parent, parentCost, task.split + 1, task.end);
    offer(s, i, next, 0, task.split);
  }
}
} // namespace

bool decode(const Profile &p, const Check &check, const Kernels &ops,
            const int8_t *input, Decoder &ws, Budget &budget, Result &out) {
  if (budget.exhausted())
    return false;
  int bright = 0, dark = 0;
  for (int i = 0; i < p.coded; ++i) {
    bright += input[i] < -20;
    dark += input[i] > 20;
  }
  // Bright glare can turn black ink white. Apply the asymmetric cap in
  // the physical print domain, before coset reversal or pivot selection.
  int floor = bright > dark + std::max(28, p.coded / 5) ? -10 : -kMaxWeight;
  Channel &c = ws.channel;
  c = {};
  int neg = 0;
  for (int i = 0; i < p.coded; ++i) {
    int q = std::clamp(int(input[i]), floor, kMaxWeight);
    if (!q)
      continue;
    int weight = std::abs(q);
    c.weights.value[i] = uint8_t(weight);
    c.visible.set(i);
    unsigned b = unsigned(q > 0) ^ p.coset.bit(i);
    c.observed.set(i, b);
    neg += int(b) * weight;
  }
  int visible = c.visible.count();
  if (!separated(p,c.visible,visible))
    return false;
  if (p.payload == 128)
    return decodeUuid(p, check, ops, c, *new (&ws.osd) Osd, budget, out);
  // Each missing independent coordinate at least doubles the number
  // of paths tied for the minimum. Never accept a partial tie group or
  // an observation hiding all differences of a single check-bit change.
  if (visible < p.k() - 6)
    return false;
  if (visible != p.coded)
    for (int j = p.payload; j < p.k(); ++j) {
      Bits delta = p.rows[j] & c.visible;
      if (!(delta.w[0] | delta.w[1] | delta.w[2]))
        return false;
    }
  auto &s = *new (&ws.trellis) Trellis;
  const auto *ix = p.payload == 15 ? anchorSteps.index : tagSteps.index;
  for (int t = 0; t < p.k() + 5; ++t) {
    for (int j = 0; j < 3; ++j) {
      int i = ix[t][j];
      int v = c.weights.value[i];
      s.steps[t].q[j] = int16_t(c.observed.bit(i) ? -v : v);
    }
  }
  int cost = neg + ops.forward(s.steps, p.k(), s.gaps);
  return search(p, check, ops, c, s, cost, budget, out);
}
} // namespace caracal::xr
