#include "caracal/internal.hpp"
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace caracal;
namespace {
struct Window {
  unsigned sync = 0;
  vector<U> payload;
};
void certify(bool sheet) {
  int n = sheet ? 16 : 8, ids = sheet ? 4096 : kD4OrbitCount, intra = 48;
  vector<Window> windows;
  windows.reserve(2 * (n - 3) * (n - 3));
  for (int y = 0; y <= n - 4; y++)
    for (int x = 0; x <= n - 4; x++)
      for (int r : {0, 1}) {
        Window &w = windows.emplace_back();
        w.payload.assign(ids, 0);
        for (int j = 0; j < 16; j++) {
          int k = r ? 15 - j : j;
          int i = x + k % 4 + n * (y + k / 4);
          w.sync |= ((symbol(sheet, 0, 3, i) < 0) ^ r) << j;
          for (int plane = 0; plane < 3; plane++)
            for (int id = 0; id < ids; id++)
              w.payload[id] |=
                  U((symbol(sheet, id, plane, i) < 0) ^ (r && plane))
                  << (3 * j + plane);
        }
        if (sheet) {
          for (int id = 1; id < ids; id++)
            intra = min(intra, popcount(w.payload[id] ^ w.payload[0]));
        } else {
          for (int a = 0; a < ids; a++)
            for (int b = 0; b < a; b++)
              intra = min(intra, popcount(w.payload[a] ^ w.payload[b]));
        }
      }
  int sync = 16;
  vector<pair<int, int>> pairs;
  for (int a = 0; a < int(windows.size()); a++)
    for (int b = 0; b < a; b++) {
      sync = min(sync, popcount(windows[a].sync ^ windows[b].sync));
      pairs.emplace_back(a, b);
    }
  atomic<int> joint{65};
#pragma omp parallel for schedule(dynamic)
  for (size_t k = 0; k < pairs.size(); k++) {
    const auto &[i, j] = pairs[k];
    auto &a = windows[i], &b = windows[j];
    int ds = popcount(a.sync ^ b.sync);
    if (ds >= joint.load())
      continue;
    int d = 48;
    for (auto u : a.payload) {
      for (auto v : b.payload)
        d = min(d, popcount(u ^ v));
      if (ds >= joint.load() || !d)
        break;
    }
    int old = joint.load();
    while (d + ds < old && !joint.compare_exchange_weak(old, d + ds)) {
    }
  }
  printf("%s states=%zu pairs=%zu sync=%d intra=%d joint=%d\n",
         sheet ? "ARRAY16" : "GRID", windows.size(), pairs.size(), sync, intra,
         int(joint));
  if (windows.size() != (sheet ? 338u : 50u) ||
      intra < (sheet ? 13 : 11) ||
      sync < (sheet ? 3 : 4) ||
      joint < (sheet ? 6 : 10))
    abort();
}

U actionD4Win(U x, int st) {
  if (st & 4)
    x = mirrorMask8(x);
  for (int j = 0; j < (st & 3); ++j)
    x = rotMask8(x);
  return (st & 8) ? ~x : x;
}

void certifyD4Occlusions() {
  // 1. Enumerate all 3,664 * 16 = 58,624 signed-oriented D4 states and the
  //    [64, 16] linear parent code E (65,536 words).
  vector<U> all_e(65536, 0);
  for (int u = 1; u < 65536; ++u)
    all_e[u] = all_e[u & (u - 1)] ^ kD4Rows[countr_zero(unsigned(u))];

  struct LegalWord {
    U w;
    uint16_t id;
  };
  vector<LegalWord> legal;
  legal.reserve(kD4OrbitCount * 16);
  for (int id = 0; id < kD4OrbitCount; ++id) {
    U base = word(id);
    for (int st = 0; st < 16; ++st)
      legal.push_back({actionD4Win(base, st), uint16_t(id)});
  }
  if (legal.size() != 58624u || 2 * legal.size() - all_e.size() != 51712u)
    abort();

  // Map every 64-bit word in E to a bitmask of up to 2 distinct canonical IDs
  // (stored as first_id + has_second_distinct_id) to certify distinct-ID pairs.
  // Since |E| = 65,536 and kD4Lut indexes E / {+-1} (32,768 projective cosets),
  // every legal word maps bijectively to one canonical ID!
  auto canonicalIdOf = [&](int u16) -> int {
    int proj = (u16 & 32768) ? ((u16 ^ 32767) & 32767) : u16;
    // Actually kD4Rows[15] == ~0ULL, so toggling bit 15 negates all_e[u16]!
    uint16_t pk = kD4Lut[proj];
    return pk == 0xFFFFu ? -1 : int(pk >> 4);
  };
  // Verify kD4Rows[15] == ~0ULL and check distinct-ID realization helper
  if (kD4Rows[15] != ~U(0))
    abort();
  auto hasDistinctIdPairWithDiff = [&](int diff_u16) -> bool {
    for (int u = 0; u < 65536; ++u) {
      int id1 = canonicalIdOf(u);
      if (id1 < 0)
        continue;
      int id2 = canonicalIdOf(u ^ diff_u16);
      if (id2 >= 0 && id2 != id1)
        return true;
    }
    return false;
  };

  auto rectMask = [](int x0, int y0, int w, int h) -> U {
    U m = 0;
    for (int dy = 0; dy < h; ++dy)
      for (int dx = 0; dx < w; ++dx)
        m |= U(1) << ((x0 + dx) + 8 * (y0 + dy));
    return m;
  };

  auto exactDistinctIdMinDist = [&](U keep_mask) -> int {
    int best_d = 65;
    // Check d == 0 directly by hashing restricted words across all 58,624 legal states
    for (int u = 1; u < 65536; ++u) {
      int d = popcount(all_e[u] & keep_mask);
      if (d >= best_d)
        continue;
      if (hasDistinctIdPairWithDiff(u)) {
        best_d = d;
        if (best_d == 0)
          return 0;
      }
    }
    return best_d;
  };

  // A. All 25/25 4x4 coarse-only crops MUST have d_min == 0 with distinct canonical IDs
  int zero_4x4 = 0;
  for (int y0 = 0; y0 <= 4; ++y0)
    for (int x0 = 0; x0 <= 4; ++x0)
      if (exactDistinctIdMinDist(rectMask(x0, y0, 4, 4)) == 0)
        ++zero_4x4;
  if (zero_4x4 != 25)
    abort();

  // B. All 6/6 3x8 (keep-3-rows) horizontal windows MUST have d_min == 2
  int two_3x8 = 0;
  for (int y0 = 0; y0 <= 5; ++y0)
    if (exactDistinctIdMinDist(rectMask(0, y0, 8, 3)) == 2)
      ++two_3x8;
  if (two_3x8 != 6)
    abort();

  // C. All 16/16 5x5 windows have d_min in [2, 3]; all 9/9 6x6 windows have d_min in [6, 7];
  //    all 25/25 erase-4x4 cutouts have d_min in [10, 12].
  int min5 = 64, max5 = 0, min6 = 64, max6 = 0, min_e4 = 64, max_e4 = 0;
  for (int y0 = 0; y0 <= 3; ++y0)
    for (int x0 = 0; x0 <= 3; ++x0) {
      int d = exactDistinctIdMinDist(rectMask(x0, y0, 5, 5));
      min5 = min(min5, d);
      max5 = max(max5, d);
    }
  for (int y0 = 0; y0 <= 2; ++y0)
    for (int x0 = 0; x0 <= 2; ++x0) {
      int d = exactDistinctIdMinDist(rectMask(x0, y0, 6, 6));
      min6 = min(min6, d);
      max6 = max(max6, d);
    }
  for (int y0 = 0; y0 <= 4; ++y0)
    for (int x0 = 0; x0 <= 4; ++x0) {
      int d = exactDistinctIdMinDist(~rectMask(x0, y0, 4, 4));
      min_e4 = min(min_e4, d);
      max_e4 = max(max_e4, d);
    }
  printf("D4 finite occlusions: keep4x4=0(%d/25) keep3x8=2(%d/6) keep5x5=%d..%d keep6x6=%d..%d erase4x4=%d..%d\n",
         zero_4x4, two_3x8, min5, max5, min6, max6, min_e4, max_e4);
  if (min5 != 2 || max5 != 3 || min6 != 6 || max6 != 7 || min_e4 != 10 || max_e4 != 12)
    abort();
}
} // namespace
int main() {
  certifyD4Occlusions();
  certify(false);
  certify(true);
}
