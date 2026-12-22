#include "caracal/internal.hpp"
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace caracal;
namespace {
struct Window {
  unsigned sync = 0;
  array<U, 4096> payload{};
};
void certify(bool sheet) {
  int n = sheet ? 16 : 8, intra = 48;
  vector<Window> windows;
  windows.reserve(2 * (n - 3) * (n - 3));
  for (int y = 0; y <= n - 4; y++)
    for (int x = 0; x <= n - 4; x++)
      for (int r : {0, 1}) {
        Window &w = windows.emplace_back();
        for (int j = 0; j < 16; j++) {
          int k = r ? 15 - j : j;
          int i = x + k % 4 + n * (y + k / 4);
          // A half turn complements the three rim bits, never the core.
          w.sync |= ((symbol(sheet, 0, 3, i) < 0) ^ r) << j;
          for (int plane = 0; plane < 3; plane++)
            for (int id = 0; id < 4096; id++)
              w.payload[id] |=
                  U((symbol(sheet, id, plane, i) < 0) ^ (r && plane))
                  << (3 * j + plane);
        }
        // Every nonzero message difference occurs against the affine origin.
        for (int id = 1; id < 4096; id++)
          intra = min(intra, popcount(w.payload[id] ^ w.payload[0]));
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
  if (windows.size() != (sheet ? 338u : 50u) || intra < 13 ||
      sync < (sheet ? 3 : 4) || joint < (sheet ? 6 : 10))
    abort();
}
} // namespace
int main() {
  certify(false);
  certify(true);
}
