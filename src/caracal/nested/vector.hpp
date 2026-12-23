#pragma once
#include <cstdint>
#include <utility>
namespace ms {
namespace {
using V = int16_t __attribute__((vector_size(2 * LANES), may_alias));
template <int d, std::size_t... i>
inline V butterfly(V a, std::index_sequence<i...>) {
  V b = __builtin_shufflevector(a, a, (i ^ d)...);
  constexpr V upper{int16_t(-int((i & d) != 0))...};
  return upper ? b - a : a + b;
}
} // namespace
void KERNEL(int16_t *t, int n) {
  auto v = reinterpret_cast<V *>(t);
  constexpr auto ix = std::make_index_sequence<LANES>{};
  for (int i = 0; i < n / LANES; i++) {
    V x = butterfly<2>(butterfly<1>(v[i], ix), ix);
    x = butterfly<4>(x, ix);
    if constexpr (LANES >= 16)
      x = butterfly<8>(x, ix);
    if constexpr (LANES == 32)
      x = butterfly<16>(x, ix);
    v[i] = x;
  }
  for (int d = 1; d < n / LANES; d *= 2)
    for (int j = 0; j < n / LANES; j += 2 * d)
      for (int i = j; i < j + d; i++) {
        V a = v[i], b = v[i + d];
        v[i] = a + b;
        v[i + d] = a - b;
      }
}
} // namespace ms
