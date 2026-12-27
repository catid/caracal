#include "parity.hpp"
#include <algorithm>

namespace caracal::xr {
namespace {
// Every path is charged q for a one and zero for a zero. This subtracts
// the same sum of negative magnitudes from every weighted Hamming cost.
// No path, nor any pairwise difference, can exceed 160 * 63 in magnitude.
// Force predecessor 0 at startup and trace back only from state 0 after
// the five flush clocks. Unreachable startup lanes cannot affect a path.
template <bool Trace>
void tick(const Branch &branch, const int16_t *prev, int16_t *next,
          int16_t *gap) {
    const auto [q0,q1,q2] = branch.q;
    int sum = q0 + q1 + q2;
    for (int s = 0; s < 16; ++s) {
      int r = (q0 & parity.mask[0][s]) + (q1 & parity.mask[1][s]) +
              (q2 & parity.mask[2][s]);
      int a = prev[2*s], b = prev[2*s+1];
      int16_t lo = int16_t(a+r), hi = int16_t(a+sum-r);
      if constexpr (Trace) {
        int16_t left = int16_t(b+sum-r), right = int16_t(b+r);
        gap[s] = int16_t(left-lo);
        gap[s+16] = int16_t(right-hi);
        lo = std::min(lo,left);
        hi = std::min(hi,right);
      }
      next[s] = lo;
      next[s+16] = hi;
    }
}
int forward(const Branch *steps, int k, Gaps &gaps) {
  int16_t metrics[2][32]{};
  for (int t = 0; t < 5; ++t)
    tick<false>(steps[t],metrics[t&1],metrics[1-(t&1)],nullptr);
  for (int t = 5; t < k+5; ++t)
    tick<true>(steps[t],metrics[t&1],metrics[1-(t&1)],gaps.row[t-5]);
  return metrics[(k+5)&1][0];
}

void eliminate(Row *rows, int r, int p) {
  for (int i = 0; i < 168; ++i) {
    if (i != r && rows[i].code.bit(p)) {
      rows[i].code = rows[i].code ^ rows[r].code;
      rows[i].message = rows[i].message ^ rows[r].message;
    }
  }
}

uint32_t distance(const Bits &v, const Weights &w) {
  uint32_t score = 0;
  for (int i = 0; i < 4; ++i)
    for (uint64_t bits = v.w[i]; bits; bits &= bits - 1)
      score += 65536 + w.value[64 * i + std::countr_zero(bits)];
  return score;
}
} // namespace

const Kernels scalar{forward, eliminate, distance};

const Kernels &kernels(caracal_backend_t active) {
  switch (active) {
#if defined(__x86_64__)
  case CARACAL_AVX512BW: return avx512;
#endif
#if defined(__x86_64__) || defined(__i386__)
  case CARACAL_AVX2: return avx2;
#elif defined(__aarch64__) || defined(_M_ARM64)
  case CARACAL_NEON: return neon;
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  case CARACAL_WASM_SIMD128: return wasmSimd128;
#endif
  default: return scalar;
  }
}
} // namespace caracal::xr
