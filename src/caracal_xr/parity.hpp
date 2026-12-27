#pragma once
#include "codec.hpp"

namespace caracal::xr {
namespace {
// Destination s stores the last five inputs, earliest in bit 0. With
// discarded input 0 the encoder register is the five-bit reversal of s.
// All taps include both endpoints. Changing either complements every bit.
struct Parity {
  alignas(64) int16_t mask[3][32]{};
  constexpr Parity() {
    for (int s = 0; s < 32; ++s) {
      unsigned reg = 0;
      for (int j = 0; j < 5; ++j)
        reg = 2 * reg + ((s >> j) & 1);
      for (int j = 0; j < 3; ++j)
        mask[j][s] = -(std::popcount(reg & kTaps[j]) & 1);
    }
  }
};
constexpr Parity parity{};
static_assert(160 * kMaxWeight < INT16_MAX);
} // namespace
} // namespace caracal::xr
