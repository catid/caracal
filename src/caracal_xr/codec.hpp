#pragma once
#include "caracal/caracal.h"
#include <bit>
#include <cstdint>

namespace caracal::xr {
inline constexpr int kMaxChecks = 64;
inline constexpr int kMaxErrors = 4;
inline constexpr int kMaxWeight = 63;
inline constexpr int kPayloadBits = 15;
inline constexpr int kCheckBits = 40;
inline constexpr int kMessageBits = kPayloadBits + kCheckBits; // 55
inline constexpr int kFlushClocks = 5;
inline constexpr int kTrellisClocks = kMessageBits + kFlushClocks; // 60
inline constexpr int kGridCells = 16;
inline constexpr int kPaddedCells = 18;
inline constexpr int kCodedBits = 160;

// Five real zero flush clocks follow the 55 information bits. Stream 0 is
// punctured every third clock (60 * 3 - 20 = 160 coded bits).
inline constexpr int kTaps[] = {047, 053, 075};
constexpr bool transmitted(int t, int stream) {
  return stream != 0 || t % 3 != 0;
}

// Words are indexed by bit number, independently of host byte order.
struct Bits {
  uint64_t w[4];
  constexpr unsigned bit(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
  constexpr void set(int i, unsigned b = 1) {
    w[i >> 6] |= uint64_t(b) << (i & 63);
  }
  constexpr void toggle(int i) { w[i >> 6] ^= uint64_t(1) << (i & 63); }
  constexpr Bits operator^(const Bits &b) const {
    return {{w[0] ^ b.w[0], w[1] ^ b.w[1], w[2] ^ b.w[2], w[3] ^ b.w[3]}};
  }
  constexpr Bits operator&(const Bits &b) const {
    return {{w[0] & b.w[0], w[1] & b.w[1], w[2] & b.w[2], w[3] & b.w[3]}};
  }
  constexpr int count() const {
    return std::popcount(w[0]) + std::popcount(w[1]) + std::popcount(w[2]) +
           std::popcount(w[3]);
  }
};

struct Profile {
  int n, payload, coded;
  char letter;
  int8_t paint[256]; // +1 dark, -1 light, 0 data
  uint8_t place[kCodedBits];
  Bits coset;
  const Bits *rows;
  // Every odd-parity check difference is complemented. One logical
  // check-bit change selects all other 39 check rows.
  Bits labelMix;
  int minCheckWeight, maxRowWeight;
  constexpr Bits checkChange(int j) const { return rows[j] ^ labelMix; }
  constexpr int measured() const { return n; }
  constexpr int padded() const { return n + 2; }
  constexpr int k() const { return payload + kCheckBits; }
};
const Profile &profile();
Bits encode(const Profile &, const Bits &message);
void activeGrid(const Profile &, const Bits &word, uint8_t *active);
caracal_status_t validate(const caracal_xr_print_t &);

struct Check {
  uint64_t a, b, c, d;
  uint32_t tenantHi;
  explicit Check(const caracal_xr_print_t &);
  ~Check();
  Check(const Check &) = delete;
  Check &operator=(const Check &) = delete;
  uint64_t tag(const Bits &) const;
  bool matches(const Bits &) const;
  Bits pack(const uint8_t payloadBytes[16]) const;
};

// Discarded bit 0/1 comes from predecessor (2*s + bit) mod 32. The
// signed metric gap is cost(1) - cost(0), ties favor predecessor 0.
struct Branch {
  int16_t q[3];
};
struct alignas(64) Gaps {
  int16_t row[kMessageBits][32];
};
struct Weights {
  uint8_t value[256];
};
struct Kernels {
  int (*forward)(const Branch *, int k, Gaps &);
  // High 16 bits are Hamming distance, low 16 bits weighted distance.
  uint32_t (*distance)(const Bits &, const Weights &);
};
extern const Kernels scalar, avx2, avx512, neon, wasmSimd128;
const Kernels &kernels(caracal_backend_t active);

struct Path {
  uint64_t word;
  uint32_t minima[7];
};
struct Interval {
  uint8_t parent, start, end, split, next;
};
struct Trellis {
  Gaps gaps;
  Branch steps[kTrellisClocks];
  Path paths[kMaxChecks];
  // One root interval, at most three offers per pop.
  Interval pending[1 + 3 * (kMaxChecks - 1)];
  uint64_t occupied[4];
  uint8_t head[256];
  int used;
};
struct Channel {
  Bits observed, visible;
  Weights weights;
};
struct Decoder {
  Channel channel;
  Trellis trellis;
};
struct Result {
  Bits message, code;
  int errors;
};
struct Budget {
  int used = 0;
  bool ambiguous = false;
  bool exhausted() const { return ambiguous || used == kMaxChecks; }
};

// Positive print evidence favors dark. Zero is a true erasure.
bool decode(const Profile &, const Check &, const Kernels &, const int8_t *,
            Decoder &, Budget &, Result &);
} // namespace caracal::xr
