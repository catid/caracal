#pragma once
#include "caracal/caracal.h"
#include <bit>
#include <cstdint>

namespace caracal::xr {
constexpr int kMaxChecks = 64;
constexpr int kMaxErrors = 4;
constexpr int kMaxWeight = 63;

// Five real zero flush clocks follow the information. TAG32 uses
// streams 1 and 2, alternately puncturing one at 26 evenly spaced times.
constexpr int kTaps[] = {047, 053, 075};
constexpr bool transmitted(int k, int t, int stream) {
  if (k == 55)
    return stream != 0 || t % 3 != 0;
  int j = (26 * t + 38) / 77;
  return stream != 0 && (t != (13 + 77 * j) / 26 || stream != 1 + j % 2);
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
  uint8_t place[240];
  Bits coset;
  const Bits *rows;
  // Every odd-parity check difference is complemented on the two Z
  // prints. One logical check-bit change selects all other check rows.
  Bits labelMix;
  int minCheckWeight, maxRowWeight;
  constexpr Bits checkChange(int j) const { return rows[j] ^ labelMix; }
  bool framed() const { return n * n - coded == 16; }
  int measured() const { return n + 2 * framed(); }
  int padded() const { return measured() + 2; }
  int k() const { return payload + 40; }
};
const Profile &profile(unsigned print);
Bits encode(const Profile &, const Bits &message);
void activeGrid(const Profile &, const Bits &word, uint8_t *active);
caracal_status_t validate(const caracal_xr_print_t &);

struct Check {
  uint64_t a, b, c, d;
  uint32_t tenantHi;
  int payload;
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
  int16_t row[72][32];
};
struct Row {
  Bits code, message;
};
struct Weights {
  uint8_t value[256];
};
struct Kernels {
  int (*forward)(const Branch *, int k, Gaps &);
  void (*eliminate)(Row *, int pivotRow, int column);
  // High 16 bits are Hamming distance, low 16 bits weighted distance.
  uint32_t (*distance)(const Bits &, const Weights &);
};
extern const Kernels scalar, avx2, avx512, neon, wasmSimd128;
const Kernels &kernels(caracal_backend_t active);

struct Path {
  uint64_t word[2];
  uint32_t minima[9];
};
struct Interval {
  uint8_t parent, start, end, split, next;
};
struct Trellis {
  Gaps gaps;
  Branch steps[77];
  Path paths[kMaxChecks];
  // One root interval, at most three offers per pop.
  Interval pending[1 + 3 * (kMaxChecks - 1)];
  uint64_t occupied[4];
  uint8_t head[256];
  int used;
};
struct Osd {
  Row basis[168];
  int head[64], next[240], pivot[168];
};
struct Channel {
  Bits observed, visible;
  Weights weights;
};
struct Decoder {
  Channel channel;
  union {
    Trellis trellis;
    Osd osd;
  };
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
bool decodeUuid(const Profile &, const Check &, const Kernels &, const Channel &,
                Osd &, Budget &, Result &);
} // namespace caracal::xr
