#include "codec.hpp"
#include <cstring>

namespace caracal::xr {
namespace {
constexpr uint8_t publicKey[16] = {
    'C','A','R','A','C','A','L','_','X','R','_','P','U','B','1','!'};

constexpr uint64_t load64(const uint8_t *bytes) {
  uint64_t x = 0;
  for (int i = 0; i < 8; ++i)
    x |= uint64_t(bytes[i]) << (8 * i);
  return x;
}

struct Sip {
  uint64_t a, b, c, d;
  constexpr void round() {
    a += b;
    b = std::rotl(b, 13) ^ a;
    a = std::rotl(a, 32);
    c += d;
    d = std::rotl(d, 16) ^ c;
    a += d;
    d = std::rotl(d, 21) ^ a;
    c += b;
    b = std::rotl(b, 17) ^ c;
    c = std::rotl(c, 32);
  }
  constexpr void absorb(uint64_t m) {
    d ^= m;
    round();
    round();
    a ^= m;
  }
  constexpr uint64_t finish(uint64_t last) {
    absorb(last);
    c ^= 0xff;
    for (int i = 0; i < 4; ++i)
      round();
    return a ^ b ^ c ^ d;
  }
};

constexpr Sip start(const uint8_t *key) {
  uint64_t x = load64(key), y = load64(key + 8);
  return {0x736f6d6570736575ULL ^ x, 0x646f72616e646f6dULL ^ y,
          0x6c7967656e657261ULL ^ x, 0x7465646279746573ULL ^ y};
}
constexpr uint8_t katKey[] = {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15};
static_assert(start(katKey).finish(0) == 0x726fdb47dd0e0e31ULL);
constexpr uint64_t mask40 = (uint64_t(1) << 40) - 1;
constexpr uint64_t mask15 = (uint64_t(1) << kPayloadBits) - 1;

void clear(void *dst, size_t n) {
  auto *p = static_cast<volatile uint8_t *>(dst);
  while (n--)
    *p++ = 0;
}
} // namespace

caracal_status_t validate(const caracal_xr_print_t &m) {
  if (m.abi_version != CARACAL_ABI_VERSION || m.struct_size != sizeof(m))
    return CARACAL_ABI_MISMATCH;
  if (m.reserved || m.print != CARACAL_XR_ANCHOR ||
      !(m.side_m > 0 && m.side_m <= 1e6))
    return CARACAL_INVALID_ARGUMENT;
  unsigned nonzero = 0, diff = 0;
  for (int i = 0; i < 16; ++i) {
    nonzero |= m.key[i];
    diff |= m.key[i] ^ publicKey[i];
  }
  if ((m.key_mode == CARACAL_XR_PUBLIC && !nonzero) ||
      (m.key_mode == CARACAL_XR_SECRET && nonzero && diff))
    return CARACAL_OK;
  return CARACAL_INVALID_ARGUMENT;
}

Check::Check(const caracal_xr_print_t &m) {
  const auto &p = profile();
  tenantHi = m.tenant >> 16;
  // The domain prefix has ten bytes. Only the first eight bytes form a
  // complete invariant word, so carry the last two into each suffix.
  Sip s = start(m.key_mode == CARACAL_XR_PUBLIC ? publicKey : m.key);
  constexpr uint64_t domain = 0x02425443ULL;
  s.absorb(domain | (uint64_t(p.letter) << 32) |
           (uint64_t(kPayloadBits) << 40) | (uint64_t(m.tenant) << 48));
  a = s.a;
  b = s.b;
  c = s.c;
  d = s.d;
  clear(&s, sizeof(s));
}

Check::~Check() { clear(this, sizeof(*this)); }

uint64_t Check::tag(const Bits &m) const {
  Sip s{a, b, c, d};
  uint64_t id = m.w[0] & mask15;
  uint64_t tail = (12ULL << 56) | tenantHi | (id << 16);
  uint64_t out = s.finish(tail) & mask40;
  clear(&s, sizeof(s));
  // Involutive labeling spreads a one-bit check typo across 39 input positions.
  out ^= (0 - uint64_t(std::popcount(out) & 1)) & mask40;
  return out;
}

bool Check::matches(const Bits &m) const {
  uint64_t field = m.w[0] >> kPayloadBits;
  return ((field ^ tag(m)) & mask40) == 0;
}

Bits Check::pack(const uint8_t bytes[16]) const {
  Bits m{{load64(bytes) & mask15, 0, 0, 0}};
  m.w[0] |= tag(m) << kPayloadBits;
  return m;
}
} // namespace caracal::xr
