#pragma once
#include <caracal/caracal.h>
#include <bobcat/bobcat.h>

static_assert(BOBCAT_ABI_VERSION == 0x00020000u, "Bobcat 2.0.0 required");
#include <stddef.h>
#include <stdint.h>

namespace caracal::data {

static constexpr uint8_t kFamilyFlag       = 1u;
static constexpr int     kMaxActiveSide    = 34;
static constexpr int     kMaxActiveCells   = kMaxActiveSide * kMaxActiveSide; // 1156
static constexpr int     kMaxPrintedSide   = 40;
inline constexpr int     kMaxPrintedCells  = kMaxPrintedSide * kMaxPrintedSide; // 1600
static constexpr int     kMaxCodedBits     = 1024;
static constexpr size_t  kBobcat32KScratch = BOBCAT_SCRATCH_MAX_LOW_RAM_32K_BYTES;
static_assert(kBobcat32KScratch == 32u * 1024u);
static_assert(BOBCAT_WORKSPACE_ALIGN == 64u);

static constexpr uint8_t kPublicKey[16] = {
    'C', 'A', 'R', 'A', 'C', 'A', 'L', '_',
    'D', 'A', 'T', 'A', '_', 'P', '1', '!'
};

enum CellRole : uint8_t {
  kRoleData   = 0,
  kRolePilot0 = 1, // Fixed white paper (ink = 0)
  kRolePilot1 = 2, // Fixed dark ink    (ink = 1)
  kRoleFormat = 3  // [16, 5, 8] RM(1,4) protected format metadata bit
};

namespace math {

static constexpr double kPi    = 3.14159265358979323846;
static constexpr double kTwoPi = 6.28318530717958647692;

static constexpr int clampi(int v, int lo, int hi) noexcept {
  return v < lo ? lo : (v > hi ? hi : v);
}
static constexpr double clampd(double v, double lo, double hi) noexcept {
  return v < lo ? lo : (v > hi ? hi : v);
}
static inline double absd(double x) noexcept { return __builtin_fabs(x); }
static inline double sqrtd(double x) noexcept { return x > 0.0 ? __builtin_sqrt(x) : 0.0; }
static constexpr int round_i32(double x) noexcept {
  return x >= 0.0 ? static_cast<int>(x + 0.5) : -static_cast<int>(-x + 0.5);
}

static inline void fast_sincos(double theta, double &s_out, double &c_out) noexcept {
  const double q = static_cast<double>(round_i32(theta * (1.0 / kTwoPi)));
  double x = theta - q * kTwoPi;
  bool neg_c = false;
  if (x > 0.5 * kPi) { x = kPi - x; neg_c = true; }
  else if (x < -0.5 * kPi) { x = -kPi - x; neg_c = true; }
  const double x2 = x * x;
  s_out = x * (1.0 - x2 * (1.0 / 6.0 - x2 * (1.0 / 120.0 - x2 * (1.0 / 5040.0 - x2 / 362880.0))));
  const double c = 1.0 - x2 * (0.5 - x2 * (1.0 / 24.0 - x2 * (1.0 / 720.0 - x2 * (1.0 / 40320.0 - x2 / 3628800.0))));
  c_out = neg_c ? -c : c;
}

static inline double fast_atan2(double y, double x) noexcept {
  if (x == 0.0 && y == 0.0) return 0.0;
  const double ay = absd(y), ax = absd(x);
  const bool sw = ay > ax;
  const double z = sw ? (ax / ay) : (ay / ax);
  const double z2 = z * z;
  double a = z * (0.99997726 - z2 * (0.33262347 - z2 * (0.19354346 - z2 * (0.11643287 - z2 * 0.05265332))));
  if (sw) a = 0.5 * kPi - a;
  if (x < 0.0) a = kPi - a;
  return y < 0.0 ? -a : a;
}

struct Vec3 {
  double x, y, z;
  constexpr Vec3 operator+(const Vec3 &o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
  constexpr Vec3 operator-(const Vec3 &o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
  constexpr Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
  constexpr double dot(const Vec3 &o) const noexcept { return x * o.x + y * o.y + z * o.z; }
  constexpr Vec3 cross(const Vec3 &o) const noexcept {
    return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
  }
  constexpr double sq() const noexcept { return x * x + y * y + z * z; }
  double norm() const noexcept { return sqrtd(sq()); }
};

static inline Vec3 unit3(const Vec3 &v) noexcept {
  const double n = v.norm();
  return (n > 1e-12) ? (v * (1.0 / n)) : Vec3{0.0, 0.0, 1.0};
}

template <int Dim>
static inline bool solve_linear(double A[Dim][Dim + 1], double x[Dim]) noexcept {
  for (int col = 0; col < Dim; ++col) {
    int piv = col;
    double best = absd(A[col][col]);
    for (int r = col + 1; r < Dim; ++r) {
      if (absd(A[r][col]) > best) { best = absd(A[r][col]); piv = r; }
    }
    if (!(best > 1e-12)) return false;
    if (piv != col) {
      for (int c = col; c <= Dim; ++c) {
        const double tmp = A[col][c]; A[col][c] = A[piv][c]; A[piv][c] = tmp;
      }
    }
    const double inv = 1.0 / A[col][col];
    for (int c = col; c <= Dim; ++c) A[col][c] *= inv;
    for (int r = 0; r < Dim; ++r) {
      if (r != col) {
        const double f = A[r][col];
        for (int c = col; c <= Dim; ++c) A[r][c] -= f * A[col][c];
      }
    }
  }
  for (int i = 0; i < Dim; ++i) x[i] = A[i][Dim];
  return true;
}

static inline bool unit_square_to_quad_homography(const double c[4][2], double H[9]) noexcept {
  double M[8][9] = {};
  const double sx[4] = {0.0, 1.0, 1.0, 0.0};
  const double sy[4] = {0.0, 0.0, 1.0, 1.0};
  for (int i = 0; i < 4; ++i) {
    const double x = sx[i], y = sy[i], u = c[i][0], v = c[i][1];
    const int r0 = 2 * i, r1 = 2 * i + 1;
    M[r0][0] = x; M[r0][1] = y; M[r0][2] = 1.0;
    M[r0][6] = -u * x; M[r0][7] = -u * y; M[r0][8] = u;
    M[r1][3] = x; M[r1][4] = y; M[r1][5] = 1.0;
    M[r1][6] = -v * x; M[r1][7] = -v * y; M[r1][8] = v;
  }
  double h8[8];
  if (!solve_linear<8>(M, h8)) return false;
  for (int i = 0; i < 8; ++i) H[i] = h8[i];
  H[8] = 1.0;
  return true;
}

} // namespace math

// [16, 5, 8] First-Order Reed-Muller RM(1, 4) Format Codec (d_min = 8)
static constexpr uint16_t kFormatCoset16 = 0x6996u;

static constexpr uint16_t rm14_encode_desc5(uint8_t desc5) noexcept {
  uint16_t cw = 0u;
  const unsigned b0 = (desc5 >> 0) & 1u;
  const unsigned b1 = (desc5 >> 1) & 1u;
  const unsigned b2 = (desc5 >> 2) & 1u;
  const unsigned b3 = (desc5 >> 3) & 1u;
  const unsigned b4 = (desc5 >> 4) & 1u;
  for (int i = 0; i < 16; ++i) {
    const unsigned bit = b0 ^
                         (b1 & unsigned(i & 1)) ^
                         (b2 & unsigned((i >> 1) & 1)) ^
                         (b3 & unsigned((i >> 2) & 1)) ^
                         (b4 & unsigned((i >> 3) & 1));
    cw |= static_cast<uint16_t>(bit << i);
  }
  return static_cast<uint16_t>(cw ^ kFormatCoset16);
}

static constexpr uint8_t make_format_desc5(uint32_t sz, uint8_t mask_id) noexcept {
  return static_cast<uint8_t>((sz & 3u) |
                              ((mask_id & 3u) << 2u) |
                              (kFamilyFlag << 4u));
}

static constexpr uint16_t encode_format_rm14(uint32_t sz, uint8_t mask_id) noexcept {
  return rm14_encode_desc5(make_format_desc5(sz, mask_id));
}

static inline int decode_format_rm14_for_size(
    uint32_t sz, const int16_t soft16[16], uint8_t &mask_out) noexcept {
  int best_corr = -1000000000;
  uint8_t best_m = 0u;
  for (uint8_t m = 0; m < 4u; ++m) {
    const uint16_t cw = encode_format_rm14(sz, m);
    int corr = 0;
    for (int i = 0; i < 16; ++i) {
      const int bit = (cw >> i) & 1u;
      corr += bit ? -int(soft16[i]) : int(soft16[i]);
    }
    if (corr > best_corr) {
      best_corr = corr;
      best_m = m;
    }
  }
  mask_out = best_m;
  return best_corr;
}

static constexpr uint8_t spatial_coset_bit(uint8_t mask_id, int x, int y) noexcept {
  switch (mask_id & 3u) {
    case 0u: return static_cast<uint8_t>((x + y) & 1);
    case 1u: return static_cast<uint8_t>(((x >> 1) + y) & 1);
    case 2u: return static_cast<uint8_t>((x + (y >> 1)) & 1);
    default: return static_cast<uint8_t>(((x ^ y) + (x & y)) & 1);
  }
}

struct DataSizeSpec {
  uint32_t size_id;       // CARACAL_DATA_16B (1), 32B (2), 64B (3)
  int      payload_bytes; // 16, 32, 64
  int      payload_bits;  // 128, 256, 512
  int      k_bits;        // 168, 296, 552 (payload_bits + 40-bit Sip40)
  int      n_bits;        // 336, 592, 1024
  int      active_side;   // S = 20, 26, 34
  int      frame_side;    // F = S + 2 = 22, 28, 36
  int      quiet_cells;   // Q = 2
  int      printed_side;  // P = S + 6 = 26, 32, 40
  int      torus_a, torus_b, torus_c, torus_d;
  int      num_pilots;
  int      num_data_quads; // N / 4 = 84, 148, 256

  uint8_t  role[kMaxActiveCells];
  uint16_t format_cells[16];
  uint16_t pilot_cells[128];
  uint8_t  pilot_ink[128];
  uint16_t data_quad_cells[256][4];
  uint16_t place_torus[kMaxCodedBits];
  int16_t  inv_torus[kMaxActiveCells];
};

namespace spec_builder {

constexpr uint32_t gcd_u32(uint32_t a, uint32_t b) noexcept {
  while (b != 0u) {
    const uint32_t r = a % b;
    a = b;
    b = r;
  }
  return a;
}

constexpr int wire_stride(int n) noexcept {
  if (n <= 1) return 1;
  const uint32_t un = static_cast<uint32_t>(n);
  uint32_t s = static_cast<uint32_t>((618034ULL * uint64_t(un)) / 1000000ULL) | 1u;
  if (s >= un) s = 1u;
  while (gcd_u32(s, un) != 1u) {
    s += 2u;
    if (s >= un) s = 1u;
  }
  return static_cast<int>(s);
}

constexpr int d4_map_cell(int idx, int S, int g) noexcept {
  const int x = idx % S, y = idx / S;
  int nx = x, ny = y;
  switch (g & 7) {
    case 0: nx = x;         ny = y;         break;
    case 1: nx = S - 1 - y; ny = x;         break;
    case 2: nx = S - 1 - x; ny = S - 1 - y; break;
    case 3: nx = y;         ny = S - 1 - x; break;
    case 4: nx = S - 1 - x; ny = y;         break;
    case 5: nx = y;         ny = x;         break;
    case 6: nx = x;         ny = S - 1 - y; break;
    default:nx = S - 1 - y; ny = S - 1 - x; break;
  }
  return ny * S + nx;
}

constexpr uint8_t anchor_quad_nib(int idx) noexcept {
  constexpr uint8_t kNibs[25] = {
    0x7u, 0x6u, 0x3u, 0x8u,
    0x9u, 0x5u, 0xCu, 0x6u,
    0xAu, 0x3u, 0x9u, 0x6u, 0x5u,
    0xCu, 0x9u, 0x3u, 0xAu, 0x6u, 0x5u, 0x9u, 0xCu,
    0x6u, 0x3u, 0xAu, 0x5u
  };
  return kNibs[idx % 25];
}

consteval DataSizeSpec make_spec(uint32_t sz) noexcept {
  DataSizeSpec s{};
  s.size_id = sz;
  s.quiet_cells = 2;
  int qa = 0, qb = 0;
  struct QCoord { int qx, qy; };
  QCoord anchors[25] = {};
  int n_anchors = 0;

  if (sz == CARACAL_DATA_16B) {
    s.payload_bytes = 16; s.payload_bits = 128; s.k_bits = 168; s.n_bits = 336;
    s.active_side = 20; s.torus_a = 8; s.torus_b = 3; s.torus_c = 1; s.torus_d = 0;
    qa = 4; qb = 5;
    const QCoord a1[8] = {{0,0},{9,0},{0,9},{9,9}, {3,3},{6,3},{3,6},{6,6}};
    n_anchors = 8;
    for (int i = 0; i < n_anchors; ++i) anchors[i] = a1[i];
  } else if (sz == CARACAL_DATA_32B) {
    s.payload_bytes = 32; s.payload_bits = 256; s.k_bits = 296; s.n_bits = 592;
    s.active_side = 26; s.torus_a = 2; s.torus_b = 1; s.torus_c = 9; s.torus_d = 25;
    qa = 5; qb = 7;
    const QCoord a2[13] = {
      {0,0},{12,0},{0,12},{12,12},
      {6,6},{3,3},{9,3},{3,9},{9,9},
      {6,2},{6,10},{2,6},{10,6}
    };
    n_anchors = 13;
    for (int i = 0; i < n_anchors; ++i) anchors[i] = a2[i];
  } else {
    s.payload_bytes = 64; s.payload_bits = 512; s.k_bits = 552; s.n_bits = 1024;
    s.active_side = 34; s.torus_a = 27; s.torus_b = 28; s.torus_c = 29; s.torus_d = 31;
    qa = 7; qb = 9;
    const QCoord a3[25] = {
      {0,0},{16,0},{0,16},{16,16},
      {8,8},{4,4},{12,4},{4,12},{12,12},{8,4},{8,12},{4,8},{12,8},
      {8,2},{8,6},{8,10},{8,14},{2,8},{6,8},{10,8},{14,8},{4,0},{12,0},{4,16},{12,16}
    };
    n_anchors = 25;
    for (int i = 0; i < n_anchors; ++i) anchors[i] = a3[i];
  }

  const int S = s.active_side;
  const int Q = S / 2;
  s.frame_side   = S + 2;
  s.printed_side = S + 2 + 2 * s.quiet_cells;

  for (int i = 0; i < kMaxActiveCells; ++i) {
    s.role[i] = kRoleData;
    s.inv_torus[i] = -1;
  }

  for (int ai = 0; ai < n_anchors; ++ai) {
    const int x0 = 2 * anchors[ai].qx, y0 = 2 * anchors[ai].qy;
    const uint8_t nib = anchor_quad_nib(ai);
    for (int dy = 0; dy < 2; ++dy) {
      for (int dx = 0; dx < 2; ++dx) {
        const int bit = (nib >> (2 * dy + dx)) & 1u;
        s.role[(y0 + dy) * S + (x0 + dx)] = bit ? kRolePilot1 : kRolePilot0;
      }
    }
  }

  constexpr uint16_t kTiming16 = 0x9635u;
  const QCoord mids[8] = {
    {qa, 0}, {qb, 0},
    {Q - 1, qa}, {Q - 1, qb},
    {qb, Q - 1}, {qa, Q - 1},
    {0, qb}, {0, qa}
  };
  for (int mi = 0; mi < 8; ++mi) {
    const int x0 = 2 * mids[mi].qx, y0 = 2 * mids[mi].qy;
    int out_c[2] = {}, in_c[2] = {};
    if (mi < 2) {
      out_c[0] = y0 * S + x0;             out_c[1] = y0 * S + (x0 + 1);
      in_c[0]  = (y0 + 1) * S + x0;       in_c[1]  = (y0 + 1) * S + (x0 + 1);
    } else if (mi < 4) {
      out_c[0] = y0 * S + (x0 + 1);       out_c[1] = (y0 + 1) * S + (x0 + 1);
      in_c[0]  = y0 * S + x0;             in_c[1]  = (y0 + 1) * S + x0;
    } else if (mi < 6) {
      out_c[0] = (y0 + 1) * S + (x0 + 1); out_c[1] = (y0 + 1) * S + x0;
      in_c[0]  = y0 * S + (x0 + 1);       in_c[1]  = y0 * S + x0;
    } else {
      out_c[0] = (y0 + 1) * S + x0;       out_c[1] = y0 * S + x0;
      in_c[0]  = (y0 + 1) * S + (x0 + 1); in_c[1]  = y0 * S + (x0 + 1);
    }
    for (int sub = 0; sub < 2; ++sub) {
      const int idx = 2 * mi + sub;
      const int tbit = (kTiming16 >> idx) & 1u;
      s.role[out_c[sub]] = tbit ? kRolePilot1 : kRolePilot0;
      s.role[in_c[sub]]  = kRoleFormat;
      s.format_cells[idx] = static_cast<uint16_t>(in_c[sub]);
    }
  }

  int np = 0;
  for (int i = 0; i < S * S; ++i) {
    if (s.role[i] == kRolePilot0 || s.role[i] == kRolePilot1) {
      s.pilot_cells[np] = static_cast<uint16_t>(i);
      s.pilot_ink[np]   = (s.role[i] == kRolePilot1) ? 1u : 0u;
      ++np;
    }
  }
  s.num_pilots = np;

  int nq = 0;
  for (int qy = 0; qy < Q; ++qy) {
    for (int step = 0; step < Q; ++step) {
      const int qx = (qy & 1) ? (Q - 1 - step) : step;
      const int c00 = (2 * qy + 0) * S + (2 * qx + 0);
      const int c10 = (2 * qy + 0) * S + (2 * qx + 1);
      const int c01 = (2 * qy + 1) * S + (2 * qx + 0);
      const int c11 = (2 * qy + 1) * S + (2 * qx + 1);
      if (s.role[c00] == kRoleData) {
        s.data_quad_cells[nq][0] = static_cast<uint16_t>(c00);
        s.data_quad_cells[nq][1] = static_cast<uint16_t>(c10);
        s.data_quad_cells[nq][2] = static_cast<uint16_t>(c01);
        s.data_quad_cells[nq][3] = static_cast<uint16_t>(c11);
        ++nq;
      }
    }
  }
  s.num_data_quads = nq;

  uint16_t raw_torus[kMaxCodedBits] = {};
  int it = 0;
  for (int t = 0; t < S * S; ++t) {
    const int u = t % S, v = t / S;
    const int tx = (s.torus_a * u + s.torus_b * v) % S;
    const int ty = (s.torus_c * u + s.torus_d * v) % S;
    const int tc = ty * S + tx;
    if (s.role[tc] == kRoleData) {
      raw_torus[it++] = static_cast<uint16_t>(tc);
    }
  }
  const int N = s.n_bits;
  const int st = wire_stride(N);
  int st_inv = 1;
  for (int x = 1; x < N; ++x) {
    if ((st * x) % N == 1) { st_inv = x; break; }
  }
  for (int w = 0; w < N; ++w) {
    const int j = (w * st_inv) % N;
    const uint16_t tc = raw_torus[j];
    s.place_torus[w] = tc;
    s.inv_torus[tc]  = static_cast<int16_t>(w);
  }
  return s;
}

consteval bool verify_spec_invariants(const DataSizeSpec &s) noexcept {
  const int S = s.active_side;
  if (s.num_data_quads * 4 != s.n_bits) return false;
  for (int q = 0; q < s.num_data_quads; ++q) {
    for (int k = 0; k < 4; ++k) {
      if (s.role[s.data_quad_cells[q][k]] != kRoleData) return false;
    }
  }
  int seen_t = 0;
  for (int c = 0; c < S * S; ++c) {
    if (s.role[c] == kRoleData) {
      if (s.inv_torus[c] < 0 || s.inv_torus[c] >= s.n_bits) return false;
      if (s.place_torus[s.inv_torus[c]] != c) return false;
      ++seen_t;
    } else {
      if (s.inv_torus[c] != -1) return false;
    }
  }
  if (seen_t != s.n_bits) return false;
  for (int g = 1; g < 8; ++g) {
    int diff = 0;
    for (int p = 0; p < s.num_pilots; ++p) {
      const int c0 = s.pilot_cells[p];
      const int cg = d4_map_cell(c0, S, g);
      if (s.role[cg] == kRolePilot0 || s.role[cg] == kRolePilot1) {
        const uint8_t ink_g = (s.role[cg] == kRolePilot1) ? 1u : 0u;
        if (ink_g != s.pilot_ink[p]) ++diff;
      } else {
        ++diff;
      }
    }
    if (diff < 16) return false;
  }
  return true;
}

} // namespace spec_builder

const DataSizeSpec &get_data_spec(uint32_t sz) noexcept;

static inline void secure_clear(void *dst, size_t n) noexcept {
  auto *p = static_cast<volatile uint8_t *>(dst);
  while (n--) *p++ = 0u;
}

static inline caracal_status_t validate_print(const caracal_data_print_t &m) noexcept {
  if (m.abi_version != CARACAL_ABI_VERSION || m.struct_size != sizeof(m)) {
    return CARACAL_ABI_MISMATCH;
  }
  if (m.reserved != 0u || m.size < CARACAL_DATA_16B || m.size > CARACAL_DATA_64B ||
      !__builtin_isfinite(m.side_m) || !(m.side_m > 0.0 && m.side_m <= 1e6)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  unsigned nonzero = 0u, diff = 0u;
  for (int i = 0; i < 16; ++i) {
    nonzero |= m.key[i];
    diff |= static_cast<unsigned>(m.key[i] ^ kPublicKey[i]);
  }
  if ((m.key_mode == CARACAL_DATA_PUBLIC && nonzero == 0u) ||
      (m.key_mode == CARACAL_DATA_SECRET && nonzero != 0u && diff != 0u)) {
    return CARACAL_OK;
  }
  return CARACAL_INVALID_ARGUMENT;
}

static inline void derive_keys(
    const caracal_data_print_t &m,
    uint8_t mac_key[16],
    uint8_t wht_key[16],
    uint32_t &frame_id) noexcept {
  const uint8_t *src = (m.key_mode == CARACAL_DATA_PUBLIC) ? kPublicKey : m.key;
  for (int i = 0; i < 16; ++i) {
    mac_key[i] = src[i];
    wht_key[i] = static_cast<uint8_t>(src[i] ^ 0x5Au);
  }
  frame_id = (0x43445431u ^ m.tenant) ^ (m.size * 0x9E3779B1u);
}

struct alignas(64) DataFixedWorkspace {
  static constexpr int kMaxRays = 240;
  double  hit_x[kMaxRays];
  double  hit_y[kMaxRays];
  double  hit_nx[kMaxRays];
  double  hit_ny[kMaxRays];
  uint8_t hit_used[kMaxRays];

  float   ext_luma[(kMaxActiveSide + 2) * (kMaxActiveSide + 2)];
  float   ext_max[(kMaxActiveSide + 2) * (kMaxActiveSide + 2)];
  uint8_t ext_sat[(kMaxActiveSide + 2) * (kMaxActiveSide + 2)];
  uint8_t ext_ok[(kMaxActiveSide + 2) * (kMaxActiveSide + 2)];

  int16_t active_raw_q3[kMaxActiveCells];
  uint8_t active_sat[kMaxActiveCells];
  int8_t  codeword_llr_q4[kMaxCodedBits];

  int16_t spatial_q3[kMaxCodedBits];
  uint8_t spatial_sat_lsb[128];
  int8_t  spatial_q4[kMaxCodedBits];
  int8_t  grid_llr_q4[kMaxActiveCells];

  caracal_data_detection_t hit;
};

struct VisionReport {
  float    split_threshold;
  double   lock_score;
  bool     detected;
  uint32_t size_id;
  uint8_t  mask_id;
  uint8_t  rot_g;
  double   corners[4][2];
  double   H_frame[9];
};

bool detect_rectify_and_condition(
    const uint8_t *gray_img,
    int width,
    int height,
    int stride,
    double fx,
    double fy,
    double cx,
    double cy,
    uint32_t expected_size,
    DataFixedWorkspace &fws,
    float *sm_buf,
    float *lo_buf,
    VisionReport &rep_out,
    caracal_backend_t active_be = CARACAL_SCALAR) noexcept;

} // namespace caracal::data
