#pragma once
#include "data_internal.hpp"
#include "combine.hpp"

namespace caracal::data::video {
struct Observation {
  int8_t q[1024];     // torus order, still masked
  int16_t luma[1024]; // pilot normalized Q3, before glare filter
  uint8_t row[1024], weight[1024];
  uint8_t mask, size;
  float rho;
};

static inline int sign(const DataSizeSpec &sp, int j, int mask) {
  int c = sp.place_torus[j];
  return spatial_coset_bit(mask, c % sp.active_side, c / sp.active_side) ? -1 : 1;
}
static inline void unmask(const DataSizeSpec &sp, int mask, int8_t *q) {
  for (int i = 0; i < sp.n_bits; i++)
    q[i] *= sign(sp, i, mask);
}

// Estimate local contamination from known pilot residuals, missing
// samples and loss of contrast. Shrink sparse tile estimates to the mean.
static inline bool observe(const DataSizeSpec &sp, const DataFixedWorkspace &ws,
                           const VisionReport &v, Observation &o) {
  if (!v.detected || v.size_id != sp.size_id || v.mask_id > 3)
    return false;
  int s = sp.active_side;
  auto tile = [s](int c) { return (c % s) * 4 / s + (c / s) * 4 / s * 4; };
  int err[16] = {}, np[16] = {}, bad[16] = {}, cnt[16] = {}, power[16] = {}, sum = 0;
  for (int i = 0; i < sp.num_pilots; i++) {
    int c = sp.pilot_cells[i], t = tile(c);
    int d = math::clampi(ws.active_raw_q3[c], -128, 128) - (sp.pilot_ink[i] ? -64 : 64);
    int e = ws.active_sat[c] ? 16384 : d * d;
    err[t] += e;
    sum += e;
    ++np[t];
  }
  int var = sum / sp.num_pilots;
  o.rho = 4096.f / (4096.f + var);
  o.mask = v.mask_id;
  o.size = (uint8_t)sp.size_id;
  const auto &h = v.H_frame;
  double lo = 1e10, hi = -1e10;
  auto sensor_y = [&](int c) {
    double x = (c % s + 1.5) / sp.frame_side, y = (c / s + 1.5) / sp.frame_side;
    return (h[3] * x + h[4] * y + h[5]) / (h[6] * x + h[7] * y + h[8]);
  };
  for (int j = 0; j < sp.n_bits; j++) {
    int c = sp.place_torus[j], t = tile(c);
    double y = sensor_y(c);
    if (!(y >= -1e8 && y <= 1e8))
      return false;
    if (y < lo)
      lo = y;
    if (y > hi)
      hi = y;
    ++cnt[t];
    int u = math::clampi(ws.active_raw_q3[c], -127, 127);
    if (ws.active_sat[c] || !u)
      ++bad[t];
    else
      power[t] += u * u;
    o.q[j] = (int8_t)(ws.codeword_llr_q4[j] * sign(sp, j, o.mask));
    o.luma[j] = ws.active_raw_q3[c];
  }
  if (hi - lo < 1)
    return false;
  int w[16];
  for (int t = 0; t < 16; t++) {
    int noise = (err[t] + 4 * var) / (np[t] + 4);
    int contrast = power[t] / (cnt[t] - bad[t] + 1);
    w[t] = (2 * bad[t] >= cnt[t] || contrast < 180)
               ? 0
               : math::clampi(16 * 1600 / (800 + noise), 1, 16);
  }
  int peak = 1;
  for (int x : w)
    if (x > peak)
      peak = x;
  for (int &x : w)
    x = (16 * x + peak / 2) / peak;
  for (int j = 0; j < sp.n_bits; j++) {
    int c = sp.place_torus[j];
    o.row[j] = (uint8_t)math::clampi(int(32 * (sensor_y(c) - lo) / (hi - lo)), 0, 31);
    o.weight[j] = (uint8_t)(ws.active_sat[c] || !o.luma[j] ? 0 : w[tile(c)]);
  }
  return true;
}

struct Lock {
  double H[9], vx, vy;
  int age;
  uint32_t size;
};
bool track(Lock &, const uint8_t *, int, int, int, const DataSizeSpec &, DataFixedWorkspace &,
           VisionReport &) noexcept;

// Verify before exposing a payload. The caller provides aligned scratch
// and a 64-byte destination, left untouched on rejection.
namespace {
struct Decoder {
  alignas(64) uint8_t scratch[kBobcat32KScratch];
  struct Check {
    uint32_t n, id, calls;
    uint8_t mac[16], wht[16], payload[64];
    static bool open(const uint8_t *p, uint32_t k, void *ctx) {
      auto &v = *static_cast<Check *>(ctx);
      ++v.calls;
      return bobcat_sip40_open(v.n, k, v.id, v.mac, v.wht, p, v.payload) == BOBCAT_OK;
    }
  };
  __attribute__((always_inline)) bobcat_status_t decode(const caracal_data_print_t &m,
                                                        const int8_t *llr, uint8_t *out,
                                                        bobcat_effort_t effort, unsigned &cap,
                                                        bool hard_only) {
    if (cap < 1 || cap > 64)
      return BOBCAT_ERR_INVALID_ARG;
    if (!out || !llr || validate_print(m) != CARACAL_OK)
      return BOBCAT_ERR_INVALID_ARG;
    const auto &sp = get_data_spec(m.size);
    Check v{};
    v.n = sp.n_bits;
    derive_keys(m, v.mac, v.wht, v.id);
    auto opt = bobcat_decode_opts_default();
    opt.flags = hard_only ? BOBCAT_FLAG_GREEDY_ONLY : BOBCAT_FLAG_LOW_RAM_32K;
    opt.effort = effort;
    opt.max_verify_calls = cap;
    opt.verify_cb = Check::open;
    opt.verify_ctx = &v;
    uint8_t candidate[128] = {};
    auto rc = bobcat_decode_soft(sp.n_bits, sp.k_bits, llr, &opt, scratch, sizeof scratch,
                                 candidate, nullptr);
    if (rc == BOBCAT_OK)
      for (int i = 0; i < sp.payload_bytes; i++)
        out[i] = v.payload[i];
    cap = cap > v.calls ? cap - v.calls : 0;
    secure_clear(candidate, sizeof candidate);
    secure_clear(reinterpret_cast<uint8_t *>(&v), sizeof v);
    return rc;
  }
};

} // namespace
} // namespace caracal::data::video
