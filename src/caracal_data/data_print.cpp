#include "data_internal.hpp"
#include "../caracal/svg.hpp"
#include <limits.h>
#include <string.h>

namespace caracal::data {
namespace {
constexpr DataSizeSpec kSpec16B = spec_builder::make_spec(CARACAL_DATA_16B);
constexpr DataSizeSpec kSpec32B = spec_builder::make_spec(CARACAL_DATA_32B);
constexpr DataSizeSpec kSpec64B = spec_builder::make_spec(CARACAL_DATA_64B);

static_assert(spec_builder::verify_spec_invariants(kSpec16B), "CARACAL_DATA_16B spec invariant failure");
static_assert(spec_builder::verify_spec_invariants(kSpec32B), "CARACAL_DATA_32B spec invariant failure");
static_assert(spec_builder::verify_spec_invariants(kSpec64B), "CARACAL_DATA_64B spec invariant failure");
} // namespace

const DataSizeSpec &get_data_spec(uint32_t sz) noexcept {
  return (sz == CARACAL_DATA_16B) ? kSpec16B : ((sz == CARACAL_DATA_32B) ? kSpec32B : kSpec64B);
}
} // namespace caracal::data

namespace {
using namespace caracal::data;

caracal_status_t validate_print_and_payload(
    const caracal_data_print_t *m,
    const uint8_t *payload,
    size_t payload_bytes) noexcept {
  if (!m || !payload) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const caracal_status_t st = validate_print(*m);
  if (st != CARACAL_OK) {
    return st;
  }
  const DataSizeSpec &sp = get_data_spec(m->size);
  if (payload_bytes != static_cast<size_t>(sp.payload_bytes)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  return CARACAL_OK;
}

__attribute__((noinline)) bool encode_printed_grid(
    const caracal_data_print_t &m,
    const uint8_t *payload,
    uint8_t *out_printed_ink) noexcept {
  const DataSizeSpec &sp = get_data_spec(m.size);
  const int S = sp.active_side;
  const int P = sp.printed_side;
  const int Q = sp.quiet_cells;

  uint8_t mac_key[16];
  uint8_t wht_key[16];
  uint32_t frame_id = 0u;
  derive_keys(m, mac_key, wht_key, frame_id);

  uint8_t framed[128] = {};
  const bobcat_status_t sst = bobcat_sip40_seal(
      static_cast<uint32_t>(sp.n_bits),
      static_cast<uint32_t>(sp.k_bits),
      frame_id,
      mac_key,
      wht_key,
      payload,
      framed);
  secure_clear(mac_key, sizeof(mac_key));
  secure_clear(wht_key, sizeof(wht_key));
  if (sst != BOBCAT_OK) {
    secure_clear(framed, sizeof(framed));
    return false;
  }

  uint8_t cw_bytes[128] = {};
  const bobcat_status_t est = bobcat_encode(
      static_cast<uint32_t>(sp.n_bits),
      static_cast<uint32_t>(sp.k_bits),
      framed,
      cw_bytes);
  secure_clear(framed, sizeof(framed));
  if (est != BOBCAT_OK) {
    return false;
  }

  // Deterministically select the spatial coset mask (0..3) closest to 50% active ink density.
  uint8_t best_mask = 0u;
  int best_imbalance = 1000000;
  for (uint8_t cand_m = 0u; cand_m < 4u; ++cand_m) {
    int ones = 0;
    for (int i = 0; i < sp.num_pilots; ++i) {
      ones += sp.pilot_ink[i];
    }
    const uint16_t fmt_cw = encode_format_rm14(m.size, cand_m);
    for (int f = 0; f < 16; ++f) {
      ones += (fmt_cw >> f) & 1u;
    }
    for (int j = 0; j < sp.n_bits; ++j) {
      const int cell = sp.place_torus[j];
      const int cx = cell % S, cy = cell / S;
      const uint8_t bit = static_cast<uint8_t>((cw_bytes[j >> 3] >> (j & 7)) & 1u);
      ones += (bit ^ spatial_coset_bit(cand_m, cx, cy));
    }
    int imb = 2 * ones - S * S;
    if (imb < 0) imb = -imb;
    if (imb < best_imbalance) {
      best_imbalance = imb;
      best_mask = cand_m;
    }
  }

  uint8_t active[kMaxActiveCells] = {};
  for (int i = 0; i < sp.num_pilots; ++i) {
    active[sp.pilot_cells[i]] = sp.pilot_ink[i];
  }
  const uint16_t fmt_cw = encode_format_rm14(m.size, best_mask);
  for (int f = 0; f < 16; ++f) {
    active[sp.format_cells[f]] = static_cast<uint8_t>((fmt_cw >> f) & 1u);
  }
  for (int j = 0; j < sp.n_bits; ++j) {
    const int cell = sp.place_torus[j];
    const int cx = cell % S, cy = cell / S;
    const uint8_t bit = static_cast<uint8_t>((cw_bytes[j >> 3] >> (j & 7)) & 1u);
    active[cell] = static_cast<uint8_t>(bit ^ spatial_coset_bit(best_mask, cx, cy));
  }

  memset(out_printed_ink, 0, static_cast<size_t>(P * P));
  for (int y = -1; y <= S; ++y) {
    for (int x = -1; x <= S; ++x) {
      out_printed_ink[(y + 1 + Q) * P + (x + 1 + Q)] = 1u;
    }
  }
  for (int y = 0; y < S; ++y) {
    for (int x = 0; x < S; ++x) {
      out_printed_ink[(y + 1 + Q) * P + (x + 1 + Q)] = active[y * S + x];
    }
  }
  return true;
}

size_t write_data_svg(
    const uint8_t *grid,
    int side,
    double mm,
    char *buf,
    size_t cap) noexcept {
  caracal::svg::Writer w{buf, cap};
  w.text("<svg xmlns='http://www.w3.org/2000/svg' width='");
  w.decimal(mm);
  w.text("mm' height='");
  w.decimal(mm);
  w.text("mm' viewBox='0 0 ");
  w.number(side);
  w.put(' ');
  w.number(side);
  w.text("'>\n<rect width='100%' height='100%' fill='white'/>"
         "<path fill='black' d='");
  for (int y = 0; y < side; ++y) {
    int begin = -1;
    for (int x = 0; x <= side; ++x) {
      const bool on = (x < side) && (grid[y * side + x] != 0u);
      if (on) {
        if (begin < 0) begin = x;
      } else if (begin >= 0) {
        w.put('M');
        w.number(begin);
        w.put(' ');
        w.number(y);
        w.put('H');
        w.number(x);
        w.put('V');
        w.number(y + 1);
        w.put('H');
        w.number(begin);
        w.put('Z');
        begin = -1;
      }
    }
  }
  w.text("'/>\n</svg>\n");
  w.put(0);
  return w.n;
}

} // namespace

void caracal_data_print_init(caracal_data_print_t *m) {
  if (m) {
    *m = {CARACAL_ABI_VERSION, sizeof(*m), CARACAL_DATA_16B, 0u,
          CARACAL_DATA_PUBLIC, 0u, {}, 0.1};
  }
}

caracal_status_t caracal_data_encode_grid(
    const caracal_data_print_t *m,
    const uint8_t *payload,
    size_t payload_bytes,
    uint8_t *ink,
    size_t ink_bytes,
    int *cells) {
  if (!cells || (!ink && ink_bytes != 0u)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const caracal_status_t st = validate_print_and_payload(m, payload, payload_bytes);
  if (st != CARACAL_OK) {
    return st;
  }
  const DataSizeSpec &sp = get_data_spec(m->size);
  *cells = sp.printed_side;
  if (!ink) {
    return CARACAL_OK;
  }
  const size_t need = static_cast<size_t>(sp.printed_side * sp.printed_side);
  if (ink_bytes < need) {
    return CARACAL_BUFFER_TOO_SMALL;
  }
  const uintptr_t p_beg = reinterpret_cast<uintptr_t>(payload);
  const uintptr_t i_beg = reinterpret_cast<uintptr_t>(ink);
  if (p_beg < i_beg + need && i_beg < p_beg + payload_bytes) {
    return CARACAL_INVALID_ARGUMENT;
  }
  uint8_t grid[kMaxPrintedCells] = {};
  if (!encode_printed_grid(*m, payload, grid)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  memcpy(ink, grid, need);
  return CARACAL_OK;
}

caracal_status_t caracal_data_render_gray(
    const caracal_data_print_t *m,
    const uint8_t *payload,
    size_t payload_bytes,
    int pixels,
    uint8_t *gray,
    int stride,
    size_t gray_bytes) {
  const caracal_status_t st = validate_print_and_payload(m, payload, payload_bytes);
  if (st != CARACAL_OK) {
    return st;
  }
  const DataSizeSpec &sp = get_data_spec(m->size);
  const int side = sp.printed_side;
  if (!gray || pixels < 8 * side || pixels > 16384 || (pixels % side) != 0 ||
      stride < pixels || uint64_t(pixels) * uint64_t(stride) > INT32_MAX) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const size_t need = static_cast<size_t>(uint64_t(pixels - 1) * uint64_t(stride) + uint64_t(pixels));
  if (gray_bytes < need) {
    return CARACAL_BUFFER_TOO_SMALL;
  }
  const uintptr_t p_beg = reinterpret_cast<uintptr_t>(payload);
  const uintptr_t g_beg = reinterpret_cast<uintptr_t>(gray);
  if (p_beg < g_beg + need && g_beg < p_beg + payload_bytes) {
    return CARACAL_INVALID_ARGUMENT;
  }
  uint8_t grid[kMaxPrintedCells] = {};
  if (!encode_printed_grid(*m, payload, grid)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const int pitch = pixels / side;
  for (int y = 0; y < pixels; ++y) {
    uint8_t *row = gray + static_cast<ptrdiff_t>(y) * stride;
    const uint8_t *grow = grid + (y / pitch) * side;
    for (int x = 0; x < side; ++x) {
      memset(row + x * pitch, grow[x] ? 0 : 255, static_cast<size_t>(pitch));
    }
  }
  return CARACAL_OK;
}

caracal_status_t caracal_data_render_svg(
    const caracal_data_print_t *m,
    const uint8_t *payload,
    size_t payload_bytes,
    char *buf,
    size_t bytes,
    size_t *required) {
  if (!required || (!buf && bytes != 0u)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const caracal_status_t st = validate_print_and_payload(m, payload, payload_bytes);
  if (st != CARACAL_OK) {
    return st;
  }
  const DataSizeSpec &sp = get_data_spec(m->size);
  const int side = sp.printed_side;
  const double mm = m->side_m * 1000.0 * static_cast<double>(side) / static_cast<double>(sp.frame_side);
  if (!(mm >= 0.0000005)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  uint8_t grid[kMaxPrintedCells] = {};
  if (!encode_printed_grid(*m, payload, grid)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  const size_t req = write_data_svg(grid, side, mm, nullptr, 0u);
  *required = req;
  if (buf && bytes < req) {
    return CARACAL_BUFFER_TOO_SMALL;
  }
  if (buf) {
    const uintptr_t p_beg = reinterpret_cast<uintptr_t>(payload);
    const uintptr_t b_beg = reinterpret_cast<uintptr_t>(buf);
    if (p_beg < b_beg + req && b_beg < p_beg + payload_bytes) {
      return CARACAL_INVALID_ARGUMENT;
    }
    write_data_svg(grid, side, mm, buf, bytes);
  }
  return CARACAL_OK;
}
