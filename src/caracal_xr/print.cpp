#include "codec.hpp"
#include "../caracal/svg.hpp"
#include <cstring>

namespace {
using namespace caracal::xr;

caracal_status_t validatePrint(const caracal_xr_print_t *m,
                               const uint8_t *payload) {
  if (!m || !payload)
    return CARACAL_INVALID_ARGUMENT;
  auto status = validate(*m);
  if (status != CARACAL_OK)
    return status;
  int bits = profile(m->print).payload;
  for (int i = bits / 8; i < 16; ++i)
    if (payload[i] >> (i == bits / 8 ? bits % 8 : 0))
      return CARACAL_INVALID_ARGUMENT;
  return CARACAL_OK;
}

void draw(const caracal_xr_print_t &m, const uint8_t *payload,
          uint8_t *grid) {
  const auto &p = profile(m.print);
  int side = p.padded(), q = 1 + p.framed();
  std::memset(grid, 0, side * side);
  if (p.framed())
    for (int i = 1; i < side - 1; ++i) {
      grid[side + i] = grid[side * (side - 2) + i] = 1;
      grid[side * i + 1] = grid[side * i + side - 2] = 1;
    }
  uint8_t active[256];
  activeGrid(p, encode(p, Check(m).pack(payload)), active);
  for (int y = 0; y < p.n; ++y)
    std::memcpy(grid + (q + y) * side + q, active + y * p.n, p.n);
}

size_t svg(const uint8_t *grid, int side, double mm, char *buf, size_t cap) {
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
  for (int y = 1; y < side - 1; ++y) {
    int begin = 0;
    for (int x = 1; x < side; ++x) {
      if (grid[y * side + x]) {
        if (!begin)
          begin = x;
      } else if (begin) {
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
        begin = 0;
      }
    }
  }
  w.text("'/>\n</svg>\n");
  w.put(0);
  return w.n;
}
} // namespace

void caracal_xr_print_init(caracal_xr_print_t *m) {
  if (m)
    *m = {CARACAL_ABI_VERSION, sizeof(*m), CARACAL_XR_ANCHOR, 0,
          CARACAL_XR_PUBLIC, 0, {}, .1};
}

caracal_status_t caracal_xr_encode_grid(const caracal_xr_print_t *m,
                                        const uint8_t payload[16], uint8_t *ink,
                                        size_t bytes, int *cells) {
  if (!cells || (!ink && bytes))
    return CARACAL_INVALID_ARGUMENT;
  auto status = validatePrint(m, payload);
  if (status != CARACAL_OK)
    return status;
  *cells = profile(m->print).padded();
  if (!ink)
    return CARACAL_OK;
  if (bytes < size_t(*cells * *cells))
    return CARACAL_BUFFER_TOO_SMALL;
  draw(*m, payload, ink);
  return CARACAL_OK;
}

caracal_status_t caracal_xr_render_gray(const caracal_xr_print_t *m,
                                        const uint8_t payload[16], int pixels,
                                        uint8_t *gray, int stride, size_t bytes) {
  auto status = validatePrint(m, payload);
  if (status != CARACAL_OK)
    return status;
  int side = profile(m->print).padded();
  if (!gray || pixels < 12 * side || pixels > 16384 || pixels % side ||
      stride < pixels || uint64_t(pixels) * stride > INT32_MAX)
    return CARACAL_INVALID_ARGUMENT;
  if (uint64_t(pixels - 1) * stride + pixels > bytes)
    return CARACAL_BUFFER_TOO_SMALL;
  uint8_t grid[400];
  draw(*m, payload, grid);
  int pitch = pixels / side;
  for (int y = 0; y < pixels; ++y) {
    auto *row = gray + ptrdiff_t(y) * stride;
    for (int x = 0; x < side; ++x)
      std::memset(row + x * pitch, grid[(y / pitch) * side + x] ? 0 : 255, pitch);
  }
  return CARACAL_OK;
}

caracal_status_t caracal_xr_render_svg(const caracal_xr_print_t *m,
                                       const uint8_t payload[16], char *buf,
                                       size_t bytes, size_t *required) {
  if (!required || (!buf && bytes))
    return CARACAL_INVALID_ARGUMENT;
  auto status = validatePrint(m, payload);
  if (status != CARACAL_OK)
    return status;
  int side = profile(m->print).padded();
  double mm = m->side_m * 1000 * side / (side - 2);
  if (mm < .0000005)
    return CARACAL_INVALID_ARGUMENT;
  uint8_t grid[400];
  draw(*m, payload, grid);
  *required = svg(grid, side, mm, nullptr, 0);
  if (buf && bytes < *required)
    return CARACAL_BUFFER_TOO_SMALL;
  if (buf)
    svg(grid, side, mm, buf, bytes);
  return CARACAL_OK;
}
