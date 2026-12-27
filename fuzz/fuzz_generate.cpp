#include <algorithm>
#include <caracal/caracal.h>
#include <cstring>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (n < 3)
    return 0;
  caracal_render_options_t o;
  caracal_render_options_init(&o);
  o.profile = data[0] % 5;
  o.pixels = 16 + data[1] % 32;
  o.id = data[2];
  if (n > 3)
    o.logo = data[3] % 4;
  if (n >= 12)
    memcpy(&o.logo_width, data + 4, 8);
  if (data[1] & 128)
    memcpy(&o, data, std::min(n, sizeof o));
  uint8_t buf[2304];
  size_t need;
  caracal_render_gray(&o, buf, 48, data[0] & 1 ? sizeof buf : data[1]);
  if (o.profile < 4 || data[1] == 0)
    caracal_render_svg(&o, (char *)buf, data[0], &need);
  caracal_xr_print_t m;
  caracal_xr_print_init(&m);
  m.print = 1 + data[0] % 3;
  uint8_t id[16]{};
  memcpy(id, data + 2, std::min(n - 2, sizeof(id)));
  if (data[0] & 4)
    memcpy(&m.side_m, id, sizeof(m.side_m));
  if (data[0] & 8) {
    m.key_mode = CARACAL_XR_SECRET;
    memcpy(m.key, id, sizeof(id));
  }
  if (data[0] & 16)
    memcpy(&m, data + 1, std::min(n - 1, sizeof(m)));
  int cells = 0;
  if (!caracal_xr_encode_grid(&m, id, nullptr, 0, &cells)) {
    caracal_xr_encode_grid(&m, id, buf, data[1] & 1 ? sizeof(buf) : data[2], &cells);
    static uint8_t gray[240 * 240];
    int w = 12 * cells;
    caracal_xr_render_gray(&m, id, w, gray, data[1] & 2 ? w : data[1],
                           data[1] & 4 ? sizeof(gray) : data[2]);
    caracal_xr_render_svg(&m, id, (char *)buf, data[1] & 8 ? sizeof(buf) : data[2], &need);
  }
  return 0;
}
