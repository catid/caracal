#include <algorithm>
#include <caracal/caracal.h>
#include <cstring>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (n < 3)
    return 0;
  caracal_render_options_t o;
  caracal_render_options_init(&o);
  o.profile = data[0] % 6;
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
  if (o.profile < 3 || data[1] == 0)
    caracal_render_svg(&o, (char *)buf, data[0], &need);
  return 0;
}
