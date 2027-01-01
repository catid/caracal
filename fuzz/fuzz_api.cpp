#include "../tests/image.hpp"
#include <algorithm>
#include <caracal/caracal.h>
#include <cmath>
#include <cstring>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (!n)
    return 0;
  static uint8_t buf[64 * 64], mem[2 << 20];
  caracal_config_t c;
  caracal_config_init(&c);
  caracal_detection_t d;
  caracal_detection_init(&d);
  int w = 64, h = 64, s = 64, count;
  c.profile = data[0] % 6;
  switch (data[0] % 12) {
  case 0:
    memcpy(&c, data, std::min(n, sizeof c));
    break;
  case 1:
    c.camera.fx = NAN;
    break;
  case 2:
    c.camera.k2 = INFINITY;
    break;
  case 3:
    memcpy(&w, data, std::min(n, sizeof w));
    break;
  case 4:
    memcpy(&s, data, std::min(n, sizeof s));
    break;
  case 5:
    d.struct_size = data[0];
    break;
  case 6:
    c.abi_version = data[0];
    break;
  case 7:
    c.camera.struct_size = data[0];
    break;
  case 8:
    c.detect_flags = data[0];
    break;
  case 9:
    c.backend = data[0];
    break;
  case 10:
    memcpy(&c.camera.k1, data, std::min(n, 6 * sizeof(double)));
    break;
  default:
    c.side_m = 0;
  }
  if (w > 64 && w <= 16384)
    s = 0;
  if (s > 64 && s <= INT32_MAX / h)
    w = 0;
  caracal_detect(&c, {mem, sizeof mem}, gray_view(buf, w, h, s), &d, 1, &count);
  caracal_xr_config_t x;
  caracal_xr_config_init(&x);
  caracal_xr_detection_t hit;
  caracal_xr_detection_init(&hit);
  x.marker.print = CARACAL_XR_ANCHOR;
  x.camera.fx = x.camera.fy = 80;
  x.camera.cx = x.camera.cy = 31.5;
  auto mutate = [&](auto &value) {
    memcpy(&value, data + 1, std::min(n - 1, sizeof(value)));
  };
  switch ((data[0] >> 2) % 8) {
  case 0: mutate(x); break;
  case 1: mutate(x.marker); break;
  case 2: mutate(x.camera); break;
  case 3: mutate(x.pose_options); break;
  case 4: mutate(hit); break;
  case 5: mutate(x.marker.side_m); break;
  case 6: mutate(x.camera.fx); break;
  default: x.backend = data[0] >> 4;
  }
  auto before = hit;
  caracal_workspace_t ws{mem + 1, data[0] & 1 ? sizeof(mem) - 1 : size_t(data[0])};
  caracal_xr_detect(&x, ws, gray_view(buf, w, h, s), &hit, &count);
  if (count != 0 || memcmp(&before, &hit, sizeof(hit)))
    __builtin_trap();
  return 0;
}
