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
  c.profile = data[0] % 5;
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
  caracal_detect(&c, {mem, sizeof mem}, buf, w, h, s, &d, 1, &count);
  return 0;
}
