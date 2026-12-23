#include <caracal/caracal.h>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (n < 4)
    return 0;
  static uint8_t frame[96 * 96], mem[2 << 20];
  caracal_config_t c;
  caracal_config_init(&c);
  int w = 32 + data[1] % 65, h = 32 + data[2] % 65;
  c.camera.fx = c.camera.fy = 80;
  c.camera.cx = w * .5;
  c.camera.cy = h * .5;
  c.profile = data[0] % 6;
  c.detect_flags = data[3] & 255;
  for (int i = 0; i < w * h; i++)
    frame[i] = data[(i + 4) % n];
  caracal_detection_t d[2];
  for (auto &v : d)
    caracal_detection_init(&v);
  int count;
  caracal_detect(&c, {mem + 1, sizeof(mem) - 1}, frame, w, h, w, d, 2, &count);
  return 0;
}
