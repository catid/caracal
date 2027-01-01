#include "../tests/image.hpp"
#include <caracal/caracal.h>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (n < 4)
    return 0;
  static uint8_t frame[240 * 240], mem[2 << 20];
  caracal_config_t c;
  caracal_config_init(&c);
  int w = 32 + data[1] % 65, h = 32 + data[2] % 65;
  c.camera.fx = c.camera.fy = 80;
  c.camera.cx = w * .5;
  c.camera.cy = h * .5;
  c.profile = data[0] % 4;
  c.detect_flags = data[3] & 127;
  for (int i = 0; i < w * h; i++)
    frame[i] = data[(i + 4) % n];
  caracal_detection_t d[2];
  for (auto &v : d)
    caracal_detection_init(&v);
  int count;
  caracal_detect(&c, {mem + 1, sizeof(mem) - 1}, gray_view(frame, w, h, w), d, 2, &count);
  caracal_xr_config_t x;
  caracal_xr_config_init(&x);
  x.camera = c.camera;
  x.marker.print = CARACAL_XR_ANCHOR;
  if (data[3] & 128) {
    // Mutate the interior of valid markers to reach the list decoders,
    // subpixel fit, and tracking fallback as well as the cold front end.
    int cells;
    uint8_t id[16]{data[1], uint8_t(data[2] & 127)};
    if (caracal_xr_encode_grid(&x.marker, id, nullptr, 0, &cells))
      __builtin_trap();
    w = h = 12 * cells;
    if (caracal_xr_render_gray(&x.marker, id, w, frame, w, sizeof(frame)))
      __builtin_trap();
    for (size_t j = 4; j + 2 < n && j < 100; j += 3) {
      int x0 = data[j] % cells * 12, y0 = data[j+1] % cells * 12;
      for (int y = y0; y < y0 + 12; ++y)
        for (int u = x0; u < x0 + 12; ++u)
          frame[y*w+u] = data[j+2];
    }
    x.camera.cx = x.camera.cy = (w-1)*.5;
    x.camera.fx = x.camera.fy = 600;
    auto &o = x.pose_options;
    o.has_seed_pose = (data[3] >> 6) & 1;
    o.seed_rotation[0] = o.seed_rotation[4] = o.seed_rotation[8] = 1;
    o.seed_translation[2] = x.marker.side_m * 600 / (12 * (cells-2));
  }
  caracal_xr_detection_t hit;
  caracal_xr_detection_init(&hit);
  if (caracal_xr_detect(&x, {mem+1, sizeof(mem)-1}, gray_view(frame, w, h, w), &hit, &count))
    __builtin_trap();
  if (count && (count != 1 || hit.hard_errors > 4 || hit.tests > 64 ||
                hit.point_count > 64 || hit.pose.iterations != 2))
    __builtin_trap();
  return 0;
}
