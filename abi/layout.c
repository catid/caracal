#include <caracal/caracal.h>
#include <string.h>
#define CHECK(x, tag) typedef char check_##tag[(x) ? 1 : -1]
#define SIZE(t, v) CHECK(sizeof(caracal_##t##_t) == (v), size_##t)
#define OFFSET(t, f, v) CHECK(offsetof(caracal_##t##_t, f) == (v), t##_##f)
SIZE(camera, 96);
SIZE(config, 136);
SIZE(detection, 3824);
SIZE(render_options, 64);
SIZE(score, 20);
OFFSET(config, side_m, 24);
OFFSET(config, erasure_mask, 32);
OFFSET(config, camera, 40);
OFFSET(camera, fx, 16);
OFFSET(camera, k1, 48);
OFFSET(camera, p1, 80);
OFFSET(detection, id, 8);
OFFSET(detection, corners, 32);
OFFSET(detection, rotation, 96);
OFFSET(detection, translation, 168);
OFFSET(detection, reproj_err_px, 192);
OFFSET(detection, mesh_xy, 224);
OFFSET(render_options, side_mm, 32);
struct aligned {
  char c;
  caracal_detection_t d;
};
CHECK(offsetof(struct aligned, d) == 8, alignment);
int main(void) {
  caracal_config_t c;
  caracal_config_init(&c);
  return c.struct_size != sizeof(c) || c.abi_version != caracal_abi_version() ||
         strcmp(caracal_version_string(), "1.0.0");
}
