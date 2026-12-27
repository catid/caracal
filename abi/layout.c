#include <caracal/caracal.h>
#include <string.h>
#define CHECK(x, tag) typedef char check_##tag[(x) ? 1 : -1]
#define SIZE(t, v) CHECK(sizeof(caracal_##t##_t) == (v), size_##t)
#define OFFSET(t, f, v) CHECK(offsetof(caracal_##t##_t, f) == (v), t##_##f)
SIZE(score, 20);
SIZE(xr_print, 48);
OFFSET(xr_print, print, 8);
OFFSET(xr_print, key, 24);
OFFSET(xr_print, side_m, 40);
SIZE(xr_config, 328);
OFFSET(xr_config, marker, 16);
OFFSET(xr_config, camera, 64);
OFFSET(xr_config, pose_options, 160);
SIZE(xr_detection, 2616);
OFFSET(xr_detection, payload, 32);
OFFSET(xr_detection, visible, 48);
OFFSET(xr_detection, corners, 80);
OFFSET(xr_detection, pose, 144);
OFFSET(xr_detection, points, 560);
OFFSET(xr_detection, visible_cells, 2608);
#if UINTPTR_MAX == UINT64_MAX
SIZE(camera, 96);
SIZE(config, 320);
SIZE(detection, 4192);
SIZE(render_options, 64);
OFFSET(config, side_m, 24);
OFFSET(config, erasure_mask, 32);
OFFSET(config, camera, 40);
SIZE(pose_options, 168);
OFFSET(config, pose_options, 136);
OFFSET(config, offset_x_px, 304);
OFFSET(detection, pose_ambiguity, 3824);
OFFSET(detection, pose_cov, 3832);
OFFSET(detection, covariance_valid, 4120);
OFFSET(detection, profile, 4124);
OFFSET(detection, board_h, 4128);
SIZE(point, 32);
SIZE(pose, 416);
SIZE(transform, 96);
SIZE(calibration, 320);
OFFSET(calibration, yaw_std_deg, 296);
SIZE(view_result, 112);
SIZE(stereo, 440);
SIZE(hand_eye, 408);
SIZE(view, 16);
SIZE(rig_marker, 128);
OFFSET(calibration, sigma_dist, 136);
OFFSET(calibration, fov_coverage_mask, 288);
OFFSET(stereo, pose_cov, 136);
OFFSET(hand_eye, pose_cov, 112);
OFFSET(pose, pose_cov, 112);
OFFSET(rig_marker, view, 112);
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
#endif
int main(void) {
  caracal_config_t c;
  caracal_config_init(&c);
  caracal_xr_config_t x;
  caracal_xr_detection_t d;
  caracal_xr_config_init(&x);
  caracal_xr_detection_init(&d);
  if (x.struct_size != sizeof(x) || x.marker.struct_size != sizeof(x.marker) ||
      d.struct_size != sizeof(d) || x.abi_version != CARACAL_ABI_VERSION)
    return 1;
  return caracal_workspace_size(32, 32) <
             caracal_calibration_workspace_size(1) ||
         c.struct_size != sizeof(c) || c.abi_version != caracal_abi_version() ||
         strcmp(caracal_version_string(), "2.0.0");
}
