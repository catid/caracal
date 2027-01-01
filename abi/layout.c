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
SIZE(data_print, 48);
OFFSET(data_print, size, 8);
OFFSET(data_print, tenant, 12);
OFFSET(data_print, key_mode, 16);
OFFSET(data_print, key, 24);
OFFSET(data_print, side_m, 40);
SIZE(data_config, 336);
OFFSET(data_config, backend, 8);
OFFSET(data_config, effort, 12);
OFFSET(data_config, max_verify_calls, 16);
OFFSET(data_config, marker, 24);
OFFSET(data_config, camera, 72);
OFFSET(data_config, pose_options, 168);
SIZE(data_detection, 576);
OFFSET(data_detection, size, 8);
OFFSET(data_detection, tenant, 12);
OFFSET(data_detection, payload_bytes, 16);
OFFSET(data_detection, verify_calls, 20);
OFFSET(data_detection, mask_id, 24);
OFFSET(data_detection, payload, 32);
OFFSET(data_detection, corners, 96);
OFFSET(data_detection, pose, 160);
SIZE(frame_meta, 288);
SIZE(video_config, 336);
SIZE(xr_video_config, 344);
SIZE(data_video_config, 352);
SIZE(data_video_detection, 584);
SIZE(xr_video_detection, 2784);
OFFSET(xr_video_detection, stabilized_corners, 2624);
OFFSET(xr_video_detection, stabilized_pose, 2688);
OFFSET(frame_meta, camera, 24);
OFFSET(frame_meta, pose_options, 120);
OFFSET(video_config, max_width, 320);
OFFSET(xr_video_config, max_width, 328);
OFFSET(data_video_config, max_width, 336);
OFFSET(data_video_detection, payload, 32);
OFFSET(data_video_detection, corners, 96);
OFFSET(data_video_detection, pose, 160);
OFFSET(xr_video_detection, anchor, 8);
OFFSET(image, data, 16);
#if UINTPTR_MAX == UINT32_MAX
SIZE(image, 40);
#endif
#if UINTPTR_MAX == UINT64_MAX
SIZE(camera, 96);
SIZE(config, 320);
SIZE(detection, 4200);
OFFSET(detection, track_id, 4192);
SIZE(image, 64);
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
struct aligned_data {
  char c;
  caracal_data_detection_t d;
};
CHECK(offsetof(struct aligned_data, d) == 8, alignment_data);
#endif
int main(void) {
  caracal_config_t c;
  caracal_config_init(&c);
  caracal_xr_config_t x;
  caracal_xr_detection_t d;
  caracal_xr_config_init(&x);
  caracal_xr_detection_init(&d);
  caracal_data_config_t dc;
  caracal_data_detection_t dd;
  caracal_data_config_init(&dc);
  caracal_data_detection_init(&dd);
  if (x.struct_size != sizeof(x) || x.marker.struct_size != sizeof(x.marker) ||
      d.struct_size != sizeof(d) || x.abi_version != CARACAL_ABI_VERSION ||
      dc.struct_size != sizeof(dc) || dc.marker.struct_size != sizeof(dc.marker) ||
      dd.struct_size != sizeof(dd) || dc.abi_version != CARACAL_ABI_VERSION ||
      dc.effort != CARACAL_DATA_DEEP || dc.max_verify_calls != 64u ||
      !caracal_data_workspace_size(32, 32))
    return 1;
  return caracal_workspace_size(32, 32) <
             caracal_calibration_workspace_size(1) ||
         c.struct_size != sizeof(c) || c.abi_version != caracal_abi_version() ||
         strcmp(caracal_version_string(), "1.0.0");
}
