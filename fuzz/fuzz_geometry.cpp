#include "../tests/image.hpp"
#include <algorithm>
#include <caracal/caracal.h>
#include <cmath>
#include <cassert>
#include <cstring>
extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t n) {
  if (n < 2)
    return 0;
  static uint8_t mem[2 << 20], pixels[64 * 64];
  caracal_workspace_t ws{mem + 1,
                         (data[1] & 1) ? sizeof mem - 1 : size_t(data[0])};
  caracal_config_t cfg;
  caracal_config_init(&cfg);
  cfg.profile = data[0] % 4;
  auto &c = cfg.camera;
  c.fx = c.fy = 350;
  c.cx = c.cy = 32;
  c.model = data[1] % 3;
  auto &o = cfg.pose_options;
  o.readout_time_s = .02;
  o.image_height = 64;
  o.ang_vel_rad_s[1] = 3;
  o.has_seed_pose = 1;
  o.seed_rotation[0] = o.seed_rotation[4] = o.seed_rotation[8] = 1;
  o.seed_translation[2] = 1;
  caracal_transform_t robot[4]{}, board[4]{};
  caracal_point_t p[4][9]{}, q[4][9]{};
  caracal_view_t v[4], right[4];
  caracal_rig_marker_t markers[4]{};
  for (int i = 0; i < 4; i++) {
    auto &t = robot[i];
    double a = .1 * i, b = .13 * i * i;
    double r[] = {cos(a),  sin(a) * sin(b), sin(a) * cos(b), 0, cos(b), -sin(b),
                  -sin(a), cos(a) * sin(b), cos(a) * cos(b)};
    std::copy_n(r, 9, t.rotation);
    board[i] = t;
    board[i].translation[2] = 1;
    for (int j = 0; j < 9; j++) {
      double x = .05 * (j % 3 - 1), y = .05 * (j / 3 - 1),
             z = 1 + x * r[6] + y * r[7];
      p[i][j] = {x, y, 32 + 350 * (r[0] * x + r[1] * y) / z,
                 32 + 350 * (r[3] * x + r[4] * y) / z};
      q[i][j] = p[i][j];
      q[i][j].img_x -= 350 * .04 / z;
    }
    right[i] = {q[i], 9};
    v[i] = {p[i], 9};
    markers[i] = {i, 1, .15, t, v[i]};
  }
  auto mutate = [&](auto &value) {
    memcpy(&value, data + 2, std::min(n - 2, sizeof value));
  };
  switch ((data[1] >> 1) % 10) {
  case 0:
    mutate(p[1]);
    break;
  case 1:
    mutate(o);
    break;
  case 2:
    mutate(c);
    break;
  case 3:
    mutate(board[1]);
    break;
  case 4:
    for (auto &q : p[0])
      q.obj_y = 0;
    break;
  case 5:
    p[0][1].img_y = NAN;
    break;
  case 6:
    o.lin_vel_m_s[2] = INFINITY;
    break;
  case 7:
    v[0].count = -1;
    markers[0].view.count = -1;
    break;
  case 8:
    o.readout_time_s = 0;
    break;
  default:
    mutate(markers[0].marker_to_rig);
  }
  caracal_pose_t pose;
  caracal_hand_eye_t hand;
  caracal_stereo_t stereo;
  caracal_calibration_t calibration;
  switch (data[0] % 6) {
  case 0:
    caracal_calibrate(data[1] % 3, 64, 64, v, 4, ws, &calibration, nullptr);
    break;
  case 1:
    caracal_calibrate_stereo(&c, &c, v, right, 4, ws, &stereo, nullptr);
    break;
  case 2:
    caracal_estimate_pose(&c, ws, v[0], &o, &pose);
    break;
  case 3:
    caracal_localize_rig(&c, ws, markers, 4, &o, &pose);
    break;
  case 4:
    caracal_calibrate_hand_eye((data[0] / 6) % 2, robot, board, 4, ws, &hand);
    break;
  default: {
    caracal_detection_t d;
    caracal_detection_init(&d);
    int count;
    for (size_t i = 0; i < sizeof pixels; i++)
      pixels[i] = data[i % n];
    caracal_detect(&cfg, ws, gray_view(pixels, 64, 64, 64), &d, 1, &count);
    caracal_xr_config_t x;
    caracal_xr_config_init(&x);
    x.marker.print = CARACAL_XR_ANCHOR;
    x.camera = c;
    x.pose_options = o;
    caracal_xr_detection_t hit;
    caracal_xr_detection_init(&hit);
    caracal_xr_detect(&x, ws, gray_view(pixels, 64, 64, 64), &hit, &count);
    if (count && (hit.hard_errors > 4 || hit.tests > 64 ||
                  !std::isfinite(hit.pose.reproj_err_px)))
      __builtin_trap();
    d.id = 0;
    d.profile = cfg.profile;
    mutate(d.board_h);
    if (caracal_extract_points(&cfg, ws, gray_view(pixels, 64, 64, 64), &d, p[0], 9, &count) == CARACAL_OK) {
      assert(count >= 0 && count <= 9);
      for (int k = 0; k < count; ++k) {
        assert(std::isfinite(p[0][k].obj_x) && std::isfinite(p[0][k].obj_y) &&
               std::isfinite(p[0][k].img_x) && std::isfinite(p[0][k].img_y));
      }
    }
  }
  }
  return 0;
}
