#include "video.hpp"
namespace caracal::data::video {
bool track(Lock &p, const uint8_t *img, int w, int h, int stride, const DataSizeSpec &sp,
           DataFixedWorkspace &ws, VisionReport &v) noexcept {
  if (!img || w < 64 || h < 64 || w > 16384 || h > 16384 || stride < w ||
      uint64_t(h) * uint64_t(stride) > INT32_MAX)
    return false;
  if (p.size != sp.size_id)
    p = {};
  if (v.detected) {
    if (v.size_id != sp.size_id) {
      p = {};
      return false;
    }
    if (p.size) {
      p.vx = math::clampd((v.H_frame[2] - p.H[2]) / (p.age + 1), -3, 3);
      p.vy = math::clampd((v.H_frame[5] - p.H[5]) / (p.age + 1), -3, 3);
    }
    for (int i = 0; i < 9; i++)
      p.H[i] = v.H_frame[i];
    p.size = sp.size_id;
    p.age = 0;
    return true;
  }
  if (!p.size || ++p.age > 2) {
    p = {};
    return false;
  }
  double best = 0, dx = 0, dy = 0;
  for (int iy = -4; iy <= 4; iy++)
    for (int ix = -4; ix <= 4; ix++) {
      double tx = p.age * p.vx + ix * 0.625, ty = p.age * p.vy + iy * 0.625;
      double dark = 0, light = 0;
      int nd = 0, nl = 0;
      for (int k = 0; k < sp.num_pilots; k++) {
        int c = sp.pilot_cells[k];
        double x = (c % sp.active_side + 1.5) / sp.frame_side;
        double y = (c / sp.active_side + 1.5) / sp.frame_side;
        double z = p.H[6] * x + p.H[7] * y + p.H[8], l;
        if (z <= 1e-6 || !sample_bilinear_u8_strided(
                             img, w, h, stride, (p.H[0] * x + p.H[1] * y + p.H[2]) / z + tx,
                             (p.H[3] * x + p.H[4] * y + p.H[5]) / z + ty, l))
          continue;
        if (sp.pilot_ink[k]) {
          dark += l;
          nd++;
        } else {
          light += l;
          nl++;
        }
      }
      if (nd + nl < sp.num_pilots * 3 / 4 || !nl || !nd)
        continue;
      double score = light / nl - dark / nd - .10 * (ix * ix + iy * iy);
      if (score > best) {
        best = score;
        dx = tx;
        dy = ty;
      }
    }
  if (best < 28)
    return false;
  double H[9];
  for (int i = 0; i < 9; i++)
    H[i] = p.H[i];
  for (int i = 0; i < 3; i++) {
    H[i] += dx * H[6 + i];
    H[3 + i] += dy * H[6 + i];
  }
  int blank = 0;
  uint8_t mask = 0;
  if (!sample_and_equalize_grid(img, w, h, stride, sp, H, mask, blank, ws) ||
      !condition_active_grid_bobcat(sp, mask, ws, blank))
    return false;
  v = {};
  v.detected = true;
  v.size_id = sp.size_id;
  v.mask_id = mask;
  for (int i = 0; i < 9; i++)
    v.H_frame[i] = H[i];
  return true;
}
} // namespace caracal::data::video

namespace caracal::data::video {} // namespace caracal::data::video
#include "stream.inc"
