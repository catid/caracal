#include "../caracal_sc2.hpp"
#include "geometry.hpp"
#include "nested/types.hpp"
#include "radiometry.hpp"
#include <cstring>
using namespace caracal;

const char *caracal_version_string() { return "1.0.0"; }
uint32_t caracal_abi_version() { return CARACAL_ABI_VERSION; }
const char *caracal_status_string(caracal_status_t s) {
  constexpr const char *names[] = {
      "success",          "invalid argument",    "ABI mismatch",
      "buffer too small", "unsupported backend", "degenerate observations",
      "no convergence"};
  return unsigned(s) < 7 ? names[s] : "unknown status";
}
const char *caracal_backend_name(int b) {
  constexpr const char *names[] = {"auto",     "scalar", "avx2",
                                   "avx512bw", "neon",   "wasm_simd128"};
  return unsigned(b) < 6 ? names[b] : "unknown";
}
uint32_t caracal_available_backends() {
  unsigned mask = 0;
  for (int b = 1; b <= 5; b++)
    if (caracal_available(b))
      mask |= 1u << b;
  return mask;
}
caracal_backend_t caracal_active_backend(int b) {
  if (!b)
    for (auto k :
         {CARACAL_AVX512BW, CARACAL_AVX2, CARACAL_NEON, CARACAL_WASM_SIMD128})
      if (caracal_available(k))
        return k;
  if (!b)
    return CARACAL_SCALAR;
  return caracal_available(b) ? caracal_backend_t(b) : CARACAL_AUTO;
}
void caracal_camera_init(caracal_camera_t *c) {
  if (!c)
    return;
  *c = {};
  c->abi_version = 1;
  c->struct_size = sizeof(*c);
  c->fx = c->fy = 1;
}
void caracal_config_init(caracal_config_t *c) {
  if (!c)
    return;
  *c = {};
  c->abi_version = 1;
  c->struct_size = sizeof(*c);
  c->side_m = .1;
  c->detect_flags =
      CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE | CARACAL_FLAG_UNDISTORT;
  caracal_camera_init(&c->camera);
}
void caracal_detection_init(caracal_detection_t *d) {
  if (!d)
    return;
  *d = {};
  d->abi_version = 1;
  d->struct_size = sizeof(*d);
  d->id = -1;
}
namespace {
using Camera = caracal_camera_t;
template <class T> bool compatible(const T &s) {
  return s.abi_version == 1 && s.struct_size == sizeof(T);
}
bool valid(const Camera &c) {
  if (c.model > 2 || c.reserved || !isfinite(c.fx) || !isfinite(c.fy) ||
      !(c.fx >= .001 && c.fy >= .001))
    return false;
  for (double v : {c.fx, c.fy, c.cx, c.cy})
    if (!isfinite(v) || !(abs(v) <= 1e8))
      return false;
  for (double v : {c.k1, c.k2, c.k3, c.k4, c.p1, c.p2})
    if (!isfinite(v) || !(abs(v) <= 100))
      return false;
  return true;
}
// object -> R,t -> normalized ray -> lens -> K -> input pixel
// The inverse sampling map below follows the last two arrows forward,
// so rectification never has to scatter samples or fill interior holes.
P lens(const Camera &c, P p) {
  double x = p.x, y = p.y, r = p.sq();
  if (c.model == CARACAL_BROWN_CONRADY) {
    double f = 1 + r * (c.k1 + r * (c.k2 + r * c.k3));
    return {x * f + 2 * c.p1 * x * y + c.p2 * (r + 2 * x * x),
            y * f + c.p1 * (r + 2 * y * y) + 2 * c.p2 * x * y};
  }
  if (c.model == CARACAL_KANNALA_BRANDT && r > 1e-20) {
    double a = sqrt(r), t = atan(a), u = t * t;
    return p * (t / a * (1 + u * (c.k1 + u * (c.k2 + u * (c.k3 + u * c.k4)))));
  }
  return p;
}
P project(const Camera &c, P p) {
  P q = lens(c, p);
  return {c.fx * q.x + c.cx, c.fy * q.y + c.cy};
}
struct RsMat3 {
  double m[3][3];
};
inline RsMat3 rs_exp_so3(double wx, double wy, double wz) noexcept {
  const double th = sqrt(wx * wx + wy * wy + wz * wz);
  if (th < 1e-12)
    return {{{1.0, -wz, wy}, {wz, 1.0, -wx}, {-wy, wx, 1.0}}};
  const double inv = 1.0 / th, ax = wx * inv, ay = wy * inv, az = wz * inv;
  const double cs = cos(th), sn = sin(th), v = 1.0 - cs;
  return {{{cs + ax * ax * v, ax * ay * v - az * sn, ax * az * v + ay * sn},
           {ay * ax * v + az * sn, cs + ay * ay * v, ay * az * v - ax * sn},
           {az * ax * v - ay * sn, az * ay * v + ax * sn, cs + az * az * v}}};
}
inline P rs_map_virtual_to_sensor(const Camera &c, int h,
                                  const caracal_pose_options_t &opt,
                                  double off_x, double off_y, double x0,
                                  double y0) noexcept {
  const double rx = (x0 + off_x - c.cx) / c.fx;
  const double ry = (y0 + off_y - c.cy) / c.fy;
  double yt = clamp(y0, 0.0, double(h - 1));
  P pt{x0 + off_x, y0 + off_y};
  for (int it = 0; it < 4; ++it) {
    const double dt = opt.readout_time_s * (yt / double(h) - 0.5);
    const RsMat3 Q =
        rs_exp_so3(-opt.ang_vel_rad_s[0] * dt, -opt.ang_vel_rad_s[1] * dt,
                   -opt.ang_vel_rad_s[2] * dt);
    const double qx = Q.m[0][0] * rx + Q.m[0][1] * ry + Q.m[0][2];
    const double qy = Q.m[1][0] * rx + Q.m[1][1] * ry + Q.m[1][2];
    const double qz = Q.m[2][0] * rx + Q.m[2][1] * ry + Q.m[2][2];
    if (qz <= 1e-4)
      break;
    pt = c.model ? project(c, {qx / qz, qy / qz})
                 : P{c.fx * (qx / qz) + c.cx, c.fy * (qy / qz) + c.cy};
    yt = clamp(pt.y, 0.0, double(h - 1));
  }
  return pt;
}
P distort(const Camera &c, P p) {
  return project(c, {(p.x - c.cx) / c.fx, (p.y - c.cy) / c.fy});
}
void finish(const Camera &c, const caracal_config_t &cfg,
            caracal_workspace_t ws, Image im, caracal_detection_t &d) {
  d.abi_version = 1;
  d.struct_size = sizeof(d);
  d.profile = cfg.profile;
  Quad q;
  for (int i = 0; i < 4; i++)
    q[i] = {d.corners[i * 2], d.corners[i * 2 + 1]};
  auto warp = fromQuad(q, .5);
  memcpy(d.board_h, &warp, sizeof warp);
  if (c.model) {
    auto warp = [&](double *a, int n) {
      for (int i = 0; i < 2 * n; i += 2) {
        auto p = distort(c, {a[i], a[i + 1]});
        a[i] = p.x;
        a[i + 1] = p.y;
      }
    };
    warp(d.corners, 4);
    warp(d.mesh_xy, d.mesh_count);
  }
  if (cfg.detect_flags & CARACAL_FLAG_POSE)
    geo::finishPose(cfg, ws, im, d);
}
bool duplicate(const caracal_detection_t *out, int n, int id,
               const double *corners) {
  Quad qc;
  P cc{};
  for (int k = 0; k < 4; ++k) {
    qc[k] = {corners[2 * k], corners[2 * k + 1]};
    cc = cc + qc[k] * .25;
  }
  auto inv_c = fromQuad(qc, 1).inv();
  for (int i = 0; i < n; ++i) {
    if (out[i].id != id)
      continue;
    Quad qi;
    P ci{};
    for (int k = 0; k < 4; ++k) {
      qi[k] = {out[i].corners[2 * k], out[i].corners[2 * k + 1]};
      ci = ci + qi[k] * .25;
    }
    if ((ci - cc).sq() < 4)
      return true;
    P u1 = fromQuad(qi, 1).inv()(cc.x, cc.y);
    if (isfinite(u1.x) && isfinite(u1.y) && max(abs(u1.x), abs(u1.y)) <= 1.05)
      return true;
    P u2 = inv_c(ci.x, ci.y);
    if (isfinite(u2.x) && isfinite(u2.y) && max(abs(u2.x), abs(u2.y)) <= 1.05)
      return true;
  }
  return false;
}
bool suppress(uint8_t *data, int w, int h, const Quad &q) {
  P lo{double(w), double(h)}, hi{};
  for (auto p : q) {
    lo = {min(lo.x, p.x), min(lo.y, p.y)};
    hi = {max(hi.x, p.x), max(hi.y, p.y)};
  }
  auto inv = fromQuad(q, 1).inv();
  bool changed = false;
  for (int y = int(clamp(lo.y, 0., double(h))); y <= min(hi.y, h - 1.); y++)
    for (int x = int(clamp(lo.x, 0., double(w))); x <= min(hi.x, w - 1.); x++) {
      auto p = inv(x, y);
      if (isfinite(p.x) && isfinite(p.y) && max(abs(p.x), abs(p.y)) <= 1.001) {
        changed |= data[ptrdiff_t(y) * w + x] != 128;
        data[ptrdiff_t(y) * w + x] = 128;
      }
    }
  return changed;
}
} // namespace
P caracal::geo::project(const Cam &c, P p) {
  P q = lens(c, p);
  return {c.fx * q.x + c.cx, c.fy * q.y + c.cy};
}
size_t caracal_workspace_size(int w, int h) {
  if (w < 32 || h < 32 || w > 16384 || h > 16384)
    return 0;
  size_t frame = frameBytes(w, h);
  if (!frame)
    return 0;
  uint64_t n = uint64_t(w) * h + max(frame, cms_workspace_size(w, h));
  return n > PTRDIFF_MAX
             ? 0
             : max(size_t(n), caracal_calibration_workspace_size(1));
}
caracal_status_t caracal_detect(const caracal_config_t *cfg,
                                caracal_workspace_t ws, const uint8_t *gray,
                                int w, int h, int stride,
                                caracal_detection_t *out, int capacity,
                                int *count) {
  if (!count)
    return CARACAL_INVALID_ARGUMENT;
  *count = 0;
  size_t need = caracal_workspace_size(w, h);
  if (!cfg || !ws.data || !out || !gray || !need || stride < w ||
      uint64_t(stride) * h > INT32_MAX || capacity < 1 || capacity > 65536)
    return CARACAL_INVALID_ARGUMENT;
  if (!compatible(*cfg) || !compatible(cfg->camera))
    return CARACAL_ABI_MISMATCH;
  auto c = cfg->camera;
  auto f = cfg->detect_flags;
  auto opt = cfg->pose_options;
  opt.image_height = h;
  Image original{gray, w, h, stride};
  if (!geo::options(opt) || !isfinite(cfg->offset_x_px) ||
      !isfinite(cfg->offset_y_px) || !isfinite(cfg->side_m) ||
      !(abs(cfg->offset_x_px) < 1e7 && abs(cfg->offset_y_px) < 1e7))
    return CARACAL_INVALID_ARGUMENT;
  bool nested = cfg->profile >= CARACAL_M1;
  if (cfg->reserved || cfg->profile > CARACAL_SC2 || cfg->backend > 5 ||
      (f & ~255u) || !valid(c) || !(cfg->side_m > 0 && cfg->side_m <= 1e6) ||
      popcount(cfg->erasure_mask) > 16 ||
      (cfg->profile >= CARACAL_ARRAY16 && cfg->erasure_mask))
    return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < need)
    return CARACAL_BUFFER_TOO_SMALL;
  auto backend = caracal_active_backend(cfg->backend);
  if (!backend)
    return CARACAL_UNSUPPORTED_BACKEND;
  for (int i = 0; i < capacity; i++)
    if (!compatible(out[i]))
      return CARACAL_ABI_MISMATCH;
  if (!(f & CARACAL_FLAG_UNDISTORT))
    c.model = 0;
  if (!(f & CARACAL_FLAG_MULTIPLE))
    capacity = 1;
  const uint8_t *orig_gray = gray;
  const int orig_stride = stride;
  auto buffer = static_cast<uint8_t *>(ws.data);
  ws = {buffer + w * h, ws.bytes - w * h};
  bool shifted = cfg->offset_x_px || cfg->offset_y_px;
  const double rs_ang_sq = opt.ang_vel_rad_s[0] * opt.ang_vel_rad_s[0] +
                           opt.ang_vel_rad_s[1] * opt.ang_vel_rad_s[1] +
                           opt.ang_vel_rad_s[2] * opt.ang_vel_rad_s[2];
  const bool rs_prewarp = (opt.readout_time_s > 0.0 && rs_ang_sq > 1e-8);
  const bool rect_in_buffer = (rs_prewarp || c.model || shifted);
  auto rectify_to_buffer = [&]() {
    Image src{orig_gray, w, h, orig_stride};
    if (rs_prewarp) {
      constexpr int GX = 16, GY = 12;
      P grid[GY + 1][GX + 1];
      for (int gy = 0; gy <= GY; ++gy) {
        const double y0 = (double(gy) * h) / GY;
        for (int gx = 0; gx <= GX; ++gx) {
          const double x0 = (double(gx) * w) / GX;
          grid[gy][gx] = rs_map_virtual_to_sensor(
              c, h, opt, cfg->offset_x_px, cfg->offset_y_px, x0, y0);
        }
      }
      const double sxg = double(GX) / w, syg = double(GY) / h;
      for (int y = 0; y < h; ++y) {
        const double fyg = y * syg;
        const int gy = min(GY - 1, int(fyg));
        const double ty = fyg - gy;
        for (int x = 0; x < w; ++x) {
          const double fxg = x * sxg;
          const int gx = min(GX - 1, int(fxg));
          const double tx = fxg - gx;
          const double ax =
              grid[gy][gx].x + tx * (grid[gy][gx + 1].x - grid[gy][gx].x);
          const double ay =
              grid[gy][gx].y + tx * (grid[gy][gx + 1].y - grid[gy][gx].y);
          const double bx =
              grid[gy + 1][gx].x +
              tx * (grid[gy + 1][gx + 1].x - grid[gy + 1][gx].x);
          const double by =
              grid[gy + 1][gx].y +
              tx * (grid[gy + 1][gx + 1].y - grid[gy + 1][gx].y);
          const double v = src({ax + ty * (bx - ax), ay + ty * (by - ay)});
          buffer[y * w + x] = v < 0 ? 128 : uint8_t(v + .5);
        }
      }
    } else {
      for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
          auto p = distort(c, {x + cfg->offset_x_px, y + cfg->offset_y_px});
          double v = src(p);
          buffer[y * w + x] = v < 0 ? 128 : uint8_t(v + .5);
        }
    }
  };
  if (rect_in_buffer) {
    rectify_to_buffer();
    gray = buffer;
    stride = w;
  } else if ((nested || cfg->profile == CARACAL_ARRAY16) && capacity > 1) {
    for (int y = 0; y < h; y++)
      memcpy(buffer + ptrdiff_t(w) * y, gray + ptrdiff_t(stride) * y, size_t(w));
    gray = buffer;
    stride = w;
  }
  const double rect_cx = shifted ? (c.cx - cfg->offset_x_px) : c.cx;
  const double rect_cy = shifted ? (c.cy - cfg->offset_y_px) : c.cy;
  ReaderConfig rc{caracal_profile_t(cfg->profile),
                  c.fx,
                  c.fy,
                  rect_cx,
                  rect_cy,
                  cfg->side_m,
                  0,
                  capacity > 1,
                  cfg->erasure_mask,
                  f,
                  backend,
                  bool(f & CARACAL_FLAG_REFINE),
                  false};
  int n = 0;
  if (!nested) {
    n = readFrame(&rc, ws, gray, w, h, stride, out, capacity);
    if (n < 0)
      return CARACAL_INVALID_ARGUMENT;
    // A dense sheet can exhaust the bounded saddle list before the last row.
    // Reuse the image scratch to uncover lower rows without enlarging the list.
    if (cfg->profile == CARACAL_ARRAY16 && capacity > 1) {
      int masked = 0;
      while (n > masked && n < capacity) {
        bool changed = false;
        for (; masked < n; masked++) {
          Quad q;
          for (int j = 0; j < 4; j++)
            q[j] = {out[masked].corners[j * 2], out[masked].corners[j * 2 + 1]};
          changed |= suppress(buffer, w, h, q);
        }
        if (!changed)
          break;
        int more =
            readFrame(&rc, ws, gray, w, h, stride, out + n, capacity - n);
        if (more <= 0)
          break;
        int end = n + more;
        for (int j = n; j < end; j++) {
          auto &d = out[j];
          if (!duplicate(out, n, d.id, d.corners)) {
            if (j != n)
              out[n] = d;
            ++n;
          }
        }
      }
    }
    for (int i = 0; i < n; i++) {
      out[i].tier = out[i].mesh_count ? 3 : 1;
      out[i].confidence = out[i].vtc_bits;
    }
  } else if (cfg->profile == CARACAL_SC2) {
    caracal_camera_t rcam = c;
    rcam.model = CARACAL_PINHOLE;
    if (shifted) {
      rcam.cx -= cfg->offset_x_px;
      rcam.cy -= cfg->offset_y_px;
    }
    unsigned char *abase = geo::aligned(ws);
    size_t pad = size_t(abase - static_cast<unsigned char *>(ws.data));
    constexpr size_t kScratchHdr = 16384;
    if (ws.bytes <= pad + kScratchHdr)
      return CARACAL_BUFFER_TOO_SMALL;
    auto *obj_xy = reinterpret_cast<double *>(abase);
    auto *view_pts = reinterpret_cast<caracal_point_t *>(abase + 4096);
    auto *cand_ptr = reinterpret_cast<caracal_detection_t *>(abase + 11520);
    caracal_workspace_t sc2_ws{abase + kScratchHdr, ws.bytes - pad - kScratchHdr};

    for (int attempt = 0; attempt < capacity + 4 && n < capacity; attempt++) {
      caracal_detection_init(cand_ptr);
      int got = sc2_detect_one(*cfg, rcam, sc2_ws, gray, w, h, stride,
                               *cand_ptr, obj_xy);
      if (got < 0)
        return CARACAL_BUFFER_TOO_SMALL;
      if (got == 0)
        break;
      Quad q_rect;
      for (int j = 0; j < 4; j++)
        q_rect[j] = {cand_ptr->corners[2 * j], cand_ptr->corners[2 * j + 1]};

      if (rs_prewarp) {
        Quad q_rs;
        for (int j = 0; j < 4; j++) {
          auto p = rs_map_virtual_to_sensor(
              c, h, opt, cfg->offset_x_px, cfg->offset_y_px,
              cand_ptr->corners[2 * j], cand_ptr->corners[2 * j + 1]);
          cand_ptr->corners[2 * j] = p.x;
          cand_ptr->corners[2 * j + 1] = p.y;
          q_rs[j] = p;
        }
        auto hw_rs = fromQuad(q_rs, .5);
        memcpy(cand_ptr->board_h, &hw_rs, sizeof hw_rs);
        for (int j = 0; j < cand_ptr->mesh_count; j++) {
          auto p = rs_map_virtual_to_sensor(
              c, h, opt, cfg->offset_x_px, cfg->offset_y_px,
              cand_ptr->mesh_xy[2 * j], cand_ptr->mesh_xy[2 * j + 1]);
          cand_ptr->mesh_xy[2 * j] = p.x;
          cand_ptr->mesh_xy[2 * j + 1] = p.y;
        }
      } else if (shifted) {
        for (int j = 0; j < 4; j++) {
          cand_ptr->corners[2 * j] += cfg->offset_x_px;
          cand_ptr->corners[2 * j + 1] += cfg->offset_y_px;
        }
        for (int j = 0; j < cand_ptr->mesh_count; j++) {
          cand_ptr->mesh_xy[2 * j] += cfg->offset_x_px;
          cand_ptr->mesh_xy[2 * j + 1] += cfg->offset_y_px;
        }
        cand_ptr->board_h[0] += cfg->offset_x_px * cand_ptr->board_h[6];
        cand_ptr->board_h[1] += cfg->offset_x_px * cand_ptr->board_h[7];
        cand_ptr->board_h[2] += cfg->offset_x_px;
        cand_ptr->board_h[3] += cfg->offset_y_px * cand_ptr->board_h[6];
        cand_ptr->board_h[4] += cfg->offset_y_px * cand_ptr->board_h[7];
        cand_ptr->board_h[5] += cfg->offset_y_px;
      }

      if (c.model && !rs_prewarp) {
        const double max_span = 6.0 * std::max(c.fx, c.fy);
        bool corners_near = true;
        for (int j = 0; j < 4; j++) {
          if (std::abs(cand_ptr->corners[2 * j] - c.cx) > max_span ||
              std::abs(cand_ptr->corners[2 * j + 1] - c.cy) > max_span)
            corners_near = false;
        }
        if (corners_near) {
          for (int j = 0; j < 4; j++) {
            auto p = distort(c, {cand_ptr->corners[2 * j],
                                 cand_ptr->corners[2 * j + 1]});
            cand_ptr->corners[2 * j] = p.x;
            cand_ptr->corners[2 * j + 1] = p.y;
          }
        }
        for (int j = 0; j < cand_ptr->mesh_count; j++) {
          auto p = distort(c, {cand_ptr->mesh_xy[2 * j],
                               cand_ptr->mesh_xy[2 * j + 1]});
          cand_ptr->mesh_xy[2 * j] = p.x;
          cand_ptr->mesh_xy[2 * j + 1] = p.y;
        }
      }

      bool accept = (!cand_ptr->mirrored || (f & CARACAL_FLAG_ALLOW_MIRRORED)) &&
                    (!cand_ptr->inverted || (f & CARACAL_FLAG_ALLOW_INVERTED));
      if (duplicate(out, n, cand_ptr->id, cand_ptr->corners))
        accept = false;

      if (accept) {
        cand_ptr->abi_version = 1;
        cand_ptr->struct_size = sizeof(*cand_ptr);
        cand_ptr->profile = CARACAL_SC2;
        if ((f & CARACAL_FLAG_POSE) && cand_ptr->mesh_count >= 4) {
          const double mir_s = cand_ptr->mirrored ? -1.0 : 1.0;
          for (int j = 0; j < cand_ptr->mesh_count; j++) {
            view_pts[j] = {mir_s * obj_xy[2 * j], obj_xy[2 * j + 1],
                           cand_ptr->mesh_xy[2 * j],
                           cand_ptr->mesh_xy[2 * j + 1]};
          }
          caracal_rig_marker_t rig_m{
              cand_ptr->id,
              CARACAL_SC2,
              cfg->side_m,
              {{1, 0, 0, 0, 1, 0, 0, 0, 1}, {0, 0, 0}},
              {view_pts, cand_ptr->mesh_count}};
          caracal_pose_t pose_out{};
          if (caracal_localize_rig(&c, sc2_ws, &rig_m, 1, &opt, &pose_out) ==
              CARACAL_OK) {
            cand_ptr->pose_valid = 1;
            cand_ptr->covariance_valid = pose_out.covariance_valid;
            cand_ptr->pose_ambiguity = pose_out.pose_ambiguity;
            cand_ptr->reproj_err_px = pose_out.reproj_err_px;
            copy_n(pose_out.pose.rotation, 9, cand_ptr->rotation);
            copy_n(pose_out.pose.translation, 3, cand_ptr->translation);
            copy_n(pose_out.pose_cov, 36, cand_ptr->pose_cov);
          } else {
            cand_ptr->pose_valid = 0;
          }
        }
        out[n++] = *cand_ptr;
      }
      if (n == capacity)
        break;
      if (gray != buffer) {
        for (int y = 0; y < h; y++)
          memcpy(buffer + ptrdiff_t(w) * y, gray + ptrdiff_t(stride) * y,
                 size_t(w));
        gray = buffer;
        stride = w;
      }
      if (!suppress(buffer, w, h, q_rect))
        break;
    }
  } else {
    cms_config mc{{cfg->profile == CARACAL_M1 ? CMS_M1 : CMS_M3, 0, backend},
                  c.fx,
                  c.fy,
                  rect_cx,
                  rect_cy,
                  1,
                  rc.side_m,
                  bool(f & CARACAL_FLAG_FAST),
                  rc.refine};
    for (int attempt = 0; attempt < capacity + 4 && n < capacity; attempt++) {
      cms_detection m{};
      if (cms_detect(&mc, ws.data, ws.bytes, gray, w, h, stride, &m) != 1)
        break;
      Quad q;
      for (int j = 0; j < 4; j++)
        q[j] = {m.corners[j * 2], m.corners[j * 2 + 1]};
      bool accept = (!m.mirrored || (f & CARACAL_FLAG_ALLOW_MIRRORED)) &&
                    (!m.inverted || (f & CARACAL_FLAG_ALLOW_INVERTED));
      if (duplicate(out, n, m.id, m.corners))
        accept = false;
      if (accept) {
        Hit hit{fromQuad(q, 4), m.id, 0, 0};
        hit.mirrored = m.mirrored;
        hit.inverted = m.inverted;
        auto &d = out[n++];
        pose(rc, Layout{false, false, 8, 4}, hit, d);
        d.tier = m.band;
        d.confidence = m.confidence;
      }
      if (n == capacity)
        break;
      if (gray != buffer) {
        for (int y = 0; y < h; y++)
          memcpy(buffer + ptrdiff_t(w) * y, gray + ptrdiff_t(stride) * y, size_t(w));
        gray = buffer;
        stride = w;
      }
      if (!suppress(buffer, w, h, q))
        break;
    }
  }
  bool from_stage1_rescue = false;
  fp02::PhotometricCalibration cal{};
  bool have_cal = false;
  if (n == 0 && !(f & CARACAL_FLAG_FAST) && cfg->profile != CARACAL_SC2) {
    const uint8_t *rect_src = rect_in_buffer ? buffer : orig_gray;
    const int rect_stride = rect_in_buffer ? w : orig_stride;
    fp02::calibrate_frame(rect_src, w, h, rect_stride, cal);
    have_cal = true;
    if (cal.dynamic_span >= 18) {
      const int r_first = (cfg->profile == CARACAL_ARRAY16) ? 4 : clamp(min(w, h) / 26, 14, 24);
      const int r_second = (cfg->profile == CARACAL_ARRAY16) ? 11 : 5;
      const bool try_two =
          (cal.has_bimodal_shadow || cal.y_max_plat <= 248 ||
           cal.est_curve != fp02::CurveType::Linear);
      const int radii[2] = {r_first, r_second};
      for (int ri = 0; ri < (try_two ? 2 : 1) && n == 0; ++ri) {
        if (ri > 0 && rect_in_buffer)
          rectify_to_buffer();
        if (!fp02::build_shadow_tobit_equalized_image_u8(
                rect_src, w, h, rect_stride, cal, buffer,
                static_cast<uint8_t *>(ws.data), ws.bytes, radii[ri]))
          break;
        int c2 = 0;
        if (!nested) {
          c2 = readFrame(&rc, ws, buffer, w, h, w, out, capacity);
          if (c2 < 0)
            c2 = 0;
          for (int i = 0; i < c2; ++i) {
            out[i].tier = out[i].mesh_count ? 3 : 1;
            out[i].confidence = out[i].vtc_bits;
          }
        } else {
          cms_config mc{
              {cfg->profile == CARACAL_M1 ? CMS_M1 : CMS_M3, 0, backend},
              c.fx,
              c.fy,
              rect_cx,
              rect_cy,
              1,
              rc.side_m,
              false,
              rc.refine};
          cms_detection m{};
          if (cms_detect(&mc, ws.data, ws.bytes, buffer, w, h, w, &m) == 1) {
            bool accept =
                (!m.mirrored || (f & CARACAL_FLAG_ALLOW_MIRRORED)) &&
                (!m.inverted || (f & CARACAL_FLAG_ALLOW_INVERTED));
            if (accept) {
              Quad q;
              for (int j = 0; j < 4; ++j)
                q[j] = {m.corners[j * 2], m.corners[j * 2 + 1]};
              Hit hit{fromQuad(q, 4), m.id, 0, 0};
              hit.mirrored = m.mirrored;
              hit.inverted = m.inverted;
              auto &d = out[c2++];
              pose(rc, Layout{false, false, 8, 4}, hit, d);
              d.tier = m.band;
              d.confidence = m.confidence;
            }
          }
        }
        if (c2 > 0) {
          if (rect_in_buffer)
            rectify_to_buffer();
          int kept = 0;
          for (int k = 0; k < c2; ++k) {
            double vtc_b = 0.0;
            if (fp02::verify_detection_fp02(
                    rect_src, w, h, rect_stride, int(cfg->profile), out[k].id,
                    out[k].corners, out[k].inverted != 0, cal,
                    static_cast<uint8_t *>(ws.data), ws.bytes, vtc_b, 8)) {
              if (!duplicate(out, kept, out[k].id, out[k].corners)) {
                out[k].vtc_bits = max(out[k].vtc_bits, vtc_b);
                out[k].confidence = max(out[k].confidence, vtc_b);
                if (kept != k)
                  out[kept] = out[k];
                ++kept;
              }
            }
          }
          if (kept > 0) {
            n = kept;
            from_stage1_rescue = true;
          } else {
            for (int k = 0; k < c2; ++k)
              caracal_detection_init(&out[k]);
          }
        }
      }
    }
  }
  for (int i = 0; i < n; i++) {
    if (cfg->profile == CARACAL_SC2) {
      for (double v : out[i].corners)
        if (!isfinite(v))
          return CARACAL_INVALID_ARGUMENT;
      continue;
    }
    if (rs_prewarp) {
      Camera c_pin = c;
      c_pin.model = 0;
      Quad q_pin;
      for (int j = 0; j < 4; j++) {
        const double vx0 = out[i].corners[2 * j];
        const double vy0 = out[i].corners[2 * j + 1];
        q_pin[j] = rs_map_virtual_to_sensor(
            c_pin, h, opt, cfg->offset_x_px, cfg->offset_y_px, vx0, vy0);
        auto p = rs_map_virtual_to_sensor(
            c, h, opt, cfg->offset_x_px, cfg->offset_y_px, vx0, vy0);
        out[i].corners[2 * j] = p.x;
        out[i].corners[2 * j + 1] = p.y;
      }
      for (int j = 0; j < out[i].mesh_count; j++) {
        auto p = rs_map_virtual_to_sensor(
            c, h, opt, cfg->offset_x_px, cfg->offset_y_px,
            out[i].mesh_xy[2 * j], out[i].mesh_xy[2 * j + 1]);
        out[i].mesh_xy[2 * j] = p.x;
        out[i].mesh_xy[2 * j + 1] = p.y;
      }
      out[i].abi_version = 1;
      out[i].struct_size = sizeof(out[i]);
      out[i].profile = cfg->profile;
      auto hw = fromQuad(q_pin, .5);
      memcpy(out[i].board_h, &hw, sizeof hw);
      if (f & CARACAL_FLAG_POSE)
        geo::finishPose(*cfg, ws, original, out[i]);
      for (double v : out[i].corners)
        if (!isfinite(v))
          return CARACAL_INVALID_ARGUMENT;
      continue;
    }
    if (shifted) {
      auto shift = [&](double *a, int n) {
        for (int k = 0; k < n; k++) {
          a[2 * k] += cfg->offset_x_px;
          a[2 * k + 1] += cfg->offset_y_px;
        }
      };
      shift(out[i].corners, 4);
      shift(out[i].mesh_xy, out[i].mesh_count);
    }
    finish(c, *cfg, ws, original, out[i]);
    if ((f & CARACAL_FLAG_POSE) && (f & CARACAL_FLAG_REFINE) &&
        (from_stage1_rescue || !out[i].pose_valid)) {
      if (!have_cal) {
        fp02::calibrate_frame(orig_gray, w, h, orig_stride, cal);
        have_cal = true;
      }
      fp02::refine_pose_visible_transitions_fp02(
          *cfg, c, opt, ws, orig_gray, w, h, orig_stride, cal, out[i],
          from_stage1_rescue);
    }
    for (double v : out[i].corners)
      if (!isfinite(v))
        return CARACAL_INVALID_ARGUMENT;
  }
  auto less = [](const auto &a, const auto &b) {
    return a.id != b.id                   ? a.id < b.id
           : a.corners[0] != b.corners[0] ? a.corners[0] < b.corners[0]
                                          : a.corners[1] < b.corners[1];
  };
  // A detection includes 225 mesh positions. Sort indices in the now
  // idle workspace, then move each large record once per permutation cycle.
  if (n > 1) {
    auto base = (uintptr_t(ws.data) + 63) & ~uintptr_t(63);
    auto order = new (reinterpret_cast<void *>(base)) int[n];
    auto tmp = new (reinterpret_cast<void *>(base + 65536 * sizeof(int)))
        caracal_detection_t;
    for (int i = 0; i < n; i++)
      order[i] = i;
    sort(order, order + n, [&](int a, int b) {
      if (less(out[a], out[b]))
        return true;
      if (less(out[b], out[a]))
        return false;
      return a < b;
    });
    for (int i = 0; i < n; i++) {
      if (order[i] == i)
        continue;
      *tmp = out[i];
      int j = i;
      while (order[j] != i) {
        int src = order[j];
        out[j] = out[src];
        order[j] = j;
        j = src;
      }
      out[j] = *tmp;
      order[j] = j;
    }
  }
  *count = n;
  return CARACAL_OK;
}
// Point queries solve the inverse projection. Frame rectification instead
// visits output centers and uses the exact forward map once per sample.
caracal_status_t caracal_undistort_point(const Camera *c, double x, double y,
                                         double *u, double *v) {
  if (!c || !u || !v || u == v || !isfinite(x) || !isfinite(y))
    return CARACAL_INVALID_ARGUMENT;
  if (!compatible(*c))
    return CARACAL_ABI_MISMATCH;
  if (!valid(*c))
    return CARACAL_INVALID_ARGUMENT;
  if (!c->model) {
    *u = x;
    *v = y;
    return CARACAL_OK;
  }
  P target{(x - c->cx) / c->fx, (y - c->cy) / c->fy}, p = target;
  const bool fish = c->model == CARACAL_KANNALA_BRANDT;
  if ((fish || (!c->p1 && !c->p2)) && target.sq() > 1e-18) {
    const double k4 = fish ? c->k4 : 0;
    const double r = target.len(), limit = fish ? pi * .5 : 1e12;
    auto radius = [&](double t) {
      double a = t * t;
      return t * (1 + a * (c->k1 + a * (c->k2 + a * (c->k3 + a * k4))));
    };
    // Bracket on the increasing branch connected to the optical axis.
    // Bound each term of the derivative from below over [lo,hi]. If the
    // bound is inconclusive, shorten the step before advancing.
    double lo = 0, hi = min(limit, r), step = hi;
    for (int i = 0; i < 256; ++i) {
      auto term = [&](double k, int power) {
        double t = k < 0 ? hi : lo;
        double value = (2 * power + 1) * k;
        for (int j = 0; j < power; ++j)
          value *= t * t;
        return value;
      };
      double lower =
          1 + term(c->k1, 1) + term(c->k2, 2) + term(c->k3, 3) + term(k4, 4);
      if (lower <= 0) {
        step = (hi - lo) * .5;
      } else {
        if (radius(hi) >= r) {
          if (hi == limit && radius(hi) == r)
            return CARACAL_INVALID_ARGUMENT;
          break;
        }
        lo = hi;
        step *= 2;
      }
      hi = min(limit, lo + step);
      if (!(hi > lo) || i == 255)
        return CARACAL_INVALID_ARGUMENT;
    }
    double t = (lo + hi) * .5;
    for (int i = 0; i < 56; ++i) {
      double a = t * t;
      double f = radius(t) - r;
      double df =
          1 + a * (3 * c->k1 + a * (5 * c->k2 + a * (7 * c->k3 + 9 * a * k4)));
      if (abs(f) < 1e-13 && df > 0)
        break;
      (f < 0 ? lo : hi) = t;
      double next = df > 1e-12 ? t - f / df : lo;
      t = next > lo && next < hi ? next : (lo + hi) * .5;
      if (i == 55)
        return CARACAL_INVALID_ARGUMENT;
    }
    if (!(t >= 0 && t < limit))
      return CARACAL_INVALID_ARGUMENT;
    p = target * ((fish ? sin(t) / cos(t) : t) / r);
  } else if (c->model == CARACAL_BROWN_CONRADY) {
    for (int i = 0; i < 96; ++i) {
      P error = lens(*c, p) - target;
      if (error.sq() < 1e-26)
        break;
      double a = p.sq(), k = 1 + a * (c->k1 + a * (c->k2 + a * c->k3)),
             d = 2 * (c->k1 + a * (2 * c->k2 + 3 * a * c->k3));
      double xx = k + d * p.x * p.x + 2 * c->p1 * p.y + 6 * c->p2 * p.x;
      double xy = d * p.x * p.y + 2 * c->p1 * p.x + 2 * c->p2 * p.y;
      double yy = k + d * p.y * p.y + 6 * c->p1 * p.y + 2 * c->p2 * p.x;
      double det = xx * yy - xy * xy;
      if (!(det > 1e-12))
        return CARACAL_INVALID_ARGUMENT;
      p = p - P{yy * error.x - xy * error.y, xx * error.y - xy * error.x} *
                  (1 / det);
    }
  }
  if (!((lens(*c, p) - target).sq() < 1e-20))
    return CARACAL_INVALID_ARGUMENT;
  *u = p.x * c->fx + c->cx;
  *v = p.y * c->fy + c->cy;
  return CARACAL_OK;
}
