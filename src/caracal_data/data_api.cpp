#include "../caracal/image.hpp"
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif

#include "data_internal.hpp"
#include "../caracal/geometry.hpp"
#include <limits.h>
#include <new>
#include <string.h>

namespace {
using namespace caracal;
using namespace caracal::data;

template <class S>
bool compatible(const S &s) noexcept {
  return s.abi_version == CARACAL_ABI_VERSION && s.struct_size == sizeof(S);
}

struct Span {
  const void *data;
  size_t bytes;
};

bool disjoint(const Span (&ranges)[5]) noexcept {
  for (int i = 0; i < 5; ++i) {
    const auto a = reinterpret_cast<uintptr_t>(ranges[i].data);
    if (ranges[i].bytes > UINTPTR_MAX - a) return false;
    for (int j = 0; j < i; ++j) {
      const auto b = reinterpret_cast<uintptr_t>(ranges[j].data);
      if (a < b + ranges[j].bytes && b < a + ranges[i].bytes) return false;
    }
  }
  return true;
}

constexpr uint64_t align_up64(uint64_t x, uint64_t a) noexcept {
  return (x + (a - 1ULL)) & ~(a - 1ULL);
}

static_assert(BOBCAT_WORKSPACE_ALIGN == 64);
static_assert(int(CARACAL_DATA_ULTRA_FAST) == int(BOBCAT_EFFORT_ULTRA_FAST) &&
              int(CARACAL_DATA_FAST) == int(BOBCAT_EFFORT_FAST) &&
              int(CARACAL_DATA_BALANCED) == int(BOBCAT_EFFORT_BALANCED) &&
              int(CARACAL_DATA_DEEP) == int(BOBCAT_EFFORT_DEEP));

struct WorkspaceLayout {
  uint64_t total_bytes;
  size_t   off_fixed;
  size_t   off_sm;
  size_t   off_lo;
  size_t   off_rect;
  size_t   off_scratch;
  size_t   scratch_bytes;
};

bool compute_layout(int w, int h, WorkspaceLayout &out) noexcept {
  if (w < 32 || w > 16384 || h < 32 || h > 16384) {
    return false;
  }
  const uint64_t area = uint64_t(w) * uint64_t(h);
  const uint64_t lo_area = uint64_t(w >> 2) * uint64_t(h >> 2);
  const size_t pose_need = caracal_calibration_workspace_size(1);
  const size_t scratch_need = (pose_need > kBobcat32KScratch) ? pose_need : kBobcat32KScratch;

  uint64_t cur = 0ULL;
  const uint64_t off_fixed   = cur;
  cur = align_up64(cur + sizeof(DataFixedWorkspace), 64ULL);
  const uint64_t off_sm      = cur;
  cur = align_up64(cur + area * sizeof(float), 64ULL);
  const uint64_t off_lo      = cur;
  cur = align_up64(cur + lo_area * sizeof(float), 64ULL);
  const uint64_t off_rect    = cur;
  cur = align_up64(cur + area, 64ULL);
  const uint64_t off_scratch = cur;
  cur = align_up64(cur + scratch_need, 64ULL);

  const uint64_t total = cur + 63ULL;
  if (total > uint64_t(PTRDIFF_MAX)) {
    return false;
  }
  out.total_bytes   = total;
  out.off_fixed     = static_cast<size_t>(off_fixed);
  out.off_sm        = static_cast<size_t>(off_sm);
  out.off_lo        = static_cast<size_t>(off_lo);
  out.off_rect      = static_cast<size_t>(off_rect);
  out.off_scratch   = static_cast<size_t>(off_scratch);
  out.scratch_bytes = scratch_need;
  return true;
}

bobcat_isa_t map_backend_to_bobcat_isa(caracal_backend_t active) noexcept {
  switch (active) {
    case CARACAL_SCALAR:       return BOBCAT_ISA_SCALAR;
    case CARACAL_AVX2:         return BOBCAT_ISA_AVX2;
    case CARACAL_AVX512BW:     return BOBCAT_ISA_AVX512;
    case CARACAL_NEON:         return BOBCAT_ISA_NEON;
    case CARACAL_WASM_SIMD128: return BOBCAT_ISA_WASM_SIMD128;
    default:                   return BOBCAT_ISA_AUTO;
  }
}

struct Sip40VerifyCtx {
  uint32_t       n_bits;
  uint32_t       frame_id;
  const uint8_t *mac_key;
  const uint8_t *wht_key;
  uint8_t       *payload_out;
};

bool sip40_verify_cb(const uint8_t *cand_bytes, uint32_t k_bits, void *user_ctx) noexcept {
  auto *c = static_cast<Sip40VerifyCtx *>(user_ctx);
  return bobcat_sip40_open(
             c->n_bits, k_bits, c->frame_id, c->mac_key, c->wht_key,
             cand_bytes, c->payload_out) == BOBCAT_OK;
}

// Find the widest light band separating two substantial groups of ink.
// Work on the existing quarter-resolution box filter, with at most 64
// bins per axis. Ignore isolated dark pixels in the quiet zones.
struct Projection {
  int ink[64] = {};
  int split(int pixels) const noexcept {
    int peak = 0, total = 0;
    for (int n : ink) {
      peak = n > peak ? n : peak;
      total += n;
    }
    int before = 0, widest = 1, cut = pixels;
    for (int i = 0; i < 64;) {
      if (ink[i] * 8 > peak) {
        before += ink[i++];
        continue;
      }
      int start = i, left = before;
      while (i < 64 && ink[i] * 8 <= peak)
        before += ink[i++];
      // A 1-bin strip of background texture may divide a gap in two; never
      // bridge a multi-bin object (e.g. a narrow 4K print) or absorb an outer print.
      int cut_start = start, cut_end = i;
      int end = i;
      while (end < 64 && ink[end] * 8 > peak) ++end;
      if (left * 8 > total && i - start >= 2 && end - i == 1 && end + 1 < 64 &&
          ink[end] * 8 <= peak && ink[end + 1] * 8 <= peak) {
        const int second_start = end;
        while (end < 64 && ink[end] * 8 <= peak) ++end;
        // Merge only if both outer groups survive, and place the cut in the wider gap half.
        int merged = before;
        for (int j = i; j < end; ++j) merged += ink[j];
        if ((total - merged) * 8 > total) {
          if (end - second_start >= i - start) {
            cut_start = second_start;
            cut_end = end;
          }
          before = merged;
          i = end;
        }
      }
      int mid = (cut_start + cut_end) * pixels / 128;
      if (i - start > widest && left * 8 > total && (total - before) * 8 > total &&
          mid >= 64 && pixels - mid >= 64) {
        widest = i - start;
        cut = mid;
      }
    }
    return cut;
  }
};

__attribute__((noinline)) void rectify_distorted_frame(
    const caracal_camera_t &cam,
    const uint8_t *src_gray,
    int w,
    int h,
    int stride,
    uint8_t *dst_gray) noexcept {
  const Image src{src_gray, w, h, stride};
  for (int y = 0; y < h; ++y) {
    uint8_t *drow = dst_gray + static_cast<ptrdiff_t>(y) * w;
    for (int x = 0; x < w; ++x) {
      const P p = geo::project(cam, {(x - cam.cx) / cam.fx, (y - cam.cy) / cam.fy});
      const double v = src(p);
      drow[x] = (v < 0.0) ? 128u : static_cast<uint8_t>(v + 0.5);
    }
  }
}

} // namespace

void caracal_data_config_init(caracal_data_config_t *cfg) {
  if (cfg) {
    *cfg = {};
    cfg->abi_version = CARACAL_ABI_VERSION;
    cfg->struct_size = sizeof(*cfg);
    cfg->backend = CARACAL_AUTO;
    cfg->effort = CARACAL_DATA_DEEP;
    cfg->max_verify_calls = 64u;
    cfg->reserved = 0u;
    caracal_data_print_init(&cfg->marker);
    caracal_camera_init(&cfg->camera);
  }
}

void caracal_data_detection_init(caracal_data_detection_t *out) {
  if (out) {
    *out = {};
    out->abi_version = CARACAL_ABI_VERSION;
    out->struct_size = sizeof(*out);
  }
}

static size_t gray_workspace_size(int width, int height) {
  WorkspaceLayout lay{};
  if (!compute_layout(width, height, lay)) {
    return 0u;
  }
  return static_cast<size_t>(lay.total_bytes);
}

size_t caracal_data_workspace_size(int w, int h) {
  return caracal::video::with_luma(gray_workspace_size(w,h), w,h);
}

caracal_status_t caracal_data_detect(
    const caracal_data_config_t *cfg,
    caracal_workspace_t work,
    const caracal_image_t *image,
    caracal_data_detection_t *out,
    int *count) {
  caracal_image_t mono{};
  const auto prepared = caracal::video::prepare(image, work, cfg,
      {out, sizeof(*out)},
      count, {}, image ? caracal_data_workspace_size(image->width,image->height) : 0, mono);
  if (prepared != CARACAL_OK) return prepared;
  auto *gray = mono.data;
  int w=mono.width, h=mono.height, stride=int(mono.stride_bytes);

  if (!count) {
    return CARACAL_INVALID_ARGUMENT;
  }
  WorkspaceLayout lay{};
  const bool ok_dim = compute_layout(w, h, lay);
  if (!cfg || !work.data || !out || !gray || !ok_dim || stride < w ||
      uint64_t(stride) * uint64_t(h) > INT32_MAX) {
    *count = 0;
    return CARACAL_INVALID_ARGUMENT;
  }
  if (!disjoint({{cfg, sizeof(*cfg)},
                 {out, sizeof(*out)},
                 {count, sizeof(*count)},
                 {gray, size_t(h - 1) * size_t(stride) + size_t(w)},
                 {work.data, work.bytes}})) {
    return CARACAL_INVALID_ARGUMENT;
  }
  *count = 0;
  if (!compatible(*cfg) || !compatible(cfg->camera) || !compatible(*out)) {
    return CARACAL_ABI_MISMATCH;
  }
  const caracal_status_t pst = validate_print(cfg->marker);
  if (pst != CARACAL_OK) {
    return pst;
  }
  auto opt = cfg->pose_options;
  if (opt.image_height && opt.image_height != h) {
    return CARACAL_INVALID_ARGUMENT;
  }
  if (opt.readout_time_s != 0.0) {
    opt.image_height = h;
  }
  if (cfg->reserved != 0u || out->reserved != 0u ||
      cfg->backend > CARACAL_WASM_SIMD128 ||
      cfg->effort > CARACAL_DATA_DEEP ||
      cfg->max_verify_calls < 1u || cfg->max_verify_calls > 64u ||
      !geo::camera(cfg->camera) || !geo::options(opt)) {
    return CARACAL_INVALID_ARGUMENT;
  }
  if (work.bytes < static_cast<size_t>(lay.total_bytes)) {
    return CARACAL_BUFFER_TOO_SMALL;
  }
  const caracal_backend_t active_be = caracal_active_backend(static_cast<int>(cfg->backend));
  if (!active_be) {
    return CARACAL_UNSUPPORTED_BACKEND;
  }
  if (w < 64 || h < 64) {
    return CARACAL_OK;
  }

  unsigned char *base = geo::aligned(work);
  auto &fws = *new (base + lay.off_fixed) DataFixedWorkspace;
  auto *sm_buf = reinterpret_cast<float *>(base + lay.off_sm);
  auto *lo_buf = reinterpret_cast<float *>(base + lay.off_lo);
  auto *rect_buf = reinterpret_cast<uint8_t *>(base + lay.off_rect);
  auto *scratch_buf = reinterpret_cast<uint8_t *>(base + lay.off_scratch);

  const uint8_t *pin_gray = gray;
  int pin_stride = stride;
  if (cfg->camera.model != CARACAL_PINHOLE) {
    rectify_distorted_frame(cfg->camera, gray, w, h, stride, rect_buf);
    pin_gray = rect_buf;
    pin_stride = w;
  }

  VisionReport vrep{};
  detect_rectify_and_condition(pin_gray, w, h, pin_stride,
                               cfg->camera.fx, cfg->camera.fy, cfg->camera.cx, cfg->camera.cy,
                               cfg->marker.size, fws, sm_buf, lo_buf, vrep, active_be);
  // A global contrast centroid can land between prints. On a miss or weak
  // pilot/format match, compare separated regions before spending any
  // verification calls. A clean pilot and format match scores about 1.55.
  if (vrep.lock_score < 1.0 && vrep.split_threshold > 0 && (w >= 128 || h >= 128)) {
    Projection cols, rows;
    const int lw = w / 4, lh = h / 4;
    for (int y = 0; y < lh; ++y)
      for (int x = 0; x < lw; ++x)
        if (lo_buf[y * lw + x] < vrep.split_threshold) {
          ++cols.ink[(4 * x + 2) * 64 / w];
          ++rows.ink[(4 * y + 2) * 64 / h];
        }
    const int sx = cols.split(w), sy = rows.split(h);
    if (sx < w || sy < h) {
      // The decoder scratch is idle until we have selected a single lock.
      static_assert(kMaxCodedBits <= kBobcat32KScratch);
      const int bits = get_data_spec(cfg->marker.size).n_bits;
      if (vrep.detected) memcpy(scratch_buf, fws.codeword_llr_q4, bits);
      const int xs[] = {0, sx, w}, ys[] = {0, sy, h};
      for (int j = 0; j < 2 && ys[j] < h; ++j) {
        for (int i = 0; i < 2 && xs[i] < w; ++i) {
          const int x = xs[i], y = ys[j];
          VisionReport local{};
          if (!detect_rectify_and_condition(
                  pin_gray + y * pin_stride + x, xs[i + 1] - x, ys[j + 1] - y, pin_stride,
                  cfg->camera.fx, cfg->camera.fy, cfg->camera.cx - x, cfg->camera.cy - y,
                  cfg->marker.size, fws, sm_buf, lo_buf, local, active_be) ||
              local.lock_score <= vrep.lock_score) continue;
          vrep = local;
          // Translate in pinhole coordinates before applying lens distortion.
          for (int k = 0; k < 3; ++k) {
            vrep.H_frame[k] += x * vrep.H_frame[6 + k];
            vrep.H_frame[3 + k] += y * vrep.H_frame[6 + k];
          }
          memcpy(scratch_buf, fws.codeword_llr_q4, bits);
        }
      }
      if (vrep.detected) memcpy(fws.codeword_llr_q4, scratch_buf, bits);
    }
  }
  if (!vrep.detected) return CARACAL_OK;

  const DataSizeSpec &sp = get_data_spec(vrep.size_id);
  const auto effort = static_cast<bobcat_effort_t>(cfg->effort);
  constexpr uint32_t flags = BOBCAT_FLAG_LOW_RAM_32K;
  const size_t need = bobcat_scratch_bytes(sp.n_bits, sp.k_bits, effort, flags);
  if (!need || need > kBobcat32KScratch) return CARACAL_ABI_MISMATCH;

  uint8_t mac_key[16];
  uint8_t wht_key[16];
  uint32_t frame_id = 0u;
  derive_keys(cfg->marker, mac_key, wht_key, frame_id);

  caracal_data_detection_init(&fws.hit);
  Sip40VerifyCtx vctx{
      static_cast<uint32_t>(sp.n_bits),
      frame_id,
      mac_key,
      wht_key,
      fws.hit.payload};

  bobcat_decode_opts_t bopts = bobcat_decode_opts_default();
  bopts.effort = effort;
  bopts.flags = flags;
  bopts.isa = cfg->backend == CARACAL_AUTO ? BOBCAT_ISA_AUTO : map_backend_to_bobcat_isa(active_be);
  bopts.max_verify_calls = cfg->max_verify_calls;
  bopts.verify_cb = &sip40_verify_cb;
  bopts.verify_ctx = &vctx;

  uint8_t framed_tmp[128] = {};
  bobcat_diag_t bdiag{};
  const bobcat_status_t dst = bobcat_decode_soft(
      static_cast<uint32_t>(sp.n_bits),
      static_cast<uint32_t>(sp.k_bits),
      fws.codeword_llr_q4,
      &bopts,
      scratch_buf,
      need,
      framed_tmp,
      &bdiag);
  secure_clear(mac_key, sizeof(mac_key));
  secure_clear(wht_key, sizeof(wht_key));
  secure_clear(framed_tmp, sizeof(framed_tmp));
  switch (dst) {
    case BOBCAT_OK:
      break;
    case BOBCAT_ERR_REJECTED_UNVERIFIED:
    case BOBCAT_ERR_UNCORRECTABLE:
    case BOBCAT_ERR_BUDGET_EXHAUSTED:
      return CARACAL_OK;
    case BOBCAT_ERR_UNSUPPORTED_ISA:
      return CARACAL_UNSUPPORTED_BACKEND;
    default:
      return CARACAL_ABI_MISMATCH;
  }

  // Map polished outer-frame homography back to sensor pixels (if distorted) and estimate 6-DoF pose.
  auto map_unit_to_sensor = [&](double ux, double uy, double &sx, double &sy) noexcept -> bool {
    const double den = vrep.H_frame[6] * ux + vrep.H_frame[7] * uy + vrep.H_frame[8];
    if (!(math::absd(den) > 1e-9)) return false;
    double px = (vrep.H_frame[0] * ux + vrep.H_frame[1] * uy + vrep.H_frame[2]) / den;
    double py = (vrep.H_frame[3] * ux + vrep.H_frame[4] * uy + vrep.H_frame[5]) / den;
    if (cfg->camera.model != CARACAL_PINHOLE) {
      const P dp = geo::project(
          cfg->camera, {(px - cfg->camera.cx) / cfg->camera.fx,
                        (py - cfg->camera.cy) / cfg->camera.fy});
      px = dp.x;
      py = dp.y;
    }
    if (!__builtin_isfinite(px) || !__builtin_isfinite(py)) return false;
    sx = px;
    sy = py;
    return true;
  };

  const double cu[4] = {0.0, 1.0, 1.0, 0.0};
  const double cv[4] = {0.0, 0.0, 1.0, 1.0};
  for (int i = 0; i < 4; ++i) {
    if (!map_unit_to_sensor(cu[i], cv[i], fws.hit.corners[2 * i], fws.hit.corners[2 * i + 1])) {
      return CARACAL_OK;
    }
  }

  const double hL = 0.5 * cfg->marker.side_m;
  caracal_point_t pts[9];
  int n_pts = 0;
  for (int gy = 0; gy < 3; ++gy) {
    for (int gx = 0; gx < 3; ++gx) {
      const double ux = 0.5 * gx;
      const double uy = 0.5 * gy;
      double sx = 0.0, sy = 0.0;
      if (!map_unit_to_sensor(ux, uy, sx, sy)) {
        return CARACAL_OK;
      }
      pts[n_pts++] = {(2.0 * ux - 1.0) * hL, (2.0 * uy - 1.0) * hL, sx, sy};
    }
  }
  const caracal_view_t view{pts, n_pts};
  const caracal_workspace_t pose_ws{scratch_buf, lay.scratch_bytes};
  if (caracal_estimate_pose(&cfg->camera, pose_ws, view, &opt, &fws.hit.pose) != CARACAL_OK) {
    return CARACAL_OK;
  }

  fws.hit.size          = vrep.size_id;
  fws.hit.tenant        = cfg->marker.tenant;
  fws.hit.payload_bytes = static_cast<uint32_t>(sp.payload_bytes);
  fws.hit.verify_calls  = bdiag.verify_calls;
  fws.hit.mask_id       = vrep.mask_id;
  fws.hit.reserved      = 0u;
  *out = fws.hit;
  *count = 1;
  return CARACAL_OK;
}
