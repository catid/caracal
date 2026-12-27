#include "vision.hpp"

namespace {
using namespace caracal;
using namespace xr;

template<class S> bool compatible(const S &s) {
  return s.abi_version == CARACAL_ABI_VERSION && s.struct_size == sizeof(S);
}

struct Span {
  const void *data;
  size_t bytes;
};

bool disjoint(const Span (&ranges)[5]) {
  for (int i = 0; i < 5; ++i) {
    auto a = uintptr_t(ranges[i].data);
    if (ranges[i].bytes > UINTPTR_MAX - a)
      return false;
    for (int j = 0; j < i; ++j) {
      auto b = uintptr_t(ranges[j].data);
      if (a < b + ranges[j].bytes && b < a + ranges[i].bytes)
        return false;
    }
  }
  return true;
}
} // namespace

void caracal_xr_config_init(caracal_xr_config_t *cfg) {
  if (cfg) {
    *cfg = {};
    cfg->abi_version = CARACAL_ABI_VERSION;
    cfg->struct_size = sizeof(*cfg);
    caracal_xr_print_init(&cfg->marker);
    caracal_camera_init(&cfg->camera);
  }
}

void caracal_xr_detection_init(caracal_xr_detection_t *out) {
  if (out) {
    *out = {};
    out->abi_version = CARACAL_ABI_VERSION;
    out->struct_size = sizeof(*out);
  }
}

size_t caracal_xr_workspace_size(int w, int h) {
  if (w < 32 || w > 16384 || h < 32 || h > 16384)
    return 0;
  size_t extra = acquisitionBytes(w,h);
  constexpr size_t fixed = 63 + sizeof(Workspace);
  if (!extra || extra > PTRDIFF_MAX - fixed)
    return 0;
  return fixed + extra;
}

caracal_status_t caracal_xr_detect(const caracal_xr_config_t *cfg,
                                  caracal_workspace_t work, const uint8_t *gray,
                                  int w, int h, int stride,
                                  caracal_xr_detection_t *out, int *count) {
  if (!count)
    return CARACAL_INVALID_ARGUMENT;
  size_t need = caracal_xr_workspace_size(w,h);
  if (!cfg || !work.data || !out || !gray || !need || stride < w ||
      uint64_t(stride) * h > INT32_MAX) {
    *count = 0;
    return CARACAL_INVALID_ARGUMENT;
  }
  if (!disjoint({{cfg,sizeof(*cfg)}, {out,sizeof(*out)}, {count,sizeof(*count)},
                 {gray,size_t(h-1)*stride+w}, {work.data,work.bytes}}))
    return CARACAL_INVALID_ARGUMENT;
  *count = 0;
  if (!compatible(*cfg) || !compatible(cfg->camera) || !compatible(*out))
    return CARACAL_ABI_MISMATCH;
  auto status = validate(cfg->marker);
  if (status != CARACAL_OK)
    return status;
  auto opt = cfg->pose_options;
  if (opt.image_height && opt.image_height != h)
    return CARACAL_INVALID_ARGUMENT;
  opt.image_height = h;
  if (cfg->reserved || out->reserved[0] || out->reserved[1] ||
      cfg->backend > CARACAL_WASM_SIMD128 || !geo::camera(cfg->camera) ||
      !geo::options(opt))
    return CARACAL_INVALID_ARGUMENT;
  if (work.bytes < need)
    return CARACAL_BUFFER_TOO_SMALL;
  auto active = caracal_active_backend(cfg->backend);
  if (!active)
    return CARACAL_UNSUPPORTED_BACKEND;

  auto *base = geo::aligned(work);
  auto &ws = *new (base) Workspace;
  const auto &p = profile(cfg->marker.print);
  Check check(cfg->marker);
  Frame frame{p, check, kernels(active), cfg->camera, opt, {gray,w,h,stride},
              cfg->marker.side_m / p.measured(), ws};
  if ((opt.has_prior_pose && frame.track(geo::load(opt.prior_rotation, opt.prior_translation))) ||
      (!frame.budget.exhausted() && frame.acquire(base + sizeof(ws)))) {
    ws.hit.print = cfg->marker.print;
    ws.hit.tenant = cfg->marker.tenant;
    *out = ws.hit;
    *count = 1;
  }
  return CARACAL_OK;
}
