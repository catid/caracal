#pragma once
#include <caracal/caracal.h>
#include <string.h>
#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace caracal::video {
caracal_status_t xr_search(bool, const caracal_xr_config_t *, caracal_workspace_t,
                           const caracal_image_t *, caracal_xr_detection_t *, int *,
                           int sensor_y = 0, int sensor_height = 0);
struct Range {
  const void *ptr;
  size_t bytes;
};

template <size_t N> static bool separate(const Range (&r)[N]) {
  for (size_t i = 0; i < N; ++i) {
    if (r[i].bytes > UINTPTR_MAX - uintptr_t(r[i].ptr))
      return false;
    if (!r[i].bytes)
      continue;
    for (size_t j = 0; j < i; ++j) {
      uintptr_t a = uintptr_t(r[i].ptr), b = uintptr_t(r[j].ptr);
      if (r[j].bytes && (a < b ? b - a < r[i].bytes : a - b < r[j].bytes))
        return false;
    }
  }
  return true;
}

static inline int channels(uint32_t format) {
  return format == 0 || format >= 5 ? 1 : format < 3 ? 3 : 4;
}

static inline bool extent(const void *p, size_t pitch, int w, int h, size_t &n) {
  if (!w)
    return !p && !pitch;
  if (!p || pitch < size_t(w) || pitch > size_t(INT32_MAX) / h)
    return false;
  n = size_t(h - 1) * pitch + w;
  return true;
}

static inline bool valid_view(const caracal_image_t &v, Range arena, Range out, Range count,
                              Range cfg = {}, Range aux = {}) {
  if (v.width < 1 || v.height < 1 || v.width > 16384 || v.height > 16384 || v.reserved ||
      v.format > CARACAL_PIXFMT_I420)
    return false;
  const bool planar = v.format == CARACAL_PIXFMT_I420;
  const bool yuv = v.format >= CARACAL_PIXFMT_NV12;
  if (yuv && ((v.width | v.height) & 1))
    return false;
  size_t n = 0, u = 0, cr = 0;
  return extent(v.data, v.stride_bytes, v.width * channels(v.format), v.height, n) &&
         extent(v.uv_data, v.uv_stride_bytes, yuv ? v.width / (1 + planar) : 0, v.height / 2, u) &&
         extent(v.v_data, v.v_stride_bytes, planar ? v.width / 2 : 0, v.height / 2, cr) &&
         separate({{&v, sizeof(v)},
                   {v.data, n},
                   {v.uv_data, u},
                   {v.v_data, cr},
                   arena,
                   out,
                   count,
                   cfg,
                   aux});
}

template <int N, int R> static void luma_rows(const caracal_image_t &v, uint8_t *dst) {
  for (int y = 0; y < v.height; ++y, dst += v.width) {
    auto *p = v.data + y * v.stride_bytes;
    int x = 0;
#if defined(__ARM_NEON)
    for (; x + 8 <= v.width; x += 8, p += 8 * N) {
      auto q = [&] {
        if constexpr (N == 3)
          return vld3_u8(p);
        else
          return vld4_u8(p);
      }();
      auto t = vmull_u8(q.val[R], vdup_n_u8(77));
      t = vmlal_u8(t, q.val[1], vdup_n_u8(150));
      t = vmlal_u8(t, q.val[2 - R], vdup_n_u8(29));
      vst1_u8(dst + x, vrshrn_n_u16(t, 8));
    }
#endif
    for (; x < v.width; ++x, p += N)
      dst[x] = uint8_t((77 * p[R] + 150 * p[1] + 29 * p[2 - R] + 128) >> 8);
  }
}

void luma_avx2(const caracal_image_t &v, uint8_t *dst);
void luma_wasm_simd128(const caracal_image_t &v, uint8_t *dst);

static inline caracal_image_t luma(const caracal_image_t &v, uint8_t *dst,
                                   [[maybe_unused]] uint32_t backend, bool copy = false) {
#if (defined(__x86_64__) || defined(__i386__)) && !defined(_MSC_VER)
  if (channels(v.format) > 1 && backend != CARACAL_SCALAR && caracal_available(CARACAL_AVX2)) {
    luma_avx2(v, dst);
    return {0, v.width, v.height, 0, dst, size_t(v.width), nullptr, 0, nullptr, 0};
  }
#elif defined(CARACAL_WASM_SIMD128_ENABLED)
  if (channels(v.format) > 1 && backend != CARACAL_SCALAR) {
    luma_wasm_simd128(v, dst);
    return {0, v.width, v.height, 0, dst, size_t(v.width), nullptr, 0, nullptr, 0};
  }
#endif
  switch (v.format) {
  case CARACAL_PIXFMT_RGB24:
    luma_rows<3, 0>(v, dst);
    break;
  case CARACAL_PIXFMT_BGR24:
    luma_rows<3, 2>(v, dst);
    break;
  case CARACAL_PIXFMT_RGBA32:
    luma_rows<4, 0>(v, dst);
    break;
  case CARACAL_PIXFMT_BGRA32:
    luma_rows<4, 2>(v, dst);
    break;
  default:
    if (!copy)
      return {0, v.width, v.height, 0, v.data, v.stride_bytes, nullptr, 0, nullptr, 0};
    for (int y = 0; y < v.height; ++y)
      memcpy(dst + y * v.width, v.data + y * v.stride_bytes, v.width);
  }
  return {0, v.width, v.height, 0, dst, size_t(v.width), nullptr, 0, nullptr, 0};
}

static inline size_t with_luma(size_t n, int w, int h) {
  return n && n <= PTRDIFF_MAX - size_t(w) * h ? n + size_t(w) * h : 0;
}

template <class Config>
static inline caracal_status_t prepare(const caracal_image_t *v, caracal_workspace_t &arena,
                                       const Config *config, Range out, int *count, Range hit, size_t need,
                                       caracal_image_t &gray) {
  const Range cfg{config, sizeof(*config)};
  if (!count || !v || !arena.data || !cfg.ptr || !out.ptr || !out.bytes || !need ||
      !valid_view(*v, {arena.data, arena.bytes}, out, {count, sizeof(*count)}, cfg, hit))
    return CARACAL_INVALID_ARGUMENT;
  *count = 0;
  if (arena.bytes < need)
    return CARACAL_BUFFER_TOO_SMALL;
  if (channels(v->format) > 1)
    arena.bytes -= size_t(v->width) * v->height;
  // Only the ABI prefix is readable on mismatch. Leave status precedence
  // to the detector, which also checks the output and nested structs.
  uint32_t backend = CARACAL_SCALAR;
  if (config->abi_version == CARACAL_ABI_VERSION && config->struct_size == sizeof(*config))
    backend = config->backend;
  gray = luma(*v, static_cast<uint8_t *>(arena.data) + arena.bytes, backend);
  return CARACAL_OK;
}
} // namespace caracal::video
