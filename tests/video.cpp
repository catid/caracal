// Exercise the Windows include order even on hosts that define NOMINMAX.
#ifdef _WIN32
#include <windows.h>
#endif
#ifndef min
#define min(a, b) ((a) < (b) ? (a) : (b))
#endif
#ifndef max
#define max(a, b) ((a) > (b) ? (a) : (b))
#endif
#include <caracal/caracal.hpp>
static_assert(min(2, 3) == 2 && max(2, 3) == 3);
#undef min
#undef max
#include "caracal_data/combine.hpp"
#include "caracal/image.hpp"
#include <array>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static bool watching;
static int allocations;
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t, size_t);
void *__real_realloc(void *, size_t);
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_malloc(size_t n) {
  allocations += watching;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m, size_t n) {
  allocations += watching;
  return __real_calloc(m, n);
}
void *__wrap_realloc(void *p, size_t n) {
  allocations += watching;
  return __real_realloc(p, n);
}
void *__wrap_aligned_alloc(size_t a, size_t n) {
  allocations += watching;
  return __real_aligned_alloc(a, n);
}
}
#endif
#define CHECK(c)                                                                                   \
  do {                                                                                             \
    if (!(c)) {                                                                                    \
      std::fprintf(stderr, "%d: %s\n", __LINE__, #c);                                              \
      std::abort();                                                                                \
    }                                                                                              \
  } while (0)
using Bytes = std::vector<uint8_t>;

static void packed_luma() {
  uint32_t seed = 17;
  for (auto format : {CARACAL_PIXFMT_RGB24, CARACAL_PIXFMT_BGR24,
                      CARACAL_PIXFMT_RGBA32, CARACAL_PIXFMT_BGRA32}) {
    const int n = caracal::video::channels(format);
    const int r = format == CARACAL_PIXFMT_RGB24 || format == CARACAL_PIXFMT_RGBA32 ? 0 : 2;
    for (int w = 1; w <= 67; ++w) {
      const size_t pitch = w * n + 7;
      // No readable padding after the last pixel.
      Bytes src(1 + 2 * pitch + w * n), dst(3 * w + 2, 13);
      for (auto &v : src) {
        seed = 1664525u * seed + 1013904223u;
        v = uint8_t(seed >> 24);
      }
      std::fill_n(src.data() + 1, n, 255);
      const caracal_image_t image{uint32_t(format), w, 3, 0, src.data() + 1, pitch,
                                  nullptr, 0, nullptr, 0};
      for (int backend : {CARACAL_AUTO, CARACAL_SCALAR}) {
        std::fill(dst.begin(), dst.end(), 13);
        const auto gray = caracal::video::luma(image, dst.data() + 1, backend);
        CHECK(gray.data == dst.data() + 1 && gray.stride_bytes == size_t(w));
        CHECK(dst.front() == 13 && dst.back() == 13);
        for (int i = 0; i < 3 * w; ++i) {
          auto *p = image.data + (i / w) * pitch + (i % w) * n;
          CHECK(gray.data[i] == (77 * p[r] + 150 * p[1] + 29 * p[2 - r] + 128) / 256);
        }
      }
    }
  }
}

static void energy() {
  // Start one sample off a vector boundary and include erasures and tails.
  alignas(16) int16_t x[1025], y[1025];
  CvEnergy expected{};
  for (int n = 1; n <= 1024; ++n) {
    int a = x[n] = n % 5 ? (n % 3 ? 16256 : -16256) : 0;
    int b = y[n] = n % 7 ? (n % 4 ? -14321 : 11234) : 0;
    if (a && b) {
      expected.xy += a * b;
      expected.xx += a * a;
      expected.yy += b * b;
      ++expected.n;
    }
    auto d = cv_dot(x + 1, y + 1, n);
    CHECK(d.xy == expected.xy && d.xx == expected.xx && d.yy == expected.yy && d.n == expected.n);
  }
#if defined(__i386__)
  CHECK(!caracal_available(CARACAL_AVX512BW));
#endif
}

static void pinhole_refit() {
  constexpr int size = 160;
  Bytes image(size * size);
  caracal_render_options_t opt;
  caracal_render_options_init(&opt);
  opt.pixels = size;
  opt.id = 23;
  opt.quiet = .125;
  CHECK(!caracal_render_gray(&opt, image.data(), size, image.size()));
  caracal_image_t frame{0, size, size, 0, image.data(), size, nullptr, 0, nullptr, 0};
  double depth[2]{};
  for (auto model : {CARACAL_PINHOLE, CARACAL_BROWN_CONRADY, CARACAL_KANNALA_BRANDT}) {
    caracal_video_config_t c;
    caracal_video_config_init(&c);
    c.max_width = c.max_height = size;
    c.max_tracks = 1;
    c.detector.detect_flags = CARACAL_FLAG_POSE | CARACAL_FLAG_REFINE;
    auto &cam = c.detector.camera;
    cam.fx = cam.fy = 400;
    cam.cx = cam.cy = (size - 1) * .5;
    cam.model = model;
    cam.k1 = -.18;
    size_t bytes = caracal_video_workspace_size(&c);
    Bytes memory(bytes + 63);
    auto *base = memory.data() + ((-uintptr_t(memory.data())) & 63);
    caracal_video_t *stream = nullptr;
    CHECK(!caracal_video_init(&c, base, bytes, &stream));
    for (unsigned i = 0; i < 2; ++i) {
      caracal_detection_t d;
      int n;
      CHECK(!caracal_video_push(stream, &frame, &d, 1, &n));
      CHECK(n == 1 && d.id == 23 && d.pose_valid && d.age_frames == i + 1);
      if (model == CARACAL_PINHOLE)
        depth[i] = d.translation[2];
      else
        CHECK(d.translation[2] == depth[i]);
    }
  }
}

static void prepare_tail() {
  CaracalVideoCombiner state{};
  int8_t values[17];
  int16_t weighted[18];
  for (int i = 0; i < 17; ++i)
    values[i] = int8_t(i - 8);
  for (int n = 1; n <= 17; ++n) {
    weighted[n] = 123;
    int proportional;
    CHECK(cv_prepare(&state, n, values, nullptr, nullptr, 0, weighted, &proportional) ==
          n - (n > 8));
    for (int i = 0; i < n; ++i)
      CHECK(weighted[i] == 16 * values[i]);
    CHECK(weighted[n] == 123);
  }
}

static void seam() {
  CaracalVideoCombiner state{};
  int8_t a[1024], b[1024], out[1024];
  uint8_t row[1024];
  for (int i = 0; i < 1024; i++) {
    row[i] = i / 32;
    a[i] = 40;
    b[i] = i < 512 ? 40 : -40;
  }
  cv_push(&state, 1024, a, row, nullptr, 0, .9f, 1, out);
  auto r = cv_push(&state, 1024, b, row, nullptr, 0, .9f, 1, out);
  CHECK(r.event == CV_SPLIT && r.split == 16 && state.sum[511] == 0 && state.sum[512] < 0);
  CHECK(out[511] == out[510] && out[511] > out[512]);

  // Reset after a split must discard its suffix, mask and cached row bins.
  cv_reset(&state);
  CHECK(!state.partial && !state.count && !state.n && !state.cached_n);
  for (int i = 0; i < 1024; ++i)
    a[i] = i & 1 ? -127 : 127;
  for (int look = 1; look <= 8; ++look) {
    r = cv_push(&state, 1024, a, row, nullptr, 3, .9f, 1, out);
    CHECK(r.event == (look == 1 ? CV_SEED : CV_SAME));
    CHECK(r.count == look && r.mask == 3);
    CHECK(state.sum[511] == -127 * 16 * look && state.sum[512] == 127 * 16 * look);
    CHECK(out[511] < 0 && out[512] > 0);
  }
  // Invalid and empty inputs consume no look, even at the reseed boundary.
  std::memset(out, 17, sizeof out);
  a[1023] = -128;
  CHECK(cv_push(&state, 1024, a, row, nullptr, 2, .9f, 1, out).event == CV_INVALID);
  std::memset(a, 0, sizeof a);
  CHECK(cv_push(&state, 1024, a, row, nullptr, 2, .9f, 1, out).event == CV_EMPTY);
  CHECK(state.count == 8 && state.mask == 3 && out[0] == 17 && out[1023] == 17);
  r = cv_push(&state, 1024, b, row, nullptr, 2, .9f, 1, out);
  CHECK(r.event == CV_SEED && r.count == 1 && r.mask == 2);
  CHECK(!std::memcmp(out, b, sizeof out));
}

static void scene(int count, int family, int frames) {
  int cols = std::min(count, 4), rows = (count + cols - 1) / cols;
  int size = family == 4 ? 208 : family == 5 ? 216 : 240;
  int cell = size + 32, w = cell * cols, h = cell * rows;
  std::printf("family %d, %d tags\n", family, count);
  caracal_video_config_t c;
  caracal_data_video_config_t d;
  caracal_xr_video_config_t x;
  caracal_video_config_init(&c);
  caracal_data_video_config_init(&d);
  caracal_xr_video_config_init(&x);
  auto configure = [&](auto &cfg) {
    CHECK(cfg.max_tracks == 8);
    cfg.max_width = w;
    cfg.max_height = h;
    cfg.max_tracks = count;
    auto &cam = cfg.detector.camera;
    cam.fx = cam.fy = 1100;
    cam.cx = (w - 1) * .5;
    cam.cy = (h - 1) * .5;
  };
  configure(c);
  configure(d);
  configure(x);
  c.detector.profile = family;
  size_t bytes = family == 4   ? caracal_data_video_workspace_size(&d)
                 : family == 5 ? caracal_xr_video_workspace_size(&x)
                               : caracal_video_workspace_size(&c);
  CHECK(bytes);
  Bytes memory(bytes + 64), im(w * h), tag(size * size);
  auto *base = memory.data() + ((-uintptr_t(memory.data())) & 63);
  caracal_video_t *p = nullptr;
  caracal_data_video_t *q = nullptr;
  caracal_xr_video_t *r = nullptr;
  watching = true;
  if (family == 4)
    CHECK(!caracal_data_video_init(&d, base, bytes, &q));
  else if (family == 5)
    CHECK(!caracal_xr_video_init(&x, base, bytes, &r));
  else
    CHECK(!caracal_video_init(&c, base, bytes, &p));
  watching = false;
  uint32_t ids[9]{};
  caracal_detection_t ph[8];
  caracal_data_video_detection_t dh[8];
  caracal_xr_video_detection_t xh[8];
  for (int f = 0; f < frames; f++) {
    std::fill(im.begin(), im.end(), 255);
    for (int i = 0; i < count; i++) {
      uint8_t data[64] = {uint8_t(i + 1)};
      if (q)
        CHECK(!caracal_data_render_gray(&d.detector.marker, data, 16, size, tag.data(), size,
                                        tag.size()));
      else if (r)
        CHECK(
            !caracal_xr_render_gray(&x.detector.marker, data, size, tag.data(), size, tag.size()));
      else {
        caracal_render_options_t opt;
        caracal_render_options_init(&opt);
        opt.profile = family;
        opt.pixels = size;
        opt.id = i + 1;
        CHECK(!caracal_render_gray(&opt, tag.data(), size, tag.size()));
      }
      int left = i % cols * cell + 12 + f, top = i / cols * cell + 12 + (i % 2 ? f : -f);
      for (int y = 0; y < size; y++) {
        int tear = f == 5 && y >= size / 2;
        auto *dst = im.data() + (y + top) * w + left + tear;
        const auto *src = tag.data() + y * size;
        memcpy(dst, src, size);
        for (int x = 1; x < size - 1; x++) {
          if (f == 2 || f == 6)
            dst[x] = uint8_t((6 * src[x] + src[x - 1] + src[x + 1] + 4) >> 3);
          int dx = x - size / 3 - i, dy = y - size / 2;
          if ((f == 3 || f == 6) && dx * dx + dy * dy < 25)
            dst[x] = 255;
        }
      }
    }
    int ch = f == 1 || f == 2 ? 3 : f == 3 || f == 4 ? 4 : 1;
    int pitch = w * ch + 5;
    Bytes frame(pitch * (h - 1) + w * ch), uv(w * h / 2, 128);
    for (int y = 0; y < h; y++)
      for (int j = 0; j < w; j++)
        for (int a = 0; a < ch; a++)
          frame[y * pitch + j * ch + a] = a == 3 ? 17 : im[y * w + j];
    caracal_image_t v{uint32_t(f), w, h, 0, frame.data(), size_t(pitch), nullptr, 0, nullptr, 0};
    if (f >= 5) {
      v.uv_data = uv.data();
      v.uv_stride_bytes = w;
    }
    if (f == 7) {
      v.v_data = uv.data() + w * h / 4;
      v.v_stride_bytes = v.uv_stride_bytes = w / 2;
    }
    int n = -1;
    watching = true;
    if (q)
      CHECK(!caracal_data_video_push(q, &v, dh, 8, &n));
    else if (r)
      CHECK(!caracal_xr_video_push(r, &v, xh, 8, &n));
    else
      CHECK(!caracal_video_push(p, &v, ph, 8, &n));
    watching = false;
    if (n != count)
      std::printf("frame %d got %d\n", f, n);
    for (int i = 0; i < n; i++) {
      int k = q ? dh[i].payload[0] : r ? xh[i].anchor.payload[0] : ph[i].id;
      auto id = q ? dh[i].track_id : r ? xh[i].track_id : ph[i].track_id;
      auto age = q ? dh[i].age_frames : r ? xh[i].age_frames : ph[i].age_frames;
      CHECK(k > 0 && k <= count && id && age == uint32_t(f + 1));
      if (!f) {
        CHECK(!ids[k]);
        ids[k] = id;
      }
      CHECK(ids[k] == id);
      if (p) {
        const auto &xy = ph[i].corners;
        double dx = (xy[0] + xy[2] + xy[4] + xy[6]) * .25 -
                    ((k - 1) % cols * cell + 12 + f + (size - 1) * .5);
        double dy = (xy[1] + xy[3] + xy[5] + xy[7]) * .25 -
                    ((k - 1) / cols * cell + 12 + ((k - 1) % 2 ? f : -f) + (size - 1) * .5);
        CHECK(dx * dx + dy * dy < 9);
        const auto &H = ph[i].board_h;
        double hx = H[2] - ((k - 1) % cols * cell + 12 + f + (size - 1) * .5);
        double hy = H[5] - ((k - 1) / cols * cell + 12 + ((k - 1) % 2 ? f : -f) + (size - 1) * .5);
        CHECK(hx * hx + hy * hy < 9);
      }
      if (q)
        CHECK(dh[i].verified && dh[i].payload_bytes == 16 && dh[i].payload_changed == unsigned(!f));
    }
    CHECK(n == count);
  }
  CHECK(!allocations);
}

static void lifetime(unsigned size, unsigned bytes) {
  const int side = size == CARACAL_DATA_64B ? 400 : 384, width = 3 * side;
  caracal_data_video_config_t cfg;
  caracal_data_video_config_init(&cfg);
  cfg.detector.marker.size = size;
  cfg.detector.camera.fx = cfg.detector.camera.fy = 1200;
  cfg.detector.camera.cx = (width - 1) * .5;
  cfg.detector.camera.cy = (side - 1) * .5;
  cfg.max_width = width;
  cfg.max_height = side;
  cfg.max_tracks = 65;
  CHECK(!caracal_data_video_workspace_size(&cfg));
  cfg.max_tracks = 0;
  CHECK(!caracal_data_video_workspace_size(&cfg));
  cfg.max_tracks = 64;
  CHECK(caracal_data_video_workspace_size(&cfg));
  cfg.max_tracks = 2;
  auto need = caracal::data_stream::workspace_size(cfg);
  Bytes storage(need + 64), frame(width * side, 255), tag(side * side);
  auto arena = std::span(storage).subspan((-uintptr_t(storage.data())) & 63, need);
  caracal_data_video_t *handle = nullptr;
  CHECK(caracal_data_video_init(&cfg, arena.data(), need - 1, &handle) == CARACAL_BUFFER_TOO_SMALL);
  CHECK(caracal_data_video_init(&cfg, arena.data() + 1, need, &handle) == CARACAL_INVALID_ARGUMENT);
  caracal::data_stream stream(cfg, arena);
  CHECK(stream.status() == CARACAL_OK);
  caracal_image_t image{0, width, side, 0, frame.data(), size_t(width), nullptr, 0, nullptr, 0};
  auto draw = [&](int k, int value) {
    uint8_t data[64] = {uint8_t(value)};
    if (value)
      CHECK(!caracal_data_render_gray(&cfg.detector.marker, data, bytes, side, tag.data(), side,
                                      tag.size()));
    else
      std::fill(tag.begin(), tag.end(), 255);
    for (int y = 0; y < side; y++)
      memcpy(frame.data() + width * y + k * side, tag.data() + y * side, side);
  };
  caracal_data_video_detection_t hits[2]{};
  auto push = [&](const caracal_frame_meta_t *m = nullptr) {
    watching = true;
    int n = stream.push(image, hits, m);
    watching = false;
    CHECK(stream.status() == CARACAL_OK);
    for (int i = 0; i < n; i++)
      CHECK(hits[i].verified && hits[i].payload_bytes == bytes);
    return n;
  };
  draw(0, 1);
  draw(1, 2);
  draw(2, 3);
  CHECK(push() == 2);
  CHECK(hits[0].payload[0] == 1 && hits[1].payload[0] == 2);
  auto first = hits[0].track_id, second = hits[1].track_id;
  std::swap(image.uv_data, image.data);
  CHECK(!stream.push(image, hits) && stream.status() == CARACAL_INVALID_ARGUMENT);
  std::swap(image.uv_data, image.data);
  CHECK(stream.push(image, {}) == 0 && stream.status() == CARACAL_OK);
  CHECK(stream.push(image, std::span(hits, 1)) == 1 && hits[0].age_frames == 3);
  CHECK(hits[0].track_id == first && hits[0].looks >= 2);
  draw(1, 0);
  CHECK(push() == 2 && hits[0].track_id == first && hits[1].track_id != second &&
        hits[1].payload[0] == 3);
  auto third = hits[1].track_id;
  draw(0, 0);
  CHECK(push() == 1 && hits[0].track_id == third);
  draw(0, 1);
  CHECK(push() == 2 && hits[0].track_id == first && hits[0].looks == 1 && hits[1].looks > 1);
  draw(0, 4);
  CHECK(push() == 2 && hits[0].track_id == first && hits[0].payload_changed &&
        hits[0].payload[0] == 4);
  caracal_frame_meta_t meta{};
  meta.has_camera = 1;
  meta.camera = cfg.detector.camera;
  meta.camera.fx += 1;
  CHECK(push(&meta) == 2 && hits[0].track_id == first);
  meta.flags = CARACAL_FRAME_DISCONTINUITY;
  CHECK(push(&meta) == 2 && hits[0].age_frames == 1 && hits[0].track_id != first);
  first = hits[0].track_id;
  draw(0, 0);
  draw(2, 0);
  for (int i = 0; i < 3; i++)
    CHECK(!push());
  draw(0, 4);
  CHECK(push() == 1 && hits[0].age_frames == 1 && hits[0].track_id != first);
  // Reacquire a zero-ink tag on gray paper with no retained evidence.
  stream.reset();
  std::fill(frame.begin(), frame.end(), 235);
  CHECK(!push());
  draw(1, 5);
  std::replace(frame.begin(), frame.end(), uint8_t(255), uint8_t(235));
  CHECK(push() == 1 && hits[0].payload[0] == 5 && hits[0].looks == 1);
  stream.reset();
  unsigned rng = 981;
  for (int i = 0; i < 16; i++) {
    for (auto &x : frame) {
      rng = rng * 1664525u + 1013904223u;
      x = uint8_t(rng >> 24);
    }
    CHECK(!push());
  }
  CHECK(!allocations);
}

// Neither half of this pair verifies in isolation. One display changes
// mid-exposure twice. The second print has different damaged cells each time.
static void simultaneous_recovery() {
  constexpr int s = 208, w = 2 * s;
  caracal_data_video_config_t cfg;
  caracal_data_video_config_init(&cfg);
  cfg.detector.camera.fx = cfg.detector.camera.fy = 900;
  cfg.detector.camera.cx = (w - 1) * .5;
  cfg.detector.camera.cy = (s - 1) * .5;
  cfg.max_width = w;
  cfg.max_height = s;
  cfg.max_tracks = 2;
  auto need = caracal::data_stream::workspace_size(cfg);
  Bytes m(need + 64), left(s * s), right(s * s), one(s * s), a(w * s), b(w * s);
  caracal::data_stream v(cfg, std::span(m).subspan((-uintptr_t(m.data())) & 63, need));
  caracal_data_video_detection_t hit[2]{};
  auto byte = [](unsigned &state) {
    state = 1664525u * state + 1013904223u;
    return uint8_t(state >> 24);
  };
  auto print = [&](Bytes &out, unsigned key) {
    std::array<uint8_t, 16> expected{};
    for (auto &x : expected)
      x = byte(key);
    CHECK(!caracal_data_render_gray(&cfg.detector.marker, expected.data(), 16, s, out.data(), s,
                                    out.size()));
    return expected;
  };
  print(left, 3);
  auto stitched = print(one, 4);
  print(right, 5);
  for (int y = 0; y < s; y++) {
    memcpy(a.data() + y * w, (y < s / 2 ? left : one).data() + y * s, s);
    memcpy(b.data() + y * w, (y < s / 2 ? one : right).data() + y * s, s);
  }
  auto fused = print(one, 14);
  left = right = one;
  unsigned key = 437;
  for (int y = 24; y < 184; y += 8)
    for (int x = 24; x < 184; x += 8) {
      for (auto *damaged : {&left, &right}) {
        auto value = one[y * s + x];
        if (byte(key) < 35)
          value = 255 - value;
        for (int j = 0; j < 8; j++)
          memset(damaged->data() + (y + j) * s + x, value, 8);
      }
    }
  for (int y = 0; y < s; y++) {
    memcpy(a.data() + s + y * w, left.data() + y * s, s);
    memcpy(b.data() + s + y * w, right.data() + y * s, s);
  }
  auto push = [&](Bytes &frame) {
    caracal_image_t im{0, w, s, 0, frame.data(), w, nullptr, 0, nullptr, 0};
    watching = true;
    int n = v.push(im, hit);
    watching = false;
    CHECK(v.status() == CARACAL_OK && !allocations);
    return n;
  };
  CHECK(push(b) == 0);
  v.reset();
  CHECK(push(a) == 0);
  CHECK(push(b) == 2);
  CHECK(hit[0].verified && hit[0].source == CARACAL_VIDEO_STITCH &&
        !memcmp(hit[0].payload, stitched.data(), 16));
  CHECK(hit[1].verified && hit[1].source == CARACAL_VIDEO_FUSED &&
        !memcmp(hit[1].payload, fused.data(), 16));
  CHECK(hit[0].track_id != hit[1].track_id && hit[1].looks == 2);

  // A one-check budget leaves no room for a stitch or a second decode.
  cfg.detector.max_verify_calls = 1;
  Bytes limited(need + 64);
  caracal::data_stream single(cfg, std::span(limited).subspan((-uintptr_t(limited.data())) & 63, need));
  for (auto *frame : {&a, &b}) {
    caracal_image_t im{0, w, s, 0, frame->data(), w, nullptr, 0, nullptr, 0};
    CHECK(single.push(im, hit) == 0 && single.status() == CARACAL_OK);
  }
}

static void jitter_and_pan() {
  constexpr int w = 640, h = 288, s = 216;
  caracal_xr_video_config_t cfg;
  caracal_xr_video_config_init(&cfg);
  cfg.detector.camera.fx = cfg.detector.camera.fy = 1000;
  cfg.detector.camera.cx = (w - 1) * .5;
  cfg.detector.camera.cy = (h - 1) * .5;
  cfg.max_width = w;
  cfg.max_height = h;
  cfg.max_tracks = 2;
  auto need = caracal::xr_stream::workspace_size(cfg);
  Bytes m(need + 64), frame(w * h), tags(2 * s * s);
  caracal::xr_stream v(cfg, std::span(m).subspan((-uintptr_t(m.data())) & 63, need));
  caracal_xr_video_detection_t hits[2];
  for (int i = 0; i < 2; i++) {
    uint8_t key[16] = {uint8_t(i + 1)};
    CHECK(!caracal_xr_render_gray(&cfg.detector.marker, key, s, tags.data() + s * s * i, s, s * s));
  }
  unsigned rng = 157001;
  caracal_transform_t raw_pose[2]{}, stable_pose[2]{};
  double tr[2]{}, rot[2]{};
  double raw[2][8]{}, stabilized[2][8]{}, raw_sq = 0, stable_sq = 0;
  uint32_t ids[2]{};
  for (int f = 0; f < 18; f++) {
    std::fill(frame.begin(), frame.end(), 224);
    for (int i = 0; i < 2; i++) {
      int pan = (i ? -1 : 1) * std::max(f - 12, 0) * 7;
      if (f == 16 && i)
        continue;
      for (int y = 0; y < s; y++)
        for (int x = 0; x < s; x++) {
          int value = tags[s * s * i + y * s + x];
          for (int j = 0; j < 6; j++) {
            rng = rng * 1664525u + 1013904223u;
            value += int((rng >> 16) % 23) - 11;
          }
          frame[(y + 36) * w + 320 * i + 52 + x + pan] = uint8_t(std::clamp(value, 0, 255));
        }
    }
    caracal_image_t im{0, w, h, 0, frame.data(), w, nullptr, 0, nullptr, 0};
    watching = true;
    int n = v.push(im, hits);
    watching = false;
    CHECK(n == (f == 16 ? 1 : 2) && v.status() == CARACAL_OK && !allocations);
    for (int j = 0; j < n; j++) {
      const auto &d = hits[j];
      int i = int(d.anchor.payload[0]) - 1;
      CHECK(i >= 0 && i < 2);
      if (f == 0)
        ids[i] = d.track_id;
      CHECK(ids[i] == d.track_id);
      bool direct = f == 0 || f >= 13;
      for (int k = 0; k < 8; k++) {
        double x = d.anchor.corners[k], z = d.stabilized_corners[k];
        if (direct)
          CHECK(x == z);
        else {
          raw_sq += (x - raw[i][k]) * (x - raw[i][k]);
          stable_sq += (z - stabilized[i][k]) * (z - stabilized[i][k]);
        }
        raw[i][k] = x;
        stabilized[i][k] = z;
      }
      auto motion = [&](const caracal_transform_t &cur, caracal_transform_t &last, int j) {
        if (!direct) {
          for (int k = 0; k < 3; k++) {
            double x = cur.translation[k] - last.translation[k];
            tr[j] += x * x;
          }
          for (int k = 0; k < 9; k++) {
            double x = cur.rotation[k] - last.rotation[k];
            rot[j] += x * x;
          }
        }
        last = cur;
      };
      motion(d.anchor.pose.pose, raw_pose[i], 0);
      motion(d.stabilized_pose, stable_pose[i], 1);
      auto &r = d.stabilized_pose.rotation;
      double det = r[0] * (r[4] * r[8] - r[5] * r[7]) - r[1] * (r[3] * r[8] - r[5] * r[6]) +
                   r[2] * (r[3] * r[7] - r[4] * r[6]);
      CHECK(det > .999999 && det < 1.000001);
      if (direct)
        CHECK(!memcmp(&d.stabilized_pose, &d.anchor.pose.pose, sizeof(d.stabilized_pose)));
    }
  }
  std::printf("XR static corner squared displacement %.9g -> %.9g\n", raw_sq, stable_sq);
  std::printf("XR static translation/rotation squared displacement %.9g -> %.9g, %.9g -> %.9g\n",
              tr[0], tr[1], rot[0], rot[1]);
  CHECK(raw_sq > 0 && stable_sq * 9 < raw_sq);
  CHECK(tr[0] > 9 * tr[1] && rot[0] > 9 * rot[1]);
}

int main(int argc, char **argv) {
  setbuf(stdout, nullptr);
  packed_luma();
  energy();
  prepare_tail();
  pinhole_refit();
  seam();
  if (argc == 1 || std::atoi(argv[1]) == 5)
    jitter_and_pan();
  simultaneous_recovery();
  if (argc == 1 || std::atoi(argv[1]) == 4) {
    lifetime(CARACAL_DATA_32B, 32);
    lifetime(CARACAL_DATA_64B, 64);
  }
  for (int family = 0; family < 6; family++) {
    if (argc > 1 && family != std::atoi(argv[1]))
      continue;
    for (int n : {1, 2, 4, 8})
      scene(n, family, 8);
  }
}
