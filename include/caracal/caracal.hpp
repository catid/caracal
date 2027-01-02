#pragma once
// Windows headers may define function-like macros before the standard headers.
#pragma push_macro("min")
#pragma push_macro("max")
#undef min
#undef max
#include "caracal.h"
#include <climits>
#include <span>
#include <utility>
#pragma pop_macro("max")
#pragma pop_macro("min")

namespace caracal {
// Borrow a stable arena. The owner keeps it alive until the session ends.
class detector {
  caracal_workspace_t work_;
  int width_, height_, required_ = 0;
  caracal_status_t status_;
  caracal_image_t gray(std::span<const uint8_t> data, int stride) const noexcept {
    if (width_ <= 0 || height_ <= 0 || stride < width_ ||
        uint64_t(height_ - 1) * stride + width_ > data.size())
      return {};
    return {CARACAL_PIXFMT_GRAY8, width_,  height_, 0,       data.data(),
            size_t(stride),       nullptr, 0,       nullptr, 0};
  }

public:
  // Reserve the largest of the three single-frame workspaces.
  static size_t workspace_size(int w, int h) noexcept {
    auto n = caracal_workspace_size(w, h);
    auto x = caracal_xr_workspace_size(w, h);
    auto d = caracal_data_workspace_size(w, h);
    if (!n || !x || !d)
      return 0;
    if (n < x)
      n = x;
    return n < d ? d : n;
  }
  detector(int w, int h, std::span<uint8_t> arena) noexcept
      : work_{arena.data(), arena.size()}, width_(w), height_(h), status_(CARACAL_OK) {
    size_t n = workspace_size(w, h);
    if (!n)
      status_ = CARACAL_INVALID_ARGUMENT;
    else if (arena.size() < n)
      status_ = CARACAL_BUFFER_TOO_SMALL;
  }
  detector(const detector &) = delete;
  detector &operator=(const detector &) = delete;
  detector(detector &&rhs) noexcept
      : work_(std::exchange(rhs.work_, {})), width_(rhs.width_), height_(rhs.height_),
        required_(rhs.required_), status_(std::exchange(rhs.status_, CARACAL_INVALID_ARGUMENT)) {}
  caracal_status_t status() const noexcept { return status_; }
  detector &operator=(detector &&rhs) noexcept {
    if (this != &rhs) {
      work_ = std::exchange(rhs.work_, {});
      width_ = rhs.width_;
      height_ = rhs.height_;
      required_ = std::exchange(rhs.required_, 0);
      status_ = std::exchange(rhs.status_, CARACAL_INVALID_ARGUMENT);
    }
    return *this;
  }
  int required_points() const noexcept { return required_; }
  int points(const caracal_config_t &cfg, const caracal_image_t &im, const caracal_detection_t &hit,
             std::span<caracal_point_t> out) noexcept {
    required_ = 0;
    status_ = out.size() > INT_MAX ? CARACAL_INVALID_ARGUMENT
                                   : caracal_extract_points(&cfg, work_, &im, &hit, out.data(),
                                                            int(out.size()), &required_);
    return status_ == CARACAL_OK ? required_ : 0;
  }
  int points(const caracal_config_t &cfg, std::span<const uint8_t> data, int stride,
             const caracal_detection_t &hit, std::span<caracal_point_t> out) noexcept {
    return points(cfg, gray(data, stride), hit, out);
  }
  int detect(const caracal_config_t &cfg, const caracal_image_t &im,
             std::span<caracal_detection_t> out) noexcept {
    int n = 0;
    if (out.size() > 65536) {
      status_ = CARACAL_INVALID_ARGUMENT;
      return 0;
    }
    for (auto &d : out)
      caracal_detection_init(&d);
    status_ = caracal_detect(&cfg, work_, &im, out.data(), int(out.size()), &n);
    return n;
  }
  int detect(const caracal_config_t &cfg, std::span<const uint8_t> data, int stride,
             std::span<caracal_detection_t> out) noexcept {
    return detect(cfg, gray(data, stride), out);
  }
  int detect(const caracal_data_config_t &cfg, const caracal_image_t &im,
             caracal_data_detection_t &out) noexcept {
    caracal_data_detection_init(&out);
    int n = 0;
    status_ = caracal_data_detect(&cfg, work_, &im, &out, &n);
    return n;
  }
  int detect(const caracal_xr_config_t &cfg, const caracal_image_t &im,
             caracal_xr_detection_t &out) noexcept {
    caracal_xr_detection_init(&out);
    int n = 0;
    status_ = caracal_xr_detect(&cfg, work_, &im, &out, &n);
    return n;
  }
};

template <class Handle, class Config, class Hit, auto Size, auto Init, auto Push, auto Reset>
class stream {
  Handle *handle_ = nullptr;
  caracal_status_t status_;

public:
  static size_t workspace_size(const Config &c) noexcept { return Size(&c); }
  stream(const Config &c, std::span<uint8_t> arena) noexcept
      : status_(Init(&c, arena.data(), arena.size(), &handle_)) {}
  // The session owns the tracking state and borrows the underlying bytes.
  ~stream() {
    if (handle_)
      Reset(handle_);
  }
  stream(const stream &) = delete;
  stream &operator=(const stream &) = delete;
  stream(stream &&rhs) noexcept
      : handle_(std::exchange(rhs.handle_, nullptr)),
        status_(std::exchange(rhs.status_, CARACAL_INVALID_ARGUMENT)) {}
  caracal_status_t status() const noexcept { return status_; }
  stream &operator=(stream &&rhs) noexcept {
    if (this != &rhs) {
      reset();
      handle_ = std::exchange(rhs.handle_, nullptr);
      status_ = std::exchange(rhs.status_, CARACAL_INVALID_ARGUMENT);
    }
    return *this;
  }
  void reset() noexcept {
    if (handle_)
      Reset(handle_);
  }
  int push(const caracal_image_t &im, std::span<Hit> out,
           const caracal_frame_meta_t *meta = nullptr) noexcept {
    int n = 0;
    status_ = out.size() > 65536 ? CARACAL_INVALID_ARGUMENT
                                 : Push(handle_, &im, meta, out.data(), int(out.size()), &n);
    return n;
  }
};
using position_stream = stream<caracal_video_t, caracal_video_config_t, caracal_detection_t,
                               caracal_video_workspace_size, caracal_video_init,
                               caracal_video_push_with_meta, caracal_video_reset>;
using data_stream =
    stream<caracal_data_video_t, caracal_data_video_config_t, caracal_data_video_detection_t,
           caracal_data_video_workspace_size, caracal_data_video_init,
           caracal_data_video_push_with_meta, caracal_data_video_reset>;
using xr_stream =
    stream<caracal_xr_video_t, caracal_xr_video_config_t, caracal_xr_video_detection_t,
           caracal_xr_video_workspace_size, caracal_xr_video_init, caracal_xr_video_push_with_meta,
           caracal_xr_video_reset>;
} // namespace caracal
