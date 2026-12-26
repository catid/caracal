#pragma once
#include "caracal.h"
#include <climits>
#include <memory>
#include <new>
#include <span>
namespace caracal {
class detector {
  std::unique_ptr<uint8_t[]> memory_;
  size_t bytes_;
  int width_, height_;
  int required_points_ = 0;
  caracal_status_t status_;

public:
  explicit detector(int w, int h) noexcept
      : bytes_(caracal_workspace_size(w, h)), width_(w), height_(h),
        status_(CARACAL_INVALID_ARGUMENT) {
    if (bytes_) {
      memory_.reset(new (std::nothrow) uint8_t[bytes_]);
      status_ = memory_ ? CARACAL_OK : CARACAL_BUFFER_TOO_SMALL;
    }
  }
  detector(detector &&) noexcept = default;
  detector &operator=(detector &&) noexcept = default;
  caracal_status_t status() const noexcept {
    return memory_
               ? status_
               : (bytes_ ? CARACAL_BUFFER_TOO_SMALL : CARACAL_INVALID_ARGUMENT);
  }
  int required_points() const noexcept { return required_points_; }
  int points(const caracal_config_t &cfg, std::span<const uint8_t> pixels,
             int stride, const caracal_detection_t &hit,
             std::span<caracal_point_t> out) noexcept {
    required_points_ = 0;
    if (!memory_) {
      status_ = bytes_ ? CARACAL_BUFFER_TOO_SMALL : CARACAL_INVALID_ARGUMENT;
      return 0;
    }
    if (stride < width_ ||
        uint64_t(height_ - 1) * stride + width_ > pixels.size() ||
        out.empty() || out.size() > INT_MAX) {
      status_ = CARACAL_INVALID_ARGUMENT;
      return 0;
    }
    int n = 0;
    status_ = caracal_extract_points(&cfg, {memory_.get(), bytes_},
                                     pixels.data(), width_, height_, stride,
                                     &hit, out.data(), int(out.size()), &n);
    required_points_ =
        (status_ == CARACAL_OK || status_ == CARACAL_BUFFER_TOO_SMALL) ? n : 0;
    return status_ == CARACAL_OK ? n : 0;
  }
  int detect(const caracal_config_t &c, std::span<const uint8_t> pixels,
             int stride, std::span<caracal_detection_t> out) noexcept {
    if (!memory_) {
      status_ = bytes_ ? CARACAL_BUFFER_TOO_SMALL : CARACAL_INVALID_ARGUMENT;
      return 0;
    }
    if (stride < width_ ||
        uint64_t(height_ - 1) * stride + width_ > pixels.size() ||
        out.empty() || out.size() > INT_MAX) {
      status_ = CARACAL_INVALID_ARGUMENT;
      return 0;
    }
    for (auto &d : out)
      caracal_detection_init(&d);
    int n = 0;
    status_ = caracal_detect(&c, {memory_.get(), bytes_}, pixels.data(), width_,
                             height_, stride, out.data(), int(out.size()), &n);
    return status_ == CARACAL_OK ? n : 0;
  }
};
} // namespace caracal
