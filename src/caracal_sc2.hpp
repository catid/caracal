#pragma once
#include "caracal/caracal.h"
#include <cstddef>
#include <cstdint>

namespace caracal {

// Workspace byte requirement for CARACAL_SC2 single-frame detection and point extraction.
size_t sc2_workspace_size(int w, int h) noexcept;

// Binary point sampler on [-0.5, +0.5]^2 for CARACAL_SC2 (0 = dark ink, 1 = white, -1 = invalid).
int sc2_ink(int id, double width, double u, double v) noexcept;

// Antialiased grayscale renderer with sub-Nyquist micro-tier analytical prefiltering.
caracal_status_t sc2_render_gray(const caracal_render_options_t *o,
                                 uint8_t *gray, int stride,
                                 size_t bytes) noexcept;

// Scale-invariant vector SVG renderer for CARACAL_SC2.
caracal_status_t sc2_render_svg(const caracal_render_options_t *o, char *buf,
                                size_t bytes, size_t *required) noexcept;

// Single-marker CARACAL_SC2 detector on rectified pinhole grayscale image (0 heap allocs, <= 12 KiB stack).
int sc2_detect_one(const caracal_config_t &cfg, const caracal_camera_t &rect_cam,
                   caracal_workspace_t ws, const uint8_t *gray, int w, int h,
                   int stride, caracal_detection_t &out,
                   double *out_obj_xy) noexcept;

// Subpixel point correspondence extractor for caracal_extract_points on CARACAL_SC2.
int sc2_extract_points(const caracal_config_t &cfg, caracal_workspace_t ws,
                       const uint8_t *gray, int w, int h, int stride,
                       const caracal_detection_t &det, caracal_point_t *out,
                       int cap) noexcept;

} // namespace caracal
