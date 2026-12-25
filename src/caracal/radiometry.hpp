#pragma once
// CA-FP-02: Zero-alloc Censored Tobit Radiometry, O(1) van Herk-Gil-Werman
// Morphological Shadow/Curve Pre-Acquisition Equalizer, Pre-Convolution
// Two-Region Shadow Dictionary, and Conditional Rank Supermartingale Verifier.

#include "geometry.hpp"
#include "internal.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_NOINLINE __attribute__((noinline))
#else
#define CARACAL_NOINLINE
#endif

namespace caracal::fp02 {

enum class CurveType : int {
  Linear = 0,
  Gamma18 = 1,
  Gamma22 = 2,
  SRGB = 3,
  Log31 = 4,
  PQ = 5
};

inline double inverse_curve(CurveType c, double y) noexcept {
  y = clamp(y, 0.0, 1.0);
  switch (c) {
  case CurveType::Linear:
    return y;
  case CurveType::Gamma18:
    return pow(y, 1.8);
  case CurveType::Gamma22:
    return pow(y, 2.2);
  case CurveType::SRGB:
    return (y <= 0.04045) ? (y / 12.92) : pow((y + 0.055) / 1.055, 2.4);
  case CurveType::Log31:
    return (pow(32.0, y) - 1.0) / 31.0;
  case CurveType::PQ: {
    constexpr double m1 = 2610.0 / 16384.0, m2 = 2523.0 / 32.0;
    constexpr double c1 = 3424.0 / 4096.0, c2 = 2413.0 / 128.0,
                     c3 = 2392.0 / 128.0;
    const double ym = pow(y, 1.0 / m2);
    const double num = max(0.0, ym - c1);
    const double den = max(1e-9, c2 - c3 * ym);
    return clamp(pow(num / den, 1.0 / m1), 0.0, 1.0);
  }
  }
  return y;
}

inline double norm_pdf(double z) noexcept {
  return 0.39894228040143268 * exp(-0.5 * z * z);
}

inline double norm_cdf(double z) noexcept {
  return 0.5 * erfc(-z * 0.70710678118654752);
}

inline double hazard_right(double alpha) noexcept {
  if (alpha > 5.0)
    return alpha + 1.0 / (alpha + 2.0 / alpha);
  if (alpha < -8.0)
    return 0.0;
  const double sf = 1.0 - norm_cdf(alpha);
  return (sf > 1e-15) ? (norm_pdf(alpha) / sf) : (alpha + 1.0 / alpha);
}

struct PhotometricCalibration {
  int y_min_plat = 1;
  int y_max_plat = 254;
  int dynamic_span = 255;
  CurveType est_curve = CurveType::Linear;
  bool has_bimodal_shadow = false;
  float jpeg_block_ratio = 1.0f;
  float a_lut[256];
  float b_lut[256];
  uint8_t left_cens[256];
  uint8_t right_cens[256];
  uint8_t lin_u8[256]; // quantized Tobit-linear [0..255] where 224 == 1.0

  void build_lut(CurveType c, int ymin_p, int ymax_p) noexcept {
    est_curve = c;
    y_min_plat = clamp(ymin_p, 0, 60);
    y_max_plat = clamp(ymax_p, 190, 255);
    for (int v = 0; v < 256; ++v) {
      left_cens[v] = uint8_t(v <= y_min_plat ? 1 : 0);
      right_cens[v] = uint8_t(v >= y_max_plat ? 1 : 0);
      double lin_v = 0.0;
      if (left_cens[v]) {
        a_lut[v] = -1e9f;
        b_lut[v] = float(inverse_curve(c, (double(y_min_plat) + 0.5) / 255.0));
        lin_v = max(0.0, double(b_lut[v]) * 0.5);
      } else if (right_cens[v]) {
        a_lut[v] = float(inverse_curve(c, (double(y_max_plat) - 0.5) / 255.0));
        b_lut[v] = 1e9f;
        lin_v = min(1.12, double(a_lut[v]) * 1.05 + 0.03);
      } else {
        a_lut[v] =
            float(inverse_curve(c, max(0.0, double(v) - 0.5) / 255.0));
        b_lut[v] =
            float(inverse_curve(c, min(255.0, double(v) + 0.5) / 255.0));
        lin_v = 0.5 * (double(a_lut[v]) + double(b_lut[v]));
      }
      lin_u8[v] = uint8_t(clamp(lround(lin_v * 224.0), 0L, 255L));
    }
  }
};

CARACAL_NOINLINE inline void calibrate_frame(const uint8_t *gray, int w, int h,
                                             int stride,
                                             PhotometricCalibration &cal) noexcept {
  cal.y_min_plat = 1;
  cal.y_max_plat = 254;
  cal.dynamic_span = 0;
  cal.est_curve = CurveType::Linear;
  cal.has_bimodal_shadow = false;
  cal.jpeg_block_ratio = 1.0f;

  int hist[256]{};
  const int sxy = max(2, min(w, h) / 240);
  int n_samp = 0;
  for (int y = 0; y < h; y += sxy) {
    const uint8_t *r = gray + ptrdiff_t(y) * stride;
    for (int x = 0; x < w; x += sxy) {
      ++hist[r[x]];
      ++n_samp;
    }
  }
  if (n_samp < 16) {
    cal.build_lut(CurveType::Linear, 1, 254);
    return;
  }

  int acc = 0, p01 = 0, p99 = 255;
  const int c01 = max(1, n_samp / 100), c99 = max(1, (n_samp * 99) / 100);
  for (int v = 0; v < 256; ++v) {
    int prev = acc;
    acc += hist[v];
    if (prev < c01 && acc >= c01)
      p01 = v;
    if (prev < c99 && acc >= c99)
      p99 = v;
  }
  cal.dynamic_span = max(0, p99 - p01);

  int dark_mid_mass = 0, lit_hi_mass = 0;
  for (int v = 22; v <= 115; ++v)
    dark_mid_mass += hist[v];
  for (int v = 155; v <= 255; ++v)
    lit_hi_mass += hist[v];
  cal.has_bimodal_shadow =
      (dark_mid_mass >= n_samp / 14 && lit_hi_mass >= n_samp / 14);

  int v_top = 255;
  while (v_top > 224 && hist[v_top] < max(4, n_samp / 4000))
    --v_top;
  int top_pile = hist[v_top] + (v_top > 0 ? hist[v_top - 1] : 0);
  int below_avg = 0;
  for (int k = max(0, v_top - 10); k < max(0, v_top - 2); ++k)
    below_avg += hist[k];
  if (v_top <= 248 && top_pile >= max(25, n_samp / 250)) {
    cal.y_max_plat = v_top - 1;
  } else if (top_pile >= max(30, n_samp / 220) &&
             top_pile * 2 > below_avg + 10) {
    cal.y_max_plat = min(254, v_top - 1);
  } else {
    cal.y_max_plat = 254;
  }

  int v_bot = 0;
  while (v_bot < 26 && hist[v_bot] < max(4, n_samp / 4000))
    ++v_bot;
  int bot_pile = hist[v_bot] + (v_bot < 255 ? hist[v_bot + 1] : 0);
  if (v_bot >= 3 && bot_pile >= max(25, n_samp / 250)) {
    cal.y_min_plat = v_bot + 1;
  } else if (bot_pile >= max(40, n_samp / 160)) {
    cal.y_min_plat = max(1, v_bot + 1);
  } else {
    cal.y_min_plat = 1;
  }

  double bnd_sum = 0.0, int_sum = 0.0;
  int bnd_cnt = 0, int_cnt = 0;
  const int jy_step = max(4, h / 120);
  for (int y = 8; y < h - 8; y += jy_step) {
    const uint8_t *r = gray + ptrdiff_t(y) * stride;
    for (int x = 7; x < w - 8; ++x) {
      int d = abs(int(r[x + 1]) - int(r[x]));
      if (d > 45)
        continue;
      if ((x & 7) == 7) {
        bnd_sum += d;
        ++bnd_cnt;
      } else if ((x & 7) == 3) {
        int_sum += d;
        ++int_cnt;
      }
    }
  }
  if (bnd_cnt > 32 && int_cnt > 32 && int_sum > 1e-3) {
    cal.jpeg_block_ratio =
        float((bnd_sum / bnd_cnt) / max(0.5, int_sum / int_cnt));
  }

  CurveType chosen = CurveType::Linear;
  float ratios[257];
  int nr = 0;
  const int cy_step = max(3, h / 140);
  const int cx_step = max(3, w / 180);
  for (int y = 4; y < h - 4 && nr < 257; y += cy_step) {
    const uint8_t *r = gray + ptrdiff_t(y) * stride;
    for (int x = 4; x < w - 4 && nr < 257; x += cx_step) {
      int a = r[x - 2], m = r[x], b = r[x + 2];
      int lo = min(a, b), hi = max(a, b);
      if (hi - lo < 45 || lo <= cal.y_min_plat + 2 || hi >= cal.y_max_plat - 2)
        continue;
      if (!((r[x - 2] <= r[x - 1] && r[x - 1] <= r[x] && r[x] <= r[x + 1] &&
             r[x + 1] <= r[x + 2]) ||
            (r[x - 2] >= r[x - 1] && r[x - 1] >= r[x] && r[x] >= r[x + 1] &&
             r[x + 1] >= r[x + 2])))
        continue;
      float frac = float(m - lo) / float(hi - lo);
      if (frac > 0.15f && frac < 0.88f)
        ratios[nr++] = frac;
    }
  }
  if (nr >= 24) {
    for (int i = 1; i < nr; ++i) {
      float key = ratios[i];
      int j = i - 1;
      while (j >= 0 && ratios[j] > key) {
        ratios[j + 1] = ratios[j];
        --j;
      }
      ratios[j + 1] = key;
    }
    const float med_f = ratios[nr / 2];
    if (med_f >= 0.85f)
      chosen = CurveType::PQ;
    else if (med_f >= 0.775f)
      chosen = CurveType::Log31;
    else if (med_f >= 0.64f)
      chosen = CurveType::SRGB;
    else if (med_f >= 0.565f)
      chosen = CurveType::Gamma18;
    else
      chosen = CurveType::Linear;
  }
  cal.build_lut(chosen, cal.y_min_plat, cal.y_max_plat);
}

// Fast O(1)-per-pixel van Herk-Gil-Werman 2D Separable Morphological Closing/Opening
// Shadow + Tobit Equalizer operating entirely inside caller workspace (0 heap allocs).
CARACAL_NOINLINE inline bool build_shadow_tobit_equalized_image_u8(
    const uint8_t *gray, int w, int h, int stride,
    const PhotometricCalibration &cal, uint8_t *out_u8, uint8_t *ws_data,
    size_t ws_bytes, int radius_override = 0) noexcept {
  if (w < 16 || h < 16 || !gray || !out_u8 || !ws_data)
    return false;
  const size_t N = size_t(w) * size_t(h);
  const size_t max_dim = size_t(max(w, h)) + 8;
  const uintptr_t raw_addr = reinterpret_cast<uintptr_t>(ws_data);
  const uintptr_t aligned_addr = (raw_addr + 15u) & ~uintptr_t(15u);
  const size_t align_pad = size_t(aligned_addr - raw_addr);
  const size_t hdr_bytes =
      align_pad + max_dim * sizeof(int) + max_dim * 5 * sizeof(uint8_t);
  if (ws_bytes < hdr_bytes + 4 * N)
    return false;

  int *dq = reinterpret_cast<int *>(aligned_addr);
  uint8_t *line_buf = reinterpret_cast<uint8_t *>(dq + max_dim);
  uint8_t *ring_out = line_buf + max_dim; // 4 * max_dim row ring buffer
  uint8_t *planes = ring_out + 4 * max_dim;

  uint8_t *p_lin = planes;
  uint8_t *p_dil = planes + N;
  uint8_t *p_ero = planes + 2 * N;
  uint8_t *p_hi = planes + 3 * N;

  for (int y = 0; y < h; ++y) {
    const uint8_t *r = gray + ptrdiff_t(y) * stride;
    uint8_t *dst = p_lin + size_t(y) * w;
    for (int x = 0; x < w; ++x)
      dst[x] = cal.lin_u8[r[x]];
  }

  auto box_extrema_2d_u8 = [&](const uint8_t *src, uint8_t *dst, int rad,
                               bool is_max) {
    for (int y = 0; y < h; ++y) {
      const uint8_t *row_in = src + size_t(y) * w;
      if (src == dst) {
        memcpy(line_buf, row_in, size_t(w));
        row_in = line_buf;
      }
      uint8_t *out_r = dst + size_t(y) * w;
      int hd = 0, tl = 0;
      for (int x = 0; x < w + rad; ++x) {
        if (x < w) {
          const uint8_t v = row_in[x];
          if (is_max) {
            while (tl > hd && row_in[dq[tl - 1]] <= v)
              --tl;
          } else {
            while (tl > hd && row_in[dq[tl - 1]] >= v)
              --tl;
          }
          dq[tl++] = x;
        }
        const int ox = x - rad;
        if (ox >= 0 && ox < w) {
          while (tl > hd && dq[hd] < ox - rad)
            ++hd;
          out_r[ox] = row_in[dq[hd]];
        }
      }
    }
    for (int x = 0; x < w; ++x) {
      for (int y = 0; y < h; ++y)
        line_buf[y] = dst[size_t(y) * w + x];
      int hd = 0, tl = 0;
      for (int y = 0; y < h + rad; ++y) {
        if (y < h) {
          const uint8_t v = line_buf[y];
          if (is_max) {
            while (tl > hd && line_buf[dq[tl - 1]] <= v)
              --tl;
          } else {
            while (tl > hd && line_buf[dq[tl - 1]] >= v)
              --tl;
          }
          dq[tl++] = y;
        }
        const int oy = y - rad;
        if (oy >= 0 && oy < h) {
          while (tl > hd && dq[hd] < oy - rad)
            ++hd;
          dst[size_t(oy) * w + x] = line_buf[dq[hd]];
        }
      }
    }
  };

  const int R =
      (radius_override > 0) ? radius_override : clamp(min(w, h) / 36, 6, 15);
  box_extrema_2d_u8(p_lin, p_dil, R, true);
  box_extrema_2d_u8(p_dil, p_hi, max(2, R - 1), false);
  box_extrema_2d_u8(p_lin, p_ero, R, false);
  // Use out_u8 temporarily as p_lo (env_lo), then stream normalized output via 4-row ring_out!
  uint8_t *p_lo = out_u8;
  box_extrema_2d_u8(p_ero, p_lo, max(2, R - 1), true);

  for (size_t idx = 0; idx < N; ++idx) {
    const int span_cl = int(p_hi[idx]) - int(p_lo[idx]);
    const int span_rw = int(p_dil[idx]) - int(p_ero[idx]);
    if (span_cl < 12 && span_rw >= 4) {
      p_hi[idx] = p_dil[idx];
      p_lo[idx] = p_ero[idx];
    }
  }

  for (int y = 0; y < h; ++y) {
    if (y >= 4) {
      memcpy(out_u8 + size_t(y - 4) * w, ring_out + size_t((y - 4) & 3) * max_dim,
             size_t(w));
    }
    uint8_t *dst_row = ring_out + size_t(y & 3) * max_dim;
    const int y0 = max(0, y - 3), y1 = min(h - 1, y + 3);
    for (int x = 0; x < w; ++x) {
      const int x0 = max(0, x - 3), x1 = min(w - 1, x + 3);
      float lo = 0.25f * float(int(p_lo[size_t(y0) * w + x0]) +
                               int(p_lo[size_t(y0) * w + x1]) +
                               int(p_lo[size_t(y1) * w + x0]) +
                               int(p_lo[size_t(y1) * w + x1]));
      float hi = 0.25f * float(int(p_hi[size_t(y0) * w + x0]) +
                               int(p_hi[size_t(y0) * w + x1]) +
                               int(p_hi[size_t(y1) * w + x0]) +
                               int(p_hi[size_t(y1) * w + x1]));
      lo = min(lo, float(p_lo[size_t(y) * w + x]));
      hi = 0.65f * hi + 0.35f * float(p_hi[size_t(y) * w + x]);
      const float span = hi - lo;
      const float v = float(p_lin[size_t(y) * w + x]);
      float norm_v = 0.5f;
      if (span >= 3.4f) {
        norm_v = clamp((v - lo) / span, 0.0f, 1.0f);
      } else {
        norm_v = clamp(v * (1.0f / 224.0f), 0.0f, 1.0f);
      }
      dst_row[x] = uint8_t(clamp(lround(16.0f + 222.0f * norm_v), 0L, 255L));
    }
  }
  for (int y = max(0, h - 4); y < h; ++y) {
    memcpy(out_u8 + size_t(y) * w, ring_out + size_t(y & 3) * max_dim, size_t(w));
  }
  return true;
}

inline double sample_ink_pt(int profile, int id, double u, double v) noexcept {
  if (abs(u) > 0.5 || abs(v) > 0.5)
    return 1.0;
  return caracal_ink(profile, id, 0.0, u, v) > 0 ? 1.0 : 0.0;
}

inline double sample_ink_sub4(int profile, int id, double u, double v,
                              double eps) noexcept {
  return 0.25 * (sample_ink_pt(profile, id, u - eps, v - eps) +
                 sample_ink_pt(profile, id, u + eps, v - eps) +
                 sample_ink_pt(profile, id, u - eps, v + eps) +
                 sample_ink_pt(profile, id, u + eps, v + eps));
}

struct ShadowLineModel {
  double nx = 1.0, ny = 0.0, c = 0.0, width_u = 0.02, gain = 1.0;
};

struct ShadowSample {
  float X1, X2, T;
  uint8_t y_obs;
};

struct VerifySite {
  int16_t px, py;
  float pred_T, shadow_D;
  uint8_t y_obs;
};

// Raw-pixel Pre-Convolution Two-Region Shadow Fit + Conditional Rank Supermartingale
// Verifier (w_h * prod E_k >= 10^7 <=> log10_E >= 7.0 on >= 20 disjoint 8x8-block pairs).
CARACAL_NOINLINE inline bool verify_detection_fp02(
    const uint8_t *raw_gray, int w, int h, int stride, int profile, int id,
    const double corners[8], bool inverted, const PhotometricCalibration &cal,
    uint8_t *ws_data, size_t ws_bytes, double &out_vtc_bits,
    int n_cands_budget = 8) noexcept {
  if (!raw_gray || !ws_data || profile < 0 || profile >= CARACAL_SC2 || id < 0)
    return false;
  const uintptr_t raw_addr = reinterpret_cast<uintptr_t>(ws_data);
  const uintptr_t al = (raw_addr + 15u) & ~uintptr_t(15u);
  const size_t pad = size_t(al - raw_addr);
  const size_t need =
      pad + 256 * sizeof(ShadowSample) + 676 * sizeof(VerifySite) + 700;
  if (ws_bytes < need)
    return false;

  auto *samps = reinterpret_cast<ShadowSample *>(al);
  auto *sites = reinterpret_cast<VerifySite *>(samps + 256);
  auto *used = reinterpret_cast<uint8_t *>(sites + 676);

  Quad q;
  for (int i = 0; i < 4; ++i)
    q[i] = {corners[2 * i], corners[2 * i + 1]};
  const H Hb = fromQuad(q, 0.5);
  if (!isfinite(Hb.a) || !isfinite(Hb.c))
    return false;

  // Strictly interior payload coordinate half-width so outer border/quiet cropping
  // and payload-only FAR inversion never contaminate held-out codeword rank pairs!
  const double pay_half = (profile == CARACAL_FAR)       ? 0.315
                          : (profile == CARACAL_GRID)    ? 0.350
                          : (profile == CARACAL_ARRAY16) ? 0.440
                                                         : 0.275;
  const double payload_span_px =
      0.5 * ((Hb(pay_half, 0.0) - Hb(-pay_half, 0.0)).len() +
             (Hb(0.0, pay_half) - Hb(0.0, -pay_half)).len());
  if (!(payload_span_px >= 14.0))
    return false;

  int ns = 0;
  for (int iy = 0; iy < 16; ++iy) {
    const double X2 = -pay_half + (2.0 * pay_half * iy) / 15.0;
    for (int ix = 0; ix < 16; ++ix) {
      const double X1 = -pay_half + (2.0 * pay_half * ix) / 15.0;
      const P p = Hb(X1, X2);
      const int px = int(lround(p.x)), py = int(lround(p.y));
      if (px < 2 || py < 2 || px >= w - 2 || py >= h - 2)
        continue;
      double tv = sample_ink_sub4(profile, id, X1, X2, 0.004);
      if (inverted)
        tv = 1.0 - tv;
      samps[ns++] = {float(X1), float(X2), float(tv),
                     raw_gray[ptrdiff_t(py) * stride + px]};
    }
  }
  if (ns < 32)
    return false;

  auto to_lin = [&](uint8_t y) -> double {
    if (cal.right_cens[y])
      return double(cal.a_lut[y]) + 0.03;
    if (cal.left_cens[y])
      return double(cal.b_lut[y]) * 0.5;
    return 0.5 * (double(cal.a_lut[y]) + double(cal.b_lut[y]));
  };

  auto rss_for_shadow = [&](const ShadowLineModel &sh) -> double {
    double ATA00 = 1e-6, ATA01 = 0.0, ATA11 = 1e-6, ATb0 = 0.0, ATb1 = 0.0;
    const double inv_w = 1.0 / max(0.005, sh.width_u);
    for (int i = 0; i < ns; ++i) {
      const double D =
          (sh.gain >= 0.99)
              ? 1.0
              : norm_cdf((sh.nx * samps[i].X1 + sh.ny * samps[i].X2 - sh.c) *
                         inv_w);
      const double al = sh.gain + (1.0 - sh.gain) * D;
      const double alt = al * double(samps[i].T);
      const double z = to_lin(samps[i].y_obs);
      ATA00 += al * al;
      ATA01 += al * alt;
      ATA11 += alt * alt;
      ATb0 += al * z;
      ATb1 += alt * z;
    }
    const double det = ATA00 * ATA11 - ATA01 * ATA01;
    if (det <= 1e-10)
      return 1e18;
    const double b0 = max(0.0, (ATA11 * ATb0 - ATA01 * ATb1) / det);
    const double b1 = (ATA00 * ATb1 - ATA01 * ATb0) / det;
    if (b1 < 0.018)
      return 1e18;
    double rss = 0.0;
    for (int i = 0; i < ns; ++i) {
      const double D =
          (sh.gain >= 0.99)
              ? 1.0
              : norm_cdf((sh.nx * samps[i].X1 + sh.ny * samps[i].X2 - sh.c) *
                         inv_w);
      const double al = sh.gain + (1.0 - sh.gain) * D;
      const double e = to_lin(samps[i].y_obs) - (b0 * al + b1 * al * samps[i].T);
      rss += e * e;
    }
    return rss;
  };

  ShadowLineModel best_sh{};
  const double unif_rss = rss_for_shadow(best_sh);
  double best_rss = unif_rss;
  const double bic_pen = 3.5 * (unif_rss / max(16, ns));
  static constexpr double kGains[3] = {0.12, 0.28, 0.50};
  for (int ai = 0; ai < 12; ++ai) {
    const double ang = (pi * ai) / 12.0;
    const double nx = cos(ang), ny = sin(ang);
    for (int ci = -3; ci <= 3; ++ci) {
      const double c_off = 0.10 * ci;
      for (double g : kGains) {
        ShadowLineModel cand_sh{nx, ny, c_off, 0.022, g};
        const double rss = rss_for_shadow(cand_sh);
        if (rss + bic_pen < best_rss) {
          best_rss = rss;
          best_sh = cand_sh;
        }
      }
    }
  }

  int n_sites = 0;
  for (int iy = 0; iy < 26; ++iy) {
    const double X2 = -pay_half + (2.0 * pay_half * iy) / 25.0;
    for (int ix = 0; ix < 26; ++ix) {
      const double X1 = -pay_half + (2.0 * pay_half * ix) / 25.0;
      const P p = Hb(X1, X2);
      const int px = int(lround(p.x)), py = int(lround(p.y));
      if (px < 3 || py < 3 || px >= w - 3 || py >= h - 3)
        continue;
      const P px1 = Hb(X1 + 0.01, X2) - p;
      const P px2 = Hb(X1, X2 + 0.01) - p;
      const double du = clamp(0.0075 / max(0.25, px1.len()), 0.0015, 0.045);
      const double dv = clamp(0.0075 / max(0.25, px2.len()), 0.0015, 0.045);
      double T_avg = 0.40 * sample_ink_pt(profile, id, X1, X2) +
                     0.15 * sample_ink_pt(profile, id, X1 - du, X2) +
                     0.15 * sample_ink_pt(profile, id, X1 + du, X2) +
                     0.15 * sample_ink_pt(profile, id, X1, X2 - dv) +
                     0.15 * sample_ink_pt(profile, id, X1, X2 + dv);
      if (inverted)
        T_avg = 1.0 - T_avg;
      const double D_sh =
          (best_sh.gain >= 0.98)
              ? 1.0
              : norm_cdf((best_sh.nx * X1 + best_sh.ny * X2 - best_sh.c) /
                         max(0.005, best_sh.width_u));
      sites[n_sites++] = {int16_t(px), int16_t(py), float(T_avg), float(D_sh),
                          raw_gray[ptrdiff_t(py) * stride + px]};
    }
  }
  if (n_sites < 24)
    return false;
  memset(used, 0, size_t(n_sites));

  const bool strict_jpeg_blocks =
      (payload_span_px >= 48.0 || cal.jpeg_block_ratio > 1.22f);
  const int min_sep =
      strict_jpeg_blocks ? 9 : clamp(int(0.22 * payload_span_px), 4, 9);
  const int min_d2 = min_sep * min_sep;
  const int max_d2 = max(min_d2 + 64, min(56 * 56, int(0.85 * payload_span_px) *
                                                       int(0.85 * payload_span_px)));

  const double log10_pos = log10(0.94 / 0.52);
  const double log10_neg = log10(0.06 / 0.48);
  double log10_E = log10(1.0 / double(max(1, n_cands_budget)));
  int n_pairs = 0;

  for (int i = 0; i < n_sites && n_pairs < 96; ++i) {
    if (used[i] || sites[i].pred_T < 0.64f)
      continue;
    int best_j = -1;
    double best_sc = 1e18;
    for (int j = 0; j < n_sites; ++j) {
      if (used[j] || sites[j].pred_T > 0.36f)
        continue;
      if (best_sh.gain < 0.95) {
        const bool both_lit =
            (sites[i].shadow_D >= 0.85f && sites[j].shadow_D >= 0.85f);
        const bool both_dark =
            (sites[i].shadow_D <= 0.15f && sites[j].shadow_D <= 0.15f);
        if (!both_lit && !both_dark)
          continue;
      }
      const int dx = int(sites[i].px) - int(sites[j].px);
      const int dy = int(sites[i].py) - int(sites[j].py);
      const int d2 = dx * dx + dy * dy;
      if (d2 < min_d2 || d2 > max_d2)
        continue;
      if (strict_jpeg_blocks && (sites[i].px >> 3) == (sites[j].px >> 3) &&
          (sites[i].py >> 3) == (sites[j].py >> 3))
        continue;
      const double sc =
          double(d2) - 400.0 * double(sites[i].pred_T - sites[j].pred_T);
      if (sc < best_sc) {
        best_sc = sc;
        best_j = j;
      }
    }
    if (best_j < 0)
      continue;
    used[i] = 1;
    used[best_j] = 1;
    ++n_pairs;

    const int diff = int(sites[i].y_obs) - int(sites[best_j].y_obs);
    if (diff >= 2)
      log10_E += log10_pos;
    else if (diff <= -2)
      log10_E += log10_neg;
  }

  if (n_pairs >= 20 && log10_E >= 7.0) {
    out_vtc_bits = log10_E * 3.321928094887362;
    return true;
  }
  return false;
}

// Subpixel Visible-Transition Tobit-Linear SE(3) Pose Refiner (0 heap allocs).
CARACAL_NOINLINE inline bool refine_pose_visible_transitions_fp02(
    const caracal_config_t &cfg, const caracal_camera_t &cam_active,
    const caracal_pose_options_t &opt_active, caracal_workspace_t ws,
    const uint8_t *raw_gray, int w, int h, int stride,
    const PhotometricCalibration &cal, caracal_detection_t &det,
    bool from_stage1_rescue) noexcept {
  if (cfg.profile >= CARACAL_SC2 || !raw_gray || !ws.data)
    return det.pose_valid != 0;

  unsigned char *abase = geo::aligned(ws);
  const size_t pad = size_t(abase - static_cast<unsigned char *>(ws.data));
  constexpr size_t kMaxPts = 256;
  const size_t pts_bytes = ((kMaxPts * sizeof(caracal_point_t)) + 63u) & ~size_t(63u);
  if (ws.bytes <= pad + pts_bytes + caracal_calibration_workspace_size(1))
    return det.pose_valid != 0;

  auto *pts = reinterpret_cast<caracal_point_t *>(abase);
  caracal_workspace_t sub_ws{abase + pts_bytes, ws.bytes - pad - pts_bytes};

  const H Hb{det.board_h[0], det.board_h[1], det.board_h[2], det.board_h[3],
             det.board_h[4], det.board_h[5], det.board_h[6], det.board_h[7]};
  auto map_pt = [&](double u, double v) -> P {
    P p = Hb(u, v);
    if (!cam_active.model)
      return p;
    return geo::project(
        cam_active,
        {(p.x - cam_active.cx) / cam_active.fx,
         (p.y - cam_active.cy) / cam_active.fy});
  };

  const double approx_span_px = ((map_pt(0.25, 0.0) - map_pt(-0.25, 0.0)).len() +
                                 (map_pt(0.0, 0.25) - map_pt(0.0, -0.25)).len());
  const bool use_coarse_M =
      (cfg.profile == CARACAL_M1) ||
      (cfg.profile == CARACAL_M3 && (approx_span_px / 66.0 < 3.6));
  const int gridN = (cfg.profile == CARACAL_FAR)       ? 12
                    : (cfg.profile == CARACAL_GRID)    ? 11
                    : (cfg.profile == CARACAL_ARRAY16) ? 16
                    : (use_coarse_M ? 11 : 66);
  const double cell_u = 1.0 / double(gridN);

  auto to_lin = [&](uint8_t y) -> double {
    if (cal.right_cens[y])
      return min(1.08, double(cal.a_lut[y]) + 0.025);
    if (cal.left_cens[y])
      return max(0.0, double(cal.b_lut[y]) * 0.5);
    return 0.5 * (double(cal.a_lut[y]) + double(cal.b_lut[y]));
  };

  auto sample_lin = [&](double px, double py) -> double {
    if (px < 1.0 || py < 1.0 || px >= w - 2.0 || py >= h - 2.0)
      return -1.0;
    const int ix = int(px), iy = int(py);
    const double fx = px - ix, fy = py - iy;
    const uint8_t *r0 = raw_gray + ptrdiff_t(iy) * stride + ix;
    const uint8_t *r1 = r0 + stride;
    return (1.0 - fy) * ((1.0 - fx) * to_lin(r0[0]) + fx * to_lin(r0[1])) +
           fy * ((1.0 - fx) * to_lin(r1[0]) + fx * to_lin(r1[1]));
  };

  int n_pts = 0;
  const int stride_cell = (gridN > 24) ? 3 : 1;
  const bool odd11 = (gridN == 11);
  const double half_off = odd11 ? 0.5 : 0.0;
  const int ix_end = odd11 ? (gridN - 1) : gridN;
  const int prof = int(cfg.profile);

  for (int iy = 1; iy < ix_end && n_pts < int(kMaxPts); iy += stride_cell) {
    const double Y = -0.5 + (iy + half_off) * cell_u;
    for (int ix = 1; ix < ix_end && n_pts < int(kMaxPts); ix += stride_cell) {
      const double X = -0.5 + (ix + half_off) * cell_u;
      const double eps = 0.22 * cell_u;
      const double t00 = sample_ink_pt(prof, det.id, X - eps, Y - eps);
      const double t10 = sample_ink_pt(prof, det.id, X + eps, Y - eps);
      const double t01 = sample_ink_pt(prof, det.id, X - eps, Y + eps);
      const double t11 = sample_ink_pt(prof, det.id, X + eps, Y + eps);
      const double dx_t = 0.5 * ((t10 - t00) + (t11 - t01));
      const double dy_t = 0.5 * ((t01 - t00) + (t11 - t10));
      const double sad_t = (t00 + t11) - (t10 + t01);
      if (!(abs(dx_t) > 0.45 || abs(sad_t) > 0.85) ||
          !(abs(dy_t) > 0.45 || abs(sad_t) > 0.85))
        continue;

      const P p0 = map_pt(X, Y);
      const P ax = map_pt(X + cell_u, Y) - p0;
      const P ay = map_pt(X, Y + cell_u) - p0;
      if (ax.len() < 3.2 || ay.len() < 3.2)
        continue;
      if (p0.x < 6.0 || p0.y < 6.0 || p0.x >= w - 7.0 || p0.y >= h - 7.0)
        continue;

      double best_du = 0.0, best_dv = 0.0;
      for (int it = 0; it < 2; ++it) {
        double JTJ00 = 1e-4, JTJ01 = 0.0, JTJ11 = 1e-4, JTr0 = 0.0, JTr1 = 0.0;
        double z_vals[9], t_vals[9];
        double zm = 0.0, tm = 0.0;
        bool oob = false;
        int k = 0;
        for (int sy = -1; sy <= 1; ++sy) {
          for (int sx = -1; sx <= 1; ++sx) {
            const double su = sx * 0.22, sv = sy * 0.22;
            const P sp = p0 + ax * (best_du + su) + ay * (best_dv + sv);
            const double zv = sample_lin(sp.x, sp.y);
            if (zv < 0.0) {
              oob = true;
              break;
            }
            double tv = sample_ink_sub4(prof, det.id, X + su * cell_u,
                                        Y + sv * cell_u, 0.03 * cell_u);
            if (det.inverted)
              tv = 1.0 - tv;
            z_vals[k] = zv;
            t_vals[k] = tv;
            zm += zv;
            tm += tv;
            ++k;
          }
          if (oob)
            break;
        }
        if (oob) {
          best_du = 99.0;
          break;
        }
        zm /= 9.0;
        tm /= 9.0;
        double stt = 0.0, stz = 0.0;
        for (int q = 0; q < 9; ++q) {
          stt += (t_vals[q] - tm) * (t_vals[q] - tm);
          stz += (t_vals[q] - tm) * (z_vals[q] - zm);
        }
        const double gain = stz / max(1e-4, stt);
        if (gain < 0.035) {
          best_du = 99.0;
          break;
        }
        for (int sy = -1; sy <= 1; ++sy) {
          for (int sx = -1; sx <= 1; ++sx) {
            const int q = (sy + 1) * 3 + (sx + 1);
            const double su = sx * 0.22, sv = sy * 0.22;
            const P sp = p0 + ax * (best_du + su) + ay * (best_dv + sv);
            constexpr double h_step = 0.06;
            const double z_p1 = sample_lin(sp.x + ax.x * h_step, sp.y + ax.y * h_step);
            const double z_m1 = sample_lin(sp.x - ax.x * h_step, sp.y - ax.y * h_step);
            const double z_p2 = sample_lin(sp.x + ay.x * h_step, sp.y + ay.y * h_step);
            const double z_m2 = sample_lin(sp.x - ay.x * h_step, sp.y - ay.y * h_step);
            if (min({z_p1, z_m1, z_p2, z_m2}) < 0.0)
              continue;
            const double ju = (z_p1 - z_m1) / (2.0 * h_step);
            const double jv = (z_p2 - z_m2) / (2.0 * h_step);
            const double err = (zm + gain * (t_vals[q] - tm)) - z_vals[q];
            JTJ00 += ju * ju;
            JTJ01 += ju * jv;
            JTJ11 += jv * jv;
            JTr0 += ju * err;
            JTr1 += jv * err;
          }
        }
        const double det2 = JTJ00 * JTJ11 - JTJ01 * JTJ01;
        if (det2 <= 1e-7) {
          best_du = 99.0;
          break;
        }
        const double ddu = (JTJ11 * JTr0 - JTJ01 * JTr1) / det2;
        const double ddv = (JTJ00 * JTr1 - JTJ01 * JTr0) / det2;
        best_du = clamp(best_du + 0.65 * ddu, -0.24, 0.24);
        best_dv = clamp(best_dv + 0.65 * ddv, -0.24, 0.24);
      }
      if (abs(best_du) >= 0.235 || abs(best_dv) >= 0.235)
        continue;
      const P pf = p0 + ax * best_du + ay * best_dv;
      pts[n_pts++] = {(det.mirrored ? -X : X) * cfg.side_m, Y * cfg.side_m,
                      pf.x, pf.y};
    }
  }

  const int min_req = from_stage1_rescue ? 5 : 12;
  if (n_pts < min_req)
    return det.pose_valid != 0;

  caracal_view_t view{pts, n_pts};
  caracal_pose_t pose_out{};
  if (caracal_estimate_pose(&cam_active, sub_ws, view, &opt_active,
                            &pose_out) == CARACAL_OK) {
    if (!det.pose_valid ||
        (from_stage1_rescue && pose_out.reproj_err_px <= 0.65 &&
         pose_out.reproj_err_px < det.reproj_err_px)) {
      det.pose_valid = 1;
      det.covariance_valid = pose_out.covariance_valid;
      det.pose_ambiguity = pose_out.pose_ambiguity;
      det.reproj_err_px = pose_out.reproj_err_px;
      copy_n(pose_out.pose.rotation, 9, det.rotation);
      copy_n(pose_out.pose.translation, 3, det.translation);
      copy_n(pose_out.pose_cov, 36, det.pose_cov);
      return true;
    }
  }
  return det.pose_valid != 0;
}

} // namespace caracal::fp02
