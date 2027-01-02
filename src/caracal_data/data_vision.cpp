#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif

#include "data_internal.hpp"
#include "../caracal/fwht.hpp"
#include <string.h>

namespace caracal::data {
namespace {

using namespace math;

// The caller supplies a valid 2x2 footprint with top-left pixel (i, j).
inline double interpolate_f32(const float *img, int w, int i, int j,
                              double u, double v) noexcept {
  const double a = u - i, b = v - j;
  const float *p = img + static_cast<ptrdiff_t>(j) * w + i;
  const double r0 = p[0] + a * (static_cast<double>(p[1]) - p[0]);
  const double r1 = p[w] + a * (static_cast<double>(p[w + 1]) - p[w]);
  return r0 + b * (r1 - r0);
}

inline bool sample_bilinear_f32(
    const float *img, int w, int h, double u, double v, double &out) noexcept {
  if (!(u >= 0.0 && u <= static_cast<double>(w - 1) &&
        v >= 0.0 && v <= static_cast<double>(h - 1))) {
    return false;
  }
  int i = static_cast<int>(u), j = static_cast<int>(v);
  if (i >= w - 1) i = w - 2;
  if (j >= h - 1) j = h - 2;
  out = interpolate_f32(img, w, i, j, u, v);
  return true;
}

inline bool sample_bilinear_u8_strided(
    const uint8_t *img, int w, int h, int stride, double u, double v, double &out) noexcept {
  if (!(u >= 0.0 && u <= static_cast<double>(w - 1) &&
        v >= 0.0 && v <= static_cast<double>(h - 1))) {
    return false;
  }
  int i = static_cast<int>(u), j = static_cast<int>(v);
  if (i >= w - 1) i = w - 2;
  if (j >= h - 1) j = h - 2;
  const double a = u - i, b = v - j;
  const uint8_t *p0 = img + static_cast<ptrdiff_t>(j) * stride + i;
  const uint8_t *p1 = p0 + stride;
  const double r0 = p0[0] + a * (static_cast<double>(p0[1]) - p0[0]);
  const double r1 = p1[0] + a * (static_cast<double>(p1[1]) - p1[0]);
  out = r0 + b * (r1 - r0);
  return true;
}

struct Line2D {
  double a, b, c;
  int    inliers;
  double score;
};

inline bool intersect_lines(const Line2D &l1, const Line2D &l2, double pt[2]) noexcept {
  const double det = l1.a * l2.b - l2.a * l1.b;
  if (absd(det) < 1e-7) return false;
  pt[0] = (l1.b * l2.c - l2.b * l1.c) / det;
  pt[1] = (l2.a * l1.c - l1.a * l2.c) / det;
  return true;
}

inline bool complete_square_from_3_sides(
    const Line2D &l_prev, const Line2D &l_mid, const Line2D &l_next,
    double cx_tag, double cy_tag, double fx, double fy, double cx, double cy,
    double quad_out[4][2]) noexcept {
  double c1[2], c2[2];
  if (!intersect_lines(l_prev, l_mid, c1) || !intersect_lines(l_mid, l_next, c2)) return false;

  const Vec3 N_prev = unit3(Vec3{l_prev.a * fx, l_prev.b * fy, l_prev.a * cx + l_prev.b * cy + l_prev.c});
  const Vec3 N_mid  = unit3(Vec3{l_mid.a  * fx, l_mid.b  * fy, l_mid.a  * cx + l_mid.b  * cy + l_mid.c});
  const Vec3 N_next = unit3(Vec3{l_next.a * fx, l_next.b * fy, l_next.a * cx + l_next.b * cy + l_next.c});

  Vec3 d_par = N_prev.cross(N_next);
  if (d_par.sq() < 1e-10) return false;
  d_par = unit3(d_par);

  const Vec3 u1{(c1[0] - cx) / fx, (c1[1] - cy) / fy, 1.0};
  const Vec3 u2{(c2[0] - cx) / fx, (c2[1] - cy) / fy, 1.0};

  Vec3 d_mid_raw = d_par.cross(N_mid);
  Vec3 d_mid;
  double z2 = 1.0, L = 0.0;
  if (d_mid_raw.norm() > 0.035) {
    d_mid = unit3(d_mid_raw);
    if ((u2 - u1).dot(d_mid) < 0.0) d_mid = d_mid * -1.0;
    const Vec3 a = u1.cross(d_mid);
    const Vec3 b = u2.cross(d_mid);
    const double b2 = b.sq();
    if (b2 < 1e-10) return false;
    z2 = a.dot(b) / b2;
    if (z2 < 0.35 || z2 > 2.85) return false;
    L = (u2 * z2 - u1).dot(d_mid);
  } else {
    const Vec3 diff = u2 - u1;
    L = diff.norm();
    if (L < 1e-5) return false;
    d_mid = diff * (1.0 / L);
  }
  if (L <= 0.02 || L > 2.5) return false;

  const Vec3 u_cen{(cx_tag - cx) / fx, (cy_tag - cy) / fy, 1.0};
  const Vec3 mid_edge = (u1 + u2 * z2) * 0.5;
  const double z_mid = mid_edge.z;
  if ((u_cen * z_mid - mid_edge).dot(d_par) < 0.0) d_par = d_par * -1.0;

  const Vec3 P1 = u1;
  const Vec3 P2 = u2 * z2;
  const Vec3 P0 = P1 + d_par * L;
  const Vec3 P3 = P2 + d_par * L;
  if (P0.z <= 0.1 || P3.z <= 0.1) return false;

  quad_out[0][0] = fx * (P0.x / P0.z) + cx; quad_out[0][1] = fy * (P0.y / P0.z) + cy;
  quad_out[1][0] = c1[0];                   quad_out[1][1] = c1[1];
  quad_out[2][0] = c2[0];                   quad_out[2][1] = c2[1];
  quad_out[3][0] = fx * (P3.x / P3.z) + cx; quad_out[3][1] = fy * (P3.y / P3.z) + cy;
  return true;
}

inline double quad_squareness_error(
    const double q[4][2], double fx, double fy, double cx, double cy) noexcept {
  double area2 = 0.0;
  for (int i = 0; i < 4; ++i) {
    const int j = (i + 1) & 3;
    area2 += q[i][0] * q[j][1] - q[j][0] * q[i][1];
  }
  if (area2 < 900.0) return 1e9;

  double H[9];
  if (!unit_square_to_quad_homography(q, H)) return 1e9;
  const Vec3 c0{(H[0] - cx * H[6]) / fx, (H[3] - cy * H[6]) / fy, H[6]};
  const Vec3 c1{(H[1] - cx * H[7]) / fx, (H[4] - cy * H[7]) / fy, H[7]};
  const double n0 = c0.norm(), n1 = c1.norm();
  if (n0 < 1e-6 || n1 < 1e-6) return 1e9;
  const double ratio = (n0 > n1) ? (n0 / n1) : (n1 / n0);
  const double cos_ang = absd(c0.dot(c1)) / (n0 * n1);
  return (ratio - 1.0) + 1.5 * cos_ang;
}

struct LockHypothesis {
  double   score;
  uint32_t size_id;
  uint8_t  rot_g;
  uint8_t  mask_id;
  double   H_frame[9];
};

__attribute__((noinline)) LockHypothesis score_quad_sizes_and_orient(
    const float *sm_img, int w, int h,
    const double q_in[4][2]) noexcept {
  LockHypothesis best{-1e30, CARACAL_DATA_16B, 0u, 0u, {}};

  double q[4][2];
  double area2 = 0.0;
  for (int i = 0; i < 4; ++i) {
    const int j = (i + 1) & 3;
    area2 += q_in[i][0] * q_in[j][1] - q_in[j][0] * q_in[i][1];
  }
  if (area2 >= 0.0) {
    for (int i = 0; i < 4; ++i) { q[i][0] = q_in[i][0]; q[i][1] = q_in[i][1]; }
  } else {
    q[0][0] = q_in[0][0]; q[0][1] = q_in[0][1];
    q[1][0] = q_in[3][0]; q[1][1] = q_in[3][1];
    q[2][0] = q_in[2][0]; q[2][1] = q_in[2][1];
    q[3][0] = q_in[1][0]; q[3][1] = q_in[1][1];
  }

  for (int rot = 0; rot < 4; ++rot) {
    double qr[4][2];
    for (int i = 0; i < 4; ++i) {
      qr[i][0] = q[(i + rot) & 3][0];
      qr[i][1] = q[(i + rot) & 3][1];
    }
    double H[9];
    if (!unit_square_to_quad_homography(qr, H)) continue;

    const uint32_t sizes[3] = {CARACAL_DATA_16B, CARACAL_DATA_32B, CARACAL_DATA_64B};
    for (int vi = 0; vi < 3; ++vi) {
      const DataSizeSpec &sp = get_data_spec(sizes[vi]);
      const int S = sp.active_side;
      const double invF = 1.0 / static_cast<double>(sp.frame_side);

      auto sample_cell = [&](double gx, double gy, double &val) noexcept -> bool {
        const double ux = (gx + 1.0) * invF;
        const double uy = (gy + 1.0) * invF;
        const double den = H[6] * ux + H[7] * uy + H[8];
        if (!(den > 1e-7)) return false;
        return sample_bilinear_f32(sm_img, w, h,
                                   (H[0] * ux + H[1] * uy + H[2]) / den,
                                   (H[3] * ux + H[4] * uy + H[5]) / den, val);
      };

      double sum_w = 0.0, sum_b = 0.0;
      int cnt_w = 0, cnt_b = 0;
      auto accum_ring = [&](double qz_ceil) noexcept {
        sum_w = 0.0; sum_b = 0.0;
        cnt_w = 0;   cnt_b = 0;
        for (int k = 0; k < S; k += 2) {
          double v_qz = 0.0, v_fr = 0.0;
          if (sample_cell(k + 0.5, -1.6, v_qz) && v_qz < qz_ceil) { sum_w += v_qz; ++cnt_w; }
          if (sample_cell(k + 0.5, -0.5, v_fr) && v_fr < 246.0)   { sum_b += v_fr; ++cnt_b; }
          if (sample_cell(k + 0.5, S + 1.6, v_qz) && v_qz < qz_ceil) { sum_w += v_qz; ++cnt_w; }
          if (sample_cell(k + 0.5, S + 0.5, v_fr) && v_fr < 246.0)   { sum_b += v_fr; ++cnt_b; }
        }
      };
      accum_ring(246.0);
      bool full_range_paper = false;
      if (cnt_w < 4) {
        accum_ring(256.0);
        full_range_paper = (cnt_w >= 4);
      }
      if (cnt_w < 4 || cnt_b < 4) continue;
      const double lw = sum_w / cnt_w, lb = sum_b / cnt_b;
      const double span = lw - lb;
      if (span < 14.0) continue;
      const double mid = 0.5 * (lw + lb);
      const double inv_half = 2.0 / span;
      const double lum_ceil = full_range_paper ? 256.0 : 248.0;

      double p_score = 0.0;
      int p_valid = 0;
      for (int p = 0; p < sp.num_pilots; ++p) {
        const int cell = sp.pilot_cells[p];
        double lum = 0.0;
        if (!sample_cell((cell % S) + 0.5, (cell / S) + 0.5, lum)) continue;
        if (lum >= lum_ceil) continue;
        const double z = clampd((lum - mid) * inv_half, -1.5, 1.5);
        p_score += sp.pilot_ink[p] ? -z : +z;
        ++p_valid;
      }
      if (p_valid < sp.num_pilots / 3) continue;

      int16_t fmt_soft[16] = {};
      for (int f = 0; f < 16; ++f) {
        const int cell = sp.format_cells[f];
        double lum = 0.0;
        if (sample_cell((cell % S) + 0.5, (cell / S) + 0.5, lum) && lum < lum_ceil) {
          fmt_soft[f] = static_cast<int16_t>(round_i32(clampd((lum - mid) * inv_half * 64.0, -96.0, 96.0)));
        }
      }
      uint8_t mask_id = 0u;
      const int fmt_corr = decode_format_rm14_for_size(sizes[vi], fmt_soft, mask_id);
      const double norm_pilot = p_score / static_cast<double>(sp.num_pilots);
      const double norm_fmt   = static_cast<double>(fmt_corr) / (16.0 * 64.0);
      const double total_sc   = norm_pilot + 0.55 * norm_fmt;

      if (total_sc > best.score) {
        best.score   = total_sc;
        best.size_id = sizes[vi];
        best.rot_g   = static_cast<uint8_t>(rot);
        best.mask_id = mask_id;
        for (int q_i = 0; q_i < 9; ++q_i) best.H_frame[q_i] = H[q_i];
      }
    }
  }
  return best;
}

__attribute__((noinline)) void polish_homography_subpixel(
    const uint8_t *raw_img, const float *sm_img, int w, int h, int stride,
    const DataSizeSpec &sp, double H[9]) noexcept {
  const int S = sp.active_side;
  const double invF = 1.0 / static_cast<double>(sp.frame_side);

  struct StepEdge { double ux, uy, dux, duy; };
  StepEdge edges[192];
  int ne = 0;

  for (int k = 0; k < S && ne + 4 <= 192; k += (S > 26 ? 2 : 1)) {
    edges[ne++] = {(k + 1.5) * invF, 0.0, 0.0, -invF};
    edges[ne++] = {(k + 1.5) * invF, 1.0, 0.0, +invF};
    edges[ne++] = {0.0, (k + 1.5) * invF, -invF, 0.0};
    edges[ne++] = {1.0, (k + 1.5) * invF, +invF, 0.0};
  }
  for (int p = 0; p < sp.num_pilots && ne + 2 <= 192; ++p) {
    const int c = sp.pilot_cells[p];
    const int x = c % S, y = c / S;
    const uint8_t ink = sp.pilot_ink[p];
    if (x + 1 < S) {
      const uint8_t rrole = sp.role[y * S + (x + 1)];
      if ((rrole == kRolePilot0 || rrole == kRolePilot1) && ((rrole == kRolePilot1) != (ink != 0))) {
        const double sgn = ink ? +1.0 : -1.0;
        edges[ne++] = {(x + 2.0) * invF, (y + 1.5) * invF, sgn * invF, 0.0};
      }
    }
    if (y + 1 < S) {
      const uint8_t drole = sp.role[(y + 1) * S + x];
      if ((drole == kRolePilot0 || drole == kRolePilot1) && ((drole == kRolePilot1) != (ink != 0))) {
        const double sgn = ink ? +1.0 : -1.0;
        edges[ne++] = {(x + 1.5) * invF, (y + 2.0) * invF, 0.0, sgn * invF};
      }
    }
  }

  for (int iter = 0; iter < 3; ++iter) {
    const bool use_raw = (iter >= 1);
    double M[8][9] = {};
    for (int d = 0; d < 8; ++d) M[d][d] = 1e-3;
    int good = 0;

    for (int e = 0; e < ne; ++e) {
      const double ux = edges[e].ux, uy = edges[e].uy;
      const double den = H[6] * ux + H[7] * uy + H[8];
      if (!(den > 1e-6)) continue;
      const double inv_d = 1.0 / den;
      const double px = (H[0] * ux + H[1] * uy + H[2]) * inv_d;
      const double py = (H[3] * ux + H[4] * uy + H[5]) * inv_d;

      const double step_m = (iter == 0) ? 0.46 : 0.38;
      const double ux_hi = ux + step_m * edges[e].dux, uy_hi = uy + step_m * edges[e].duy;
      const double ux_lo = ux - step_m * edges[e].dux, uy_lo = uy - step_m * edges[e].duy;
      const double d_hi = H[6] * ux_hi + H[7] * uy_hi + H[8];
      const double d_lo = H[6] * ux_lo + H[7] * uy_lo + H[8];
      if (!(d_hi > 1e-6 && d_lo > 1e-6)) continue;
      const double px_hi = (H[0] * ux_hi + H[1] * uy_hi + H[2]) / d_hi;
      const double py_hi = (H[3] * ux_hi + H[4] * uy_hi + H[5]) / d_hi;
      const double px_lo = (H[0] * ux_lo + H[1] * uy_lo + H[2]) / d_lo;
      const double py_lo = (H[3] * ux_lo + H[4] * uy_lo + H[5]) / d_lo;

      double mid = 0.0, light = 0.0, dark = 0.0;
      bool ok = false;
      if (use_raw) {
        ok = sample_bilinear_u8_strided(raw_img, w, h, stride, px, py, mid) &&
             sample_bilinear_u8_strided(raw_img, w, h, stride, px_hi, py_hi, light) &&
             sample_bilinear_u8_strided(raw_img, w, h, stride, px_lo, py_lo, dark);
      } else {
        ok = sample_bilinear_f32(sm_img, w, h, px, py, mid) &&
             sample_bilinear_f32(sm_img, w, h, px_hi, py_hi, light) &&
             sample_bilinear_f32(sm_img, w, h, px_lo, py_lo, dark);
      }
      if (!ok) continue;
      if (dark >= 246.0 && light >= 246.0) continue;
      const double contrast = light - dark;
      if (contrast < 24.0) continue;

      const double vx = px_hi - px_lo, vy = py_hi - py_lo;
      const double vlen = sqrtd(vx * vx + vy * vy);
      if (vlen < 0.5) continue;
      const double nx = vx / vlen, ny = vy / vlen;

      const double local_mid = 0.5 * (dark + light);
      // Sharp, high-pitch edges saturate the contrast estimate. Bound the
      // update so the fit cannot oscillate across a narrow pixel transition.
      const double scale = clampd(0.85 * vlen, 0.0, 3.0);
      const double disp_px = clampd(((local_mid - mid) / contrast) * scale, -0.45 * vlen, 0.45 * vlen);
      const double wt = clampd((contrast - 24.0) / 60.0, 0.05, 1.0) / (1.0 + disp_px * disp_px);

      const double J[8] = {
        nx * px, nx * py, nx,
        ny * px, ny * py, ny,
        -(nx * px + ny * py) * px,
        -(nx * px + ny * py) * py
      };
      for (int r = 0; r < 8; ++r) {
        const double wr = wt * J[r];
        for (int c = 0; c < 8; ++c) M[r][c] += wr * J[c];
        M[r][8] += wr * disp_px;
      }
      ++good;
    }
    if (good < 12) break;
    double d[8];
    if (!solve_linear<8>(M, d)) break;
    const double Upd[9] = {
      1.0 + d[0], d[1],       d[2],
      d[3],       1.0 + d[4], d[5],
      d[6],       d[7],       1.0
    };
    double Hn[9];
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        Hn[3 * r + c] = Upd[3 * r + 0] * H[0 + c] + Upd[3 * r + 1] * H[3 + c] + Upd[3 * r + 2] * H[6 + c];
      }
    }
    if (absd(Hn[8]) > 1e-9) {
      const double inv8 = 1.0 / Hn[8];
      for (int i = 0; i < 9; ++i) H[i] = Hn[i] * inv8;
    }
  }
}

__attribute__((noinline)) bool smooth_and_find_centroid(
    const uint8_t *gray_img,
    int width,
    int height,
    int stride,
    float *sm_buf,
    float *lo_buf,
    DataFixedWorkspace &fws,
    caracal_backend_t active_be,
    float &out_q_dark,
    float &out_g_span,
    float &out_g_mid,
    double &out_cx_tag,
    double &out_cy_tag) noexcept {
  const int lw = width >> 2, lh = height >> 2;
  const int all_cnt = lw * lh;
  if (all_cnt < 32) return false;

  [[maybe_unused]] const caracal_backend_t be =
      (active_be == CARACAL_AUTO) ? caracal_active_backend(CARACAL_AUTO) : active_be;
  using BlurBoxFn = void (*)(const uint8_t *, int, int, int, float *, float *) noexcept;
  using StripExtremaFn = void (*)(const float *, int, int, uint32_t, float *, float *, float *, float *) noexcept;
  BlurBoxFn blur_box_fn = nullptr;
  StripExtremaFn strip_fn = nullptr;
#if defined(__x86_64__)
  if (be == CARACAL_AVX512BW) {
    blur_box_fn = &caracal::data_blur_and_box_avx512;
    strip_fn    = &caracal::data_strip_extrema_avx512;
  } else if (be == CARACAL_AVX2) {
    blur_box_fn = &caracal::data_blur_and_box_avx2;
    strip_fn    = &caracal::data_strip_extrema_avx2;
  }
#elif defined(__i386__)
  if (be == CARACAL_AVX2) {
    blur_box_fn = &caracal::data_blur_and_box_avx2;
    strip_fn    = &caracal::data_strip_extrema_avx2;
  }
#elif defined(__aarch64__) && !defined(CARACAL_TEST_LANES)
  if (be == CARACAL_NEON) {
    blur_box_fn = &caracal::data_blur_and_box_neon;
    strip_fn    = &caracal::data_strip_extrema_neon;
  }
#elif defined(CARACAL_WASM_SIMD128_ENABLED) && !defined(CARACAL_TEST_LANES)
  if (be == CARACAL_WASM_SIMD128) {
    blur_box_fn = &caracal::data_blur_and_box_wasm_simd128;
    strip_fn    = &caracal::data_strip_extrema_wasm_simd128;
  }
#endif

  int hist_all[256] = {};

  if (blur_box_fn) {
    blur_box_fn(gray_img, width, height, stride, sm_buf, lo_buf);
    for (int idx = 0; idx < all_cnt; ++idx) {
      const int bi = clampi(round_i32(lo_buf[idx]), 0, 255);
      ++hist_all[bi];
    }
  } else {
    for (int y = 0; y < height; ++y) {
      const uint8_t *r0 = gray_img + static_cast<ptrdiff_t>(y > 0 ? y - 1 : 0) * stride;
      const uint8_t *r1 = gray_img + static_cast<ptrdiff_t>(y) * stride;
      const uint8_t *r2 = gray_img + static_cast<ptrdiff_t>(y + 1 < height ? y + 1 : height - 1) * stride;
      float *dst = sm_buf + static_cast<ptrdiff_t>(y) * width;
      dst[0] = static_cast<float>(r1[0]);
      for (int x = 1; x < width - 1; ++x) {
        const int s0 = int(r0[x - 1]) + 2 * int(r0[x]) + int(r0[x + 1]);
        const int s1 = int(r1[x - 1]) + 2 * int(r1[x]) + int(r1[x + 1]);
        const int s2 = int(r2[x - 1]) + 2 * int(r2[x]) + int(r2[x + 1]);
        dst[x] = static_cast<float>(s0 + 2 * s1 + s2) * 0.0625f;
      }
      dst[width - 1] = static_cast<float>(r1[width - 1]);
    }
    for (int ly = 0; ly < lh; ++ly) {
      for (int lx = 0; lx < lw; ++lx) {
        float acc = 0.0f;
        for (int dy = 0; dy < 4; ++dy) {
          const float *row = sm_buf + static_cast<ptrdiff_t>(4 * ly + dy) * width + 4 * lx;
          acc += row[0] + row[1] + row[2] + row[3];
        }
        const float v = acc * 0.0625f;
        lo_buf[ly * lw + lx] = v;
        const int bi = clampi(round_i32(v), 0, 255);
        ++hist_all[bi];
      }
    }
  }

  // The interior histogram is exactly bins [2, 248) of the full one.
  // Its ranks are positive for 32 or more samples, so they stop before
  // bin 248. Full-range ranks may be zero and must start at bin 0.
  int hist_cnt = all_cnt - hist_all[0] - hist_all[1];
  for (int b = 248; b < 256; ++b) hist_cnt -= hist_all[b];
  auto quant_of = [&](int total, int pct, int start = 0) noexcept -> float {
    const int target = (total * pct) / 100;
    int acc = 0;
    for (int b = start; b < 256; ++b) {
      acc += hist_all[b];
      if (acc >= target) return static_cast<float>(b);
    }
    return 190.0f;
  };
  float q_dark = 0.0f, q_paper = 0.0f;
  const float paper = quant_of(all_cnt, 78);
  const bool full_range = paper >= 248.0f;
  if (!full_range && hist_cnt >= 32) {
    q_dark  = quant_of(hist_cnt, 8, 2);
    q_paper = quant_of(hist_cnt, 78, 2);
  }
  if (full_range || (q_paper - q_dark) < 18.0f) {
    q_dark  = quant_of(all_cnt, 8);
    q_paper = paper;
    if ((q_paper - q_dark) < 18.0f) {
      q_dark  = quant_of(all_cnt, 2);
      q_paper = quant_of(all_cnt, 98);
    }
  }
  const float g_span = q_paper - q_dark;
  if (g_span < 18.0f) return false;

  const float v_ceil = (q_paper >= 246.0f) ? 256.0f : 246.0f;
  double sum_wx = 0.0, sum_wy = 0.0, sum_w = 0.0;
  for (int pass = 0; pass < 2; ++pass) {
    const float ceil_p = (pass == 0) ? v_ceil : 256.0f;
    if (strip_fn) {
      const uint32_t ceil_bits = __builtin_bit_cast(uint32_t, ceil_p);
      float *vmin_ws = fws.ext_luma;
      float *vmax_ws = fws.ext_max;
      float *mn5_ws  = fws.ext_luma + 256;
      float *mx5_ws  = fws.ext_max + 256;
      for (int ly = 2; ly < lh - 2; ++ly) {
        for (int left = 2; left < lw - 2; left += 128) {
          const int count = (lw - 2 - left < 128) ? (lw - 2 - left) : 128;
          strip_fn(lo_buf + (ly - 2) * lw + (left - 2), lw, count, ceil_bits,
                   vmin_ws, vmax_ws, mn5_ws, mx5_ws);
          for (int i = 0; i < count; ++i) {
            const float mn5 = mn5_ws[i], mx5 = mx5_ws[i];
            if (mx5 >= mn5 && mn5 < q_paper - 0.34f * g_span && (mx5 - mn5) > 0.28f * g_span) {
              const int lx = left + i;
              const double wt = static_cast<double>(mx5 - mn5);
              sum_wx += wt * (4.0 * lx + 2.0);
              sum_wy += wt * (4.0 * ly + 2.0);
              sum_w  += wt;
            }
          }
        }
      }
    } else {
      for (int ly = 2; ly < lh - 2; ++ly) {
        // Vertical extrema include the two-pixel halo on both sides of each strip.
        for (int left = 2; left < lw - 2; left += 128) {
          const int count = (lw - 2 - left < 128) ? (lw - 2 - left) : 128;
          alignas(64) float vmin[132], vmax[132];
          for (int i = 0; i < count + 4; ++i) {
            float mn = 255.0f, mx = 0.0f;
            for (int dy = -2; dy <= 2; ++dy) {
              const float v = lo_buf[(ly + dy) * lw + left - 2 + i];
              mn = (v < ceil_p && v < mn) ? v : mn;
              mx = (v < ceil_p && v > mx) ? v : mx;
            }
            vmin[i] = mn;
            vmax[i] = mx;
          }
          for (int i = 0; i < count; ++i) {
            const int lx = left + i;
            float mn5 = vmin[i], mx5 = vmax[i];
            for (int j = 1; j < 5; ++j) {
              mn5 = vmin[i + j] < mn5 ? vmin[i + j] : mn5;
              mx5 = vmax[i + j] > mx5 ? vmax[i + j] : mx5;
            }
            if (mx5 >= mn5 && mn5 < q_paper - 0.34f * g_span && (mx5 - mn5) > 0.28f * g_span) {
              const double wt = static_cast<double>(mx5 - mn5);
              sum_wx += wt * (4.0 * lx + 2.0);
              sum_wy += wt * (4.0 * ly + 2.0);
              sum_w  += wt;
            }
          }
        }
      }
    }
    if (sum_w > 10.0 || ceil_p >= 256.0f) break;
  }
  out_q_dark = q_dark;
  out_g_span = g_span;
  out_g_mid  = 0.5f * (q_dark + q_paper);
  out_cx_tag = (sum_w > 10.0) ? (sum_wx / sum_w) : (0.5 * width);
  out_cy_tag = (sum_w > 10.0) ? (sum_wy / sum_w) : (0.5 * height);
  return true;
}

__attribute__((noinline)) int scan_outer_frame_rays(
    const float *sm_buf,
    int width,
    int height,
    float q_dark,
    float g_span,
    float g_mid,
    double out_ceil,
    double cx_tag,
    double cy_tag,
    DataFixedWorkspace &ws) noexcept {
  int n_hits = 0;
  const double max_r_bound = 0.72 * static_cast<double>(width < height ? width : height);
  for (int ri = 0; ri < 144 && n_hits < DataFixedWorkspace::kMaxRays; ++ri) {
    const double ang = static_cast<double>(ri) * (kTwoPi / 144.0);
    double ux = 0.0, uy = 0.0;
    fast_sincos(ang, uy, ux);

    double r_hi = max_r_bound;
    if (ux > 1e-4)  { const double r = (width - 7.0 - cx_tag) / ux;  if (r < r_hi) r_hi = r; }
    if (ux < -1e-4) { const double r = (6.0 - cx_tag) / ux;          if (r < r_hi) r_hi = r; }
    if (uy > 1e-4)  { const double r = (height - 7.0 - cy_tag) / uy; if (r < r_hi) r_hi = r; }
    if (uy < -1e-4) { const double r = (6.0 - cy_tag) / uy;          if (r < r_hi) r_hi = r; }
    if (r_hi < 36.0) continue;

    // Every sample below, including the subpixel search, has radius
    // in [0, r_hi]. Check the affine segment once with a pixel of
    // slack so even the last bilinear footprint is inside the frame.
    auto interior = [&](double x, double y) noexcept {
      return x >= 1 && x <= width - 2 && y >= 1 && y <= height - 2;
    };
    if (!interior(cx_tag, cy_tag) ||
        !interior(cx_tag + r_hi * ux, cy_tag + r_hi * uy)) continue;
    auto ray_sm = [&](double r) noexcept -> double {
      const double u = cx_tag + r * ux, v = cy_tag + r * uy;
      return interpolate_f32(sm_buf, width, static_cast<int>(u),
                             static_cast<int>(v), u, v);
    };

    double hit_r = -1.0;
    for (double r = r_hi - 6.0; r >= 20.0; r -= 1.0) {
      const double out_avg = 0.25 * (ray_sm(r + 2.0) + ray_sm(r + 3.2) + ray_sm(r + 4.4) + ray_sm(r + 5.6));
      if (out_avg < static_cast<double>(g_mid + 0.16f * g_span) || out_avg >= out_ceil) continue;
      const double in1 = ray_sm(r - 1.6), in2 = ray_sm(r - 2.8), in3 = ray_sm(r - 4.0);
      const double in_min = (in1 < in2) ? (in1 < in3 ? in1 : in3) : (in2 < in3 ? in2 : in3);
      if (in_min <= static_cast<double>(q_dark + 0.36f * g_span) &&
          (out_avg - in_min) >= static_cast<double>(0.42f * g_span)) {
        double best_g = -1.0, best_r = r;
        for (double dr = -2.5; dr <= 2.5; dr += 0.5) {
          const double rr = r + dr;
          if (rr >= 18.0 && rr <= r_hi - 4.0) {
            const double g = ray_sm(rr + 2.0) - ray_sm(rr - 2.0);
            if (g > best_g) { best_g = g; best_r = rr; }
          }
        }
        const double v_hi = ray_sm(best_r + 2.5);
        const double v_lo = ray_sm(best_r - 2.5);
        const double half = 0.5 * (v_hi + v_lo);
        double r_sub = best_r;
        for (double s = best_r + 2.5; s >= best_r - 2.0; s -= 0.5) {
          const double a = ray_sm(s), b = ray_sm(s - 0.5);
          if ((a >= half && b <= half) || (b >= half && a <= half)) {
            const double denom = a - b;
            r_sub = (absd(denom) > 1e-4) ? (s - 0.5 * (a - half) / denom) : (s - 0.25);
            break;
          }
        }
        hit_r = r_sub;
        break;
      }
    }
    if (hit_r < 0.0) continue;

    const double px = cx_tag + hit_r * ux;
    const double py = cy_tag + hit_r * uy;
    double xp = 0.0, xm = 0.0, yp = 0.0, ym = 0.0;
    if (!sample_bilinear_f32(sm_buf, width, height, px + 2.0, py, xp) ||
        !sample_bilinear_f32(sm_buf, width, height, px - 2.0, py, xm) ||
        !sample_bilinear_f32(sm_buf, width, height, px, py + 2.0, yp) ||
        !sample_bilinear_f32(sm_buf, width, height, px, py - 2.0, ym)) {
      continue;
    }
    const double gx = xp - xm, gy = yp - ym;
    const double gn = sqrtd(gx * gx + gy * gy);
    if (gn < 6.0) continue;
    const double nx = gx / gn, ny = gy / gn;
    if (nx * ux + ny * uy < 0.25) continue;

    ws.hit_x[n_hits]    = px;
    ws.hit_y[n_hits]    = py;
    ws.hit_nx[n_hits]   = nx;
    ws.hit_ny[n_hits]   = ny;
    ws.hit_used[n_hits] = 0u;
    ++n_hits;
  }
  return n_hits;
}

__attribute__((noinline)) bool fit_ransac_quad_and_lock(
    const float *sm_buf,
    int width,
    int height,
    int n_hits,
    double cx_tag,
    double cy_tag,
    double fx,
    double fy,
    double cx,
    double cy,
    DataFixedWorkspace &ws,
    LockHypothesis &out_lock) noexcept {
  Line2D lines[4] = {};
  int n_lines = 0;
  for (int side = 0; side < 4; ++side) {
    Line2D best_l{0.0, 0.0, 0.0, 0, -1.0};
    for (int i = 0; i < n_hits; ++i) {
      if (ws.hit_used[i]) continue;
      for (int step = 3; step <= 27; step += 3) {
        const int j = (i + step) % n_hits;
        if (ws.hit_used[j] || j == i) continue;
        if (ws.hit_nx[i] * ws.hit_nx[j] + ws.hit_ny[i] * ws.hit_ny[j] < 0.82) continue;
        const double dx = ws.hit_x[j] - ws.hit_x[i], dy = ws.hit_y[j] - ws.hit_y[i];
        const double dl = sqrtd(dx * dx + dy * dy);
        if (dl < 14.0) continue;
        double a = -dy / dl, b = dx / dl;
        if (a * (ws.hit_nx[i] + ws.hit_nx[j]) + b * (ws.hit_ny[i] + ws.hit_ny[j]) < 0.0) {
          a = -a; b = -b;
        }
        bool dup_dir = false;
        for (int prev = 0; prev < n_lines; ++prev) {
          if (a * lines[prev].a + b * lines[prev].b > 0.68) { dup_dir = true; break; }
        }
        if (dup_dir) continue;

        const double c = -(a * ws.hit_x[i] + b * ws.hit_y[i]);
        double sc = 0.0;
        int inl = 0;
        for (int k = 0; k < n_hits; ++k) {
          if (ws.hit_used[k]) continue;
          if (a * ws.hit_nx[k] + b * ws.hit_ny[k] < 0.78) continue;
          const double dist = absd(a * ws.hit_x[k] + b * ws.hit_y[k] + c);
          if (dist < 2.4) {
            ++inl;
            sc += 1.0 / (1.0 + dist * dist);
          }
        }
        if (sc > best_l.score) {
          best_l = {a, b, c, inl, sc};
        }
      }
    }
    if (best_l.inliers < 7) break;

    double a = best_l.a, b = best_l.b, c = best_l.c;
    for (int it = 0; it < 2; ++it) {
      double sw = 0.0, mx_p = 0.0, my_p = 0.0;
      for (int k = 0; k < n_hits; ++k) {
        if (ws.hit_used[k] || (a * ws.hit_nx[k] + b * ws.hit_ny[k] < 0.75)) continue;
        const double d = absd(a * ws.hit_x[k] + b * ws.hit_y[k] + c);
        if (d < 2.8) {
          const double wt = 1.0 / (1.0 + d * d);
          sw += wt; mx_p += wt * ws.hit_x[k]; my_p += wt * ws.hit_y[k];
        }
      }
      if (sw < 3.0) break;
      mx_p /= sw; my_p /= sw;
      double sxx = 0.0, syy = 0.0, sxy = 0.0;
      for (int k = 0; k < n_hits; ++k) {
        if (ws.hit_used[k] || (a * ws.hit_nx[k] + b * ws.hit_ny[k] < 0.75)) continue;
        const double d = absd(a * ws.hit_x[k] + b * ws.hit_y[k] + c);
        if (d < 2.8) {
          const double wt = 1.0 / (1.0 + d * d);
          const double ux_k = ws.hit_x[k] - mx_p, uy_k = ws.hit_y[k] - my_p;
          sxx += wt * ux_k * ux_k; syy += wt * uy_k * uy_k; sxy += wt * ux_k * uy_k;
        }
      }
      const double phi = 0.5 * fast_atan2(2.0 * sxy, sxx - syy);
      double sn = 0.0, cs = 0.0;
      fast_sincos(phi, sn, cs);
      double na = -sn, nb = cs;
      if (na * best_l.a + nb * best_l.b < 0.0) { na = -na; nb = -nb; }
      a = na; b = nb; c = -(a * mx_p + b * my_p);
    }
    best_l.a = a; best_l.b = b; best_l.c = c;

    int claimed = 0;
    for (int k = 0; k < n_hits; ++k) {
      if (!ws.hit_used[k] && (a * ws.hit_nx[k] + b * ws.hit_ny[k] >= 0.72) &&
          absd(a * ws.hit_x[k] + b * ws.hit_y[k] + c) < 3.0) {
        ws.hit_used[k] = 1u;
        ++claimed;
      }
    }
    best_l.inliers = claimed;
    lines[n_lines++] = best_l;
  }

  if (n_lines < 3) return false;

  double angs[4];
  for (int i = 0; i < n_lines; ++i) angs[i] = fast_atan2(lines[i].b, lines[i].a);
  for (int i = 0; i < n_lines; ++i) {
    for (int j = i + 1; j < n_lines; ++j) {
      if (angs[j] < angs[i]) {
        const double ta = angs[i]; angs[i] = angs[j]; angs[j] = ta;
        const Line2D tl = lines[i]; lines[i] = lines[j]; lines[j] = tl;
      }
    }
  }

  double cand_quads[5][4][2];
  int n_cands = 0;
  if (n_lines == 4) {
    double q4[4][2];
    if (intersect_lines(lines[3], lines[0], q4[0]) &&
        intersect_lines(lines[0], lines[1], q4[1]) &&
        intersect_lines(lines[1], lines[2], q4[2]) &&
        intersect_lines(lines[2], lines[3], q4[3])) {
      const double sq_err = quad_squareness_error(q4, fx, fy, cx, cy);
      if (sq_err < 0.35) {
        for (int c = 0; c < 4; ++c) {
          cand_quads[n_cands][c][0] = q4[c][0];
          cand_quads[n_cands][c][1] = q4[c][1];
        }
        ++n_cands;
      }
      if (sq_err > 0.10) {
        for (int drop = 0; drop < 4 && n_cands < 5; ++drop) {
          const Line2D &lp = lines[(drop + 1) & 3];
          const Line2D &lm = lines[(drop + 2) & 3];
          const Line2D &ln = lines[(drop + 3) & 3];
          if (lp.a * ln.a + lp.b * ln.b < -0.35) {
            if (complete_square_from_3_sides(lp, lm, ln, cx_tag, cy_tag, fx, fy, cx, cy, cand_quads[n_cands])) {
              ++n_cands;
            }
          }
        }
      }
    }
  } else {
    for (int mid_i = 0; mid_i < 3; ++mid_i) {
      const Line2D &lp = lines[(mid_i + 2) % 3];
      const Line2D &lm = lines[mid_i];
      const Line2D &ln = lines[(mid_i + 1) % 3];
      if (lp.a * ln.a + lp.b * ln.b < -0.35) {
        if (complete_square_from_3_sides(lp, lm, ln, cx_tag, cy_tag, fx, fy, cx, cy, cand_quads[n_cands])) {
          ++n_cands;
        }
      }
    }
  }
  if (n_cands == 0) return false;

  LockHypothesis best_lock{-1e30, CARACAL_DATA_16B, 0u, 0u, {}};
  int best_ci = -1;
  for (int ci = 0; ci < n_cands; ++ci) {
    const LockHypothesis lh = score_quad_sizes_and_orient(sm_buf, width, height, cand_quads[ci]);
    if (lh.score > best_lock.score) {
      best_lock = lh;
      best_ci   = ci;
    }
  }
  if (best_ci < 0 || best_lock.score < 0.22) return false;
  out_lock = best_lock;
  return true;
}

__attribute__((noinline)) bool sample_and_equalize_grid(
    const uint8_t *gray_img,
    int width,
    int height,
    int stride,
    const DataSizeSpec &sp,
    const double H[9],
    uint8_t &io_mask_id,
    int &blanked,
    DataFixedWorkspace &ws) noexcept {
  const int S = sp.active_side;
  const int E = S + 2;
  const double invF = 1.0 / static_cast<double>(sp.frame_side);

  for (int ey = 0; ey < E; ++ey) {
    for (int ex = 0; ex < E; ++ex) {
      const double gx = static_cast<double>(ex - 1) + 0.5;
      const double gy = static_cast<double>(ey - 1) + 0.5;
      double acc = 0.0, mx_v = 0.0;
      int good = 0;
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dx = -1; dx <= 1; ++dx) {
          const double ux = (gx + 0.22 * dx + 1.0) * invF;
          const double uy = (gy + 0.22 * dy + 1.0) * invF;
          const double den = H[6] * ux + H[7] * uy + H[8];
          if (!(den > 1e-6)) continue;
          double val = 0.0;
          if (sample_bilinear_u8_strided(gray_img, width, height, stride,
                                         (H[0] * ux + H[1] * uy + H[2]) / den,
                                         (H[3] * ux + H[4] * uy + H[5]) / den, val)) {
            const int wt = (dx == 0 && dy == 0) ? 2 : 1;
            acc += wt * val;
            good += wt;
            if (val > mx_v) mx_v = val;
          }
        }
      }
      const int idx = ey * E + ex;
      if (good >= 6) {
        ws.ext_luma[idx] = static_cast<float>(acc / good);
        ws.ext_max[idx]  = static_cast<float>(mx_v);
        ws.ext_sat[idx]  = (mx_v >= 250.0) ? 1u : 0u;
        ws.ext_ok[idx]   = 1u;
      } else {
        ws.ext_luma[idx] = 0.0f;
        ws.ext_max[idx]  = 0.0f;
        ws.ext_sat[idx]  = 0u;
        ws.ext_ok[idx]   = 0u;
      }
    }
  }

  // Detect pure digital renders or bright-white studio paper (where >50% of known white pilots >= 242)
  // vs localized specular glare on natural paper (< 242 median across known white pilots).
  auto pilot_median = [&](int ink, float &median) noexcept {
    float values[64];
    int n = 0;
    for (int p = 0; p < sp.num_pilots && n < 64; ++p) {
      if (sp.pilot_ink[p] != ink) continue;
      const int c = sp.pilot_cells[p];
      const int ei = ((c / S) + 1) * E + ((c % S) + 1);
      if (ws.ext_ok[ei]) values[n++] = ws.ext_luma[ei];
    }
    if (n < 4) return false;
    for (int i = 1; i < n; ++i) {
      const float v = values[i];
      int j = i - 1;
      while (j >= 0 && values[j] > v) { values[j + 1] = values[j]; --j; }
      values[j + 1] = v;
    }
    median = values[n >> 1];
    return true;
  };
  float paper = 0.0f;
  const bool have_paper = pilot_median(0, paper);
  const bool full_range_paper = have_paper && paper >= 242.0f;

  double qz_diffs[160];
  int n_qzd = 0;
  auto sample_qz_raw = [&](double gx, double gy, double &out_v) noexcept -> bool {
    const double ux = (gx + 1.0) * invF;
    const double uy = (gy + 1.0) * invF;
    const double den = H[6] * ux + H[7] * uy + H[8];
    if (!(den > 1e-6)) return false;
    return sample_bilinear_u8_strided(gray_img, width, height, stride,
                                      (H[0] * ux + H[1] * uy + H[2]) / den,
                                      (H[3] * ux + H[4] * uy + H[5]) / den, out_v);
  };
  const double qz_hi = full_range_paper ? 256.0 : 244.0;
  for (int side = 0; side < 4; ++side) {
    double prev_v = -1.0;
    for (int k = 0; k < S && n_qzd < 160; ++k) {
      double gx = 0.0, gy = 0.0, v = 0.0;
      if (side == 0)      { gx = k + 0.5; gy = -1.65; }
      else if (side == 1) { gx = k + 0.5; gy = S + 1.65; }
      else if (side == 2) { gx = -1.65;   gy = k + 0.5; }
      else                { gx = S + 1.65;gy = k + 0.5; }
      if (sample_qz_raw(gx, gy, v) && v > (full_range_paper ? -1.0 : 8.0) && v < qz_hi) {
        if (prev_v >= 0.0) qz_diffs[n_qzd++] = absd(v - prev_v);
        prev_v = v;
      } else {
        prev_v = -1.0;
      }
    }
  }
  for (int i = 1; i < n_qzd; ++i) {
    const double v = qz_diffs[i];
    int j = i - 1;
    while (j >= 0 && qz_diffs[j] > v) { qz_diffs[j + 1] = qz_diffs[j]; --j; }
    qz_diffs[j + 1] = v;
  }
  const double qz_diff_med    = (n_qzd >= 8) ? qz_diffs[n_qzd >> 1] : 2.5;
  const bool low_sensor_noise = (qz_diff_med < 7.0);

  int h_act[256] = {}, n_act = 0;
  for (int y = 0; y < S; ++y) {
    for (int x = 0; x < S; ++x) {
      const int ei = (y + 1) * E + (x + 1);
      if (!ws.ext_ok[ei]) continue;
      if (full_range_paper) {
        const int b = clampi(round_i32(ws.ext_luma[ei]), 0, 255);
        ++h_act[b];
        ++n_act;
      } else if (ws.ext_max[ei] < (low_sensor_noise ? 242.0f : 250.0f)) {
        const int b = clampi(round_i32(ws.ext_luma[ei]), 0, 255);
        if (b > 1 && b < 248) { ++h_act[b]; ++n_act; }
      }
    }
  }
  auto act_q = [&](int pct) noexcept -> double {
    const int target = (n_act * pct) / 100;
    int acc = 0;
    for (int b = 0; b < 256; ++b) {
      acc += h_act[b];
      if (acc >= target) return static_cast<double>(b);
    }
    return 190.0;
  };
  double plane_b[3] = {act_q(16), 0.0, 0.0};
  double plane_w[3] = {act_q(low_sensor_noise ? 78 : 84), 0.0, 0.0};
  if (n_act < 24 || plane_w[0] - plane_b[0] < 14.0) {
    // The glare cuts can remove all zero-valued ink or most bright
    // paper cells. Recover only from known pilots of both polarities.
    float ink = 0.0f;
    if (!have_paper || !pilot_median(1, ink) || paper - ink < 14.0f) return false;
    plane_b[0] = ink;
    plane_w[0] = paper;
  }

  for (int pass = 0; pass < 2; ++pass) {
    double Ab[3][4] = {{0.06,0,0,0.06*plane_b[0]}, {0,0.25,0,0}, {0,0,0.25,0}};
    double Aw[3][4] = {{0.06,0,0,0.06*plane_w[0]}, {0,0.25,0,0}, {0,0,0.25,0}};
    const double z_hi_w = (!full_range_paper && low_sensor_noise) ? 1.15 : 1.35;
    for (int y = 0; y < S; ++y) {
      for (int x = 0; x < S; ++x) {
        const int ei = (y + 1) * E + (x + 1);
        if (!ws.ext_ok[ei]) continue;
        if (!full_range_paper && low_sensor_noise && ws.ext_max[ei] >= 242.0f) continue;
        const double lum = ws.ext_luma[ei];
        if (!full_range_paper && lum >= 247.0) continue;
        const double b_f[3] = {1.0, (x + 0.5) / S - 0.5, (y + 0.5) / S - 0.5};
        const double b_est = plane_b[0] + b_f[1] * plane_b[1] + b_f[2] * plane_b[2];
        const double w_est = plane_w[0] + b_f[1] * plane_w[1] + b_f[2] * plane_w[2];
        const double spn = (w_est - b_est > 16.0) ? (w_est - b_est) : 16.0;
        const double z = (lum - b_est) / spn;
        const uint8_t role = sp.role[y * S + x];
        int cls = -1;
        double wt = 1.0;
        if (role == kRolePilot1 && z < 0.40)                    { cls = 0; wt = 2.0; }
        else if (role == kRolePilot0 && z > 0.60 && z < z_hi_w) { cls = 1; wt = 2.0; }
        else if (z > -0.35 && z < 0.24)                         { cls = 0; wt = 1.0; }
        else if (z > 0.76 && z < z_hi_w)                        { cls = 1; wt = 1.0; }
        if (cls >= 0) {
          auto &A = (cls == 0) ? Ab : Aw;
          for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) A[r][c] += wt * b_f[r] * b_f[c];
            A[r][3] += wt * b_f[r] * lum;
          }
        }
      }
    }
    double sb[3], sw[3];
    if (solve_linear<3>(Ab, sb)) { for (int i = 0; i < 3; ++i) plane_b[i] = sb[i]; }
    if (solve_linear<3>(Aw, sw)) { for (int i = 0; i < 3; ++i) plane_w[i] = sw[i]; }
  }

  for (int ey = 0; ey < E; ++ey) {
    for (int ex = 0; ex < E; ++ex) {
      const int idx = ey * E + ex;
      if (!ws.ext_ok[idx]) { ws.ext_sat[idx] = 0u; continue; }
      const double lx = clampd((ex - 0.5) / S - 0.5, -0.6, 0.6);
      const double ly = clampd((ey - 0.5) / S - 0.5, -0.6, 0.6);
      const double b_est = plane_b[0] + lx * plane_b[1] + ly * plane_b[2];
      const double w_est = plane_w[0] + lx * plane_w[1] + ly * plane_w[2];
      const double spn   = (w_est - b_est > 16.0) ? (w_est - b_est) : 16.0;
      const double mid   = 0.5 * (b_est + w_est);
      bool sat = !full_range_paper &&
                 (low_sensor_noise
                      ? (ws.ext_max[idx] >= 251.0f && ws.ext_luma[idx] >= 241.0f)
                      : (ws.ext_max[idx] >= 254.0f && ws.ext_luma[idx] >= 249.0f));
      if (low_sensor_noise && !sat) {
        const bool known_black = (ex == 0 || ex == E - 1 || ey == 0 || ey == E - 1) ||
                                 (sp.role[(ey - 1) * S + (ex - 1)] == kRolePilot1);
        if (known_black && static_cast<double>(ws.ext_luma[idx]) > mid + 0.08 * spn) {
          sat = true;
        }
      }
      ws.ext_sat[idx] = sat ? 1u : 0u;
    }
  }

  {
    int16_t fmt_soft[16] = {};
    for (int f = 0; f < 16; ++f) {
      const int cell = sp.format_cells[f];
      const int x = cell % S, y = cell / S;
      const int ei = (y + 1) * E + (x + 1);
      if (ws.ext_ok[ei] && !ws.ext_sat[ei]) {
        const double lx = (x + 0.5) / S - 0.5, ly = (y + 0.5) / S - 0.5;
        const double b_est = plane_b[0] + lx * plane_b[1] + ly * plane_b[2];
        const double w_est = plane_w[0] + lx * plane_w[1] + ly * plane_w[2];
        const double spn = (w_est - b_est > 16.0) ? (w_est - b_est) : 16.0;
        const double mid = 0.5 * (b_est + w_est);
        const double lum = ws.ext_luma[ei];
        if (!full_range_paper && low_sensor_noise && lum > w_est + 0.13 * spn) continue;
        fmt_soft[f] = static_cast<int16_t>(round_i32(clampd((lum - mid) * (128.0 / spn), -96.0, 96.0)));
      }
    }
    (void)decode_format_rm14_for_size(sp.size_id, fmt_soft, io_mask_id);
  }

  // Pilot-calibrated 5-tap 2D spatial ISI linear equalizer (Lucky 1965)
  double alpha_isi = 0.0;
  {
    auto cell_z = [&](int x, int y) noexcept -> double {
      const int ei = (y + 1) * E + (x + 1);
      if (!ws.ext_ok[ei]) return 0.0;
      const double lx = (clampd(x + 0.5, 0.0, double(S)) / S) - 0.5;
      const double ly = (clampd(y + 0.5, 0.0, double(S)) / S) - 0.5;
      const double b_est = plane_b[0] + lx * plane_b[1] + ly * plane_b[2];
      const double w_est = plane_w[0] + lx * plane_w[1] + ly * plane_w[2];
      const double spn = (w_est - b_est > 16.0) ? (w_est - b_est) : 16.0;
      return clampd((ws.ext_luma[ei] - 0.5 * (b_est + w_est)) * (2.0 / spn), -1.8, 1.8);
    };

    double num = 0.0, den = 4.0, err_sq = 0.0;
    int np_fit = 0;
    for (int p = 0; p < sp.num_pilots; ++p) {
      const int cell = sp.pilot_cells[p];
      const int x = cell % S, y = cell / S;
      const int ei = (y + 1) * E + (x + 1);
      if (!ws.ext_ok[ei] || ws.ext_sat[ei]) continue;
      const double target = sp.pilot_ink[p] ? -1.0 : +1.0;
      const double z0 = cell_z(x, y);
      if (absd(z0 - target) > 1.35) continue;
      const double zn = cell_z(x - 1, y) + cell_z(x + 1, y) + cell_z(x, y - 1) + cell_z(x, y + 1);
      const double g = zn - 4.0 * target;
      const double e = z0 - target;
      num += e * g;
      den += g * g;
      err_sq += e * e;
      ++np_fit;
    }
    if (np_fit >= 16) {
      const double a_raw = clampd(num / den, 0.0, 0.22);
      const double resid_mse = (err_sq - a_raw * num) / static_cast<double>(np_fit);
      const double snr_gate  = clampd(1.0 - (resid_mse - 0.14) * 2.5, 0.0, 1.0);
      alpha_isi = a_raw * snr_gate;
    }
  }

  for (int y = 0; y < S; ++y) {
    for (int x = 0; x < S; ++x) {
      const int ei = (y + 1) * E + (x + 1);
      const int idx = y * S + x;
      ws.active_sat[idx] = ws.ext_sat[ei];
      if (!ws.ext_ok[ei]) {
        ws.active_raw_q3[idx] = 0;
        continue;
      }
      const double lx = (x + 0.5) / S - 0.5, ly = (y + 0.5) / S - 0.5;
      const double b_est = plane_b[0] + lx * plane_b[1] + ly * plane_b[2];
      const double w_est = plane_w[0] + lx * plane_w[1] + ly * plane_w[2];
      const double spn = (w_est - b_est > 16.0) ? (w_est - b_est) : 16.0;
      const double mid = 0.5 * (b_est + w_est);
      double lum = ws.ext_luma[ei];

      if (alpha_isi > 0.005 && !ws.ext_sat[ei]) {
        const int nbs[4] = {y * E + (x + 1), (y + 2) * E + (x + 1), (y + 1) * E + x, (y + 1) * E + (x + 2)};
        double sum_nb = 0.0;
        int cnt_nb = 0;
        for (int k = 0; k < 4; ++k) {
          if (ws.ext_ok[nbs[k]] && !ws.ext_sat[nbs[k]]) {
            sum_nb += ws.ext_luma[nbs[k]] - mid;
            ++cnt_nb;
          }
        }
        if (cnt_nb == 4) {
          lum = mid + ((lum - mid) - alpha_isi * sum_nb) / (1.0 - 4.0 * alpha_isi + 1e-6);
        }
      }

      double q3_f = (lum - mid) * (128.0 / spn);
      uint8_t is_sat = ws.ext_sat[ei];
      if (!full_range_paper && low_sensor_noise) {
        const bool opp_h  = ws.ext_sat[(y + 1) * E + x] && ws.ext_sat[(y + 1) * E + (x + 2)];
        const bool opp_v  = ws.ext_sat[y * E + (x + 1)] && ws.ext_sat[(y + 2) * E + (x + 1)];
        const bool opp_d1 = ws.ext_sat[y * E + x] && ws.ext_sat[(y + 2) * E + (x + 2)];
        const bool opp_d2 = ws.ext_sat[y * E + (x + 2)] && ws.ext_sat[(y + 2) * E + x];
        int sat8 = 0;
        for (int dy = -1; dy <= 1; ++dy) {
          for (int dx = -1; dx <= 1; ++dx) {
            if ((dx || dy) && ws.ext_sat[(y + 1 + dy) * E + (x + 1 + dx)]) ++sat8;
          }
        }
        if (!is_sat && (opp_h || opp_v || opp_d1 || opp_d2 || sat8 >= 4)) {
          if (lum < 232.0) {
            q3_f = -32.0;
          } else {
            is_sat = 1u;
          }
        } else if (!is_sat && lum > mid && sat8 >= 3) {
          is_sat = 1u;
        }
        if (lum >= 245.0) {
          q3_f += (lum - 245.0) * 16.0;
        }
        if (is_sat && q3_f < 224.0) q3_f = 224.0;
      }
      // Crop fill can exceed the fitted paper white without clipping
      // the sensor. Compare before equalization to avoid edge overshoot.
      if (sp.size_id == CARACAL_DATA_64B && low_sensor_noise && !full_range_paper &&
          ws.ext_luma[ei] > w_est + 0.25 * spn) {
        is_sat = 1u;
      }
      ws.active_sat[idx] = is_sat;
      int q3 = round_i32(clampd(q3_f, -4096.0, 30000.0));
      if (q3 == 0) q3 = (lum >= mid) ? 1 : -1;
      ws.active_raw_q3[idx] = static_cast<int16_t>(q3);
    }
  }

  // Spatially coherent constant-reflectance opaque occluder blanking
  {
    const int Q = S / 2;
    uint8_t quad_flat[17 * 17] = {};
    int16_t quad_mean[17 * 17] = {};
    const int flat_span_lim = low_sensor_noise ? 25 : 20;
    for (int qy = 0; qy < Q; ++qy) {
      for (int qx = 0; qx < Q; ++qx) {
        int16_t mn4 = 32767, mx4 = -32767;
        int32_t sum4 = 0;
        bool any_sat = false;
        for (int dy = 0; dy < 2; ++dy) {
          for (int dx = 0; dx < 2; ++dx) {
            const int c = (2 * qy + dy) * S + (2 * qx + dx);
            const int16_t v = ws.active_raw_q3[c];
            if (ws.active_sat[c] || v > 84) any_sat = true;
            if (v < mn4) mn4 = v;
            if (v > mx4) mx4 = v;
            sum4 += v;
          }
        }
        const int16_t mu = static_cast<int16_t>(sum4 >> 2);
        quad_mean[qy * Q + qx] = mu;
        if (!any_sat && (mx4 - mn4) <= flat_span_lim && mu > -52 && mu < 52) {
          quad_flat[qy * Q + qx] = 1u;
        }
      }
    }
    const int min_same_nb = low_sensor_noise ? 1 : 2;
    for (int qy = 0; qy < Q; ++qy) {
      for (int qx = 0; qx < Q; ++qx) {
        if (!quad_flat[qy * Q + qx]) continue;
        const int16_t mu0 = quad_mean[qy * Q + qx];
        int same_nb = 0;
        for (int dy = -1; dy <= 1; ++dy) {
          for (int dx = -1; dx <= 1; ++dx) {
            if (dx == 0 && dy == 0) continue;
            const int ny = qy + dy, nx = qx + dx;
            if (ny >= 0 && ny < Q && nx >= 0 && nx < Q && quad_flat[ny * Q + nx]) {
              const int diff = int(quad_mean[ny * Q + nx]) - int(mu0);
              if (diff >= -18 && diff <= 18) ++same_nb;
            }
          }
        }
        if (same_nb >= min_same_nb) {
          blanked += 4;
          for (int dy = 0; dy < 2; ++dy) {
            for (int dx = 0; dx < 2; ++dx) {
              ws.active_raw_q3[(2 * qy + dy) * S + (2 * qx + dx)] = 0;
            }
          }
        }
      }
    }
  }
  return true;
}

__attribute__((noinline)) bool condition_active_grid_bobcat(
    const DataSizeSpec &sp,
    uint8_t mask_id,
    DataFixedWorkspace &ws,
    int blanked) noexcept {
  const int S = sp.active_side;
  const int total_data = sp.n_bits;

  memset(ws.spatial_sat_lsb, 0, sizeof(ws.spatial_sat_lsb));
  for (int q = 0; q < sp.num_data_quads; ++q) {
    for (int s = 0; s < 4; ++s) {
      const int idx = 4 * q + s;
      const int cell = sp.data_quad_cells[q][s];
      ws.spatial_q3[idx] = ws.active_raw_q3[cell];
      if (ws.active_sat[cell]) {
        ws.spatial_sat_lsb[idx >> 3] |= static_cast<uint8_t>(1u << (idx & 7));
      }
    }
  }

  for (int base = 0; base < total_data; base += 224) {
    const int rem = (total_data - base < 224) ? (total_data - base) : 224;
    if (bobcat_glare_filter_quads224_q4(
        ws.spatial_q3 + base,
        ws.spatial_sat_lsb + (base >> 3),
        static_cast<uint32_t>(rem),
        ws.spatial_q4 + base) != BOBCAT_OK) return false;
  }

  memset(ws.grid_llr_q4, 0, static_cast<size_t>(S * S));
  for (int q = 0; q < sp.num_data_quads; ++q) {
    for (int s = 0; s < 4; ++s) {
      const int cell = sp.data_quad_cells[q][s];
      const int cx = cell % S, cy = cell / S;
      const int8_t q4 = ws.spatial_q4[4 * q + s];
      ws.grid_llr_q4[cell] = spatial_coset_bit(mask_id, cx, cy)
                                 ? static_cast<int8_t>(-q4)
                                 : q4;
    }
  }
  for (int j = 0; j < sp.n_bits; ++j) {
    int q = ws.grid_llr_q4[sp.place_torus[j]];
    if (sp.size_id == CARACAL_DATA_64B) {
      // Keep weak signs at opaque patch edges out of the erasure solve.
      // Only the flat-patch detector contributes to this count.
      if (blanked >= 128 && q > -6 && q < 6) q = 0;
      // Scale the optical Q4 evidence for the low-memory LDPC decoder.
      // Leave erasures at zero and keep both signs representable.
      q = clampi(3 * q, -127, 127);
    }
    ws.codeword_llr_q4[j] = static_cast<int8_t>(q);
  }
  return true;
}

} // namespace

__attribute__((noinline)) bool detect_rectify_and_condition(
    const uint8_t *gray_img,
    int width,
    int height,
    int stride,
    double fx,
    double fy,
    double cx,
    double cy,
    uint32_t expected_size,
    DataFixedWorkspace &fws,
    float *sm_buf,
    float *lo_buf,
    VisionReport &rep_out,
    caracal_backend_t active_be) noexcept {
  rep_out = {};
  if (!gray_img || width < 64 || height < 64 || stride < width) {
    return false;
  }

  float q_dark = 0.0f, g_span = 0.0f, g_mid = 0.0f;
  double cx_tag = 0.0, cy_tag = 0.0;
  if (!smooth_and_find_centroid(gray_img, width, height, stride, sm_buf, lo_buf,
                                fws, active_be, q_dark, g_span, g_mid, cx_tag, cy_tag)) {
    return false;
  }

  rep_out.split_threshold = g_mid;
  const float q_paper_est = 2.0f * g_mid - q_dark;
  const double first_ceil = (q_paper_est >= 246.0f) ? 256.0 : 247.0;
  int n_hits = scan_outer_frame_rays(
      sm_buf, width, height, q_dark, g_span, g_mid, first_ceil, cx_tag, cy_tag, fws);
  if (n_hits < 24 && first_ceil < 256.0) {
    n_hits = scan_outer_frame_rays(
        sm_buf, width, height, q_dark, g_span, g_mid, 256.0, cx_tag, cy_tag, fws);
  }
  if (n_hits < 24) {
    return false;
  }

  LockHypothesis best_lock{};
  if (!fit_ransac_quad_and_lock(
          sm_buf, width, height, n_hits, cx_tag, cy_tag, fx, fy, cx, cy, fws, best_lock)) {
    return false;
  }

  if (best_lock.size_id != expected_size) return false;
  const DataSizeSpec &sp = get_data_spec(best_lock.size_id);
  double H[9];
  for (int i = 0; i < 9; ++i) H[i] = best_lock.H_frame[i];
  polish_homography_subpixel(gray_img, sm_buf, width, height, stride, sp, H);

  const double u_c[4] = {0.0, 1.0, 1.0, 0.0};
  const double v_c[4] = {0.0, 0.0, 1.0, 1.0};
  for (int i = 0; i < 4; ++i) {
    const double den = H[6] * u_c[i] + H[7] * v_c[i] + H[8];
    if (!(math::absd(den) > 1e-9)) return false;
    rep_out.corners[i][0] = (H[0] * u_c[i] + H[1] * v_c[i] + H[2]) / den;
    rep_out.corners[i][1] = (H[3] * u_c[i] + H[4] * v_c[i] + H[5]) / den;
  }

  int blanked = 0;
  uint8_t polished_mask = best_lock.mask_id;
  if (!sample_and_equalize_grid(gray_img, width, height, stride, sp, H, polished_mask, blanked, fws)) {
    return false;
  }

  if (!condition_active_grid_bobcat(sp, polished_mask, fws, blanked)) return false;

  rep_out.detected = true;
  rep_out.lock_score = best_lock.score;
  rep_out.size_id  = best_lock.size_id;
  rep_out.mask_id  = polished_mask;
  rep_out.rot_g    = best_lock.rot_g;
  for (int i = 0; i < 9; ++i) rep_out.H_frame[i] = H[i];
  return true;
}

} // namespace caracal::data

#include "video_vision.inc"
