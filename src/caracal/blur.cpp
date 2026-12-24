// Zero-IMU Motion-Blur Background Cancellation, 8x8 Linear-MMSE Soft Quadrature
// Aperture, and Decision-Directed Anisotropic Pilot-PSF Homography Refinement.
//
// Zero heap allocations, zero .bss/static constructors, <= 12 KiB stack frames,
// and 0-import freestanding WebAssembly compatibility.

#include "fwht.hpp"
#include "internal.hpp"

namespace caracal {
namespace {

constexpr int kBlurR = 5;
constexpr int kBlurK = 2 * kBlurR + 1; // 13x13 subpixels (+-1.5 macro-cells)
constexpr int kBlurParams = (kBlurK * kBlurK + 1) / 2; // 85 centrosymmetric taps
constexpr int kBlurMPad = 10; // 3 macro-cells quiet-zone padding
constexpr int kMaxSide = 16;
constexpr int kMaxSW = kMaxSide * 4 + 2 * kBlurMPad; // 88
constexpr int kMaxGrid = kMaxSW * kMaxSW; // 7,744
constexpr int kCellEdge[8] = {1, 2, 7, 11, 14, 13, 8, 4};

struct BlurCellWalsh {
  int16_t hat[2][4];
  double ez_mf[8];
  double body_b;
  double z2;
};

struct BlurLine {
  double nx, ny, d;
};

struct BlurCandidateComp {
  double score;
  double cx, cy;
};

static constexpr int kMaxBlurCands = 32;
struct BlurPassCache {
  uint32_t magic;
  int w, h, n_cands;
  uint8_t hflip, invert;
  double blur_len, blur_theta;
  BlurCandidateComp cands[kMaxBlurCands];
};

// All large working buffers live in caller-owned caracal_workspace_t (off stack).
struct alignas(64) BlurFixedScratch {
  alignas(64) int16_t fwht_t[4096];
  Normal<kBlurParams> psf_eq;
  Normal<10> gn_eq;
  Normal<8> hom_eq;
  double psf_row[kBlurParams];
  double psf_sol[kBlurParams];
  float H_psf[kBlurK][kBlurK];
  float K_dir[kBlurK][kBlurK];
  float body_tpl[4 + 2 * kBlurR][4 + 2 * kBlurR];
  float sub_raw[kMaxGrid];
  float sub_obs[kMaxGrid];
  float corner_frame[kMaxGrid];
  float full_bg[kMaxGrid];
  float R_pip[kMaxGrid];
  float b_cont[kMaxSide * kMaxSide];
  float b_next[kMaxSide * kMaxSide];
  float g0_cell[kMaxSide * kMaxSide];
  float b_sign[kMaxSide * kMaxSide];
  uint8_t fit_mask[kMaxGrid];
  uint8_t erased_sub[kMaxGrid];
  BlurPassCache pass_cache;
  BlurCellWalsh cells[kMaxSide * kMaxSide];
  P contour[180];
  int avail[180];
  int inliers[180];
  int best_inliers[180];
  uint8_t used[180];
  int8_t far_y[64];
  int8_t far_orient[8][64];
};

// Deterministic zero-state 64-bit PRNG for RANSAC line proposals (0 STL bloat).
struct XorShift64 {
  uint64_t s;
  uint32_t nextU32() {
    uint64_t x = s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    s = x;
    return uint32_t(x >> 32);
  }
};

inline double sampleClamped(const Image &im, double px, double py) {
  if (!isfinite(px) || !isfinite(py))
    return 128.0;
  px = clamp(px, 0.0, double(im.w - 1.001));
  py = clamp(py, 0.0, double(im.h - 1.001));
  double v = im(P{px, py});
  return v >= 0.0 ? v : 128.0;
}

inline double mean3x3(const Image &im, double px, double py) {
  if (!isfinite(px) || !isfinite(py))
    return 128.0;
  px = clamp(px, 1.0, double(im.w - 2));
  py = clamp(py, 1.0, double(im.h - 2));
  int cx = clamp(int(lround(px)), 1, im.w - 2);
  int cy = clamp(int(lround(py)), 1, im.h - 2);
  int sum = 0;
  for (int dy = -1; dy <= 1; ++dy)
    for (int dx = -1; dx <= 1; ++dx)
      sum += im.at(cx + dx, cy + dy);
  return double(sum) * (1.0 / 9.0);
}

inline void buildErasedSubMask(uint64_t mask, bool is_sheet, int sw, int sh,
                               uint8_t *erased_sub) {
  memset(erased_sub, 0, size_t(sw * sh));
  if (is_sheet || !mask)
    return;
  for (uint64_t m = mask; m; m &= m - 1ULL) {
    int bit = countr_zero(m);
    int ecx = bit & 7, ecy = bit >> 3;
    int x0 = max(0, kBlurMPad + 4 * ecx - kBlurR);
    int x1 = min(sw - 1, kBlurMPad + 4 * ecx + 3 + kBlurR);
    int y0 = max(0, kBlurMPad + 4 * ecy - kBlurR);
    int y1 = min(sh - 1, kBlurMPad + 4 * ecy + 3 + kBlurR);
    for (int sy = y0; sy <= y1; ++sy)
      for (int sx = x0; sx <= x1; ++sx)
        erased_sub[size_t(sy) * sw + sx] = 1u;
  }
}

inline void addSparsePsfEq(Normal<kBlurParams> &eq,
                           const double (&row)[kBlurParams], double r,
                           double w) {
  int nz[kBlurParams];
  int nnz = 0;
  for (int i = 0; i < kBlurParams; ++i)
    if (row[i] != 0.0)
      nz[nnz++] = i;
  for (int a = 0; a < nnz; ++a) {
    int i = nz[a];
    double q = w * row[i];
    for (int b = a; b < nnz; ++b) {
      int j = nz[b];
      eq.a[i][j] += q * row[j];
    }
    eq.a[i][kBlurParams] += q * r;
  }
}

inline int tapToParam(int dx, int dy) {
  int idx = (dy + kBlurR) * kBlurK + (dx + kBlurR);
  int rev = (-dy + kBlurR) * kBlurK + (-dx + kBlurR);
  return min(idx, rev);
}

// Bilinearly interpolated 4x4-tile summed-area table query: continuous O(1)
// local box mean over [px - rad, px + rad] x [py - rad, py + rad] using 0.5 B/px.
double sat4BoxMean(const uint64_t *sat4, int sx_stride, int nx, int ny,
                   double px, double py, double rad_px) {
  if (!isfinite(px) || !isfinite(py) || !isfinite(rad_px))
    return 128.0;
  double u0 = clamp((px - rad_px) * 0.25, 0.0, double(nx));
  double v0 = clamp((py - rad_px) * 0.25, 0.0, double(ny));
  double u1 = clamp((px + rad_px + 1.0) * 0.25, u0 + 0.25, double(nx));
  double v1 = clamp((py + rad_px + 1.0) * 0.25, v0 + 0.25, double(ny));
  if (u1 > double(nx)) {
    u1 = double(nx);
    u0 = min(u0, max(0.0, u1 - 0.25));
  }
  if (v1 > double(ny)) {
    v1 = double(ny);
    v0 = min(v0, max(0.0, v1 - 0.25));
  }

  auto evalSat = [&](double u, double v) -> double {
    int iu = min(int(u), nx - 1);
    int iv = min(int(v), ny - 1);
    iu = max(0, iu);
    iv = max(0, iv);
    double fu = u - iu, fv = v - iv;
    const uint64_t *r0 = sat4 + size_t(iv) * sx_stride + iu;
    const uint64_t *r1 = r0 + sx_stride;
    double s00 = double(r0[0]), s10 = double(r0[1]);
    double s01 = double(r1[0]), s11 = double(r1[1]);
    return (s00 + fu * (s10 - s00)) * (1.0 - fv) +
           fv * (s01 + fu * (s11 - s01));
  };

  double area_px = 16.0 * max(1e-3, (u1 - u0) * (v1 - v0));
  double sum = evalSat(u1, v1) - evalSat(u0, v1) - evalSat(u1, v0) + evalSat(u0, v0);
  return sum / area_px;
}

void buildSubpixelDirPsf(const H &H_cell, int side, double blur_theta,
                         double blur_len, float K_out[kBlurK][kBlurK]) {
  for (int j = 0; j < kBlurK; ++j)
    for (int i = 0; i < kBlurK; ++i)
      K_out[j][i] = 0.0f;

  if (blur_len < 1.5) {
    K_out[kBlurR][kBlurR] = 0.52f;
    K_out[kBlurR - 1][kBlurR] = K_out[kBlurR + 1][kBlurR] = 0.10f;
    K_out[kBlurR][kBlurR - 1] = K_out[kBlurR][kBlurR + 1] = 0.10f;
    K_out[kBlurR - 1][kBlurR - 1] = K_out[kBlurR - 1][kBlurR + 1] = 0.02f;
    K_out[kBlurR + 1][kBlurR - 1] = K_out[kBlurR + 1][kBlurR + 1] = 0.02f;
    return;
  }

  const double hc = 0.5 * side;
  P p0 = H_cell(hc, hc);
  P pu = H_cell(hc + 0.25, hc) - p0;
  P pv = H_cell(hc, hc + 0.25) - p0;
  double det = pu.x * pv.y - pu.y * pv.x;
  if (!(isfinite(det) && abs(det) >= 1e-6)) {
    K_out[kBlurR][kBlurR] = 1.0f;
    return;
  }
  double bx = blur_len * cos(blur_theta);
  double by = blur_len * sin(blur_theta);
  double du = (pv.y * bx - pv.x * by) / det;
  double dv = (-pu.y * bx + pu.x * by) / det;

  constexpr int kSamples = 49;
  float wsum = 0.0f;
  for (int s = 0; s < kSamples; ++s) {
    double tau = (double(s) + 0.5) / double(kSamples) - 0.5;
    double sx = clamp(tau * du + double(kBlurR), 0.0, double(kBlurK - 1.001));
    double sy = clamp(tau * dv + double(kBlurR), 0.0, double(kBlurK - 1.001));
    int ix = int(sx), iy = int(sy);
    float fx = float(sx - ix), fy = float(sy - iy);
    K_out[iy][ix] += (1.0f - fx) * (1.0f - fy);
    K_out[iy][ix + 1] += fx * (1.0f - fy);
    K_out[iy + 1][ix] += (1.0f - fx) * fy;
    K_out[iy + 1][ix + 1] += fx * fy;
    wsum += 1.0f;
  }
  for (int j = 0; j < kBlurK; ++j)
    for (int i = 0; i < kBlurK; ++i)
      K_out[j][i] /= wsum;
}

H composeCellDelta(const H &h, const double d[8]) {
  double m00 = 1.0 + d[0], m01 = d[1], m02 = d[2];
  double m10 = d[3], m11 = 1.0 + d[4], m12 = d[5];
  double m20 = d[6], m21 = d[7], m22 = 1.0;

  double a = h.a * m00 + h.b * m10 + h.c * m20;
  double b = h.a * m01 + h.b * m11 + h.c * m21;
  double c = h.a * m02 + h.b * m12 + h.c * m22;
  double dv = h.d * m00 + h.e * m10 + h.f * m20;
  double e = h.d * m01 + h.e * m11 + h.f * m21;
  double f = h.d * m02 + h.e * m12 + h.f * m22;
  double g = h.g * m00 + h.h * m10 + m20;
  double hv = h.g * m01 + h.h * m11 + m21;
  double s = h.g * m02 + h.h * m12 + m22;
  if (!(isfinite(s) && abs(s) >= 1e-9))
    return h;
  double inv_s = 1.0 / s;
  return {a * inv_s,  b * inv_s, c * inv_s, dv * inv_s,
          e * inv_s,  f * inv_s, g * inv_s, hv * inv_s};
}

// Efficient Second-Order Minimization (ESM) projective Gauss-Newton alignment
// against a forward-blurred subpixel template B_sub.
void alignHomographyToBlurredTemplate(const Image &im, int side,
                                      const float *B_sub,
                                      const uint8_t *fit_mask, int max_iters,
                                      double damp, BlurFixedScratch &sc,
                                      H &H_cell) {
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;

  double alpha = 103.0, beta = 129.0;
  for (int it = 0; it < max_iters; ++it) {
    sc.gn_eq = {};
    int count = 0;
    for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
      for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
        if (!fit_mask[size_t(sy) * sw + sx])
          continue;
        double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
        double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
        P ip = H_cell(u, v);
        if (!(isfinite(ip.x) && isfinite(ip.y) && ip.x >= 3.0 &&
              ip.x < im.w - 4.0 && ip.y >= 3.0 && ip.y < im.h - 4.0))
          continue;

        double I_obs = sampleClamped(im, ip.x, ip.y);
        constexpr double eps = 0.0625;
        P ip_u = H_cell(u + eps, v), ip_um = H_cell(u - eps, v);
        P ip_v = H_cell(u, v + eps), ip_vm = H_cell(u, v - eps);
        double dIdu = (sampleClamped(im, ip_u.x, ip_u.y) -
                       sampleClamped(im, ip_um.x, ip_um.y)) /
                      (2.0 * eps);
        double dIdv = (sampleClamped(im, ip_v.x, ip_v.y) -
                       sampleClamped(im, ip_vm.x, ip_vm.y)) /
                      (2.0 * eps);

        double B_val = double(B_sub[size_t(sy) * sw + sx]);
        double dBdu = 2.0 * (double(B_sub[size_t(sy) * sw + (sx + 1)]) -
                             double(B_sub[size_t(sy) * sw + (sx - 1)]));
        double dBdv = 2.0 * (double(B_sub[size_t(sy + 1) * sw + sx]) -
                             double(B_sub[size_t(sy - 1) * sw + sx]));

        double gu = 0.5 * (dIdu + alpha * dBdu);
        double gv = 0.5 * (dIdv + alpha * dBdv);
        double J[10] = {gu * u,
                        gu * v,
                        gu,
                        gv * u,
                        gv * v,
                        gv,
                        -(gu * u * u + gv * u * v),
                        -(gu * u * v + gv * v * v),
                        -B_val,
                        -1.0};
        double res = (alpha * B_val + beta) - I_obs;
        sc.gn_eq.add(J, res, 1.0);
        ++count;
      }
    }
    if (count < 40)
      break;
    double sol[10]{};
    if (!sc.gn_eq.solve(sol, damp))
      break;
    for (int k = 0; k < 6; ++k)
      sol[k] = clamp(sol[k], -0.25, 0.25);
    sol[6] = clamp(sol[6], -0.02, 0.02);
    sol[7] = clamp(sol[7], -0.02, 0.02);
    H_cell = composeCellDelta(H_cell, sol);
    alpha = clamp(alpha + sol[8], 20.0, 145.0);
    beta = clamp(beta + sol[9], 45.0, 215.0);
    if (sol[0] * sol[0] + sol[1] * sol[1] + sol[2] * sol[2] + sol[3] * sol[3] +
            sol[4] * sol[4] + sol[5] * sol[5] <
        1e-7)
      break;
  }
}

void refineSharpCornerSaddles(const Image &im, int side, BlurFixedScratch &sc,
                              H &H_cell) {
  constexpr int rad = 2;
  for (int iter = 0; iter < 3; ++iter) {
    sc.hom_eq = {};
    int good = 0;
    for (int vy = 1; vy < side; ++vy) {
      for (int vx = 1; vx < side; ++vx) {
        P pred = H_cell(vx, vy);
        if (!(isfinite(pred.x) && isfinite(pred.y) &&
              abs(pred.x) < 1e7 && abs(pred.y) < 1e7))
          continue;
        int x0 = int(lround(pred.x)), y0 = int(lround(pred.y));
        if (x0 <= rad + 2 || x0 >= im.w - rad - 3 || y0 <= rad + 2 ||
            y0 >= im.h - rad - 3)
          continue;
        int A = im.at(x0 - 2, y0 - 2), C = im.at(x0 + 2, y0 - 2);
        int G = im.at(x0 - 2, y0 + 2), I = im.at(x0 + 2, y0 + 2);
        int diag = max(min(A, I) - max(C, G), min(C, G) - max(A, I));
        if (diag < 45)
          continue;

        double xx = 0, xy = 0, yy = 0, u = 0, v = 0;
        for (int j = y0 - rad; j <= y0 + rad; ++j) {
          for (int i = x0 - rad; i <= x0 + rad; ++i) {
            double a = double(im.at(i + 1, j)) - double(im.at(i - 1, j));
            double b = double(im.at(i, j + 1)) - double(im.at(i, j - 1));
            double dx = i - pred.x, dy = j - pred.y;
            double wt = max(0.0, 1.0 - (dx * dx + dy * dy) / 7.0);
            double tv = wt * (a * dx + b * dy);
            xx += wt * a * a;
            xy += wt * a * b;
            yy += wt * b * b;
            u += tv * a;
            v += tv * b;
          }
        }
        double det = xx * yy - xy * xy;
        if (det < 5e3)
          continue;
        P d{(yy * u - xy * v) / det, (xx * v - xy * u) / det};
        if (d.sq() > 2.25)
          continue;
        fitPoint(sc.hom_eq, vx, vy, pred + d, 1.0);
        ++good;
      }
    }
    if (good >= 10) {
      H H_new{};
      if (fitH(sc.hom_eq, H_new))
        H_cell = H_new;
    }
  }
}

bool insideKnownDetections(const Image &im, double cx, double cy,
                           const caracal_detection_t *known, int known_count) {
  const double qx = im.hflip ? (double(im.w - 1) - cx) : cx;
  for (int i = 0; i < known_count; ++i) {
    Quad qj;
    for (int k = 0; k < 4; ++k)
      qj[k] = {known[i].corners[2 * k], known[i].corners[2 * k + 1]};
    P uv = fromQuad(qj, 1.0).inv()(qx, cy);
    if (isfinite(uv.x) && isfinite(uv.y) && max(abs(uv.x), abs(uv.y)) <= 1.05)
      return true;
  }
  return false;
}

bool localizeQuadFromCentroid(const Image &im, Layout l, const uint64_t *sat4,
                              int sx_stride, int nx, int ny, double best_cx,
                              double best_cy, double blur_theta,
                              double blur_len, BlurFixedScratch &sc,
                              H &out_H) {
  const bool is_sheet = l.sheet;
  const int side = l.cells();
  int n_contour = 0;
  const double max_r = min(double(max(im.w, im.h)) * 0.48, 600.0);

  for (int a_idx = 0; a_idx < 180; ++a_idx) {
    double ang = (2.0 * pi * a_idx) / 180.0;
    double dx = cos(ang), dy = sin(ang);
    int r_apron = -1;
    double apron_val = 230.0;
    for (int r = 32; r <= int(max_r); r += 2) {
      double px = best_cx + r * dx, py = best_cy + r * dy;
      if (px < 14.0 || px >= im.w - 14.0 || py < 14.0 || py >= im.h - 14.0)
        break;
      double m33 = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
      if (m33 > 207.0) {
        r_apron = r;
        double m_out = sat4BoxMean(sat4, sx_stride, nx, ny, px + 5.0 * dx,
                                   py + 5.0 * dy, 8.0);
        apron_val = max(m33, m_out);
        break;
      }
    }
    if (r_apron < 28)
      continue;

    if (!is_sheet) {
      double min_ring = 255.0;
      int r_min = r_apron;
      for (int r = r_apron; r >= max(14, r_apron - 80); --r) {
        double v = mean3x3(im, best_cx + r * dx, best_cy + r * dy);
        if (v < min_ring) {
          min_ring = v;
          r_min = r;
        }
        if (r < r_min - 5 && v > min_ring + 25.0 && min_ring < 150.0)
          break;
      }
      if (min_ring > 155.0)
        continue;
      double target = 0.5 * (apron_val + 28.0);
      if (min_ring > target - 8.0)
        target = 0.5 * (apron_val + min_ring);
      for (int r = r_min; r < r_apron; ++r) {
        double v0 = mean3x3(im, best_cx + r * dx, best_cy + r * dy);
        double v1 = mean3x3(im, best_cx + (r + 1) * dx, best_cy + (r + 1) * dy);
        if (v0 <= target && v1 >= target) {
          double frac = (v1 > v0) ? ((target - v0) / (v1 - v0)) : 0.5;
          double rf = r + frac;
          sc.contour[n_contour++] = {best_cx + rf * dx, best_cy + rf * dy};
          break;
        }
      }
    } else {
      double target = 0.5 * (apron_val + 129.0);
      for (int r = r_apron; r >= 18; --r) {
        double v1 = sat4BoxMean(sat4, sx_stride, nx, ny, best_cx + r * dx,
                                best_cy + r * dy, 13.0);
        double v0 = sat4BoxMean(sat4, sx_stride, nx, ny, best_cx + (r - 1) * dx,
                                best_cy + (r - 1) * dy, 13.0);
        if (v1 >= target && v0 < target) {
          double frac = (v1 > v0) ? ((v1 - target) / (v1 - v0)) : 0.5;
          double rf = r - frac;
          sc.contour[n_contour++] = {best_cx + rf * dx, best_cy + rf * dy};
          break;
        }
      }
    }
  }
  if (n_contour < 56)
    return false;

  memset(sc.used, 0, size_t(n_contour));
  BlurLine sides[4]{};
  XorShift64 rng{0x9E3779B97F4A7C15ULL};
  const double inlier_th = max(3.0, 0.14 * blur_len + 2.5);

  for (int s = 0; s < 4; ++s) {
    int n_avail = 0;
    for (int i = 0; i < n_contour; ++i)
      if (!sc.used[i])
        sc.avail[n_avail++] = i;
    if (n_avail < 8)
      return false;

    BlurLine best_ln{};
    int n_best = 0;
    for (int it = 0; it < 200; ++it) {
      int i0 = sc.avail[rng.nextU32() % unsigned(n_avail)];
      int i1 = sc.avail[rng.nextU32() % unsigned(n_avail)];
      if (i0 == i1)
        continue;
      P diff = sc.contour[i1] - sc.contour[i0];
      double len = diff.len();
      if (len < 16.0)
        continue;
      double lnx = -diff.y / len, lny = diff.x / len;
      double ld = -(lnx * sc.contour[i0].x + lny * sc.contour[i0].y);
      if (lnx * best_cx + lny * best_cy + ld > 0.0) {
        lnx = -lnx;
        lny = -lny;
        ld = -ld;
      }

      bool dup_dir = false;
      for (int prev = 0; prev < s; ++prev) {
        if (lnx * sides[prev].nx + lny * sides[prev].ny > 0.78) {
          dup_dir = true;
          break;
        }
      }
      if (dup_dir)
        continue;

      int n_inl = 0;
      for (int a = 0; a < n_avail; ++a) {
        int idx = sc.avail[a];
        if (abs(lnx * sc.contour[idx].x + lny * sc.contour[idx].y + ld) <=
            inlier_th)
          sc.inliers[n_inl++] = idx;
      }
      if (n_inl > n_best) {
        n_best = n_inl;
        best_ln = {lnx, lny, ld};
        memcpy(sc.best_inliers, sc.inliers, size_t(n_inl) * sizeof(int));
      }
    }
    if (n_best < 7)
      return false;
    for (int k = 0; k < n_best; ++k)
      sc.used[sc.best_inliers[k]] = 1;

    double tx = -best_ln.ny, ty = best_ln.nx;
    for (int i = 1; i < n_best; ++i) {
      int key = sc.best_inliers[i];
      double key_p = sc.contour[key].x * tx + sc.contour[key].y * ty;
      int j = i - 1;
      while (j >= 0 &&
             (sc.contour[sc.best_inliers[j]].x * tx +
              sc.contour[sc.best_inliers[j]].y * ty) > key_p) {
        sc.best_inliers[j + 1] = sc.best_inliers[j];
        --j;
      }
      sc.best_inliers[j + 1] = key;
    }
    int trim = n_best / 6;
    int i_beg = (n_best > 10) ? trim : 0;
    int i_end = (n_best > 10) ? (n_best - trim) : n_best;

    double mx = 0.0, my = 0.0;
    double n_fit = double(i_end - i_beg);
    for (int k = i_beg; k < i_end; ++k) {
      mx += sc.contour[sc.best_inliers[k]].x;
      my += sc.contour[sc.best_inliers[k]].y;
    }
    mx /= n_fit;
    my /= n_fit;
    double sxx = 0.0, sxy = 0.0, syy = 0.0;
    for (int k = i_beg; k < i_end; ++k) {
      double ux = sc.contour[sc.best_inliers[k]].x - mx;
      double uy = sc.contour[sc.best_inliers[k]].y - my;
      sxx += ux * ux;
      sxy += ux * uy;
      syy += uy * uy;
    }
    double ang = 0.5 * atan2(2.0 * sxy, sxx - syy) + 0.5 * pi;
    double lnx = cos(ang), lny = sin(ang);
    double ld = -(lnx * mx + lny * my);
    if (lnx * best_cx + lny * best_cy + ld > 0.0) {
      lnx = -lnx;
      lny = -lny;
      ld = -ld;
    }
    sides[s] = {lnx, lny, ld};
  }

  double side_ang[4];
  for (int i = 0; i < 4; ++i)
    side_ang[i] = atan2(sides[i].ny, sides[i].nx);
  for (int i = 1; i < 4; ++i) {
    for (int j = i; j > 0 && side_ang[j] < side_ang[j - 1]; --j) {
      swap(side_ang[j], side_ang[j - 1]);
      swap(sides[j], sides[j - 1]);
    }
  }

  Quad quad{};
  for (int s = 0; s < 4; ++s) {
    const BlurLine &l0 = sides[(s + 3) & 3];
    const BlurLine &l1 = sides[s];
    double det = l0.nx * l1.ny - l0.ny * l1.nx;
    if (abs(det) < 1e-4)
      return false;
    double x = (l0.ny * l1.d - l1.ny * l0.d) / det;
    double y = (l1.nx * l0.d - l0.nx * l1.d) / det;
    if (!(isfinite(x) && isfinite(y)) || x < -120.0 || x > im.w + 120.0 ||
        y < -120.0 || y > im.h + 120.0)
      return false;
    quad[s] = {x, y};
  }
  if ((quad[1] - quad[0]).cross(quad[2] - quad[0]) < 0.0)
    swap(quad[1], quad[3]);

  for (int i = 0; i < 4; ++i) {
    P v = quad[(i + 1) & 3] - quad[i], d = quad[(i + 3) & 3] - quad[i];
    if (v.sq() < 144.0 || v.cross(d) < 3.0 * v.len())
      return false;
  }

  const double outer_r = l.edge;
  H H_centered = fromQuad(quad, outer_r);
  if (!((abs(H_centered.g) + abs(H_centered.h)) * outer_r < 0.85))
    return false;
  H H_cell = H_centered.shift(-0.5 * side, -0.5 * side);

  // Pre-decode forward-blurred boundary alignment (or sharp 5x5 saddle snap when L < 4 px)
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;
  const int border_sub = int(lround((outer_r - 0.5 * side) * 4.0));
  buildSubpixelDirPsf(H_cell, side, blur_theta, blur_len, sc.K_dir);

  for (int sy = 0; sy < sh; ++sy) {
    for (int sx = 0; sx < sw; ++sx) {
      int mx = sx - kBlurMPad, my = sy - kBlurMPad;
      if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
        sc.corner_frame[size_t(sy) * sw + sx] = 0.0f;
      } else if (!is_sheet && mx >= -border_sub && mx < side * 4 + border_sub &&
                 my >= -border_sub && my < side * 4 + border_sub) {
        sc.corner_frame[size_t(sy) * sw + sx] = -1.0f;
      } else {
        sc.corner_frame[size_t(sy) * sw + sx] = 1.0f;
      }
      int dist_out =
          is_sheet
              ? max({-mx, mx - (side * 4 - 1), -my, my - (side * 4 - 1)})
              : max({-(mx + border_sub), mx - (side * 4 + border_sub - 1),
                     -(my + border_sub), my - (side * 4 + border_sub - 1)});
      sc.fit_mask[size_t(sy) * sw + sx] =
          (is_sheet ? (dist_out >= -4 && dist_out <= 6)
                    : (dist_out >= -(border_sub + 3) && dist_out <= 6))
              ? 1u
              : 0u;
    }
  }

  if (blur_len < 4.0 && l.grid) {
    refineSharpCornerSaddles(im, side, sc, H_cell);
  } else {
    memset(sc.R_pip, 0, size_t(sw * sh) * sizeof(float));
    for (int sy = kBlurR; sy < sh - kBlurR; ++sy) {
      for (int sx = kBlurR; sx < sw - kBlurR; ++sx) {
        float acc = 0.0f;
        for (int dy = -kBlurR; dy <= kBlurR; ++dy)
          for (int dx = -kBlurR; dx <= kBlurR; ++dx)
            acc += sc.K_dir[dy + kBlurR][dx + kBlurR] *
                   sc.corner_frame[size_t(sy - dy) * sw + (sx - dx)];
        sc.R_pip[size_t(sy) * sw + sx] = acc;
      }
    }
    alignHomographyToBlurredTemplate(im, side, sc.R_pip, sc.fit_mask, 5, 1e-2,
                                     sc, H_cell);
  }

  // OTF-aware 90-degree corner-saddle parity canonicalization for CSHC-16 profiles
  if (l.grid) {
    buildSubpixelDirPsf(H_cell, side, blur_theta, blur_len, sc.K_dir);
    memset(sc.corner_frame, 0, size_t(sw * sh) * sizeof(float));
    for (int sy = 0; sy < sh; ++sy) {
      for (int sx = 0; sx < sw; ++sx) {
        int mx = sx - kBlurMPad, my = sy - kBlurMPad;
        if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
          int lx = mx & 3, ly = my & 3;
          if ((lx == 0 || lx == 3) && (ly == 0 || ly == 3))
            sc.corner_frame[size_t(sy) * sw + sx] = (lx == ly) ? 1.0f : -1.0f;
        }
      }
    }
    double otf_corr = 0.0;
    for (int cy_i = 0; cy_i < side; ++cy_i) {
      for (int cx_i = 0; cx_i < side; ++cx_i) {
        constexpr int kCorners[4][2] = {{0, 0}, {3, 0}, {0, 3}, {3, 3}};
        for (const auto &c : kCorners) {
          int sx = kBlurMPad + cx_i * 4 + c[0];
          int sy = kBlurMPad + cy_i * 4 + c[1];
          float pred_c = 0.0f;
          for (int dy = -kBlurR; dy <= kBlurR; ++dy)
            for (int dx = -kBlurR; dx <= kBlurR; ++dx)
              pred_c += sc.K_dir[dy + kBlurR][dx + kBlurR] *
                        sc.corner_frame[size_t(sy - dy) * sw + (sx - dx)];
          double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
          double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
          P ip = H_cell(u, v);
          double obs = sampleClamped(im, ip.x, ip.y) - 129.0;
          otf_corr += obs * double(pred_c);
        }
      }
    }
    if (otf_corr < 0.0) {
      double hc = 0.5 * side;
      H_cell = H_cell.shift(hc, hc).turn().shift(-hc, -hc);
    }
  }

  out_H = H_cell;
  return true;
}

bool extractBgCanceledCells(const Image &im, Layout l, double blur_theta,
                            double blur_len, const H &H_cell,
                            BlurFixedScratch &sc) {
  const bool is_sheet = l.sheet;
  const bool has_corners = l.grid;
  const int side = l.cells();
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;
  const int border_sub = int(lround((l.edge - 0.5 * side) * 4.0));

  double white_sum = 0.0, black_sum = 0.0;
  int white_cnt = 0, black_cnt = 0;

  for (int sy = 0; sy < sh; ++sy) {
    for (int sx = 0; sx < sw; ++sx) {
      float acc = 0.0f;
      for (int qy = 0; qy < 2; ++qy) {
        for (int qx = 0; qx < 2; ++qx) {
          double u = (double(sx - kBlurMPad) + 0.25 + 0.5 * qx) * 0.25;
          double v = (double(sy - kBlurMPad) + 0.25 + 0.5 * qy) * 0.25;
          P ip = H_cell(u, v);
          acc += float(sampleClamped(im, ip.x, ip.y));
        }
      }
      float val = 0.25f * acc;
      sc.sub_raw[size_t(sy) * sw + sx] = val;
      int mx = sx - kBlurMPad, my = sy - kBlurMPad;
      int out_d =
          is_sheet
              ? max({-mx, mx - (side * 4 - 1), -my, my - (side * 4 - 1)})
              : max({-(mx + border_sub), mx - (side * 4 + border_sub - 1),
                     -(my + border_sub), my - (side * 4 + border_sub - 1)});
      if (out_d >= (is_sheet ? 7 : 2)) {
        white_sum += val;
        ++white_cnt;
      }
      if (!is_sheet && mx >= -(border_sub - 1) &&
          mx < side * 4 + (border_sub - 1) && my >= -(border_sub - 1) &&
          my < side * 4 + (border_sub - 1) &&
          (mx < -1 || mx >= side * 4 + 1 || my < -1 || my >= side * 4 + 1)) {
        black_sum += val;
        ++black_cnt;
      }
    }
  }

  double payload_sum = 0.0;
  for (int sy = kBlurMPad; sy < kBlurMPad + side * 4; ++sy)
    for (int sx = kBlurMPad; sx < kBlurMPad + side * 4; ++sx)
      payload_sum += sc.sub_raw[size_t(sy) * sw + sx];
  double payload_mean = payload_sum / double(side * 4 * side * 4);
  double white_lvl = (white_cnt > 10) ? (white_sum / white_cnt) : 230.0;
  double half_span = max(16.0, white_lvl - payload_mean);
  if (!is_sheet && black_cnt > 10 && blur_len < 18.0) {
    double black_lvl = black_sum / black_cnt;
    if (white_lvl - black_lvl < 24.0)
      return false;
    payload_mean = 0.5 * (white_lvl + black_lvl);
    half_span = max(16.0, 0.5 * (white_lvl - black_lvl));
  } else if (white_lvl - payload_mean < 14.0) {
    return false;
  }

  for (int i = 0; i < sw * sh; ++i)
    sc.sub_obs[i] =
        clamp(float((double(sc.sub_raw[i]) - payload_mean) / half_span), -1.35f,
              1.35f);

  for (int sy = 0; sy < sh; ++sy) {
    for (int sx = 0; sx < sw; ++sx) {
      int mx = sx - kBlurMPad, my = sy - kBlurMPad;
      if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
        int lx = mx & 3, ly = my & 3;
        if (has_corners && (lx == 0 || lx == 3) && (ly == 0 || ly == 3))
          sc.corner_frame[size_t(sy) * sw + sx] = (lx == ly) ? 1.0f : -1.0f;
        else
          sc.corner_frame[size_t(sy) * sw + sx] = 0.0f;
      } else if (!is_sheet && mx >= -border_sub && mx < side * 4 + border_sub &&
                 my >= -border_sub && my < side * 4 + border_sub) {
        sc.corner_frame[size_t(sy) * sw + sx] = -1.0f;
      } else {
        sc.corner_frame[size_t(sy) * sw + sx] = 1.0f;
      }
    }
  }

  buildSubpixelDirPsf(H_cell, side, blur_theta, blur_len, sc.H_psf);
  memset(sc.b_cont, 0, size_t(side * side) * sizeof(float));

  auto convAt = [&](const float *grid, int sx, int sy) -> float {
    float acc = 0.0f;
    for (int dy = -kBlurR; dy <= kBlurR; ++dy) {
      const float *r = grid + size_t(sy - dy) * sw + sx;
      for (int dx = -kBlurR; dx <= kBlurR; ++dx)
        acc += sc.H_psf[dy + kBlurR][dx + kBlurR] * r[-dx];
    }
    return acc;
  };

  auto slotWeight = [&](int lx, int ly) -> float {
    if (!has_corners)
      return 1.0f;
    if ((lx == 0 || lx == 3) && (ly == 0 || ly == 3))
      return 0.0f;
    return (lx >= 1 && lx <= 2 && ly >= 1 && ly <= 2) ? 1.0f : 0.75f;
  };

  auto runLandweberCoarse = [&](int n_iters) {
    constexpr int kTplW = 4 + 2 * kBlurR; // 14
    float body_tpl_norm2 = 0.0f;
    for (int oy = -kBlurR; oy < 4 + kBlurR; ++oy) {
      for (int ox = -kBlurR; ox < 4 + kBlurR; ++ox) {
        float acc = 0.0f;
        for (int ly = 0; ly < 4; ++ly) {
          for (int lx = 0; lx < 4; ++lx) {
            float ws = slotWeight(lx, ly);
            if (ws == 0.0f)
              continue;
            int ky = oy - ly, kx = ox - lx;
            if (kx >= -kBlurR && kx <= kBlurR && ky >= -kBlurR && ky <= kBlurR)
              acc += ws * sc.H_psf[ky + kBlurR][kx + kBlurR];
          }
        }
        sc.body_tpl[oy + kBlurR][ox + kBlurR] = acc;
        body_tpl_norm2 += acc * acc;
      }
    }
    body_tpl_norm2 = max(1e-3f, body_tpl_norm2);
    const float step_gain = 0.75f / body_tpl_norm2;

    // 1. Precompute static corner/border residual R_0 = sub_obs - H_psf * corner_frame
    //    and correlate g0_cell[cy, cx] = <R_0, body_tpl_{cx, cy}> ONCE!
    //    Because kBlurMPad == 2 * kBlurR (10), every cell's 14x14 support lies
    //    strictly inside [kBlurR, sw - kBlurR)^2 with zero boundary clipping!
    for (int sy = kBlurR; sy < sh - kBlurR; ++sy)
      for (int sx = kBlurR; sx < sw - kBlurR; ++sx)
        sc.R_pip[size_t(sy) * sw + sx] =
            sc.sub_obs[size_t(sy) * sw + sx] - convAt(sc.corner_frame, sx, sy);

    for (int cy = 0; cy < side; ++cy) {
      for (int cx = 0; cx < side; ++cx) {
        const int bx0 = kBlurMPad + cx * 4, by0 = kBlurMPad + cy * 4;
        float g0 = 0.0f;
        for (int oy = -kBlurR; oy < 4 + kBlurR; ++oy)
          for (int ox = -kBlurR; ox < 4 + kBlurR; ++ox)
            g0 += sc.R_pip[size_t(by0 + oy) * sw + (bx0 + ox)] *
                  sc.body_tpl[oy + kBlurR][ox + kBlurR];
        sc.g0_cell[cy * side + cx] = g0;
      }
    }

    // 2. Precompute shift-invariant 7x7 cell-domain Toeplitz Gram stencil G[dy+3][dx+3]
    //    (49 floats: |4*dx| < 14 <=> |dx| <= 3).
    float G_cell[7][7]{};
    for (int dy = -3; dy <= 3; ++dy) {
      const int u_lo = max(0, 4 * dy), u_hi = min(kTplW, kTplW + 4 * dy);
      for (int dx = -3; dx <= 3; ++dx) {
        const int v_lo = max(0, 4 * dx), v_hi = min(kTplW, kTplW + 4 * dx);
        float s = 0.0f;
        for (int u = u_lo; u < u_hi; ++u)
          for (int v = v_lo; v < v_hi; ++v)
            s += sc.body_tpl[u][v] * sc.body_tpl[u - 4 * dy][v - 4 * dx];
        G_cell[dy + 3][dx + 3] = s;
      }
    }

    // 3. Exact synchronous Jacobi Landweber iterations in cell domain (~45x fewer FMAs!)
    for (int it = 0; it < n_iters; ++it) {
      for (int cy = 0; cy < side; ++cy) {
        const int dy_lo = max(-3, -cy), dy_hi = min(3, side - 1 - cy);
        for (int cx = 0; cx < side; ++cx) {
          const int dx_lo = max(-3, -cx), dx_hi = min(3, side - 1 - cx);
          float g_dot = 0.0f;
          for (int dy = dy_lo; dy <= dy_hi; ++dy) {
            const float *g_row = G_cell[dy + 3] + 3;
            const float *b_row = sc.b_cont + (cy + dy) * side + cx;
            for (int dx = dx_lo; dx <= dx_hi; ++dx)
              g_dot += g_row[dx] * b_row[dx];
          }
          const float grad = sc.g0_cell[cy * side + cx] - g_dot;
          sc.b_next[cy * side + cx] =
              clamp(sc.b_cont[cy * side + cx] + step_gain * grad, -1.15f, 1.15f);
        }
      }
      memcpy(sc.b_cont, sc.b_next, size_t(side * side) * sizeof(float));
    }
  };

  runLandweberCoarse(9);

  // Stacked full-board 85-parameter centrosymmetric 13x13 PSF identification
  {
    memcpy(sc.full_bg, sc.corner_frame, size_t(sw * sh) * sizeof(float));
    for (int cy = 0; cy < side; ++cy) {
      for (int cx = 0; cx < side; ++cx) {
        int bx0 = kBlurMPad + cx * 4, by0 = kBlurMPad + cy * 4;
        float bc = sc.b_cont[cy * side + cx];
        float bv = (abs(bc) >= 0.45f) ? ((bc >= 0.0f) ? 1.0f : -1.0f) : bc;
        for (int ly = 0; ly < 4; ++ly) {
          for (int lx = 0; lx < 4; ++lx) {
            float ws = slotWeight(lx, ly);
            if (ws > 0.0f)
              sc.full_bg[size_t(by0 + ly) * sw + (bx0 + lx)] = ws * bv;
          }
        }
      }
    }

    buildErasedSubMask(l.mask, is_sheet, sw, sh, sc.erased_sub);
    sc.psf_eq = {};
    for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
      for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
        if ((((sx >> 2) + (sy >> 2) + sx + sy) & 1) != 0 ||
            sc.erased_sub[size_t(sy) * sw + sx])
          continue;
        int mx = sx - kBlurMPad, my = sy - kBlurMPad;
        bool in_board = (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4);
        bool is_rim = has_corners && in_board &&
                      !(((mx & 3) == 0 || (mx & 3) == 3) &&
                        ((my & 3) == 0 || (my & 3) == 3)) &&
                      !((mx & 3) >= 1 && (mx & 3) <= 2 && (my & 3) >= 1 &&
                        (my & 3) <= 2);
        double wt = is_rim ? 0.5 : (in_board ? 2.0 : 1.0);
        memset(sc.psf_row, 0, sizeof(sc.psf_row));
        for (int dy = -kBlurR; dy <= kBlurR; ++dy)
          for (int dx = -kBlurR; dx <= kBlurR; ++dx)
            sc.psf_row[tapToParam(dx, dy)] +=
                double(sc.full_bg[size_t(sy - dy) * sw + (sx - dx)]);
        addSparsePsfEq(sc.psf_eq, sc.psf_row, double(sc.sub_obs[size_t(sy) * sw + sx]), wt);
      }
    }
    memset(sc.psf_row, 0, sizeof(sc.psf_row));
    for (int dy = -kBlurR; dy <= kBlurR; ++dy)
      for (int dx = -kBlurR; dx <= kBlurR; ++dx)
        sc.psf_row[tapToParam(dx, dy)] += 1.0;
    sc.psf_eq.add(sc.psf_row, 1.0, 50.0);

    if (sc.psf_eq.solve(sc.psf_sol, 2.5e-2)) {
      float psum = 0.0f;
      for (int dy = -kBlurR; dy <= kBlurR; ++dy) {
        for (int dx = -kBlurR; dx <= kBlurR; ++dx) {
          float v = max(0.0f, float(sc.psf_sol[tapToParam(dx, dy)]));
          sc.H_psf[dy + kBlurR][dx + kBlurR] = v;
          psum += v;
        }
      }
      if (psum > 0.1f) {
        for (int j = 0; j < kBlurK; ++j)
          for (int i = 0; i < kBlurK; ++i)
            sc.H_psf[j][i] /= psum;
      }
    }
  }

  runLandweberCoarse(4);

  if (!has_corners)
    return true; // CARACAL_FAR uses unmixed sc.b_cont[0..63] directly

  // Zero-bias expected background cancellation + 8x8 Linear-MMSE soft-aperture pip unmixing
  memcpy(sc.full_bg, sc.corner_frame, size_t(sw * sh) * sizeof(float));
  for (int cy = 0; cy < side; ++cy) {
    for (int cx = 0; cx < side; ++cx) {
      int idx = cy * side + cx;
      float bc = sc.b_cont[idx];
      sc.b_sign[idx] = (bc >= 0.0f) ? 1.0f : -1.0f;
      float bv = (abs(bc) >= 0.40f) ? sc.b_sign[idx] : bc;
      int bx0 = kBlurMPad + cx * 4, by0 = kBlurMPad + cy * 4;
      for (int ly = 0; ly < 4; ++ly) {
        for (int lx = 0; lx < 4; ++lx) {
          float ws = slotWeight(lx, ly);
          if (ws > 0.0f)
            sc.full_bg[size_t(by0 + ly) * sw + (bx0 + lx)] = ws * bv;
        }
      }
    }
  }

  memset(sc.R_pip, 0, size_t(sw * sh) * sizeof(float));
  for (int sy = kBlurR; sy < sh - kBlurR; ++sy)
    for (int sx = kBlurR; sx < sw - kBlurR; ++sx)
      sc.R_pip[size_t(sy) * sw + sx] =
          sc.sub_obs[size_t(sy) * sw + sx] - convAt(sc.full_bg, sx, sy);

  double G_pip[8][8]{};
  for (int s1 = 0; s1 < 8; ++s1) {
    int x1 = kCellEdge[s1] & 3, y1 = kCellEdge[s1] >> 2;
    for (int s2 = s1; s2 < 8; ++s2) {
      int x2 = kCellEdge[s2] & 3, y2 = kCellEdge[s2] >> 2;
      int dx_s = x2 - x1, dy_s = y2 - y1;
      double dot = 0.0;
      for (int ky = -kBlurR; ky <= kBlurR; ++ky) {
        int ky2 = ky - dy_s;
        if (ky2 < -kBlurR || ky2 > kBlurR)
          continue;
        for (int kx = -kBlurR; kx <= kBlurR; ++kx) {
          int kx2 = kx - dx_s;
          if (kx2 < -kBlurR || kx2 > kBlurR)
            continue;
          dot += double(sc.H_psf[ky + kBlurR][kx + kBlurR]) *
                 double(sc.H_psf[ky2 + kBlurR][kx2 + kBlurR]);
        }
      }
      G_pip[s1][s2] = G_pip[s2][s1] = dot;
    }
  }
  const double reg_mu = max(1e-4, 0.14 * G_pip[0][0]);
  double G_inv[8][8]{};
  {
    double L[8][8]{};
    bool chol_ok = true;
    for (int r = 0; r < 8 && chol_ok; ++r) {
      for (int c = 0; c <= r; ++c) {
        double v = G_pip[r][c] + ((r == c) ? (reg_mu * (1.0 + 1e-12) + 1e-12) : 0.0);
        for (int k = 0; k < c; ++k)
          v -= L[r][k] * L[c][k];
        if (r == c) {
          if (!(v > 1e-13 && isfinite(v))) {
            chol_ok = false;
            break;
          }
          L[r][r] = sqrt(v);
        } else {
          L[r][c] = v / L[c][c];
        }
      }
    }
    if (chol_ok) {
      for (int col = 0; col < 8; ++col) {
        double y[8]{};
        for (int r = 0; r < 8; ++r) {
          double v = (r == col) ? 1.0 : 0.0;
          for (int k = 0; k < r; ++k)
            v -= L[r][k] * y[k];
          y[r] = v / L[r][r];
        }
        for (int r = 7; r >= 0; --r) {
          double v = y[r];
          for (int k = r + 1; k < 8; ++k)
            v -= L[k][r] * G_inv[k][col];
          G_inv[r][col] = v / L[r][r];
        }
      }
    } else {
      const double diag_inv = 1.0 / max(1e-3, G_pip[0][0]);
      for (int col = 0; col < 8; ++col)
        G_inv[col][col] = diag_inv;
    }
  }

  const int scale = is_sheet ? 30 : 90;
  for (int cy = 0; cy < side; ++cy) {
    for (int cx = 0; cx < side; ++cx) {
      int idx = cy * side + cx;
      auto &cw = sc.cells[idx];
      int bx0 = kBlurMPad + cx * 4, by0 = kBlurMPad + cy * 4;
      float b_sign = sc.b_sign[idx];
      float b_mag = clamp(abs(sc.b_cont[idx]), 0.15f, 1.0f);
      cw.body_b = double(b_sign * b_mag);
      cw.z2 = 4.0 * double(b_mag * b_mag);

      double mf[8]{};
      for (int s = 0; s < 8; ++s) {
        int lx = kCellEdge[s] & 3, ly = kCellEdge[s] >> 2;
        int px = bx0 + lx, py = by0 + ly;
        double corr = 0.0;
        for (int dy = -kBlurR; dy <= kBlurR; ++dy) {
          const float *r = sc.R_pip + size_t(py + dy) * sw + px;
          for (int dx = -kBlurR; dx <= kBlurR; ++dx)
            corr += double(sc.H_psf[dy + kBlurR][dx + kBlurR]) * double(r[dx]);
        }
        mf[s] = corr;
      }

      for (int s = 0; s < 8; ++s) {
        double delta_s = 0.0;
        for (int k = 0; k < 8; ++k)
          delta_s += G_inv[s][k] * mf[k];
        double z_rec = clamp(0.75 * cw.body_b + delta_s, -1.25, 1.25);
        cw.ez_mf[s] = z_rec;
        cw.z2 += z_rec * z_rec;
      }

      double S_i = 4.0 * cw.body_b;
      for (int s = 0; s < 8; ++s)
        S_i += cw.ez_mf[s];

      for (int sneg = 0; sneg < 2; ++sneg) {
        double Fn[4];
        for (int p = 0; p < 4; ++p)
          Fn[p] = clamp((S_i - 2.0 * cw.ez_mf[slot(4 * sneg + p)]) / 12.0, -1.0,
                        1.0);
        const int16_t h0 =
            int16_t(lround(scale * (Fn[0] + Fn[1] + Fn[2] + Fn[3])));
        const int16_t h1 =
            int16_t(lround(scale * (Fn[0] - Fn[1] + Fn[2] - Fn[3])));
        const int16_t h2 =
            int16_t(lround(scale * (Fn[0] + Fn[1] - Fn[2] - Fn[3])));
        const int16_t h3 =
            int16_t(lround(scale * (Fn[0] - Fn[1] - Fn[2] + Fn[3])));
        cw.hat[sneg][0] = h0;
        cw.hat[sneg][1] = h1;
        cw.hat[sneg][2] = h2;
        cw.hat[sneg][3] = h3;
      }
    }
  }
  return true;
}

// Decision-Directed Pilot-Aided Anisotropic PSF & Homography Super-Resolution:
// Once FEC + 5-Axis VTC verify decoded_id, the exact binary marker template is
// 100% known, eliminating asymmetric motion-blur border pose drift with 0 pixel deconvolution.
void superResolvePoseWithDecodedId(const Image &im, Layout l, int decoded_id,
                                   bool payload_inv, BlurFixedScratch &sc,
                                   H &H_cell) {
  const bool is_sheet = l.sheet;
  const int side = l.cells();
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;
  const int border_sub = int(lround((l.edge - 0.5 * side) * 4.0));
  buildErasedSubMask(l.mask, is_sheet, sw, sh, sc.erased_sub);

  for (int sy = 0; sy < sh; ++sy) {
    for (int sx = 0; sx < sw; ++sx) {
      int mx = sx - kBlurMPad, my = sy - kBlurMPad;
      if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
        int bit = l.grid ? (micro(decoded_id, mx, my, is_sheet) != 0)
                         : (sign(word(decoded_id), (mx >> 2) + 8 * (my >> 2)) > 0);
        if (payload_inv)
          bit ^= 1;
        sc.full_bg[size_t(sy) * sw + sx] = bit ? 1.0f : -1.0f;
      } else if (!is_sheet && mx >= -border_sub && mx < side * 4 + border_sub &&
                 my >= -border_sub && my < side * 4 + border_sub) {
        sc.full_bg[size_t(sy) * sw + sx] = -1.0f;
      } else {
        sc.full_bg[size_t(sy) * sw + sx] = 1.0f;
      }
      bool use_pt = false;
      if (sy >= kBlurR + 1 && sy < sh - kBlurR - 1 && sx >= kBlurR + 1 &&
          sx < sw - kBlurR - 1 && !sc.erased_sub[size_t(sy) * sw + sx]) {
        use_pt = !is_sheet || (((mx & 1) == 0) && ((my & 1) == 0));
      }
      sc.fit_mask[size_t(sy) * sw + sx] = use_pt ? 1u : 0u;
    }
  }

  for (int outer = 0; outer < 2; ++outer) {
    double w_sum = 0.0, p_sum = 0.0;
    int w_cnt = 0, p_cnt = 0;
    for (int sy = 0; sy < sh; ++sy) {
      for (int sx = 0; sx < sw; ++sx) {
        double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
        double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
        P ip = H_cell(u, v);
        float val = float(sampleClamped(im, ip.x, ip.y));
        sc.sub_obs[size_t(sy) * sw + sx] = val;
        int mx = sx - kBlurMPad, my = sy - kBlurMPad;
        if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
          p_sum += val;
          ++p_cnt;
        } else if (mx < -(border_sub + 2) || mx >= side * 4 + (border_sub + 2) ||
                   my < -(border_sub + 2) || my >= side * 4 + (border_sub + 2)) {
          w_sum += val;
          ++w_cnt;
        }
      }
    }
    double mid = (p_cnt > 0) ? (p_sum / p_cnt) : 129.0;
    double span = max(16.0, ((w_cnt > 0) ? (w_sum / w_cnt) : 230.0) - mid);
    for (int i = 0; i < sw * sh; ++i)
      sc.sub_obs[i] = float((double(sc.sub_obs[i]) - mid) / span);

    sc.psf_eq = {};
    for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
      for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
        if ((((sx >> 2) + (sy >> 2) + sx + sy) & 1) != 0 ||
            sc.erased_sub[size_t(sy) * sw + sx])
          continue;
        memset(sc.psf_row, 0, sizeof(sc.psf_row));
        for (int dy = -kBlurR; dy <= kBlurR; ++dy)
          for (int dx = -kBlurR; dx <= kBlurR; ++dx)
            sc.psf_row[tapToParam(dx, dy)] +=
                double(sc.full_bg[size_t(sy - dy) * sw + (sx - dx)]);
        addSparsePsfEq(sc.psf_eq, sc.psf_row, double(sc.sub_obs[size_t(sy) * sw + sx]), 1.0);
      }
    }
    memset(sc.psf_row, 0, sizeof(sc.psf_row));
    for (int dy = -kBlurR; dy <= kBlurR; ++dy)
      for (int dx = -kBlurR; dx <= kBlurR; ++dx)
        sc.psf_row[tapToParam(dx, dy)] += 1.0;
    sc.psf_eq.add(sc.psf_row, 1.0, 40.0);

    for (int j = 0; j < kBlurK; ++j)
      for (int i = 0; i < kBlurK; ++i)
        sc.H_psf[j][i] = 0.0f;

    if (sc.psf_eq.solve(sc.psf_sol, 1.5e-2)) {
      float psum = 0.0f;
      for (int dy = -kBlurR; dy <= kBlurR; ++dy) {
        for (int dx = -kBlurR; dx <= kBlurR; ++dx) {
          float v = max(0.0f, float(sc.psf_sol[tapToParam(dx, dy)]));
          sc.H_psf[dy + kBlurR][dx + kBlurR] = v;
          psum += v;
        }
      }
      if (psum > 0.1f) {
        for (int j = 0; j < kBlurK; ++j)
          for (int i = 0; i < kBlurK; ++i)
            sc.H_psf[j][i] /= psum;
      } else {
        sc.H_psf[kBlurR][kBlurR] = 1.0f;
      }
    } else {
      sc.H_psf[kBlurR][kBlurR] = 1.0f;
    }

    for (int i = 0; i < sw * sh; ++i)
      sc.R_pip[i] = 1.0f;
    for (int sy = kBlurR; sy < sh - kBlurR; ++sy) {
      for (int sx = kBlurR; sx < sw - kBlurR; ++sx) {
        float acc = 0.0f;
        for (int dy = -kBlurR; dy <= kBlurR; ++dy)
          for (int dx = -kBlurR; dx <= kBlurR; ++dx)
            acc += sc.H_psf[dy + kBlurR][dx + kBlurR] *
                   sc.full_bg[size_t(sy - dy) * sw + (sx - dx)];
        sc.R_pip[size_t(sy) * sw + sx] = acc;
      }
    }
    alignHomographyToBlurredTemplate(im, side, sc.R_pip, sc.fit_mask,
                                     (outer == 0) ? 4 : 3, 5e-3, sc, H_cell);
  }
}

bool decodeFarFromUnmixedBodies(const Image &im, Layout l, double blur_len,
                                H H_cell, BlurFixedScratch &sc, Hit &out) {
  bool allow_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
  bool allow_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
  double norm = 0.0;
  for (int i = 0; i < 64; ++i) {
    int8_t v = int8_t(clamp(lround(120.0 * double(sc.b_cont[i])), -127L, 127L));
    sc.far_y[i] = v;
    norm += double(v) * double(v);
  }
  if (norm < 40000.0)
    return false;

  int id = -1, best = -20000, next = -20000, rot = 0;
  uint8_t hit_mir = 0, raw_inv = 0;
  if (!l.mask ||
      (rotMask8(l.mask) == l.mask && mirrorMask8(l.mask) == l.mask)) {
    int8_t obs[64];
    for (int k = 0; k < 64; ++k)
      obs[k] = (l.mask >> k & 1) ? 0 : sc.far_y[k];
    caracal_score_t r{};
    caracal_score(l.mask ? obs : sc.far_y, l.backend, &r);
    if (r.id < 0 || (r.mirrored && !allow_mir))
      return false;
    if (im.invert ? (r.inverted != 0) : (r.inverted && !allow_inv))
      return false;
    id = r.id;
    best = r.best;
    next = r.next;
    rot = r.rot;
    hit_mir = r.mirrored;
    raw_inv = r.inverted;
  } else {
    int8_t cur[64];
    memcpy(cur, sc.far_y, 64);
    for (int j = 0; j < 4; ++j) {
      for (int mir = 0; mir < 2; ++mir) {
        int8_t *yc = sc.far_orient[mir * 4 + j];
        memcpy(yc, cur, 64);
        if (mir) {
          for (int row = 0; row < 8; ++row)
            for (int col = 0; col < 4; ++col)
              swap(yc[row * 8 + col], yc[row * 8 + (7 - col)]);
        }
        for (int k = 0; k < 64; ++k)
          if (l.mask >> k & 1)
            yc[k] = 0;
      }
      int8_t tmp[64];
      for (int k = 0; k < 64; ++k)
        tmp[k] = cur[k % 8 * 8 + 7 - k / 8];
      memcpy(cur, tmp, 64);
    }
    caracal_score_t r = scoreAsymD4(l.asym_lut, sc.far_orient, l.backend);
    if (r.id < 0 || (r.mirrored && !allow_mir))
      return false;
    if (im.invert ? (r.inverted != 0) : (r.inverted && !allow_inv))
      return false;
    id = r.id;
    best = r.best;
    next = r.next;
    rot = r.rot;
    hit_mir = r.mirrored;
    raw_inv = r.inverted;
  }

  H h_centered = H_cell.shift(4.0, 4.0);
  for (int j = 0; j < rot; ++j) {
    h_centered = h_centered.turn();
    int8_t tmp[64];
    for (int k = 0; k < 64; ++k)
      tmp[k] = sc.far_y[k % 8 * 8 + 7 - k / 8];
    memcpy(sc.far_y, tmp, 64);
  }
  if (hit_mir) {
    h_centered = h_centered.flipX();
    for (int row = 0; row < 8; ++row)
      for (int col = 0; col < 4; ++col)
        swap(sc.far_y[row * 8 + col], sc.far_y[row * 8 + (7 - col)]);
  }
  if (raw_inv) {
    for (int k = 0; k < 64; ++k)
      sc.far_y[k] = int8_t(-clamp(int(sc.far_y[k]), -127, 127));
  }
  if (l.mask) {
    norm = 0.0;
    for (int i = 0; i < 64; ++i) {
      if (l.mask >> i & 1)
        sc.far_y[i] = 0;
      norm += double(sc.far_y[i]) * double(sc.far_y[i]);
    }
    if (norm < 40000.0)
      return false;
  }

  double l2 = sqrt(norm);
  double margin = (best - next) / l2;
  if (margin < 0.85 || best < 4.55 * l2)
    return false;
  U wd = word(id);
  double prior_debit =
      14.5 + (allow_mir ? 1.0 : 0.0) + (allow_inv ? 1.0 : 0.0);
  double bits = -100.0;
  for (double b : {0.5, 1.0, 2.0, 4.0, 8.0}) {
    double s = -prior_debit - log2(5.0), sc_k = b * 8.0 / l2;
    for (int j = 0; j < 64; ++j)
      s += logEvidence(sc.far_y[j] * sign(wd, j) * sc_k);
    bits = max(bits, s);
  }
  if (bits < 12.0)
    return false;

  H H_canon_cell = h_centered.shift(-4.0, -4.0);
  if ((l.flags & CARACAL_FLAG_REFINE) && blur_len >= 4.0)
    superResolvePoseWithDecodedId(im, l, id, raw_inv != 0, sc, H_canon_cell);

  out = {};
  out.h = H_canon_cell.shift(4.0, 4.0);
  out.id = id;
  out.bits = bits;
  out.margin = margin;
  out.mirrored = hit_mir;
  out.inverted = im.invert ? 1 : raw_inv;
  out.payload_inverted_only = (!im.invert && raw_inv != 0);
  return true;
}

} // namespace

// Zero-IMU Blind Motion-Blur Estimator (< 0.2 ms, < 900 B stack, 0 workspace).
double estimateMotionBlurLength(Image im, double &theta_out) {
  theta_out = 0.0;
  if (im.w < 96 || im.h < 96)
    return 0.0;

  const int mx = min(40, im.w / 6), my = min(40, im.h / 6);
  double gxx = 0.0, gxy = 0.0, gyy = 0.0;
  for (int y = my; y < im.h - my; y += 2) {
    for (int x = mx; x < im.w - mx; x += 2) {
      double gx = double(im.at(x + 1, y)) - double(im.at(x - 1, y));
      double gy = double(im.at(x, y + 1)) - double(im.at(x, y - 1));
      double mag2 = gx * gx + gy * gy;
      if (mag2 < 144.0)
        continue;
      gxx += gx * gx;
      gxy += gx * gy;
      gyy += gy * gy;
    }
  }
  double aniso = hypot(gxx - gyy, 2.0 * gxy) / max(1.0, gxx + gyy);
  if (aniso < 0.04)
    return 0.0;

  double theta = 0.5 * atan2(2.0 * gxy, gxx - gyy) + 0.5 * pi;
  while (theta < 0.0)
    theta += pi;
  while (theta >= pi)
    theta -= pi;
  theta_out = theta;

  double ux = cos(theta), uy = sin(theta);
  auto smoothPt = [&](double px, double py) -> double {
    return 0.5 * sampleClamped(im, px, py) +
           0.25 * (sampleClamped(im, px - uy, py + ux) +
                   sampleClamped(im, px + uy, py - ux));
  };
  auto dirGrad = [&](double px, double py) -> double {
    return 0.5 * (smoothPt(px + 1.5 * ux, py + 1.5 * uy) -
                  smoothPt(px - 1.5 * ux, py - 1.5 * uy));
  };

  // Fixed 256-bin histogram (0.25 px resolution over [0, 63.75 px]) -> 512 B stack!
  uint16_t hist[256]{};
  int total_ramps = 0;
  const int rx = min(70, im.w / 5), ry = min(70, im.h / 5);
  const int step_xy = max(4, min(im.w, im.h) / 130);

  for (int y = ry; y < im.h - ry; y += step_xy) {
    for (int x = rx; x < im.w - rx; x += step_xy) {
      double g0 = dirGrad(x, y);
      double ag0 = abs(g0);
      if (ag0 < 2.2)
        continue;
      double gm = dirGrad(x - 2.0 * ux, y - 2.0 * uy);
      double gp = dirGrad(x + 2.0 * ux, y + 2.0 * uy);
      if (abs(gm) > ag0 * 1.05 || abs(gp) > ag0 * 1.05)
        continue;

      double sgn = (g0 > 0.0) ? 1.0 : -1.0;
      double g_th = max(1.1, 0.16 * ag0);
      double s_pos = 0.0, s_neg = 0.0;
      for (int s_step = 1; s_step <= 32; ++s_step) {
        double px = x + s_step * ux, py = y + s_step * uy;
        if (px < 6.0 || px >= im.w - 7.0 || py < 6.0 || py >= im.h - 7.0)
          break;
        double gs = sgn * dirGrad(px, py);
        if (gs < g_th) {
          double prev_gs = sgn * dirGrad(px - ux, py - uy);
          s_pos = (s_step - 1) +
                  ((prev_gs > gs) ? ((prev_gs - g_th) / (prev_gs - gs)) : 0.5);
          break;
        }
        s_pos = double(s_step);
      }
      for (int s_step = 1; s_step <= 32; ++s_step) {
        double px = x - s_step * ux, py = y - s_step * uy;
        if (px < 6.0 || px >= im.w - 7.0 || py < 6.0 || py >= im.h - 7.0)
          break;
        double gs = sgn * dirGrad(px, py);
        if (gs < g_th) {
          double prev_gs = sgn * dirGrad(px + ux, py + uy);
          s_neg = (s_step - 1) +
                  ((prev_gs > gs) ? ((prev_gs - g_th) / (prev_gs - gs)) : 0.5);
          break;
        }
        s_neg = double(s_step);
      }
      double total_delta = abs(smoothPt(x + s_pos * ux, y + s_pos * uy) -
                               smoothPt(x - s_neg * ux, y - s_neg * uy));
      if (total_delta > 95.0 && total_ramps < 65000) {
        double w_est = clamp((s_pos + s_neg) - 2.6, 0.0, 63.75);
        int bin = clamp(int(w_est * 4.0 + 0.5), 0, 255);
        ++hist[bin];
        ++total_ramps;
      }
    }
  }
  if (total_ramps < 8)
    return 0.0;
  int target_rank = (total_ramps * 78) / 100;
  int acc = 0;
  double L_est = 0.0;
  for (int b = 0; b < 256; ++b) {
    acc += hist[b];
    if (acc > target_rank) {
      L_est = 0.25 * double(b);
      break;
    }
  }
  return (L_est < 3.5) ? 0.0 : clamp(L_est, 0.0, 48.0);
}

Hit detectMotionBlur(Image im, Layout l, uint8_t *arena, size_t arena_bytes,
                     const caracal_detection_t *known, int known_count,
                     bool reuse_pass_sat, double pre_blur_len,
                     double pre_blur_theta) {
  if (!arena || im.w < 96 || im.h < 96 || !l.valid())
    return {};

  // Align workspace pointer to 64 B (UBSan-clean on arbitrary caller buffers)
  const uintptr_t raw_addr = reinterpret_cast<uintptr_t>(arena);
  const uintptr_t aligned_addr = (raw_addr + 63u) & ~uintptr_t(63u);
  const size_t pad = size_t(aligned_addr - raw_addr);
  if (pad >= arena_bytes)
    return {};
  uint8_t *ptr = reinterpret_cast<uint8_t *>(aligned_addr);
  size_t rem = arena_bytes - pad;

  const int nx = im.w / 4, ny = im.h / 4;
  const int sx_stride = nx + 1;
  const size_t sat4_elems = size_t(nx + 1) * size_t(ny + 1);
  const int gw = im.w / 8, gh = im.h / 8;
  const size_t g_elems = size_t(gw) * size_t(gh);

  const size_t fixed_bytes = (sizeof(BlurFixedScratch) + 63u) & ~size_t(63u);
  const size_t sat4_bytes =
      (sat4_elems * sizeof(uint64_t) + 63u) & ~size_t(63u);
  const size_t bfs_bytes = (g_elems * sizeof(int32_t) + 63u) & ~size_t(63u);
  const size_t grid_bytes = g_elems * 2;
  if (rem < fixed_bytes + sat4_bytes + bfs_bytes + grid_bytes)
    return {};

  auto *sc = reinterpret_cast<BlurFixedScratch *>(ptr);
  auto *sat4 = reinterpret_cast<uint64_t *>(ptr + fixed_bytes);
  auto *bfs_q = reinterpret_cast<int32_t *>(ptr + fixed_bytes + sat4_bytes);
  auto *dark_grid =
      reinterpret_cast<uint8_t *>(ptr + fixed_bytes + sat4_bytes + bfs_bytes);
  auto *vis = dark_grid + g_elems;

  constexpr uint32_t kBlurPassMagic = 0x424C5552u;
  auto &pc = sc->pass_cache;
  const bool cache_hit =
      reuse_pass_sat && pc.magic == kBlurPassMagic && pc.w == im.w &&
      pc.h == im.h && pc.hflip == uint8_t(im.hflip) &&
      pc.invert == uint8_t(im.invert);

  double blur_theta = 0.0;
  double blur_len = 0.0;

  if (cache_hit) {
    blur_len = pc.blur_len;
    blur_theta = pc.blur_theta;
  } else {
    if (pre_blur_len >= 0.0) {
      blur_len = pre_blur_len;
      blur_theta = im.hflip ? (pi - pre_blur_theta) : pre_blur_theta;
      if (blur_theta >= pi)
        blur_theta -= pi;
    } else {
      blur_len = estimateMotionBlurLength(im, blur_theta);
    }

    // 1. Build 4x4-tile Summed-Area Table (`sat4`, 0.5 B/px) ONCE per (inv, mir) pass!
    for (int x = 0; x <= nx; ++x)
      sat4[x] = 0;
    for (int ty = 0; ty < ny; ++ty) {
      uint64_t row_sum = 0;
      const uint64_t *prev_r = sat4 + size_t(ty) * sx_stride;
      uint64_t *dst_r = sat4 + size_t(ty + 1) * sx_stride;
      dst_r[0] = 0;
      const int y0 = ty * 4;
      for (int tx = 0; tx < nx; ++tx) {
        const int x0 = tx * 4;
        int tsum = 0;
        for (int dy = 0; dy < 4; ++dy)
          for (int dx = 0; dx < 4; ++dx)
            tsum += im.at(x0 + dx, y0 + dy);
        row_sum += uint64_t(tsum);
        dst_r[tx + 1] = prev_r[tx + 1] + row_sum;
      }
    }

    // 2. Segment up to top kMaxBlurCands (32) enclosed dark marker footprints ONCE per pass!
    memset(dark_grid, 0, g_elems);
    memset(vis, 0, g_elems);
    for (int gy = 2; gy < gh - 2; ++gy) {
      for (int gx = 2; gx < gw - 2; ++gx) {
        double m33 = sat4BoxMean(sat4, sx_stride, nx, ny, gx * 8 + 4.0,
                                 gy * 8 + 4.0, 16.0);
        if (m33 < 172.0)
          dark_grid[size_t(gy) * gw + gx] = 1;
      }
    }

    int n_all = 0;
    for (int sy = 3; sy < gh - 3; ++sy) {
      for (int sx = 3; sx < gw - 3; ++sx) {
        int sidx = sy * gw + sx;
        if (!dark_grid[sidx] || vis[sidx])
          continue;
        int q_len = 0;
        bfs_q[q_len++] = sidx;
        vis[sidx] = 1;
        bool touches_edge = false;
        double w_sum = 0.0, x_sum = 0.0, y_sum = 0.0, halo_sum = 0.0;
        int halo_cnt = 0;

        for (int qi = 0; qi < q_len; ++qi) {
          int cur = bfs_q[qi];
          int cx_g = cur % gw, cy_g = cur / gw;
          if (cx_g <= 2 || cx_g >= gw - 3 || cy_g <= 2 || cy_g >= gh - 3)
            touches_edge = true;
          double px = cx_g * 8 + 4.0, py = cy_g * 8 + 4.0;
          double mv = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
          double wt = max(1.0, 180.0 - mv);
          w_sum += wt;
          x_sum += wt * px;
          y_sum += wt * py;

          constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
          for (int d = 0; d < 4; ++d) {
            int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
            if (nnx < 0 || nnx >= gw || nny < 0 || nny >= gh)
              continue;
            int nidx = nny * gw + nnx;
            if (dark_grid[nidx]) {
              if (!vis[nidx]) {
                vis[nidx] = 1;
                bfs_q[q_len++] = nidx;
              }
            } else {
              int hx = clamp(cx_g + 3 * dx4[d], 1, gw - 2);
              int hy = clamp(cy_g + 3 * dy4[d], 1, gh - 2);
              halo_sum += sat4BoxMean(sat4, sx_stride, nx, ny, hx * 8 + 4.0,
                                      hy * 8 + 4.0, 12.0);
              ++halo_cnt;
            }
          }
        }
        if (touches_edge || q_len < 16 || halo_cnt < 10)
          continue;
        double halo_mean = halo_sum / halo_cnt;
        if (halo_mean < 190.0)
          continue;
        double ccx = x_sum / w_sum, ccy = y_sum / w_sum;
        double score = w_sum * (halo_mean - 170.0);
        BlurCandidateComp cc{score, ccx, ccy};
        if (n_all < kMaxBlurCands) {
          pc.cands[n_all++] = cc;
        } else {
          int worst = 0;
          for (int k = 1; k < kMaxBlurCands; ++k)
            if (pc.cands[k].score < pc.cands[worst].score)
              worst = k;
          if (score > pc.cands[worst].score)
            pc.cands[worst] = cc;
        }
      }
    }
    for (int i = 1; i < n_all; ++i)
      for (int j = i; j > 0 && pc.cands[j].score > pc.cands[j - 1].score; --j)
        swap(pc.cands[j], pc.cands[j - 1]);
    pc.magic = kBlurPassMagic;
    pc.w = im.w;
    pc.h = im.h;
    pc.hflip = uint8_t(im.hflip);
    pc.invert = uint8_t(im.invert);
    pc.n_cands = n_all;
    pc.blur_len = blur_len;
    pc.blur_theta = blur_theta;
  }

  BlurCandidateComp cands[4]{};
  int n_cands = 0;
  for (int i = 0; i < pc.n_cands && n_cands < 4; ++i) {
    if (known && known_count > 0 &&
        insideKnownDetections(im, pc.cands[i].cx, pc.cands[i].cy, known,
                              known_count))
      continue;
    cands[n_cands++] = pc.cands[i];
  }
  if (n_cands == 0)
    return {};

  const bool is_sheet = l.sheet;
  const int side = l.cells();
  const int n_cells = side * side;
  const double hc = 0.5 * side;

  for (int ci = 0; ci < n_cands; ++ci) {
    H H0_base{};
    if (!localizeQuadFromCentroid(im, l, sat4, sx_stride, nx, ny, cands[ci].cx,
                                  cands[ci].cy, blur_theta, blur_len, *sc,
                                  H0_base))
      continue;

    if (!l.grid) {
      if (!extractBgCanceledCells(im, l, blur_theta, blur_len, H0_base, *sc))
        continue;
      Hit far_hit{};
      if (decodeFarFromUnmixedBodies(im, l, blur_len, H0_base, *sc, far_hit))
        return far_hit;
      continue;
    }

    const int max_rot90 = (blur_len >= 11.0) ? 2 : 1;
    for (int rot90 = 0; rot90 < max_rot90; ++rot90) {
      H H0 = (rot90 == 0) ? H0_base
                          : H0_base.shift(hc, hc).turn().shift(-hc, -hc);
      if (!extractBgCanceledCells(im, l, blur_theta, blur_len, H0, *sc))
        continue;

      int best_id = -1, best_r = 0;
      double best_sc = -1e9, next_sc = -1e9;

      for (int r_turn = 0; r_turn < 2; ++r_turn) {
        if (is_sheet) {
          fill_n(sc->fwht_t, 4096, int16_t(0));
          for (int i = 0; i < n_cells; ++i) {
            int B = r_turn ? (n_cells - 1 - i) : i;
            int sneg = (phase(true, 3, B) < 0) ^ r_turn;
            int c0 = column(true, 0, B);
            int c1 = column(true, 1, B);
            int c2 = column(true, 2, B);
            int s0 = phase(true, 0, B);
            int s1 = phase(true, 1, B) * (r_turn ? -1 : 1);
            int s2 = phase(true, 2, B) * (r_turn ? -1 : 1);
            const auto *ht = sc->cells[i].hat[sneg];
            sc->fwht_t[c0] = int16_t(sc->fwht_t[c0] + ht[0] * s0);
            sc->fwht_t[c0 ^ c2] =
                int16_t(sc->fwht_t[c0 ^ c2] + ht[1] * s0 * s2);
            sc->fwht_t[c0 ^ c1] =
                int16_t(sc->fwht_t[c0 ^ c1] + ht[2] * s0 * s1);
            sc->fwht_t[c0 ^ c1 ^ c2] =
                int16_t(sc->fwht_t[c0 ^ c1 ^ c2] + ht[3] * s0 * s1 * s2);
          }
          auto top = transform(sc->fwht_t, l.backend);
          if (top.id < 0)
            continue;
          double s = double(top.best);
          if (s > best_sc) {
            next_sc =
                (best_id >= 0) ? max(best_sc, double(top.next)) : double(top.next);
            best_sc = s;
            best_id = top.id;
            best_r = r_turn;
          } else {
            next_sc = max(next_sc, s);
          }
        } else {
          for (int q = 0; q < 8; ++q) {
            fill_n(sc->fwht_t, 4096, int16_t(0));
            for (int i = 0; i < n_cells; ++i) {
              int B = r_turn ? (n_cells - 1 - i) : i;
              if (l.mask && ((l.mask >> B) & 1ULL))
                continue;
              int sneg = (phase(false, 3, B) < 0) ^ r_turn;
              int c0 = column(false, 0, B);
              int c1 = column(false, 1, B);
              int c2 = column(false, 2, B);
              int s0 = cosetPhase(q, 0, B);
              int s1 = cosetPhase(q, 1, B) * (r_turn ? -1 : 1);
              int s2 = cosetPhase(q, 2, B) * (r_turn ? -1 : 1);
              const auto *ht = sc->cells[i].hat[sneg];
              sc->fwht_t[c0] = int16_t(sc->fwht_t[c0] + ht[0] * s0);
              sc->fwht_t[c0 ^ c2] =
                  int16_t(sc->fwht_t[c0 ^ c2] + ht[1] * s0 * s2);
              sc->fwht_t[c0 ^ c1] =
                  int16_t(sc->fwht_t[c0 ^ c1] + ht[2] * s0 * s1);
              sc->fwht_t[c0 ^ c1 ^ c2] =
                  int16_t(sc->fwht_t[c0 ^ c1 ^ c2] + ht[3] * s0 * s1 * s2);
            }
            transformRaw(sc->fwht_t, l.backend);
            for (int u = 0; u < 4096; ++u) {
              double s = double(sc->fwht_t[u]);
              if (s <= next_sc && s < best_sc)
                continue;
              uint16_t packed = kD4Lut[(q << 12) | u];
              if (packed == 0xFFFFu || (packed & 15u) != 0u)
                continue;
              int cid = packed >> 4;
              if (s > best_sc) {
                if (best_id >= 0)
                  next_sc = best_sc;
                best_sc = s;
                best_id = cid;
                best_r = r_turn;
              } else if (s > next_sc) {
                next_sc = s;
              }
            }
          }
        }
      }
      if (best_id < 0)
        continue;

      const int scale = is_sheet ? 30 : 90;
      const double phys_div = scale / 3.0;
      const double best_phys = best_sc / phys_div;
      const double next_phys = next_sc / phys_div;

      double sum_z2 = 0.0, pip_diff_sum = 0.0, sync_gap = 0.0, body_sum = 0.0;
      int active_cells = 0;
      for (int i = 0; i < n_cells; ++i) {
        int B = best_r ? (n_cells - 1 - i) : i;
        if (!is_sheet && l.mask && ((l.mask >> B) & 1ULL))
          continue;
        ++active_cells;
        const auto &c = sc->cells[i];
        sum_z2 += c.z2;
        int b = symbol(is_sheet, best_id, 0, B);
        int sneg = (phase(is_sheet, 3, B) < 0) ^ best_r;
        int p = 2 * ((symbol(is_sheet, best_id, 1, B) < 0) ^ best_r) +
                ((symbol(is_sheet, best_id, 2, B) < 0) ^ best_r);
        int st_tr = slot(4 * sneg + p);
        int st_an = slot(4 * (1 - sneg) + p);
        double zs = c.ez_mf[st_tr];
        double za = c.ez_mf[st_an];
        double eo7 = 0.0;
        for (int s = 0; s < 8; ++s)
          if (s != st_tr)
            eo7 += c.ez_mf[s];
        pip_diff_sum += b * (eo7 / 7.0 - zs);
        sync_gap += 2.0 * b * (za - zs);
        body_sum += b * c.body_b;
      }
      if (active_cells < 16)
        continue;

      const double l2 = sqrt(max(1.0, sum_z2));
      const double margin = (best_phys - next_phys) / l2;
      const double best_over_l2 = best_phys / l2;
      bool allow_mir = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
      bool allow_inv = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
      const double prior_debit = (is_sheet ? 19.5 : 17.5) +
                                 (rot90 > 0 ? 1.0 : 0.0) +
                                 (allow_mir ? 1.0 : 0.0) +
                                 (allow_inv ? 1.0 : 0.0);

      double vtc = -100.0;
      for (double beta : {0.5, 1.0, 1.8}) {
        double s_bits = -prior_debit - 1.6;
        for (int i = 0; i < n_cells; ++i) {
          int B = best_r ? (n_cells - 1 - i) : i;
          if (!is_sheet && l.mask && ((l.mask >> B) & 1ULL))
            continue;
          int b = symbol(is_sheet, best_id, 0, B);
          int sneg = (phase(is_sheet, 3, B) < 0) ^ best_r;
          int p = 2 * ((symbol(is_sheet, best_id, 1, B) < 0) ^ best_r) +
                  ((symbol(is_sheet, best_id, 2, B) < 0) ^ best_r);
          int st_tr = slot(4 * sneg + p);
          double pip_ev =
              0.35 * b * (sc->cells[i].body_b - sc->cells[i].ez_mf[st_tr]);
          s_bits += logEvidence(beta * pip_ev);
        }
        vtc = max(vtc, s_bits);
      }

      if (pip_diff_sum < 0.20 * active_cells ||
          sync_gap < 0.15 * active_cells ||
          body_sum < 0.22 * active_cells || margin < 0.68 ||
          best_over_l2 < 5.00 || vtc < 0.0)
        continue;

      H H_final = H0;
      if (best_r == 1)
        H_final = H_final.shift(hc, hc).turn().turn().shift(-hc, -hc);

      if (l.flags & CARACAL_FLAG_REFINE) {
        if (blur_len < 4.0)
          refineSharpCornerSaddles(im, side, *sc, H_final);
        else
          superResolvePoseWithDecodedId(im, l, best_id, false, *sc, H_final);
      }

      Hit hit{};
      hit.h = H_final.shift(hc, hc);
      hit.id = best_id;
      hit.bits = vtc;
      hit.margin = margin;
      if (is_sheet) {
        int mc = 0;
        for (int vy = 1; vy < side; ++vy)
          for (int vx = 1; vx < side; ++vx)
            hit.mesh[mc++] = hit.h(double(vx) - hc, double(vy) - hc);
        hit.count = mc;
      }
      return hit;
    }
  }
  return {};
}

// Local ROI Zero-IMU blur estimator inside a detected quad's bounding box (< 0.06 ms):
double estimateLocalQuadBlur(const Image &im, const H &h_centered, double edge_r,
                             double &theta_out) {
  Quad q = h_centered.corners(edge_r + 1.5);
  int x0 = im.w, y0 = im.h, x1 = 0, y1 = 0;
  for (int i = 0; i < 4; ++i) {
    if (!isfinite(q[i].x) || !isfinite(q[i].y) ||
        abs(q[i].x) > 1e7 || abs(q[i].y) > 1e7)
      return 0.0;
    x0 = min(x0, int(floor(q[i].x)));
    y0 = min(y0, int(floor(q[i].y)));
    x1 = max(x1, int(ceil(q[i].x)));
    y1 = max(y1, int(ceil(q[i].y)));
  }
  x0 = clamp(x0, 8, im.w - 9);
  y0 = clamp(y0, 8, im.h - 9);
  x1 = clamp(x1, x0, im.w - 9);
  y1 = clamp(y1, y0, im.h - 9);
  if (x1 - x0 < 32 || y1 - y0 < 32)
    return 0.0;

  double gxx = 0.0, gxy = 0.0, gyy = 0.0;
  for (int y = y0; y <= y1; y += 2) {
    for (int x = x0; x <= x1; x += 2) {
      double gx = double(im.at(x + 1, y)) - double(im.at(x - 1, y));
      double gy = double(im.at(x, y + 1)) - double(im.at(x, y - 1));
      double mag2 = gx * gx + gy * gy;
      if (mag2 < 100.0)
        continue;
      gxx += gx * gx;
      gxy += gx * gy;
      gyy += gy * gy;
    }
  }
  double aniso = hypot(gxx - gyy, 2.0 * gxy) / max(1.0, gxx + gyy);
  if (aniso < 0.045)
    return 0.0;

  double theta = 0.5 * atan2(2.0 * gxy, gxx - gyy) + 0.5 * pi;
  while (theta < 0.0)
    theta += pi;
  while (theta >= pi)
    theta -= pi;
  theta_out = theta;

  double ux = cos(theta), uy = sin(theta);
  auto smoothPt = [&](double px, double py) -> double {
    return 0.5 * sampleClamped(im, px, py) +
           0.25 * (sampleClamped(im, px - uy, py + ux) +
                   sampleClamped(im, px + uy, py - ux));
  };
  auto dirGrad = [&](double px, double py) -> double {
    return 0.5 * (smoothPt(px + 1.5 * ux, py + 1.5 * uy) -
                  smoothPt(px - 1.5 * ux, py - 1.5 * uy));
  };

  uint16_t hist[256]{};
  int total_ramps = 0;
  for (int y = y0; y <= y1; y += 4) {
    for (int x = x0; x <= x1; x += 4) {
      double g0 = dirGrad(x, y);
      double ag0 = abs(g0);
      if (ag0 < 1.8)
        continue;
      if (abs(dirGrad(x - 2.0 * ux, y - 2.0 * uy)) > ag0 * 1.05 ||
          abs(dirGrad(x + 2.0 * ux, y + 2.0 * uy)) > ag0 * 1.05)
        continue;
      double sgn = (g0 > 0.0) ? 1.0 : -1.0;
      double g_th = max(1.0, 0.16 * ag0);
      double s_pos = 0.0, s_neg = 0.0;
      for (int s = 1; s <= 36; ++s) {
        double px = x + s * ux, py = y + s * uy;
        if (px < 6.0 || px >= im.w - 7.0 || py < 6.0 || py >= im.h - 7.0)
          break;
        double gs = sgn * dirGrad(px, py);
        if (gs < g_th) {
          double prev = sgn * dirGrad(px - ux, py - uy);
          s_pos = (s - 1) + ((prev > gs) ? ((prev - g_th) / (prev - gs)) : 0.5);
          break;
        }
        s_pos = double(s);
      }
      for (int s = 1; s <= 36; ++s) {
        double px = x - s * ux, py = y - s * uy;
        if (px < 6.0 || px >= im.w - 7.0 || py < 6.0 || py >= im.h - 7.0)
          break;
        double gs = sgn * dirGrad(px, py);
        if (gs < g_th) {
          double prev = sgn * dirGrad(px + ux, py + uy);
          s_neg = (s - 1) + ((prev > gs) ? ((prev - g_th) / (prev - gs)) : 0.5);
          break;
        }
        s_neg = double(s);
      }
      double delta = abs(smoothPt(x + s_pos * ux, y + s_pos * uy) -
                         smoothPt(x - s_neg * ux, y - s_neg * uy));
      if (delta > 85.0 && total_ramps < 65000) {
        double w_est = clamp((s_pos + s_neg) - 2.6, 0.0, 63.75);
        ++hist[clamp(int(w_est * 4.0 + 0.5), 0, 255)];
        ++total_ramps;
      }
    }
  }
  if (total_ramps < 5)
    return 0.0;
  int target = (total_ramps * 80) / 100, acc = 0;
  for (int b = 0; b < 256; ++b) {
    acc += hist[b];
    if (acc > target) {
      double L = 0.25 * double(b);
      return (L < 4.5) ? 0.0 : clamp(L, 0.0, 48.0);
    }
  }
  return 0.0;
}

bool superResolveHitMotionBlur(Image im, Layout l, uint8_t *arena,
                               size_t arena_bytes, Hit &hit) {
  if (!arena || im.w < 96 || im.h < 96 || hit.id < 0)
    return false;
  const uintptr_t raw_addr = reinterpret_cast<uintptr_t>(arena);
  const uintptr_t aligned_addr = (raw_addr + 63u) & ~uintptr_t(63u);
  const size_t pad = size_t(aligned_addr - raw_addr);
  if (pad >= arena_bytes ||
      arena_bytes - pad < ((sizeof(BlurFixedScratch) + 63u) & ~size_t(63u)))
    return false;
  auto *sc = reinterpret_cast<BlurFixedScratch *>(aligned_addr);

  auto flipImgX = [](const H &h0, int w) -> H {
    const double wm1 = double(w - 1);
    return {wm1 * h0.g - h0.a, wm1 * h0.h - h0.b, wm1 - h0.c,
            h0.d,              h0.e,              h0.f,
            h0.g,              h0.h};
  };

  const int side = l.cells();
  const double hc = 0.5 * side;
  // hit.h maps canonical unmirrored tag coords (u, v) directly to unflipped sensor pixels;
  // flipImgX maps (u, v) into flipped image coordinates x_flip = (w - 1) - x_orig matching active_im.hflip!
  H pose_h = hit.mirrored ? flipImgX(hit.h, im.w) : hit.h;
  Image active_im = im;
  if (hit.mirrored)
    active_im.hflip = !active_im.hflip;

  double loc_theta = 0.0;
  double loc_len = estimateLocalQuadBlur(active_im, pose_h, l.edge, loc_theta);
  if (loc_len < (l.grid ? 14.5 : 5.0))
    return false;

  H H_cell = pose_h.shift(-hc, -hc);
  const H H_cell_init = H_cell;

  // Step 1: Pre-center H_cell against zero-phase-centered `K_dir * T_boundary`
  // so outer-contour threshold offset (+L/2) never creates a double-peaked symmetric PSF!
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;
  const int border_sub = int(lround((l.edge - hc) * 4.0));
  buildErasedSubMask(l.mask, l.sheet, sw, sh, sc->erased_sub);
  buildSubpixelDirPsf(H_cell, side, loc_theta, loc_len, sc->K_dir);
  for (int sy = 0; sy < sh; ++sy) {
    for (int sx = 0; sx < sw; ++sx) {
      int mx = sx - kBlurMPad, my = sy - kBlurMPad;
      if (mx >= 0 && mx < side * 4 && my >= 0 && my < side * 4) {
        int bit = l.grid ? (micro(hit.id, mx, my, l.sheet) != 0)
                         : (sign(word(hit.id), (mx >> 2) + 8 * (my >> 2)) > 0);
        if (hit.payload_inverted_only)
          bit ^= 1;
        sc->full_bg[size_t(sy) * sw + sx] = bit ? 1.0f : -1.0f;
      } else if (!l.sheet && mx >= -border_sub && mx < side * 4 + border_sub &&
                 my >= -border_sub && my < side * 4 + border_sub) {
        sc->full_bg[size_t(sy) * sw + sx] = -1.0f;
      } else {
        sc->full_bg[size_t(sy) * sw + sx] = 1.0f;
      }
      sc->fit_mask[size_t(sy) * sw + sx] =
          (sy >= kBlurR + 1 && sy < sh - kBlurR - 1 && sx >= kBlurR + 1 &&
           sx < sw - kBlurR - 1 && !sc->erased_sub[size_t(sy) * sw + sx] &&
           (((sx >> 2) + (sy >> 2) + sx + sy) & 1) == 0)
              ? 1u
              : 0u;
    }
  }
  for (int i = 0; i < sw * sh; ++i)
    sc->R_pip[i] = 1.0f;
  for (int sy = kBlurR; sy < sh - kBlurR; ++sy) {
    for (int sx = kBlurR; sx < sw - kBlurR; ++sx) {
      float acc = 0.0f;
      for (int dy = -kBlurR; dy <= kBlurR; ++dy)
        for (int dx = -kBlurR; dx <= kBlurR; ++dx)
          acc += sc->K_dir[dy + kBlurR][dx + kBlurR] *
                 sc->full_bg[size_t(sy - dy) * sw + (sx - dx)];
      sc->R_pip[size_t(sy) * sw + sx] = acc;
    }
  }

  auto evalAffineResidual = [&](const H &hc_eval, const float *tpl) -> double {
    double sI = 0.0, sB = 0.0, sII = 0.0, sBB = 0.0, sIB = 0.0;
    int cnt = 0;
    for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
      for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
        if (sc->erased_sub[size_t(sy) * sw + sx] ||
            (((sx >> 2) + (sy >> 2) + sx + sy) & 1) != 0)
          continue;
        double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
        double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
        P ip = hc_eval(u, v);
        if (!(isfinite(ip.x) && isfinite(ip.y) && ip.x >= 2.0 &&
              ip.x < active_im.w - 3.0 && ip.y >= 2.0 &&
              ip.y < active_im.h - 3.0))
          continue;
        double iv = sampleClamped(active_im, ip.x, ip.y);
        double bv = double(tpl[size_t(sy) * sw + sx]);
        sI += iv;
        sB += bv;
        sII += iv * iv;
        sBB += bv * bv;
        sIB += iv * bv;
        ++cnt;
      }
    }
    if (cnt < 40)
      return 1e9;
    const double inv_n = 1.0 / double(cnt);
    const double varI = sII - sI * sI * inv_n;
    const double varB = sBB - sB * sB * inv_n;
    const double covIB = sIB - sI * sB * inv_n;
    if (!(varI > 1.0 && varB > 1e-4 && covIB > 0.0))
      return 1.0;
    return max(0.0, 1.0 - (covIB * covIB) / (varI * varB));
  };

  memcpy(sc->sub_raw, sc->R_pip, size_t(sw * sh) * sizeof(float));
  const double res_init = evalAffineResidual(H_cell_init, sc->sub_raw);

  alignHomographyToBlurredTemplate(active_im, side, sc->R_pip, sc->fit_mask, 4,
                                   8e-3, *sc, H_cell);

  // Step 2: Refine exact 2D motion+vibration Pilot-PSF & projective homography!
  superResolvePoseWithDecodedId(active_im, l, hit.id, hit.payload_inverted_only,
                                *sc, H_cell);

  const double res_final_dir = evalAffineResidual(H_cell, sc->sub_raw);
  const double res_final_psf = evalAffineResidual(H_cell, sc->R_pip);
  const double res_final = min(res_final_dir, res_final_psf);
  if (!isfinite(res_final) || res_final >= 0.95 ||
      (isfinite(res_init) && res_final > res_init * 1.03 + 0.01))
    return false;

  H H_new = H_cell.shift(hc, hc);
  hit.h = hit.mirrored ? flipImgX(H_new, im.w) : H_new;
  return true;
}

} // namespace caracal
