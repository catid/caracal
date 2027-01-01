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
  float comp_mean = 129.0f;
  float halo_mean = 230.0f;
  float r_est = 64.0f;
  uint8_t kind = 0; // 0 = light/white apron, 1 = dark-bg borderless, 2 = texture borderless
};

static constexpr int kMaxBlurCands = 32;
struct BlurPassCache {
  uint32_t magic;
  int w, h, n_cands;
  uint8_t hflip, invert, is_sheet;
  int n_sheet_lens;
  double blur_len, blur_theta;
  double sheet_theta;
  double sheet_lens[4];
  BlurCandidateComp cands[kMaxBlurCands];
};

struct Arr16WalshTables {
  uint16_t unique_masks[65];
  uint8_t res_cidx[16][4];
  int8_t micro_w[4096][4];
};

constexpr Arr16WalshTables makeArr16WalshTables() {
  Arr16WalshTables t{};
  int16_t map[4096]{};
  for (int i = 0; i < 4096; ++i)
    map[i] = -1;
  map[0] = 0;
  t.unique_masks[0] = 0;
  int n_u = 1;

  constexpr auto c0_arr = frequencies(0);
  constexpr auto c1_arr = frequencies(1);
  constexpr auto c2_arr = frequencies(2);

  for (int ry = 0; ry < 4; ++ry) {
    for (int rx = 0; rx < 4; ++rx) {
      int r = rx + 4 * ry;
      int idx = rx + 8 * ry;
      uint16_t m[4] = {
          c0_arr[idx],
          uint16_t(c0_arr[idx] ^ c1_arr[idx]),
          uint16_t(c0_arr[idx] ^ c2_arr[idx]),
          uint16_t(c0_arr[idx] ^ c1_arr[idx] ^ c2_arr[idx]),
      };
      for (int k = 0; k < 4; ++k) {
        if (map[m[k]] < 0) {
          map[m[k]] = int16_t(n_u);
          t.unique_masks[n_u] = m[k];
          ++n_u;
        }
        t.res_cidx[r][k] = uint8_t(map[m[k]]);
      }
    }
  }

  constexpr int slots[16] = {-1, 0,  1,  -1, 7,  -1, -1, 2,
                             6,  -1, -1, 3,  -1, 5,  4,  -1};
  for (int my = 0; my < 64; ++my) {
    for (int mx = 0; mx < 64; ++mx) {
      int m_idx = (my << 6) | mx;
      int lx = mx & 3, ly = my & 3;
      if ((lx == 0 || lx == 3) && (ly == 0 || ly == 3)) {
        t.micro_w[m_idx][0] = (lx == ly) ? 2 : -2;
        continue;
      }
      int cx = mx >> 2, cy = my >> 2;
      int cell = cx + 16 * cy;
      uint8_t sb = 0;
      for (int p = 0; p < 4; ++p)
        if (((offsets[p][cell / 64] >> (cell % 64)) & 1ULL) != 0ULL)
          sb |= uint8_t(1u << p);
      int s0 = (sb & 1u) ? -1 : 1;
      int sync_b = (sb >> 3) & 1u;
      int sl = slots[lx + 4 * ly];
      if (sl < 0) {
        t.micro_w[m_idx][0] = int8_t(2 * s0);
      } else {
        int f_a1 = 0, f_a2 = 0;
        for (int a1 = 0; a1 < 2; ++a1) {
          for (int a2 = 0; a2 < 2; ++a2) {
            int pv = sync_b * 4 + a1 * 2 + a2;
            if ((pv < 4 ? pv : (pv ^ 3)) == sl) {
              f_a1 = a1;
              f_a2 = a2;
            }
          }
        }
        int s1 = (sb & 2u) ? -1 : 1;
        int s2 = (sb & 4u) ? -1 : 1;
        int e1 = (f_a1 ? -1 : 1) * s1;
        int e2 = (f_a2 ? -1 : 1) * s2;
        t.micro_w[m_idx][0] = int8_t(+s0);
        t.micro_w[m_idx][1] = int8_t(-s0 * e1);
        t.micro_w[m_idx][2] = int8_t(-s0 * e2);
        t.micro_w[m_idx][3] = int8_t(-s0 * e1 * e2);
      }
    }
  }
  return t;
}

constexpr Arr16WalshTables kArr16W = makeArr16WalshTables();

struct Arr16MlWork {
  int64_t fw[3][4096];
  int64_t sum_F[4][65];
  int64_t sum_YF[4][65];
  int64_t gram_ut[4][2145];
  int64_t strip_F[4][4][65];
  int64_t strip_YF[4][4][65];
  double strip_Y[4];
  int strip_n[4];
  double tx_list[72];
  double ty_list[72];
  double t_merged[148];
  int seg_mx[148];
  int seg_my[148];
  int32_t seg_dt[148];
  int32_t fc[4][65];
  uint8_t nz_idx[65];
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
  Arr16MlWork ml_work;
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
  double val0 = clamp((py - rad_px) * 0.25, 0.0, double(ny));
  double u1 = clamp((px + rad_px + 1.0) * 0.25, u0 + 0.25, double(nx));
  double val1 = clamp((py + rad_px + 1.0) * 0.25, val0 + 0.25, double(ny));
  if (u1 > double(nx)) {
    u1 = double(nx);
    u0 = min(u0, max(0.0, u1 - 0.25));
  }
  if (val1 > double(ny)) {
    val1 = double(ny);
    val0 = min(val0, max(0.0, val1 - 0.25));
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

  double area_px = 16.0 * max(1e-3, (u1 - u0) * (val1 - val0));
  double sum = evalSat(u1, val1) - evalSat(u0, val1) - evalSat(u1, val0) + evalSat(u0, val0);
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
        double val0 = mean3x3(im, best_cx + r * dx, best_cy + r * dy);
        double val1 = mean3x3(im, best_cx + (r + 1) * dx, best_cy + (r + 1) * dy);
        if (val0 <= target && val1 >= target) {
          double frac = (val1 > val0) ? ((target - val0) / (val1 - val0)) : 0.5;
          double rf = r + frac;
          sc.contour[n_contour++] = {best_cx + rf * dx, best_cy + rf * dy};
          break;
        }
      }
    } else {
      double target = 0.5 * (apron_val + 129.0);
      for (int r = r_apron; r >= 18; --r) {
        double val1 = sat4BoxMean(sat4, sx_stride, nx, ny, best_cx + r * dx,
                                best_cy + r * dy, 13.0);
        double val0 = sat4BoxMean(sat4, sx_stride, nx, ny, best_cx + (r - 1) * dx,
                                best_cy + (r - 1) * dy, 13.0);
        if (val1 >= target && val0 < target) {
          double frac = (val1 > val0) ? ((val1 - target) / (val1 - val0)) : 0.5;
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

namespace {

inline void accumMicrotileFast(int rx, int ry, int32_t dt, int32_t f_c[65]) noexcept {
  const int pos = ((ry & 3) << 2) | (rx & 3);
  const int m_idx = (ry << 6) | rx;
  const int8_t *mw = kArr16W.micro_w[m_idx];
  if ((0x9009u >> pos) & 1u) {
    f_c[0] += mw[0] * dt;
    return;
  }
  const uint8_t *ci = kArr16W.res_cidx[((rx >> 2) & 3) + 4 * ((ry >> 2) & 3)];
  f_c[ci[0]] += mw[0] * dt;
  if (mw[1] != 0) {
    f_c[ci[1]] += mw[1] * dt;
    f_c[ci[2]] += mw[2] * dt;
    f_c[ci[3]] += mw[3] * dt;
  }
}

inline void fwht4096_i64(int64_t *a) noexcept {
  for (int len = 1; len < 4096; len <<= 2) {
    const int step = len << 2;
    for (int i = 0; i < 4096; i += step) {
      int64_t *p0 = a + i, *p1 = p0 + len, *p2 = p1 + len, *p3 = p2 + len;
      for (int j = 0; j < len; ++j) {
        int64_t x0 = p0[j], x1 = p1[j], x2 = p2[j], x3 = p3[j];
        int64_t t0 = x0 + x1, t1 = x0 - x1;
        int64_t t2 = x2 + x3, t3 = x2 - x3;
        p0[j] = t0 + t2;
        p1[j] = t1 + t3;
        p2[j] = t0 - t2;
        p3[j] = t1 - t3;
      }
    }
  }
}

struct Arr16MlResult {
  int id = -1;
  int rot = 0;
  double r2_pay = -1.0;
  double z1 = 0.0;
  double z2 = 0.0;
  double pay_peak_over_rms = 0.0;
  double pay_gap_over_rms = 0.0;
  double z_c0 = 0.0;
  int positive_strips = 0;
  int valid_strips = 0;
};

#if defined(__GNUC__)
__attribute__((noinline))
#endif
Arr16MlResult evalArray16ExposureMl(const Image &im, const H &H_cell,
                                    double bx, double by,
                                    bool allow_white_apron, int max_samples,
                                    Arr16MlWork &wk) noexcept {
  const H H_micro = H_cell.scale(0.25);
  const HInv inv = H_micro.inv();
  if (!inv.valid())
    return {};

  P c4[4] = {H_micro(0, 0), H_micro(64, 0), H_micro(64, 64), H_micro(0, 64)};
  double x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
  for (int i = 0; i < 4; ++i) {
    if (!isfinite(c4[i].x) || !isfinite(c4[i].y))
      return {};
    x0 = min(x0, c4[i].x);
    x1 = max(x1, c4[i].x);
    y0 = min(y0, c4[i].y);
    y1 = max(y1, c4[i].y);
  }
  const double bl = hypot(bx, by);
  const double pad = allow_white_apron ? (0.45 * bl + 2.0) : 0.0;
  int px_lo = max(4, int(floor(x0 - pad)));
  int px_hi = min(im.w - 5, int(ceil(x1 + pad)));
  int py_lo = max(4, int(floor(y0 - pad)));
  int py_hi = min(im.h - 5, int(ceil(y1 + pad)));
  if (px_hi <= px_lo + 8 || py_hi <= py_lo + 8)
    return {};

  const int span_x = px_hi - px_lo, span_y = py_hi - py_lo;
  const double eff_w =
      allow_white_apron ? double(span_x) : max(12.0, double(span_x) - abs(bx));
  const double eff_h =
      allow_white_apron ? double(span_y) : max(12.0, double(span_y) - abs(by));
  const double eff_area = eff_w * eff_h;
  const int step_xy =
      (eff_area > double(max_samples))
          ? max(1, int(lround(sqrt(eff_area / double(max_samples)))))
          : 1;

  const double nx_p = (bl > 1e-3) ? (-by / bl) : 0.0;
  const double ny_p = (bl > 1e-3) ? (bx / bl) : 1.0;
  const double apron_lim = allow_white_apron ? 10.0 : 0.0;

  double p_min = 1e9, p_max = -1e9;
  const int probe_step = max(2, step_xy * 2);
  for (int py_t = py_lo; py_t < py_hi; py_t += probe_step) {
    for (int px_t = px_lo; px_t < px_hi; px_t += probe_step) {
      double sx0 = px_t + 0.5 * bx, sy0 = py_t + 0.5 * by;
      double sx1 = px_t - 0.5 * bx, sy1 = py_t - 0.5 * by;
      double c0 = inv.m20 * sx0 + inv.m21 * sy0 + inv.m22;
      double c1 = inv.m20 * sx1 + inv.m21 * sy1 + inv.m22;
      if (c0 * c1 <= 1e-18)
        continue;
      double u0 = (inv.m00 * sx0 + inv.m01 * sy0 + inv.m02) / c0;
      double val0 = (inv.m10 * sx0 + inv.m11 * sy0 + inv.m12) / c0;
      double u1 = (inv.m00 * sx1 + inv.m01 * sy1 + inv.m02) / c1;
      double val1 = (inv.m10 * sx1 + inv.m11 * sy1 + inv.m12) / c1;
      if (u0 >= -apron_lim && u0 < 64.0 + apron_lim && u1 >= -apron_lim &&
          u1 < 64.0 + apron_lim && val0 >= -apron_lim && val0 < 64.0 + apron_lim &&
          val1 >= -apron_lim && val1 < 64.0 + apron_lim) {
        double pr = px_t * nx_p + py_t * ny_p;
        p_min = min(p_min, pr);
        p_max = max(p_max, pr);
      }
    }
  }
  if (!(p_max > p_min + 4.0))
    return {};
  const double p_inv_span = 3.999 / (p_max - p_min);

  memset(wk.sum_F, 0, sizeof(wk.sum_F));
  memset(wk.sum_YF, 0, sizeof(wk.sum_YF));
  memset(wk.gram_ut, 0, sizeof(wk.gram_ut));
  memset(wk.strip_F, 0, sizeof(wk.strip_F));
  memset(wk.strip_YF, 0, sizeof(wk.strip_YF));
  memset(wk.strip_Y, 0, sizeof(wk.strip_Y));
  memset(wk.strip_n, 0, sizeof(wk.strip_n));

  double sum_Y = 0.0, sum_YY = 0.0, sum_perp_d2 = 0.0;
  int n_pix = 0, perp_cnt = 0;
  const double micro_px = clamp(0.5 * ((c4[1] - c4[0]).len() + (c4[3] - c4[0]).len()) / 64.0, 2.0, 16.0);
  const int dnx = int(lround(1.25 * micro_px * nx_p)), dny = int(lround(1.25 * micro_px * ny_p));
  const int dnx2 = int(lround(2.35 * micro_px * nx_p)), dny2 = int(lround(2.35 * micro_px * ny_p));

  static constexpr double sr2[2][2] = {{-0.25, -0.25}, {0.25, 0.25}};
  constexpr int32_t ray_ticks = 2048;

  for (int py = py_lo; py < py_hi; py += step_xy) {
    for (int px = px_lo; px < px_hi; px += step_xy) {
      int n_seg = 0;
      int32_t white_ticks = 0;
      bool ray_bad = false;

      for (int sr = 0; sr < 2; ++sr) {
        const double sx0 = px + sr2[sr][0] + 0.5 * bx;
        const double sy0 = py + sr2[sr][1] + 0.5 * by;
        const double ax = inv.m00 * sx0 + inv.m01 * sy0 + inv.m02;
        const double bx_h = -(inv.m00 * bx + inv.m01 * by);
        const double ay = inv.m10 * sx0 + inv.m11 * sy0 + inv.m12;
        const double by_h = -(inv.m10 * bx + inv.m11 * by);
        const double c = inv.m20 * sx0 + inv.m21 * sy0 + inv.m22;
        const double d = -(inv.m20 * bx + inv.m21 * by);

        if (c * (c + d) <= 1e-18 || abs(c) <= 1e-12) {
          ray_bad = true;
          break;
        }
        const double u0 = ax / c, u1 = (ax + bx_h) / (c + d);
        const double val0 = ay / c, val1 = (ay + by_h) / (c + d);

        if (!allow_white_apron) {
          if (u0 < 0.0 || u0 >= 64.0 || u1 < 0.0 || u1 >= 64.0 || val0 < 0.0 ||
              val0 >= 64.0 || val1 < 0.0 || val1 >= 64.0) {
            ray_bad = true;
            break;
          }
        } else {
          if (u0 < -apron_lim || u0 > 64.0 + apron_lim || u1 < -apron_lim ||
              u1 > 64.0 + apron_lim || val0 < -apron_lim ||
              val0 > 64.0 + apron_lim || val1 < -apron_lim ||
              val1 > 64.0 + apron_lim) {
            ray_bad = true;
            break;
          }
        }

        int ntx = 0;
        if (abs(u1 - u0) > 1e-7) {
          int k_lo = max(0, int(ceil(min(u0, u1))));
          int k_hi = min(64, int(floor(max(u0, u1))));
          if (u1 > u0) {
            for (int k = k_lo; k <= k_hi; ++k) {
              double den = bx_h - k * d;
              if (abs(den) > 1e-12) {
                double tc = (k * c - ax) / den;
                if (tc > 1e-6 && tc < 1.0 - 1e-6)
                  wk.tx_list[ntx++] = tc;
              }
            }
          } else {
            for (int k = k_hi; k >= k_lo; --k) {
              double den = bx_h - k * d;
              if (abs(den) > 1e-12) {
                double tc = (k * c - ax) / den;
                if (tc > 1e-6 && tc < 1.0 - 1e-6)
                  wk.tx_list[ntx++] = tc;
              }
            }
          }
        }

        int nty = 0;
        if (abs(val1 - val0) > 1e-7) {
          int k_lo = max(0, int(ceil(min(val0, val1))));
          int k_hi = min(64, int(floor(max(val0, val1))));
          if (val1 > val0) {
            for (int k = k_lo; k <= k_hi; ++k) {
              double den = by_h - k * d;
              if (abs(den) > 1e-12) {
                double tc = (k * c - ay) / den;
                if (tc > 1e-6 && tc < 1.0 - 1e-6)
                  wk.ty_list[nty++] = tc;
              }
            }
          } else {
            for (int k = k_hi; k >= k_lo; --k) {
              double den = by_h - k * d;
              if (abs(den) > 1e-12) {
                double tc = (k * c - ay) / den;
                if (tc > 1e-6 && tc < 1.0 - 1e-6)
                  wk.ty_list[nty++] = tc;
              }
            }
          }
        }

        int nm = 0;
        wk.t_merged[nm++] = 0.0;
        int ix = 0, iy = 0;
        while (ix < ntx && iy < nty) {
          double v = (wk.tx_list[ix] <= wk.ty_list[iy]) ? wk.tx_list[ix++]
                                                        : wk.ty_list[iy++];
          if (v > wk.t_merged[nm - 1] + 1e-6)
            wk.t_merged[nm++] = v;
        }
        while (ix < ntx) {
          double v = wk.tx_list[ix++];
          if (v > wk.t_merged[nm - 1] + 1e-6)
            wk.t_merged[nm++] = v;
        }
        while (iy < nty) {
          double v = wk.ty_list[iy++];
          if (v > wk.t_merged[nm - 1] + 1e-6)
            wk.t_merged[nm++] = v;
        }
        if (1.0 > wk.t_merged[nm - 1] + 1e-6)
          wk.t_merged[nm++] = 1.0;
        else
          wk.t_merged[nm - 1] = 1.0;

        for (int s = 0; s + 1 < nm; ++s) {
          int32_t dt =
              int32_t(lround((wk.t_merged[s + 1] - wk.t_merged[s]) * ray_ticks));
          if (dt <= 0)
            continue;
          double tm = 0.5 * (wk.t_merged[s] + wk.t_merged[s + 1]);
          double denom = c + d * tm;
          int mx = int(floor((ax + bx_h * tm) / denom));
          int my = int(floor((ay + by_h * tm) / denom));
          if (mx < 0 || mx >= 64 || my < 0 || my >= 64) {
            white_ticks += dt;
          } else if (n_seg < 144) {
            wk.seg_mx[n_seg] = mx;
            wk.seg_my[n_seg] = my;
            wk.seg_dt[n_seg] = dt;
            ++n_seg;
          }
        }
      }
      if (ray_bad || n_seg == 0)
        continue;

      memset(wk.fc, 0, sizeof(wk.fc));
      for (int rot = 0; rot < 4; ++rot)
        wk.fc[rot][0] = 2 * white_ticks;
      for (int s = 0; s < n_seg; ++s) {
        int mx = wk.seg_mx[s], my = wk.seg_my[s];
        int32_t dt = wk.seg_dt[s];
        // rot == k corresponds to k calls to H.shift(8,8).turn().shift(-8,-8):
        // Since H_c.turn()(dx', dy') = H_c(-dy', +dx'), u = 16 - v', v = u' -> (u', v') = (v, 16 - u):
        accumMicrotileFast(mx, my, dt, wk.fc[0]);
        accumMicrotileFast(my, 63 - mx, dt, wk.fc[1]);
        accumMicrotileFast(63 - mx, 63 - my, dt, wk.fc[2]);
        accumMicrotileFast(63 - my, mx, dt, wk.fc[3]);
      }

      bool has_pay = false;
      for (int g = 1; g < 65; ++g) {
        if (wk.fc[0][g] != 0) {
          has_pay = true;
          break;
        }
      }
      if (!has_pay)
        continue;

      const int y_obs = im.at(px, py);
      sum_Y += double(y_obs);
      sum_YY += double(y_obs * y_obs);
      ++n_pix;
      if (px - abs(dnx2) >= 1 && px + abs(dnx2) < im.w - 1 &&
          py - abs(dny2) >= 1 && py + abs(dny2) < im.h - 1) {
        int val1 = abs(2 * y_obs - im.at(px + dnx, py + dny) - im.at(px - dnx, py - dny));
        int val2 = abs(2 * y_obs - im.at(px + dnx2, py + dny2) - im.at(px - dnx2, py - dny2));
        sum_perp_d2 += double(max(val1, val2));
        ++perp_cnt;
      }

      int st = clamp(int((px * nx_p + py * ny_p - p_min) * p_inv_span), 0, 3);
      wk.strip_Y[st] += double(y_obs);
      wk.strip_n[st] += 1;

      for (int rot = 0; rot < 4; ++rot) {
        int nnz = 0;
        const int32_t *fcr = wk.fc[rot];
        for (int g = 0; g < 65; ++g)
          if (fcr[g] != 0)
            wk.nz_idx[nnz++] = uint8_t(g);
        int64_t *gut = wk.gram_ut[rot];
        for (int a = 0; a < nnz; ++a) {
          int ga = wk.nz_idx[a];
          int64_t fa = fcr[ga];
          wk.sum_F[rot][ga] += fa;
          wk.sum_YF[rot][ga] += int64_t(y_obs) * fa;
          wk.strip_F[rot][st][ga] += fa;
          wk.strip_YF[rot][st][ga] += int64_t(y_obs) * fa;
          int row_off = ga * 65 - (ga * (ga - 1)) / 2;
          for (int b = a; b < nnz; ++b) {
            int gb = wk.nz_idx[b];
            gut[row_off + (gb - ga)] += fa * int64_t(fcr[gb]);
          }
        }
      }
    }
  }

  if (n_pix < 64)
    return {};
  const double inv_n = 1.0 / double(n_pix);
  const double var_Y = sum_YY - sum_Y * sum_Y * inv_n;
  if (!(var_Y > 4.0 * n_pix))
    return {};
  const double mean_perp_d2 = (perp_cnt > 0) ? (sum_perp_d2 / perp_cnt) : 0.0;
  const double std_Y = sqrt(var_Y * inv_n);
  if (mean_perp_d2 < 0.16 * std_Y)
    return {};

  int64_t *SF = wk.fw[0], *SYF = wk.fw[1], *CFF = wk.fw[2];
  Arr16MlResult res{};
  double best_z = -1.0, second_z = 0.0;
  double rot_pay_rms[4]{};

  for (int rot = 0; rot < 4; ++rot) {
    memset(SF, 0, 4096 * sizeof(int64_t));
    memset(SYF, 0, 4096 * sizeof(int64_t));
    memset(CFF, 0, 4096 * sizeof(int64_t));
    const int64_t *gut = wk.gram_ut[rot];
    const double sf0_r = double(wk.sum_F[rot][0]);
    const double syf0_r = double(wk.sum_YF[rot][0]);
    const double vf0_r = double(gut[0]) - sf0_r * sf0_r * inv_n;
    const double zc0_r =
        (vf0_r > 1e6) ? ((syf0_r - sum_Y * sf0_r * inv_n) / sqrt(vf0_r)) : 0.0;
    const bool rot_c0_ok = (zc0_r >= -0.45);

    for (int g = 1; g < 65; ++g) {
      uint16_t mk = kArr16W.unique_masks[g];
      SF[mk] = wk.sum_F[rot][g];
      SYF[mk] = wk.sum_YF[rot][g];
      int row_off = g * 65 - (g * (g - 1)) / 2;
      CFF[0] += gut[row_off];
      for (int b = g + 1; b < 65; ++b) {
        uint16_t xmk = mk ^ kArr16W.unique_masks[b];
        CFF[xmk] += 2LL * gut[row_off + (b - g)];
      }
    }
    fwht4096_i64(SF);
    fwht4096_i64(SYF);
    fwht4096_i64(CFF);

    double sum_pay_z2 = 0.0;
    int valid_u = 0;
    for (int u = 0; u < 4096; ++u) {
      double sf = double(SF[u]);
      double syf = double(SYF[u]);
      double cff = double(CFF[u]);
      double cyf = syf - sum_Y * sf * inv_n;
      double vf = cff - sf * sf * inv_n;
      if (vf <= 1e5)
        continue;
      double z = cyf / sqrt(vf);
      sum_pay_z2 += z * z;
      ++valid_u;
      if (!rot_c0_ok || z <= 0.0)
        continue;
      if (z > best_z) {
        second_z = best_z;
        best_z = z;
        res.id = u;
        res.rot = rot;
      } else if (z > second_z) {
        second_z = z;
      }
    }
    rot_pay_rms[rot] = sqrt(max(1e-9, sum_pay_z2 / max(1, valid_u)));
  }

  if (res.id < 0 || best_z <= 0.0)
    return {};
  res.z1 = best_z;
  res.z2 = max(0.0, second_z);
  res.r2_pay = (best_z * best_z) / var_Y;
  double other_rms = 0.0;
  for (int r = 0; r < 4; ++r)
    if (r != res.rot)
      other_rms += rot_pay_rms[r];
  other_rms = max(1e-6, other_rms / 3.0);
  res.pay_peak_over_rms = best_z / other_rms;
  res.pay_gap_over_rms = (best_z - res.z2) / other_rms;

  double sf0 = double(wk.sum_F[res.rot][0]);
  double syf0 = double(wk.sum_YF[res.rot][0]);
  double vf0 = double(wk.gram_ut[res.rot][0]) - sf0 * sf0 * inv_n;
  res.z_c0 = (vf0 > 1e6) ? ((syf0 - sum_Y * sf0 * inv_n) / sqrt(vf0)) : 0.0;

  int pos_strips = 0, val_strips = 0;
  for (int st = 0; st < 4; ++st) {
    if (wk.strip_n[st] < 8)
      continue;
    ++val_strips;
    int64_t sf_s = 0, syf_s = 0;
    for (int g = 1; g < 65; ++g) {
      int sgn =
          (popcount(unsigned(res.id & kArr16W.unique_masks[g])) & 1) ? -1 : 1;
      sf_s += sgn * wk.strip_F[res.rot][st][g];
      syf_s += sgn * wk.strip_YF[res.rot][st][g];
    }
    double cov_s =
        double(syf_s) - wk.strip_Y[st] * double(sf_s) / double(wk.strip_n[st]);
    if (cov_s > 0.0)
      ++pos_strips;
  }
  res.positive_strips = pos_strips;
  res.valid_strips = val_strips;
  return res;
}

// Multi-scale sat4 + pixel anisotropy & extended (<= 108 px) ramp + directional-derivative
// negative-autocorrelation trough blur estimator for ARRAY16 sheets.
#if defined(__GNUC__)
__attribute__((noinline))
#endif
void estimateSheetBlurHypotheses(const Image &im, const uint64_t *sat4,
                                 int sx_stride, int nx, int ny,
                                 double base_len, double base_theta,
                                 double &out_theta, double out_lens[4],
                                 int &out_n_lens, double &out_aniso) noexcept {
  out_theta = base_theta;
  out_n_lens = 0;
  out_aniso = 0.0;

  // Scale 0: pixel-level anisotropy
  const int mx = min(40, im.w / 6), my = min(40, im.h / 6);
  double gxx0 = 0.0, gxy0 = 0.0, gyy0 = 0.0;
  for (int y = my; y < im.h - my; y += 3) {
    for (int x = mx; x < im.w - mx; x += 3) {
      double gx = double(im.at(x + 1, y)) - double(im.at(x - 1, y));
      double gy = double(im.at(x, y + 1)) - double(im.at(x, y - 1));
      double m2 = gx * gx + gy * gy;
      if (m2 < 81.0)
        continue;
      gxx0 += gx * gx;
      gxy0 += gx * gy;
      gyy0 += gy * gy;
    }
  }
  double best_aniso = hypot(gxx0 - gyy0, 2.0 * gxy0) / max(1.0, gxx0 + gyy0);
  double best_gxx = gxx0, best_gxy = gxy0, best_gyy = gyy0;

  // Scale 1 & 2: sat4 noise-suppressed box differences (rad = 3.5 & 7.0 px)
  for (double rad : {3.5, 7.0}) {
    int step = int(rad * 2.0);
    int b_pad = max(16, step + 8);
    double sxx = 0.0, sxy = 0.0, syy = 0.0;
    for (int y = b_pad; y < im.h - b_pad; y += 8) {
      for (int x = b_pad; x < im.w - b_pad; x += 8) {
        double gx = sat4BoxMean(sat4, sx_stride, nx, ny, x + rad, y, rad) -
                    sat4BoxMean(sat4, sx_stride, nx, ny, x - rad, y, rad);
        double gy = sat4BoxMean(sat4, sx_stride, nx, ny, x, y + rad, rad) -
                    sat4BoxMean(sat4, sx_stride, nx, ny, x, y - rad, rad);
        if (gx * gx + gy * gy < 16.0)
          continue;
        sxx += gx * gx;
        sxy += gx * gy;
        syy += gy * gy;
      }
    }
    double an = hypot(sxx - syy, 2.0 * sxy) / max(1.0, sxx + syy);
    if (an > best_aniso) {
      best_aniso = an;
      best_gxx = sxx;
      best_gxy = sxy;
      best_gyy = syy;
    }
  }
  out_aniso = best_aniso;
  if (best_aniso < 0.035) {
    if (base_len >= 3.5)
      out_lens[out_n_lens++] = base_len;
    return;
  }

  double th = 0.5 * atan2(2.0 * best_gxy, best_gxx - best_gyy) + 0.5 * pi;
  while (th < 0.0)
    th += pi;
  while (th >= pi)
    th -= pi;
  if (base_len >= 4.0)
    th = base_theta;
  out_theta = th;

  auto pushLen = [&](double L) {
    if (!(isfinite(L) && L >= 3.5 && L <= 112.0))
      return;
    for (int i = 0; i < out_n_lens; ++i)
      if (abs(out_lens[i] - L) < max(3.0, 0.09 * L))
        return;
    if (out_n_lens < 4)
      out_lens[out_n_lens++] = L;
  };

  if (base_len >= 3.5)
    pushLen(base_len);

  const double ux = cos(th), uy = sin(th);
  const double nx_p = -uy, ny_p = ux;

  // 1. Directional-derivative negative-autocorrelation troughs over lags [8..106] px
  double acf[56]{}; // lag = 2 * k for k = 0..55 (0..110 px)
  double prof_d[220];
  const double cx0 = 0.5 * im.w, cy0 = 0.5 * im.h;
  const double half_span = min(200.0, 0.42 * min(im.w, im.h));
  for (int li = -7; li <= 7; ++li) {
    double ox = cx0 + li * 12.0 * nx_p;
    double oy = cy0 + li * 12.0 * ny_p;
    int n_pts = 0;
    for (double s = -half_span; s <= half_span && n_pts < 216; s += 2.0) {
      double px = ox + s * ux, py = oy + s * uy;
      if (px < 10.0 || px >= im.w - 10.0 || py < 10.0 || py >= im.h - 10.0) {
        prof_d[n_pts++] = 0.0;
        continue;
      }
      double vp = sat4BoxMean(sat4, sx_stride, nx, ny, px + 2.5 * ux,
                              py + 2.5 * uy, 3.5);
      double vm = sat4BoxMean(sat4, sx_stride, nx, ny, px - 2.5 * ux,
                              py - 2.5 * uy, 3.5);
      prof_d[n_pts++] = vp - vm;
    }
    for (int k = 3; k <= 54; ++k) {
      double s_acc = 0.0;
      for (int i = 0; i + k < n_pts; ++i)
        s_acc += prof_d[i] * prof_d[i + k];
      acf[k] += s_acc;
    }
  }
  double best_trough1 = 0.0, best_trough2 = 0.0;
  double lag1 = 0.0, lag2 = 0.0;
  for (int k = 4; k <= 53; ++k) {
    if (acf[k] < acf[k - 1] && acf[k] <= acf[k + 1] && acf[k] < -50.0) {
      double denom = acf[k - 1] - 2.0 * acf[k] + acf[k + 1];
      double off = (abs(denom) > 1e-9)
                       ? clamp(0.5 * (acf[k - 1] - acf[k + 1]) / denom, -0.5, 0.5)
                       : 0.0;
      double L_cand = 2.0 * (double(k) + off);
      if (acf[k] < best_trough1) {
        best_trough2 = best_trough1;
        lag2 = lag1;
        best_trough1 = acf[k];
        lag1 = L_cand;
      } else if (acf[k] < best_trough2) {
        best_trough2 = acf[k];
        lag2 = L_cand;
      }
    }
  }
  if (lag1 >= 8.0)
    pushLen(lag1);

  // 2. Extended low-contrast smoothed ramp width estimator (up to 108 px!)
  uint16_t hist[112]{}; // 1 px bins [0..111]
  int total_ramps = 0;
  const int rx = min(64, im.w / 6), ry = min(64, im.h / 6);
  const int step_xy = max(6, min(im.w, im.h) / 96);
  auto smVal = [&](double px, double py) {
    return sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 3.5);
  };
  auto smGrad = [&](double px, double py) {
    return 0.25 * (smVal(px + 2.0 * ux, py + 2.0 * uy) -
                   smVal(px - 2.0 * ux, py - 2.0 * uy));
  };
  for (int y = ry; y < im.h - ry; y += step_xy) {
    for (int x = rx; x < im.w - rx; x += step_xy) {
      double g0 = smGrad(x, y);
      double ag0 = abs(g0);
      if (ag0 < 0.75)
        continue;
      if (abs(smGrad(x - 3.0 * ux, y - 3.0 * uy)) > ag0 * 1.08 ||
          abs(smGrad(x + 3.0 * ux, y + 3.0 * uy)) > ag0 * 1.08)
        continue;
      double sgn = (g0 > 0.0) ? 1.0 : -1.0;
      double g_th = max(0.30, 0.18 * ag0);
      double s_pos = 0.0, s_neg = 0.0;
      for (int st = 2; st <= 58; st += 2) {
        double px = x + st * ux, py = y + st * uy;
        if (px < 8.0 || px >= im.w - 8.0 || py < 8.0 || py >= im.h - 8.0)
          break;
        if (sgn * smGrad(px, py) < g_th) {
          s_pos = double(st - 1);
          break;
        }
        s_pos = double(st);
      }
      for (int st = 2; st <= 58; st += 2) {
        double px = x - st * ux, py = y - st * uy;
        if (px < 8.0 || px >= im.w - 8.0 || py < 8.0 || py >= im.h - 8.0)
          break;
        if (sgn * smGrad(px, py) < g_th) {
          s_neg = double(st - 1);
          break;
        }
        s_neg = double(st);
      }
      double td = abs(smVal(x + s_pos * ux, y + s_pos * uy) -
                      smVal(x - s_neg * ux, y - s_neg * uy));
      if (td > 24.0 && total_ramps < 60000) {
        int b = clamp(int(lround((s_pos + s_neg) - 4.0)), 0, 111);
        ++hist[b];
        ++total_ramps;
      }
    }
  }
  if (total_ramps >= 8) {
    int target = (total_ramps * 76) / 100, acc = 0;
    for (int b = 4; b < 112; ++b) {
      acc += hist[b];
      if (acc > target) {
        pushLen(double(b));
        break;
      }
    }
  }
  if (lag2 >= 8.0)
    pushLen(lag2);
}

bool fitRansacQuadFromContour(const Image &im, Layout l, double best_cx,
                              double best_cy, double blur_len, int n_contour,
                              BlurFixedScratch &sc, Quad &out_quad) noexcept {
  if (n_contour < 44)
    return false;
  memset(sc.used, 0, size_t(n_contour));
  BlurLine sides[4]{};
  XorShift64 rng{0x9E3779B97F4A7C15ULL};
  const double inlier_th = max(3.5, 0.14 * blur_len + 2.5);

  for (int s = 0; s < 4; ++s) {
    int n_avail = 0;
    for (int i = 0; i < n_contour; ++i)
      if (!sc.used[i])
        sc.avail[n_avail++] = i;
    if (n_avail < 7)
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
      if (len < 14.0)
        continue;
      double lnx = -diff.y / len, lny = diff.x / len;
      double ld = -(lnx * sc.contour[i0].x + lny * sc.contour[i0].y);
      if (lnx * best_cx + lny * best_cy + ld > 0.0) {
        lnx = -lnx;
        lny = -lny;
        ld = -ld;
      }
      bool dup_dir = false;
      for (int prev = 0; prev < s; ++prev)
        if (lnx * sides[prev].nx + lny * sides[prev].ny > 0.78)
          dup_dir = true;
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
    if (n_best < 6)
      return false;
    for (int k = 0; k < n_best; ++k)
      sc.used[sc.best_inliers[k]] = 1;

    double tx = -best_ln.ny, ty = best_ln.nx;
    for (int i = 1; i < n_best; ++i) {
      int key = sc.best_inliers[i];
      double key_p = sc.contour[key].x * tx + sc.contour[key].y * ty;
      int j = i - 1;
      while (j >= 0 && (sc.contour[sc.best_inliers[j]].x * tx +
                        sc.contour[sc.best_inliers[j]].y * ty) > key_p) {
        sc.best_inliers[j + 1] = sc.best_inliers[j];
        --j;
      }
      sc.best_inliers[j + 1] = key;
    }
    int trim = n_best / 6;
    int i_beg = (n_best > 10) ? trim : 0;
    int i_end = (n_best > 10) ? (n_best - trim) : n_best;
    double mx = 0.0, my = 0.0, n_fit = double(i_end - i_beg);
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
  for (int i = 1; i < 4; ++i)
    for (int j = i; j > 0 && side_ang[j] < side_ang[j - 1]; --j) {
      swap(side_ang[j], side_ang[j - 1]);
      swap(sides[j], sides[j - 1]);
    }

  for (int s = 0; s < 4; ++s) {
    const BlurLine &l0 = sides[(s + 3) & 3];
    const BlurLine &l1 = sides[s];
    double det = l0.nx * l1.ny - l0.ny * l1.nx;
    if (abs(det) < 1e-4)
      return false;
    double x = (l0.ny * l1.d - l1.ny * l0.d) / det;
    double y = (l1.nx * l0.d - l0.nx * l1.d) / det;
    if (!(isfinite(x) && isfinite(y)) || x < -140.0 || x > im.w + 140.0 ||
        y < -140.0 || y > im.h + 140.0)
      return false;
    out_quad[s] = {x, y};
  }
  if ((out_quad[1] - out_quad[0]).cross(out_quad[2] - out_quad[0]) < 0.0)
    swap(out_quad[1], out_quad[3]);
  for (int i = 0; i < 4; ++i) {
    P v = out_quad[(i + 1) & 3] - out_quad[i];
    P d = out_quad[(i + 3) & 3] - out_quad[i];
    if (v.sq() < 144.0 || v.cross(d) < 3.0 * v.len())
      return false;
  }
  (void)l;
  return true;
}

// Continuous untruncated ray-integrated boundary & decoded-ID template pose refinement for ARRAY16
#if defined(__GNUC__)
__attribute__((noinline))
#endif
void alignSheetToUntruncatedBoundary(const Image &im, int side, int cand_kind,
                                     double blur_theta, double blur_len,
                                     BlurFixedScratch &sc, H &H_cell) noexcept {
  if (blur_len < 3.0 && cand_kind == 0) {
    refineSharpCornerSaddles(im, side, sc, H_cell);
    return;
  }
  const double S = double(side);
  const double nxp = -sin(blur_theta), nyp = cos(blur_theta);
  for (int iter = 0; iter < 2; ++iter) {
    double edge_off[4]{};
    bool all_ok = true;
    for (int s_idx = 0; s_idx < 4; ++s_idx) {
      constexpr int kN = 81; // delta in [-3.2, +3.2] cells (step 0.08 cell)
      double prof[kN]{};
      int cnt[kN]{};
      for (int ni = 0; ni < kN; ++ni) {
        double delta = (double(ni) - 40.0) * 0.08; // < 0 outside, > 0 inside
        for (int ti = 0; ti < 48; ++ti) {
          double t_pos = 1.0 + (S - 2.0) * (double(ti) + 0.5) / 48.0;
          double u = (s_idx == 0) ? t_pos : (s_idx == 1) ? (S - delta) : (s_idx == 2) ? t_pos : delta;
          double v = (s_idx == 0) ? delta : (s_idx == 1) ? t_pos : (s_idx == 2) ? (S - delta) : t_pos;
          P ip = H_cell(u, v);
          if (isfinite(ip.x) && isfinite(ip.y) && ip.x >= 5.0 &&
              ip.x < im.w - 6.0 && ip.y >= 5.0 && ip.y < im.h - 6.0) {
            if (cand_kind == 2) {
              // Tangential-averaged 1 px resolution perpendicular microtile oscillation!
              double c0 = sampleClamped(im, ip.x, ip.y);
              double d2 = abs(2.0 * c0 - sampleClamped(im, ip.x + 2.6 * nxp, ip.y + 2.6 * nyp) -
                              sampleClamped(im, ip.x - 2.6 * nxp, ip.y - 2.6 * nyp));
              prof[ni] += d2;
            } else {
              prof[ni] += sampleClamped(im, ip.x, ip.y);
            }
            ++cnt[ni];
          }
        }
        prof[ni] = (cnt[ni] >= 16) ? (prof[ni] / double(cnt[ni])) : -1.0;
      }
      double in_sum = 0.0;
      int in_c = 0;
      for (int ni = 56; ni < kN; ++ni) {
        if (prof[ni] >= 0.0) {
          in_sum += prof[ni];
          ++in_c;
        }
      }
      if (in_c < 4) {
        all_ok = false;
        break;
      }
      double in_mean = in_sum / in_c;
      bool found_cross = false;
      if (cand_kind == 0) {
        double out_peak = -1.0;
        int peak_ni = -1;
        for (int ni = 2; ni <= 38; ++ni) {
          if (prof[ni] > out_peak) {
            out_peak = prof[ni];
            peak_ni = ni;
          }
        }
        if (peak_ni >= 0 && out_peak >= in_mean + 15.0) {
          double mid = 0.5 * (out_peak + in_mean);
          for (int ni = peak_ni; ni + 1 < kN; ++ni) {
            if (prof[ni] >= mid && prof[ni + 1] >= 0.0 && prof[ni + 1] < mid) {
              double frac = (prof[ni] > prof[ni + 1]) ? ((prof[ni] - mid) / (prof[ni] - prof[ni + 1])) : 0.5;
              edge_off[s_idx] = ((double(ni) + frac) - 40.0) * 0.08;
              found_cross = true;
              break;
            }
          }
        }
      } else {
        // Dark-bg (kind==1) or texture-oscillation (kind==2): inside > outside!
        double out_min = 1e9;
        int min_ni = -1;
        for (int ni = 2; ni <= 34; ++ni) {
          if (prof[ni] >= 0.0 && prof[ni] < out_min) {
            out_min = prof[ni];
            min_ni = ni;
          }
        }
        double min_gap = (cand_kind == 1) ? 14.0 : 2.5;
        if (min_ni >= 0 && in_mean >= out_min + min_gap) {
          double mid = 0.5 * (in_mean + out_min);
          for (int ni = min_ni; ni + 1 < kN; ++ni) {
            if (prof[ni] >= 0.0 && prof[ni] <= mid && prof[ni + 1] > mid) {
              double frac = (prof[ni + 1] > prof[ni]) ? ((mid - prof[ni]) / (prof[ni + 1] - prof[ni])) : 0.5;
              edge_off[s_idx] = ((double(ni) + frac) - 40.0) * 0.08;
              found_cross = true;
              break;
            }
          }
        }
      }
      if (!found_cross) {
        if (cand_kind == 2) {
          edge_off[s_idx] = 0.0; // keep RANSAC/sharp side if smeared end is flat on clutter
        } else {
          all_ok = false;
          break;
        }
      }
    }
    if (!all_ok)
      break;
    const double u0 = clamp(edge_off[3], -1.8, 1.8);
    const double u1 = S - clamp(edge_off[1], -1.8, 1.8);
    const double val0 = clamp(edge_off[0], -1.8, 1.8);
    const double val1 = S - clamp(edge_off[2], -1.8, 1.8);
    if (u1 - u0 < S * 0.75 || val1 - val0 < S * 0.75)
      break;
    Quad q_new = {H_cell(u0, val0), H_cell(u1, val0), H_cell(u1, val1), H_cell(u0, val1)};
    H Hc_new = fromQuad(q_new, 0.5 * S);
    if ((abs(Hc_new.g) + abs(Hc_new.h)) * (0.5 * S) < 0.85)
      H_cell = Hc_new.shift(-0.5 * S, -0.5 * S);
  }
  (void)sc;
}

#if defined(__GNUC__)
__attribute__((noinline))
#endif
double refineSheetPoseWithExposureId(const Image &im, Layout l, int decoded_id,
                                     double bx, double by,
                                     bool allow_white_apron,
                                     BlurFixedScratch &sc, H &H_cell) noexcept {
  const int side = l.cells();
  const int sw = side * 4 + 2 * kBlurMPad;
  const int sh = sw;
  const double hc = 0.5 * side;
  const double blur_len = hypot(bx, by);

  if (blur_len < 4.0) {
    refineSharpCornerSaddles(im, side, sc, H_cell);
    return 1.0;
  }

  auto buildTplAndEvalCorr = [&](const H &hc_eval) -> double {
    P p0 = hc_eval(hc, hc);
    P pu = hc_eval(hc + 0.25, hc) - p0;
    P pv = hc_eval(hc, hc + 0.25) - p0;
    double det = pu.x * pv.y - pu.y * pv.x;
    if (!(isfinite(det) && abs(det) >= 1e-6))
      return -1.0;
    double du = (pv.y * bx - pv.x * by) / det;
    double dv = (-pu.y * bx + pu.x * by) / det;

    constexpr int kSamples = 49;
    double sI = 0.0, sB = 0.0, sII = 0.0, sBB = 0.0, sIB = 0.0;
    int cnt = 0;
    for (int sy = 0; sy < sh; ++sy) {
      for (int sx = 0; sx < sw; ++sx) {
        int mx0 = sx - kBlurMPad, my0 = sy - kBlurMPad;
        double acc = 0.0;
        bool all_inside = true;
        for (int s_i = 0; s_i < kSamples; ++s_i) {
          double tau = (double(s_i) + 0.5) / double(kSamples) - 0.5;
          int mx = int(floor((double(mx0) + 0.5) - tau * du));
          int my = int(floor((double(my0) + 0.5) - tau * dv));
          if (mx >= 0 && mx < 64 && my >= 0 && my < 64) {
            acc += micro(decoded_id, mx, my, true) ? 1.0 : -1.0;
          } else {
            all_inside = false;
            acc += 1.0;
          }
        }
        float bval = float(acc / double(kSamples));
        sc.R_pip[size_t(sy) * sw + sx] = bval;
        bool valid_pt = sy >= kBlurR + 1 && sy < sh - kBlurR - 1 &&
                        sx >= kBlurR + 1 && sx < sw - kBlurR - 1 &&
                        (allow_white_apron ||
                         (mx0 >= 0 && mx0 < 64 && my0 >= 0 && my0 < 64 &&
                          all_inside));
        sc.fit_mask[size_t(sy) * sw + sx] = valid_pt ? 1u : 0u;
        if (valid_pt) {
          double u = (double(mx0) + 0.5) * 0.25;
          double v = (double(my0) + 0.5) * 0.25;
          P ip = hc_eval(u, v);
          if (isfinite(ip.x) && isfinite(ip.y) && ip.x >= 2.0 &&
              ip.x < im.w - 3.0 && ip.y >= 2.0 && ip.y < im.h - 3.0) {
            double iv = sampleClamped(im, ip.x, ip.y);
            double bv = double(bval);
            sI += iv; sB += bv; sII += iv * iv; sBB += bv * bv; sIB += iv * bv;
            ++cnt;
          }
        }
      }
    }
    if (cnt < 32)
      return -1.0;
    double inv_c = 1.0 / double(cnt);
    double vI = sII - sI * sI * inv_c, vB = sBB - sB * sB * inv_c;
    double cIB = sIB - sI * sB * inv_c;
    if (!(vI > 1.0 && vB > 1e-5 && cIB > 0.0))
      return 0.0;
    return cIB / sqrt(vI * vB);
  };

  H H_seed = H_cell;
  double best_corr = buildTplAndEvalCorr(H_seed);
  if (best_corr < 0.0)
    return 0.25;

  // Gain-adaptive ESM alignment: freeze projective (g, h) when borderless or heavy smear (> 26 px)
  // so narrow interior support never keystones outer corners, and cancel noisy contour keystone
  // via opposite-edge parallelogram projection whenever affine template correlation matches!
  const bool freeze_proj = (!allow_white_apron || blur_len > 26.0);
  if (freeze_proj && (abs(H_seed.g) + abs(H_seed.h)) > 1e-6) {
    const double S = double(side);
    const P q0 = H_seed(0.0, 0.0), q1 = H_seed(S, 0.0),
            q2 = H_seed(S, S),     q3 = H_seed(0.0, S);
    const P c_m = (q0 + q1 + q2 + q3) * 0.25;
    const P u_a = ((q1 - q0) + (q2 - q3)) * (0.5 / S);
    const P v_a = ((q3 - q0) + (q2 - q1)) * (0.5 / S);
    const P o_a = c_m - (u_a + v_a) * (0.5 * S);
    const H H_aff{u_a.x, v_a.x, o_a.x, u_a.y, v_a.y, o_a.y, 0.0, 0.0};
    const double c_aff = buildTplAndEvalCorr(H_aff);
    if (c_aff >= best_corr * 0.96) {
      H_seed = H_aff;
      best_corr = c_aff;
    } else {
      buildTplAndEvalCorr(H_seed);
    }
  }
  H H_cur = H_seed;
  for (int outer = 0; outer < 2; ++outer) {
    if (outer > 0 && buildTplAndEvalCorr(H_cur) <= 0.0)
      break;
    // Estimate exact initial linear gain (alpha, beta) on active fit_mask
    double sI = 0.0, sB = 0.0, sBB = 0.0, sIB = 0.0;
    int cnt = 0;
    for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
      for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
        if (!sc.fit_mask[size_t(sy) * sw + sx]) continue;
        double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
        double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
        P ip = H_cur(u, v);
        if (!(isfinite(ip.x) && isfinite(ip.y) && ip.x >= 3.0 &&
              ip.x < im.w - 4.0 && ip.y >= 3.0 && ip.y < im.h - 4.0))
          continue;
        double iv = sampleClamped(im, ip.x, ip.y);
        double bv = double(sc.R_pip[size_t(sy) * sw + sx]);
        sI += iv; sB += bv; sBB += bv * bv; sIB += iv * bv;
        ++cnt;
      }
    }
    if (cnt < 40) break;
    double inv_c = 1.0 / double(cnt);
    double vB = max(1e-4, sBB - sB * sB * inv_c);
    double alpha = clamp((sIB - sI * sB * inv_c) / vB, 12.0, 145.0);
    double beta = clamp((sI - alpha * sB) * inv_c, 30.0, 225.0);

    for (int it = 0; it < (outer == 0 ? 4 : 3); ++it) {
      sc.gn_eq = {};
      int gcnt = 0;
      for (int sy = kBlurR + 1; sy < sh - kBlurR - 1; ++sy) {
        for (int sx = kBlurR + 1; sx < sw - kBlurR - 1; ++sx) {
          if (!sc.fit_mask[size_t(sy) * sw + sx]) continue;
          double u = (double(sx - kBlurMPad) + 0.5) * 0.25;
          double v = (double(sy - kBlurMPad) + 0.5) * 0.25;
          P ip = H_cur(u, v);
          if (!(isfinite(ip.x) && isfinite(ip.y) && ip.x >= 3.0 &&
                ip.x < im.w - 4.0 && ip.y >= 3.0 && ip.y < im.h - 4.0))
            continue;
          double I_obs = sampleClamped(im, ip.x, ip.y);
          constexpr double eps = 0.0625;
          P ip_u = H_cur(u + eps, v), ip_um = H_cur(u - eps, v);
          P ip_v = H_cur(u, v + eps), ip_vm = H_cur(u, v - eps);
          double dIdu = (sampleClamped(im, ip_u.x, ip_u.y) - sampleClamped(im, ip_um.x, ip_um.y)) / (2.0 * eps);
          double dIdv = (sampleClamped(im, ip_v.x, ip_v.y) - sampleClamped(im, ip_vm.x, ip_vm.y)) / (2.0 * eps);
          double B_val = double(sc.R_pip[size_t(sy) * sw + sx]);
          double dBdu = 2.0 * (double(sc.R_pip[size_t(sy) * sw + (sx + 1)]) - double(sc.R_pip[size_t(sy) * sw + (sx - 1)]));
          double dBdv = 2.0 * (double(sc.R_pip[size_t(sy + 1) * sw + sx]) - double(sc.R_pip[size_t(sy - 1) * sw + sx]));
          double gu = 0.5 * (dIdu + alpha * dBdu);
          double gv = 0.5 * (dIdv + alpha * dBdv);
          double J[10] = {gu * u, gu * v, gu, gv * u, gv * v, gv,
                          freeze_proj ? 0.0 : -(gu * u * u + gv * u * v),
                          freeze_proj ? 0.0 : -(gu * u * v + gv * v * v),
                          -B_val, -1.0};
          sc.gn_eq.add(J, (alpha * B_val + beta) - I_obs, 1.0);
          ++gcnt;
        }
      }
      if (gcnt < 40) break;
      double sol[10]{};
      if (!sc.gn_eq.solve(sol, freeze_proj ? 2.5e-2 : 8e-3)) break;
      for (int k = 0; k < 6; ++k) sol[k] = clamp(sol[k], -0.12, 0.12);
      sol[6] = freeze_proj ? 0.0 : clamp(sol[6], -0.012, 0.012);
      sol[7] = freeze_proj ? 0.0 : clamp(sol[7], -0.012, 0.012);
      H_cur = composeCellDelta(H_cur, sol);
      alpha = clamp(alpha + sol[8], 10.0, 145.0);
      beta = clamp(beta + sol[9], 30.0, 225.0);
    }
  }

  // Ratchet: only accept H_cur if template correlation improved AND corners did not blow up!
  double c_after = buildTplAndEvalCorr(H_cur);
  bool corners_sane = true;
  const double max_drift = 0.22 * ((H_seed(side, 0) - H_seed(0, 0)).len());
  for (int ci = 0; ci < 4; ++ci) {
    double cu = (ci == 1 || ci == 2) ? double(side) : 0.0;
    double cv = (ci >= 2) ? double(side) : 0.0;
    if ((H_cur(cu, cv) - H_seed(cu, cv)).len() > max_drift)
      corners_sane = false;
  }
  if (corners_sane && c_after >= best_corr) {
    H_cell = H_cur;
    best_corr = c_after;
  } else {
    H_cell = H_seed;
  }

  if (allow_white_apron && blur_len <= 24.0) {
    H H_pre = H_cell;
    double c_pre = best_corr;
    superResolvePoseWithDecodedId(im, l, decoded_id, false, sc, H_cell);
    double c_post = buildTplAndEvalCorr(H_cell);
    if (!(isfinite(H_cell.a) && c_post >= c_pre * 0.96))
      H_cell = H_pre;
    else
      best_corr = max(best_corr, c_post);
  }
  return best_corr;
}

#if defined(__GNUC__)
__attribute__((noinline))
#endif
bool localizeSheetCandidateQuad(const Image &im, Layout l, const uint64_t *sat4,
                                int sx_stride, int nx, int ny,
                                const uint8_t *tex_q, int gw, int gh,
                                const BlurCandidateComp &cand,
                                double blur_theta, double blur_len,
                                BlurFixedScratch &sc, H &out_H, H &out_H_raw,
                                bool &out_apron_white) noexcept {
  out_apron_white = false;
  const int side = l.cells();
  const double max_r = min(double(max(im.w, im.h)) * 0.48, 600.0);
  int n_contour = 0;

  if (cand.kind == 0) {
    const double comp_m = double(cand.comp_mean);
    const double halo_m = double(cand.halo_mean);
    if (halo_m < 192.0) {
      // Borderless sheet on dim-light background (halo_m < 192): walk INWARD from outside component bbox
      // using DC-balanced rad=20 box so interior 170 DN cell clusters NEVER prematurely stop rays!
      const int r_start_in = min(int(max_r), max(36, int(cand.r_est + 18.0)));
      for (int a_idx = 0; a_idx < 180; ++a_idx) {
        double ang = (2.0 * pi * a_idx) / 180.0;
        double dx = cos(ang), dy = sin(ang);
        int r0 = r_start_in;
        while (r0 > 24 && (cand.cx + r0 * dx < 14.0 || cand.cx + r0 * dx >= im.w - 14.0 ||
                           cand.cy + r0 * dy < 14.0 || cand.cy + r0 * dy >= im.h - 14.0))
          r0 -= 2;
        if (r0 <= 24)
          continue;
        double out_v = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + r0 * dx,
                                   cand.cy + r0 * dy, 20.0);
        if (out_v < comp_m + 10.0)
          out_v = halo_m;
        double target = 0.5 * (out_v + comp_m);
        for (int r = r0; r >= 18; --r) {
          double val1 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + r * dx,
                                  cand.cy + r * dy, 20.0);
          double val0 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + (r - 1) * dx,
                                  cand.cy + (r - 1) * dy, 20.0);
          if (val1 >= target && val0 < target) {
            double frac = (val1 > val0) ? ((val1 - target) / (val1 - val0)) : 0.5;
            double rf = r - frac;
            sc.contour[n_contour++] = {cand.cx + rf * dx, cand.cy + rf * dy};
            break;
          }
        }
      }
    } else {
      // Bright white quiet-zone pad surrounded by arbitrary room background:
      // Walk outward to locate the white quiet-zone ring, then walk inward to 50% ramp!
      const double apron_th =
          max(comp_m + 14.0, min(207.0, comp_m + 0.60 * (halo_m - comp_m)));
      const int r_beg = max(26, min(96, int(0.42 * cand.r_est)));
      for (int a_idx = 0; a_idx < 180; ++a_idx) {
        double ang = (2.0 * pi * a_idx) / 180.0;
        double dx = cos(ang), dy = sin(ang);
        int r_apron = -1, peak_r = -1;
        double apron_val = halo_m, peak_m = -1.0;
        const int r_peak_hi = min(int(max_r), max(r_beg + 24, int(1.65 * cand.r_est + 36.0)));
        for (int r = r_beg; r <= int(max_r); r += 2) {
          double px = cand.cx + r * dx, py = cand.cy + r * dy;
          if (px < 14.0 || px >= im.w - 14.0 || py < 14.0 || py >= im.h - 14.0)
            break;
          double m_cur = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
          if (r >= int(0.70 * cand.r_est) && r <= r_peak_hi && m_cur > peak_m) {
            peak_m = m_cur;
            peak_r = r;
          }
          if (m_cur > apron_th) {
            double px2 = px + 6.0 * dx, py2 = py + 6.0 * dy;
            if (px2 >= 8.0 && px2 < im.w - 8.0 && py2 >= 8.0 && py2 < im.h - 8.0) {
              double m_ahead = sat4BoxMean(sat4, sx_stride, nx, ny, px2, py2, 12.0);
              if (m_ahead < apron_th - 11.0)
                continue;
              apron_val = max(m_cur, m_ahead);
            } else {
              apron_val = m_cur;
            }
            r_apron = r;
            break;
          }
        }
        if (r_apron < 24 && peak_r >= 24 && peak_m >= comp_m + 18.0) {
          r_apron = peak_r;
          apron_val = peak_m;
        }
        if (r_apron < 24)
          continue;
        double target = 0.5 * (apron_val + comp_m);
        for (int r = r_apron; r >= 18; --r) {
          double val1 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + r * dx,
                                  cand.cy + r * dy, 14.0);
          double val0 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + (r - 1) * dx,
                                  cand.cy + (r - 1) * dy, 14.0);
          if (val1 >= target && val0 < target) {
            double frac = (val1 > val0) ? ((val1 - target) / (val1 - val0)) : 0.5;
            double rf = r - frac;
            sc.contour[n_contour++] = {cand.cx + rf * dx, cand.cy + rf * dy};
            break;
          }
        }
      }
    }
  } else if (cand.kind == 1) {
    // Dark-background borderless sheet: walk INWARD from outside component bbox (r_est + 18 px)
    // using DC-balanced rad=20 box so interior 86 DN dark cells NEVER prematurely stop rays!
    const double comp_m = double(cand.comp_mean);
    const double halo_m = double(cand.halo_mean);
    const int r_start_in = min(int(max_r), max(36, int(cand.r_est + 18.0)));
    for (int a_idx = 0; a_idx < 180; ++a_idx) {
      double ang = (2.0 * pi * a_idx) / 180.0;
      double dx = cos(ang), dy = sin(ang);
      int r0 = r_start_in;
      while (r0 > 24 && (cand.cx + r0 * dx < 14.0 || cand.cx + r0 * dx >= im.w - 14.0 ||
                         cand.cy + r0 * dy < 14.0 || cand.cy + r0 * dy >= im.h - 14.0))
        r0 -= 2;
      if (r0 <= 24)
        continue;
      double out_v = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + r0 * dx,
                                 cand.cy + r0 * dy, 20.0);
      if (out_v > comp_m - 10.0)
        out_v = halo_m;
      double target = 0.5 * (comp_m + out_v);
      for (int r = r0; r >= 18; --r) {
        double val1 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + r * dx,
                                cand.cy + r * dy, 20.0);
        double val0 = sat4BoxMean(sat4, sx_stride, nx, ny, cand.cx + (r - 1) * dx,
                                cand.cy + (r - 1) * dy, 20.0);
        if (val1 <= target && val0 > target) {
          double frac = (val0 > val1) ? ((target - val1) / (val0 - val1)) : 0.5;
          double rf = r - frac;
          sc.contour[n_contour++] = {cand.cx + rf * dx, cand.cy + rf * dy};
          break;
        }
      }
    }  } else {
    // Kind 2: Same-mean borderless sheet localized from 50% contour of perpendicular texture field tex_q!
    auto sampleTex = [&](double px, double py) -> double {
      double gx_f = clamp((px - 4.0) * 0.125, 1.0, double(gw - 3));
      double gy_f = clamp((py - 4.0) * 0.125, 1.0, double(gh - 3));
      int ix = int(gx_f), iy = int(gy_f);
      double fx = gx_f - ix, fy = gy_f - iy;
      auto smCell = [&](int cx_i, int cy_i) -> double {
        int s = 0;
        for (int dy = -1; dy <= 1; ++dy)
          for (int dx = -1; dx <= 1; ++dx)
            s += tex_q[(cy_i + dy) * gw + (cx_i + dx)];
        return double(s) * (1.0 / 36.0);
      };
      double v00 = smCell(ix, iy), v10 = smCell(ix + 1, iy);
      double v01 = smCell(ix, iy + 1), v11 = smCell(ix + 1, iy + 1);
      return (v00 + fx * (v10 - v00)) * (1.0 - fy) +
             fy * (v01 + fx * (v11 - v01));
    };
    double center_tex = sampleTex(cand.cx, cand.cy);
    for (int dy = -8; dy <= 8; dy += 8)
      for (int dx = -8; dx <= 8; dx += 8)
        center_tex = max(center_tex, sampleTex(cand.cx + dx, cand.cy + dy));
    const double target = max(1.1, 0.44 * center_tex);
    for (int a_idx = 0; a_idx < 180; ++a_idx) {
      double ang = (2.0 * pi * a_idx) / 180.0;
      double dx = cos(ang), dy = sin(ang);
      int r_drop = -1;
      for (int r = 20; r <= int(max_r); r += 3) {
        double px = cand.cx + r * dx, py = cand.cy + r * dy;
        if (px < 10.0 || px >= im.w - 10.0 || py < 10.0 || py >= im.h - 10.0)
          break;
        if (sampleTex(px, py) < target) {
          r_drop = r;
          break;
        }
      }
      if (r_drop < 20)
        continue;
      double val1 = sampleTex(cand.cx + r_drop * dx, cand.cy + r_drop * dy);
      double val0 = sampleTex(cand.cx + (r_drop - 3) * dx, cand.cy + (r_drop - 3) * dy);
      double frac = (val0 > val1) ? clamp((val0 - target) / (val0 - val1), 0.0, 1.0) : 0.5;
      double rf = (r_drop - 3) + 3.0 * frac;
      sc.contour[n_contour++] = {cand.cx + rf * dx, cand.cy + rf * dy};
    }
  }

  Quad quad{};
  if (!fitRansacQuadFromContour(im, l, cand.cx, cand.cy, blur_len, n_contour,
                                sc, quad)) {
    if (cand.kind != 2 || n_contour < 24)
      return false;
    // Fallback for heavily smeared (L >= 0.5*W) rotated borderless square:
    // Fit the dominant sharp side line via 1-line RANSAC on contour points near perpendicular axis n!
    double nx_p = -sin(blur_theta), ny_p = cos(blur_theta);
    XorShift64 rng{0xA5A5F00DCAFE1234ULL};
    double best_lnx = nx_p, best_lny = ny_p;
    int best_inl = 0;
    for (int it = 0; it < 180; ++it) {
      int i0 = rng.nextU32() % unsigned(n_contour);
      int i1 = rng.nextU32() % unsigned(n_contour);
      if (i0 == i1) continue;
      P df = sc.contour[i1] - sc.contour[i0];
      double len = df.len();
      if (len < 16.0) continue;
      double lnx = -df.y / len, lny = df.x / len;
      if (abs(lnx * nx_p + lny * ny_p) < 0.55) continue; // prefer sharp perpendicular-ish side
      double ld = -(lnx * sc.contour[i0].x + lny * sc.contour[i0].y);
      int inl = 0;
      for (int k = 0; k < n_contour; ++k)
        if (abs(lnx * sc.contour[k].x + lny * sc.contour[k].y + ld) <= 4.5)
          ++inl;
      if (inl > best_inl) {
        best_inl = inl;
        best_lnx = lnx;
        best_lny = lny;
      }
    }
    // Project contour along (best_lnx, best_lny) to measure true unblurred square width!
    double t_ux = -best_lny, t_uy = best_lnx;
    double p_lo = 1e9, p_hi = -1e9;
    for (int i = 0; i < n_contour; ++i) {
      double dx = sc.contour[i].x - cand.cx, dy = sc.contour[i].y - cand.cy;
      if (abs(dx * t_ux + dy * t_uy) < 36.0) {
        double pn = dx * best_lnx + dy * best_lny;
        p_lo = min(p_lo, pn);
        p_hi = max(p_hi, pn);
      }
    }
    if (!(p_hi > p_lo + 44.0))
      return false;
    double half_w = 0.5 * (p_hi - p_lo);
    double mid_n = 0.5 * (p_hi + p_lo);
    double cx_adj = cand.cx + mid_n * best_lnx;
    double cy_adj = cand.cy + mid_n * best_lny;
    P u_vec{t_ux * half_w, t_uy * half_w};
    P v_vec{best_lnx * half_w, best_lny * half_w};
    P c_pt{cx_adj, cy_adj};
    quad = {c_pt - u_vec - v_vec, c_pt + u_vec - v_vec,
            c_pt + u_vec + v_vec, c_pt - u_vec + v_vec};
    if ((quad[1] - quad[0]).cross(quad[2] - quad[0]) < 0.0)
      swap(quad[1], quad[3]);
  }

  const double outer_r = l.edge;
  H H_centered = fromQuad(quad, outer_r);
  if (!((abs(H_centered.g) + abs(H_centered.h)) * outer_r < 0.85))
    return false;
  H H_cell = H_centered.shift(-0.5 * side, -0.5 * side);

  out_H_raw = H_cell;

  // Check if perimeter truly has a bright uniform white apron
  if (cand.kind == 0) {
    double perim_sum = 0.0, side_min = 255.0;
    int perim_cnt = 0;
    for (int s = 0; s < 4; ++s) {
      double s_sum = 0.0;
      int s_cnt = 0;
      for (int k = 1; k <= 7; ++k) {
        double t = (k / 8.0) * 2.0 - 1.0;
        double best_mv = -1.0;
        for (double rm : {1.10, 1.24, 1.38}) {
          double u = (s == 0) ? (t * outer_r)
                   : (s == 1) ? (outer_r * rm)
                   : (s == 2) ? (-t * outer_r)
                              : (-outer_r * rm);
          double v = (s == 0) ? (-outer_r * rm)
                   : (s == 1) ? (t * outer_r)
                   : (s == 2) ? (outer_r * rm)
                              : (-t * outer_r);
          P ip = H_centered(u, v);
          if (isfinite(ip.x) && isfinite(ip.y) && ip.x >= 8.0 &&
              ip.x < im.w - 8.0 && ip.y >= 8.0 && ip.y < im.h - 8.0) {
            best_mv = max(best_mv, sat4BoxMean(sat4, sx_stride, nx, ny, ip.x, ip.y, 6.0));
          }
        }
        if (best_mv >= 0.0) {
          perim_sum += best_mv;
          ++perim_cnt;
          s_sum += best_mv;
          ++s_cnt;
        }
      }
      if (s_cnt > 0)
        side_min = min(side_min, s_sum / s_cnt);
    }
    double perim_mean = (perim_cnt > 0) ? (perim_sum / perim_cnt) : 0.0;
    out_apron_white = (perim_cnt >= 16 &&
                       perim_mean >= max(172.0, double(cand.comp_mean) + 34.0) &&
                       side_min >= double(cand.comp_mean) + 18.0);
    alignSheetToUntruncatedBoundary(im, side, 0, blur_theta, blur_len, sc,
                                    H_cell);
  } else {
    alignSheetToUntruncatedBoundary(im, side, cand.kind, blur_theta, blur_len,
                                    sc, H_cell);
  }

  out_H = H_cell;
  return true;
}

#if defined(__GNUC__)
__attribute__((noinline))
#endif
bool decodeArray16SheetExposure(const Image &im, Layout l,
                                const BlurCandidateComp &cand, const H &H0_base,
                                const H &H0_raw, bool apron_white, double sheet_theta,
                                const double *sheet_lens, int n_lens,
                                BlurFixedScratch &sc, Hit &out_hit) noexcept {
  const int side = l.cells();
  const double hc = 0.5 * side;

  // Estimate local ROI blur angle inside H0_base (immune to outer background!)
  P q4[4] = {H0_base(0, 0), H0_base(side, 0), H0_base(side, side), H0_base(0, side)};
  double rx0 = 1e9, ry0 = 1e9, rx1 = -1e9, ry1 = -1e9;
  for (int i = 0; i < 4; ++i) {
    rx0 = min(rx0, q4[i].x); rx1 = max(rx1, q4[i].x);
    ry0 = min(ry0, q4[i].y); ry1 = max(ry1, q4[i].y);
  }
  const double quad_span = 0.5 * ((q4[1] - q4[0]).len() + (q4[2] - q4[1]).len());
  double loc_th = sheet_theta;
  {
    int x_lo = max(6, int(rx0)), x_hi = min(im.w - 7, int(rx1));
    int y_lo = max(6, int(ry0)), y_hi = min(im.h - 7, int(ry1));
    if (x_hi > x_lo + 24 && y_hi > y_lo + 24) {
      double gxx = 0.0, gxy = 0.0, gyy = 0.0;
      for (int y = y_lo; y < y_hi; y += 2) {
        for (int x = x_lo; x < x_hi; x += 2) {
          double gx = 0.5 * (double(im.at(x + 2, y) + im.at(x + 1, y)) -
                             double(im.at(x - 2, y) + im.at(x - 1, y)));
          double gy = 0.5 * (double(im.at(x, y + 2) + im.at(x, y + 1)) -
                             double(im.at(x, y - 2) + im.at(x, y - 1)));
          if (gx * gx + gy * gy < 36.0)
            continue;
          gxx += gx * gx;
          gxy += gx * gy;
          gyy += gy * gy;
        }
      }
      double an = hypot(gxx - gyy, 2.0 * gxy) / max(1.0, gxx + gyy);
      if (an >= 0.06) {
        double roi_th = 0.5 * atan2(2.0 * gxy, gxx - gyy) + 0.5 * pi;
        while (roi_th < 0.0) roi_th += pi;
        while (roi_th >= pi) roi_th -= pi;
        if (n_lens == 0 || cand.kind == 2)
          loc_th = roi_th;
      }
    }
  }

  // Stage 1: Full-range log-spaced blur length ladder [8..98 px] at loc_th (& sheet_theta if distinct):
  // Immune to ramp-width underestimation (min(w_cell, L) < L) and periodic-clutter ACF troughs!
  double test_lens[12]{};
  int n_tl = 0;
  auto pushL = [&](double L) {
    const double max_L = apron_white ? min(104.0, 0.80 * quad_span) : min(104.0, 0.68 * quad_span);
    if (!(isfinite(L) && L >= 5.0 && L <= max_L))
      return;
    for (int i = 0; i < n_tl; ++i)
      if (abs(test_lens[i] - L) < max(2.8, 0.11 * L))
        return;
    if (n_tl < 12)
      test_lens[n_tl++] = L;
  };
  for (int i = 0; i < n_lens; ++i)
    pushL(sheet_lens[i]);
  for (double L_rung : {10.0, 16.0, 24.0, 34.0, 46.0, 64.0, 88.0, 98.0})
    pushL(L_rung);

  auto coarseScore = [](const Arr16MlResult &r) noexcept -> double {
    if (r.id < 0 || r.z_c0 < -0.55)
      return -1e9;
    return r.pay_peak_over_rms + 0.80 * r.pay_gap_over_rms +
           min(1.10, max(0.0, 0.06 * r.z_c0));
  };

  Arr16MlResult best_coarse{};
  double best_cscore = -1e9;
  H best_H = H0_base;
  double best_L = 20.0, best_th = loc_th;

  for (int li = 0; li < n_tl; ++li) {
    double L = test_lens[li];
    auto r = evalArray16ExposureMl(im, H0_base, L * cos(loc_th), L * sin(loc_th),
                                   apron_white, 560, sc.ml_work);
    double cs = coarseScore(r);
    if (cs > best_cscore) {
      best_cscore = cs;
      best_coarse = r;
      best_L = L;
      best_th = loc_th;
    }
  }
  // If global sheet_theta differed from ROI loc_th by > 4 deg, check sheet_theta too
  double d_th_glob = abs(sheet_theta - loc_th);
  d_th_glob = min(d_th_glob, abs(pi - d_th_glob));
  if (d_th_glob > 0.07 && best_coarse.pay_peak_over_rms < 6.2) {
    for (int li = 0; li < n_tl; ++li) {
      double L = test_lens[li];
      auto r = evalArray16ExposureMl(im, H0_base, L * cos(sheet_theta),
                                     L * sin(sheet_theta), apron_white, 560,
                                     sc.ml_work);
      double cs = coarseScore(r);
      if (cs > best_cscore) {
        best_cscore = cs;
        best_coarse = r;
        best_L = L;
        best_th = sheet_theta;
      }
    }
  }

  // Stage 2: Fine (theta +- 0.11 rad, L * {0.91, 1.09}) refinement around (best_L, best_th)
  if (best_L >= 7.0) {
    const double base_th = best_th, base_L = best_L;
    for (double dth : {-0.11, -0.055, 0.055, 0.11}) {
      double th = base_th + dth;
      auto r = evalArray16ExposureMl(im, H0_base, base_L * cos(th),
                                     base_L * sin(th), apron_white, 560,
                                     sc.ml_work);
      double cs = coarseScore(r);
      if (cs > best_cscore) {
        best_cscore = cs;
        best_coarse = r;
        best_th = th;
      }
    }
    for (double lm : {0.91, 1.09}) {
      double L = base_L * lm;
      auto r = evalArray16ExposureMl(im, H0_base, L * cos(best_th),
                                     L * sin(best_th), apron_white, 560,
                                     sc.ml_work);
      double cs = coarseScore(r);
      if (cs > best_cscore) {
        best_cscore = cs;
        best_coarse = r;
        best_L = L;
      }
    }
  }

  // Also evaluate un-snapped RANSAC quad H0_raw across test_lens if H0_base did not lock strongly
  if (best_cscore < 7.2) {
    for (int li = 0; li < n_tl; ++li) {
      double L = test_lens[li];
      auto r = evalArray16ExposureMl(im, H0_raw, L * cos(best_th),
                                     L * sin(best_th), apron_white, 560,
                                     sc.ml_work);
      double cs = coarseScore(r);
      if (cs > best_cscore) {
        best_cscore = cs;
        best_coarse = r;
        best_H = H0_raw;
        best_L = L;
      }
    }
  }
  double best_bx = best_L * cos(best_th), best_by = best_L * sin(best_th);

  // Stage 3: Sub-cell perpendicular offset & scale search when initial quad has edge/vibration jitter
  if (best_coarse.pay_peak_over_rms < 6.80 || best_coarse.pay_gap_over_rms < 0.85) {
    const double bl = max(1e-3, hypot(best_bx, best_by));
    const double nxp = -best_by / bl, nyp = best_bx / bl;
    P p0 = best_H(hc, hc);
    P pu = best_H(hc + 1.0, hc) - p0, pv = best_H(hc, hc + 1.0) - p0;
    double det = pu.x * pv.y - pu.y * pv.x;
    if (abs(det) > 1e-6) {
      double cu_n = (pv.y * nxp - pv.x * nyp) / det;
      double cv_n = (-pu.y * nxp + pu.x * nyp) / det;
      double cn_len = max(1e-6, hypot(cu_n, cv_n));
      cu_n /= cn_len;
      cv_n /= cn_len;
      H H_seed0 = best_H;
      for (double dn_cell : {-0.56, -0.38, -0.19, 0.19, 0.38, 0.56}) {
        H Hs = H_seed0.shift(dn_cell * cu_n, dn_cell * cv_n);
        auto r = evalArray16ExposureMl(im, Hs, best_bx, best_by, apron_white,
                                       650, sc.ml_work);
        double cs = coarseScore(r);
        if (cs > best_cscore) {
          best_cscore = cs;
          best_coarse = r;
          best_H = Hs;
        }
      }
      if (best_coarse.pay_peak_over_rms < 6.80 || best_coarse.pay_gap_over_rms < 0.85) {
        H H_seed = best_H;
        for (double sc_f : {0.975, 1.025, 0.945, 1.055}) {
          H Hs = H_seed.shift(hc, hc).scale(sc_f).shift(-hc, -hc);
          auto r = evalArray16ExposureMl(im, Hs, best_bx, best_by, apron_white,
                                         650, sc.ml_work);
          double cs = coarseScore(r);
          if (cs > best_cscore) {
            best_cscore = cs;
            best_coarse = r;
            best_H = Hs;
          }
        }
      }
    }
  }

  if (best_coarse.id < 0 || best_coarse.pay_peak_over_rms < 4.20)
    return false;

  // Stage 4: Full-resolution 4-rotation verification + strict 4-strip & explained-variance H0 gate
  auto rf = evalArray16ExposureMl(im, best_H, best_bx, best_by, apron_white,
                                  3600, sc.ml_work);
  if (rf.id < 0 || rf.valid_strips < 3)
    return false;
  const double min_peak =
      5.42 + (cand.kind == 2 ? 0.30 : 0.0) +
      ((l.flags & CARACAL_FLAG_ALLOW_MIRRORED) ? 0.18 : 0.0) +
      ((l.flags & CARACAL_FLAG_ALLOW_INVERTED) ? 0.18 : 0.0);
  const bool strips_ok =
      (rf.positive_strips == rf.valid_strips) ||
      (rf.valid_strips == 4 && rf.positive_strips == 3 &&
       rf.pay_peak_over_rms >= min_peak + 0.32);
  const bool r2_ok =
      (rf.r2_pay >= 0.058) ||
      (rf.r2_pay >= 0.042 && rf.pay_peak_over_rms >= min_peak + 1.15);
  if (!strips_ok || !r2_ok || rf.pay_peak_over_rms < min_peak ||
      rf.pay_gap_over_rms < 0.34 || rf.z_c0 < -0.35)
    return false;

  H H_final = best_H;
  for (int t = 0; t < rf.rot; ++t)
    H_final = H_final.shift(hc, hc).turn().shift(-hc, -hc);

  if (l.flags & CARACAL_FLAG_REFINE) {
    double r_corr = refineSheetPoseWithExposureId(im, l, rf.id, best_bx, best_by,
                                                  apron_white, sc, H_final);
    (void)r_corr;
  }

  out_hit = {};
  out_hit.h = H_final.shift(hc, hc);
  out_hit.id = rf.id;
  out_hit.bits = max(12.0, (rf.pay_peak_over_rms - 4.0) * 6.0);
  out_hit.margin = max(0.70, rf.pay_gap_over_rms);
  int mc = 0;
  for (int vy = 1; vy < side; ++vy)
    for (int vx = 1; vx < side; ++vx)
      out_hit.mesh[mc++] = out_hit.h(double(vx) - hc, double(vy) - hc);
  out_hit.count = mc;
  return true;
}

} // namespace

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
  const size_t grid_bytes = g_elems * 3;
  if (rem < fixed_bytes + sat4_bytes + bfs_bytes + grid_bytes)
    return {};

  auto *sc = reinterpret_cast<BlurFixedScratch *>(ptr);
  auto *sat4 = reinterpret_cast<uint64_t *>(ptr + fixed_bytes);
  auto *bfs_q = reinterpret_cast<int32_t *>(ptr + fixed_bytes + sat4_bytes);
  auto *dark_grid =
      reinterpret_cast<uint8_t *>(ptr + fixed_bytes + sat4_bytes + bfs_bytes);
  auto *vis = dark_grid + g_elems;
  auto *tex_q = vis + g_elems;

  constexpr uint32_t kBlurPassMagic = 0x424C5552u;
  auto &pc = sc->pass_cache;
  const bool cache_hit =
      reuse_pass_sat && pc.magic == kBlurPassMagic && pc.w == im.w &&
      pc.h == im.h && pc.hflip == uint8_t(im.hflip) &&
      pc.invert == uint8_t(im.invert) && pc.is_sheet == uint8_t(l.sheet);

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

    pc.sheet_theta = blur_theta;
    pc.n_sheet_lens = 0;
    double sheet_aniso = 0.0;
    if (l.sheet) {
      estimateSheetBlurHypotheses(im, sat4, sx_stride, nx, ny, blur_len,
                                  blur_theta, pc.sheet_theta, pc.sheet_lens,
                                  pc.n_sheet_lens, sheet_aniso);
      if (pc.n_sheet_lens > 0 && blur_len < 3.5) {
        blur_len = pc.sheet_lens[0];
        blur_theta = pc.sheet_theta;
      }
    }

    auto pushCand = [&](int &n_all_ref, const BlurCandidateComp &cc) {
      for (int k = 0; k < n_all_ref; ++k) {
        if (hypot(pc.cands[k].cx - cc.cx, pc.cands[k].cy - cc.cy) < 28.0 &&
            pc.cands[k].kind == cc.kind) {
          if (cc.score > pc.cands[k].score)
            pc.cands[k] = cc;
          return;
        }
      }
      if (n_all_ref < kMaxBlurCands) {
        pc.cands[n_all_ref++] = cc;
      } else {
        int worst = 0;
        for (int k = 1; k < kMaxBlurCands; ++k)
          if (pc.cands[k].score < pc.cands[worst].score)
            worst = k;
        if (cc.score > pc.cands[worst].score)
          pc.cands[worst] = cc;
      }
    };

    // 2. Segment enclosed dark marker footprints (relaxed halo_mean for ARRAY16 sheets!)
    memset(dark_grid, 0, g_elems);
    memset(vis, 0, g_elems);
    const double dark_th = l.sheet ? 174.0 : 172.0;
    const double dark_rad = l.sheet ? 18.0 : 16.0;
    for (int gy = 2; gy < gh - 2; ++gy) {
      for (int gx = 2; gx < gw - 2; ++gx) {
        double m33 = sat4BoxMean(sat4, sx_stride, nx, ny, gx * 8 + 4.0,
                                 gy * 8 + 4.0, dark_rad);
        if (m33 < dark_th)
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
        double w_sum = 0.0, x_sum = 0.0, y_sum = 0.0, halo_sum = 0.0, mv_sum = 0.0;
        int halo_cnt = 0;
        int gx_lo = gw, gx_hi = 0, gy_lo = gh, gy_hi = 0;

        for (int qi = 0; qi < q_len; ++qi) {
          int cur = bfs_q[qi];
          int cx_g = cur % gw, cy_g = cur / gw;
          gx_lo = min(gx_lo, cx_g); gx_hi = max(gx_hi, cx_g);
          gy_lo = min(gy_lo, cy_g); gy_hi = max(gy_hi, cy_g);
          if (cx_g <= 2 || cx_g >= gw - 3 || cy_g <= 2 || cy_g >= gh - 3)
            touches_edge = true;
          double px = cx_g * 8 + 4.0, py = cy_g * 8 + 4.0;
          double mv = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
          mv_sum += mv;
          double wt = max(1.0, (l.sheet ? 184.0 : 180.0) - mv);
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
            } else if (!l.sheet) {
              int hx = clamp(cx_g + 3 * dx4[d], 1, gw - 2);
              int hy = clamp(cy_g + 3 * dy4[d], 1, gh - 2);
              halo_sum += sat4BoxMean(sat4, sx_stride, nx, ny, hx * 8 + 4.0,
                                      hy * 8 + 4.0, 12.0);
              ++halo_cnt;
            }
          }
        }
        if (l.sheet && !touches_edge && q_len >= 16) {
          // Sample outer perimeter halo ONLY outside component bbox (immune to interior bright cell holes!)
          constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
          for (int qi = 0; qi < q_len; ++qi) {
            int cur = bfs_q[qi];
            int cx_g = cur % gw, cy_g = cur / gw;
            for (int d = 0; d < 4; ++d) {
              int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
              if (nnx < 0 || nnx >= gw || nny < 0 || nny >= gh || dark_grid[nny * gw + nnx])
                continue;
              int hx = clamp(cx_g + 3 * dx4[d], 1, gw - 2);
              int hy = clamp(cy_g + 3 * dy4[d], 1, gh - 2);
              if (hx > gx_lo + 1 && hx < gx_hi - 1 && hy > gy_lo + 1 && hy < gy_hi - 1)
                continue; // skip interior holes!
              halo_sum += sat4BoxMean(sat4, sx_stride, nx, ny, hx * 8 + 4.0,
                                      hy * 8 + 4.0, 12.0);
              ++halo_cnt;
            }
          }
        }
        if (touches_edge || q_len < 16 || halo_cnt < 8)
          continue;
        double comp_mean = mv_sum / q_len;
        double halo_mean = halo_sum / halo_cnt;
        float r_est = float(max(0.5 * sqrt(double(q_len) * 64.0), 4.0 * hypot(double(gx_hi - gx_lo + 2), double(gy_hi - gy_lo + 2))));
        if (!l.sheet) {
          if (halo_mean < 190.0)
            continue;
          double score = w_sum * (halo_mean - 170.0);
          pushCand(n_all, {score, x_sum / w_sum, y_sum / w_sum,
                           float(comp_mean), float(halo_mean), r_est, 0});
        } else {
          if (halo_mean < max(138.0, comp_mean + 11.0))
            continue;
          double score = 1e7 + w_sum * max(4.0, halo_mean - comp_mean);
          pushCand(n_all, {score, x_sum / w_sum, y_sum / w_sum,
                           float(comp_mean), float(halo_mean), r_est, 0});
        }
      }
    }

    // 3. ARRAY16 Borderless Proposals: (a0) dim-light borderless (140..184 DN bg), (a1) bright-on-dark, (b) same-mean texture!
    memset(tex_q, 0, g_elems);
    if (l.sheet) {
      const double tot_sum = double(sat4[size_t(ny) * sx_stride + nx]);
      const double frame_mean = tot_sum / max(1.0, double(nx * ny * 16));
      double perim_bg = frame_mean;
      if (nx > 16 && ny > 16) {
        const int bx = 4, by = 4;
        const double in_sum =
            double(sat4[size_t(ny - by) * sx_stride + (nx - bx)]) -
            double(sat4[size_t(by) * sx_stride + (nx - bx)]) -
            double(sat4[size_t(ny - by) * sx_stride + bx]) +
            double(sat4[size_t(by) * sx_stride + bx]);
        const double p_tiles = double(nx * ny - (nx - 2 * bx) * (ny - 2 * by));
        if (p_tiles > 1.0)
          perim_bg = (tot_sum - in_sum) / (p_tiles * 16.0);
      }
      // (a0) Borderless sheet (~128 DN) on dim-light surface (142..184 DN) where fixed dark_th=174 flooded frame border!
      if (n_all < 4 && perim_bg >= 140.0 && perim_bg <= 186.0) {
        const double dim_th = perim_bg - 13.0;
        memset(dark_grid, 0, g_elems);
        memset(vis, 0, g_elems);
        for (int gy = 2; gy < gh - 2; ++gy)
          for (int gx = 2; gx < gw - 2; ++gx)
            if (sat4BoxMean(sat4, sx_stride, nx, ny, gx * 8 + 4.0, gy * 8 + 4.0, 22.0) < dim_th)
              dark_grid[size_t(gy) * gw + gx] = 1;
        for (int sy = 3; sy < gh - 3; ++sy) {
          for (int sx = 3; sx < gw - 3; ++sx) {
            int sidx = sy * gw + sx;
            if (!dark_grid[sidx] || vis[sidx]) continue;
            int q_len = 0; bfs_q[q_len++] = sidx; vis[sidx] = 1;
            bool touches_edge = false;
            double w_sum = 0.0, x_sum = 0.0, y_sum = 0.0, halo_sum = 0.0, mv_sum = 0.0;
            int halo_cnt = 0, gx_lo = gw, gx_hi = 0, gy_lo = gh, gy_hi = 0;
            for (int qi = 0; qi < q_len; ++qi) {
              int cur = bfs_q[qi]; int cx_g = cur % gw, cy_g = cur / gw;
              gx_lo = min(gx_lo, cx_g); gx_hi = max(gx_hi, cx_g);
              gy_lo = min(gy_lo, cy_g); gy_hi = max(gy_hi, cy_g);
              if (cx_g <= 2 || cx_g >= gw - 3 || cy_g <= 2 || cy_g >= gh - 3) touches_edge = true;
              double px = cx_g * 8 + 4.0, py = cy_g * 8 + 4.0;
              double mv = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
              mv_sum += mv;
              double wt = max(1.0, perim_bg - mv);
              w_sum += wt; x_sum += wt * px; y_sum += wt * py;
              constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
              for (int d = 0; d < 4; ++d) {
                int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
                if (nnx >= 0 && nnx < gw && nny >= 0 && nny < gh && dark_grid[nny * gw + nnx] && !vis[nny * gw + nnx]) {
                  vis[nny * gw + nnx] = 1; bfs_q[q_len++] = nny * gw + nnx;
                }
              }
            }
            if (!touches_edge && q_len >= 16) {
              constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
              for (int qi = 0; qi < q_len; ++qi) {
                int cur = bfs_q[qi]; int cx_g = cur % gw, cy_g = cur / gw;
                for (int d = 0; d < 4; ++d) {
                  int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
                  if (nnx < 0 || nnx >= gw || nny < 0 || nny >= gh || dark_grid[nny * gw + nnx]) continue;
                  int hx = clamp(cx_g + 3 * dx4[d], 1, gw - 2), hy = clamp(cy_g + 3 * dy4[d], 1, gh - 2);
                  if (hx > gx_lo + 1 && hx < gx_hi - 1 && hy > gy_lo + 1 && hy < gy_hi - 1) continue;
                  halo_sum += sat4BoxMean(sat4, sx_stride, nx, ny, hx * 8 + 4.0, hy * 8 + 4.0, 12.0);
                  ++halo_cnt;
                }
              }
            }
            if (touches_edge || q_len < 16 || halo_cnt < 8) continue;
            double comp_mean = mv_sum / q_len, halo_mean = halo_sum / halo_cnt;
            if (halo_mean >= comp_mean + 11.0) {
              pushCand(n_all, {8e6 + w_sum * (halo_mean - comp_mean), x_sum / w_sum, y_sum / w_sum,
                               float(comp_mean), float(halo_mean), float(max(0.5 * sqrt(double(q_len) * 64.0), 4.0 * hypot(double(gx_hi - gx_lo + 2), double(gy_hi - gy_lo + 2)))), 0});
            }
          }
        }
      }
      if (n_all == 0 && perim_bg < 118.0) {
        memset(dark_grid, 0, g_elems);
        memset(vis, 0, g_elems);
        const double br_th = min(116.0, perim_bg + 13.0);
        for (int gy = 2; gy < gh - 2; ++gy)
          for (int gx = 2; gx < gw - 2; ++gx)
            if (sat4BoxMean(sat4, sx_stride, nx, ny, gx * 8 + 4.0, gy * 8 + 4.0,
                            22.0) > br_th)
              dark_grid[size_t(gy) * gw + gx] = 1;
        for (int sy = 3; sy < gh - 3; ++sy) {
          for (int sx = 3; sx < gw - 3; ++sx) {
            int sidx = sy * gw + sx;
            if (!dark_grid[sidx] || vis[sidx])
              continue;
            int q_len = 0;
            bfs_q[q_len++] = sidx;
            vis[sidx] = 1;
            bool touches_edge = false;
            double w_sum = 0.0, x_sum = 0.0, y_sum = 0.0, halo_sum = 0.0, mv_sum = 0.0;
            int halo_cnt = 0, gx_lo = gw, gx_hi = 0, gy_lo = gh, gy_hi = 0;
            for (int qi = 0; qi < q_len; ++qi) {
              int cur = bfs_q[qi];
              int cx_g = cur % gw, cy_g = cur / gw;
              gx_lo = min(gx_lo, cx_g); gx_hi = max(gx_hi, cx_g);
              gy_lo = min(gy_lo, cy_g); gy_hi = max(gy_hi, cy_g);
              if (cx_g <= 2 || cx_g >= gw - 3 || cy_g <= 2 || cy_g >= gh - 3)
                touches_edge = true;
              double px = cx_g * 8 + 4.0, py = cy_g * 8 + 4.0;
              double mv = sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 16.0);
              mv_sum += mv;
              double wt = max(1.0, mv - perim_bg);
              w_sum += wt;
              x_sum += wt * px;
              y_sum += wt * py;
              constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
              for (int d = 0; d < 4; ++d) {
                int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
                if (nnx >= 0 && nnx < gw && nny >= 0 && nny < gh &&
                    dark_grid[nny * gw + nnx] && !vis[nny * gw + nnx]) {
                  vis[nny * gw + nnx] = 1;
                  bfs_q[q_len++] = nny * gw + nnx;
                }
              }
            }
            if (!touches_edge && q_len >= 16) {
              constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
              for (int qi = 0; qi < q_len; ++qi) {
                int cur = bfs_q[qi]; int cx_g = cur % gw, cy_g = cur / gw;
                for (int d = 0; d < 4; ++d) {
                  int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
                  if (nnx < 0 || nnx >= gw || nny < 0 || nny >= gh || dark_grid[nny * gw + nnx]) continue;
                  int hx = clamp(cx_g + 3 * dx4[d], 1, gw - 2), hy = clamp(cy_g + 3 * dy4[d], 1, gh - 2);
                  if (hx > gx_lo + 1 && hx < gx_hi - 1 && hy > gy_lo + 1 && hy < gy_hi - 1) continue;
                  halo_sum += sat4BoxMean(sat4, sx_stride, nx, ny, hx * 8 + 4.0, hy * 8 + 4.0, 12.0);
                  ++halo_cnt;
                }
              }
            }
            if (touches_edge || q_len < 16 || halo_cnt < 8)
              continue;
            double comp_mean = mv_sum / q_len, halo_mean = halo_sum / halo_cnt;
            if (comp_mean >= halo_mean + 12.0) {
              float r_est = float(max(0.5 * sqrt(double(q_len) * 64.0),
                                      4.0 * hypot(double(gx_hi - gx_lo + 2), double(gy_hi - gy_lo + 2))));
              pushCand(n_all, {5e6 + w_sum * (comp_mean - halo_mean) * 0.85,
                               x_sum / w_sum, y_sum / w_sum, float(comp_mean),
                               float(halo_mean), r_est, 1});
            }
          }
        }
      }

      // (b) Same-mean borderless sheet proposer via 1D e-smoothed continuous perpendicular microtile oscillation:
      // Taking min over 3 perpendicular probes {-5.2, 0.0, +5.2} px zeroes isolated >= 14 px checkerboard step edges!
      if (n_all == 0 && sheet_aniso >= 0.025 && gw >= 12 && gh >= 12) {
        const double L_ref = (pc.n_sheet_lens > 0) ? pc.sheet_lens[0] : 36.0;
        const double step_e = clamp(0.11 * L_ref, 2.5, 8.5);
        const double ex = cos(pc.sheet_theta), ey = sin(pc.sheet_theta);
        const double nx_p = -ey, ny_p = ex;
        auto strip1D = [&](double px, double py) -> double {
          double acc = 0.0;
          for (int k = -4; k <= 4; ++k)
            acc += sampleClamped(im, px + k * step_e * ex, py + k * step_e * ey);
          return acc * (1.0 / 9.0);
        };
        auto probeOsc = [&](double bx0, double by0) -> double {
          double c0 = strip1D(bx0, by0);
          double d2a = abs(2.0 * c0 - strip1D(bx0 + 2.4 * nx_p, by0 + 2.4 * ny_p) -
                           strip1D(bx0 - 2.4 * nx_p, by0 - 2.4 * ny_p));
          double d2b = abs(2.0 * c0 - strip1D(bx0 + 4.2 * nx_p, by0 + 4.2 * ny_p) -
                           strip1D(bx0 - 4.2 * nx_p, by0 - 4.2 * ny_p));
          return max(d2a, d2b);
        };
        for (int gy = 2; gy < gh - 2; ++gy) {
          for (int gx = 2; gx < gw - 2; ++gx) {
            double px = gx * 8 + 4.0, py = gy * 8 + 4.0;
            double e0 = probeOsc(px, py);
            double em = probeOsc(px - 5.2 * nx_p, py - 5.2 * ny_p);
            double ep = probeOsc(px + 5.2 * nx_p, py + 5.2 * ny_p);
            // Continuous dense microtile oscillation requires ALL 3 probes active (kills 20-40px checkerboard lines!)
            double dense_osc = min({e0, em, ep}) + 0.25 * (e0 + em + ep);
            double dc_dev =
                abs(sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 8.0) -
                    sat4BoxMean(sat4, sx_stride, nx, ny, px, py, 24.0));
            double sc_tex = max(0.0, dense_osc - 0.85 * dc_dev);
            tex_q[size_t(gy) * gw + gx] =
                uint8_t(clamp(int(lround(sc_tex * 4.0)), 0, 255));
          }
        }
        int max_sm = 0;
        for (int gy = 3; gy < gh - 3; ++gy) {
          for (int gx = 3; gx < gw - 3; ++gx) {
            int sm = 0;
            for (int dy = -1; dy <= 1; ++dy)
              for (int dx = -1; dx <= 1; ++dx)
                sm += tex_q[(gy + dy) * gw + (gx + dx)];
            max_sm = max(max_sm, sm);
          }
        }
        const int th_sm = max(110, int(0.46 * max_sm));
        memset(dark_grid, 0, g_elems);
        memset(vis, 0, g_elems);
        for (int gy = 3; gy < gh - 3; ++gy) {
          for (int gx = 3; gx < gw - 3; ++gx) {
            int sm = 0;
            for (int dy = -1; dy <= 1; ++dy)
              for (int dx = -1; dx <= 1; ++dx)
                sm += tex_q[(gy + dy) * gw + (gx + dx)];
            if (sm >= th_sm)
              dark_grid[size_t(gy) * gw + gx] = 1;
          }
        }
        for (int sy = 3; sy < gh - 3; ++sy) {
          for (int sx = 3; sx < gw - 3; ++sx) {
            int sidx = sy * gw + sx;
            if (!dark_grid[sidx] || vis[sidx])
              continue;
            int q_len = 0;
            bfs_q[q_len++] = sidx;
            vis[sidx] = 1;
            double w_sum = 0.0, x_sum = 0.0, y_sum = 0.0;
            int peak_q = 0;
            for (int qi = 0; qi < q_len; ++qi) {
              int cur = bfs_q[qi];
              int cx_g = cur % gw, cy_g = cur / gw;
              int tq = tex_q[cur];
              peak_q = max(peak_q, tq);
              double wt = max(1.0, double(tq));
              w_sum += wt;
              x_sum += wt * (cx_g * 8 + 4.0);
              y_sum += wt * (cy_g * 8 + 4.0);
              constexpr int dx4[4] = {1, -1, 0, 0}, dy4[4] = {0, 0, 1, -1};
              for (int d = 0; d < 4; ++d) {
                int nnx = cx_g + dx4[d], nny = cy_g + dy4[d];
                if (nnx < 2 || nnx >= gw - 2 || nny < 2 || nny >= gh - 2)
                  continue;
                int nidx = nny * gw + nnx;
                if (dark_grid[nidx] && !vis[nidx]) {
                  vis[nidx] = 1;
                  bfs_q[q_len++] = nidx;
                }
              }
            }
            if (q_len >= 20 && q_len <= (gw * gh * 7) / 10) {
              pushCand(n_all, {w_sum * 3.0, x_sum / w_sum, y_sum / w_sum,
                               float((w_sum / q_len) * 0.25), 0.0f, float(0.5 * sqrt(double(q_len) * 64.0)), 2});
            }
          }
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
    pc.is_sheet = uint8_t(l.sheet);
    pc.n_cands = n_all;
    pc.blur_len = blur_len;
    pc.blur_theta = blur_theta;
  }

  BlurCandidateComp cands[6]{};
  int n_cands = 0;
  const int max_try = l.sheet ? 6 : 4;
  for (int i = 0; i < pc.n_cands && n_cands < max_try; ++i) {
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
    if (is_sheet) {
      // Fast path 1: For white-apron sheets, try standard BgCanceled + 2D Pilot-PSF first (handles 2D Lissajous vibration + <= 28 px blur!)
      if (cands[ci].kind == 0 && cands[ci].halo_mean >= 190.0 && blur_len <= 32.0) {
        H H0_std{};
        if (localizeQuadFromCentroid(im, l, sat4, sx_stride, nx, ny, cands[ci].cx,
                                     cands[ci].cy, blur_theta, blur_len, *sc, H0_std)) {
          const int max_r90 = (blur_len >= 11.0) ? 2 : 1;
          for (int r90 = 0; r90 < max_r90; ++r90) {
            H H0 = (r90 == 0) ? H0_std : H0_std.shift(hc, hc).turn().shift(-hc, -hc);
            if (!extractBgCanceledCells(im, l, blur_theta, blur_len, H0, *sc))
              continue;
            int b_id = -1, b_r = 0;
            double b_sc = -1e9, n_sc = -1e9;
            for (int rt = 0; rt < 2; ++rt) {
              fill_n(sc->fwht_t, 4096, int16_t(0));
              for (int i = 0; i < n_cells; ++i) {
                int B = rt ? (n_cells - 1 - i) : i;
                int sneg = (carrier_sign(true, 3, B) < 0) ^ rt;
                int c0 = column(true, 0, B), c1 = column(true, 1, B), c2 = column(true, 2, B);
                int s0 = carrier_sign(true, 0, B);
                int s1 = carrier_sign(true, 1, B) * (rt ? -1 : 1);
                int s2 = carrier_sign(true, 2, B) * (rt ? -1 : 1);
                const auto *ht = sc->cells[i].hat[sneg];
                sc->fwht_t[c0] = int16_t(sc->fwht_t[c0] + ht[0] * s0);
                sc->fwht_t[c0 ^ c2] = int16_t(sc->fwht_t[c0 ^ c2] + ht[1] * s0 * s2);
                sc->fwht_t[c0 ^ c1] = int16_t(sc->fwht_t[c0 ^ c1] + ht[2] * s0 * s1);
                sc->fwht_t[c0 ^ c1 ^ c2] = int16_t(sc->fwht_t[c0 ^ c1 ^ c2] + ht[3] * s0 * s1 * s2);
              }
              auto top = transform(sc->fwht_t, l.backend);
              if (top.id < 0) continue;
              double sv = double(top.best);
              if (sv > b_sc) {
                n_sc = (b_id >= 0) ? max(b_sc, double(top.next)) : double(top.next);
                b_sc = sv; b_id = top.id; b_r = rt;
              } else {
                n_sc = max(n_sc, sv);
              }
            }
            if (b_id >= 0) {
              const double phys_div = 10.0;
              const double b_phys = b_sc / phys_div, n_phys = n_sc / phys_div;
              double sum_z2 = 0.0, pip_diff = 0.0, s_gap = 0.0, b_sum = 0.0;
              for (int i = 0; i < n_cells; ++i) {
                int B = b_r ? (n_cells - 1 - i) : i;
                const auto &c = sc->cells[i];
                sum_z2 += c.z2;
                int b = symbol(true, b_id, 0, B);
                int sneg = (carrier_sign(true, 3, B) < 0) ^ b_r;
                int pv = 2 * ((symbol(true, b_id, 1, B) < 0) ^ b_r) + ((symbol(true, b_id, 2, B) < 0) ^ b_r);
                int st_tr = slot(4 * sneg + pv), st_an = slot(4 * (1 - sneg) + pv);
                double eo7 = 0.0;
                for (int si = 0; si < 8; ++si) if (si != st_tr) eo7 += c.ez_mf[si];
                pip_diff += b * (eo7 / 7.0 - c.ez_mf[st_tr]);
                s_gap += 2.0 * b * (c.ez_mf[st_an] - c.ez_mf[st_tr]);
                b_sum += b * c.body_b;
              }
              double l2 = sqrt(max(1.0, sum_z2));
              double marg = (b_phys - n_phys) / l2, bol2 = b_phys / l2;
              bool am = (l.flags & CARACAL_FLAG_ALLOW_MIRRORED) != 0;
              bool ai = (l.flags & CARACAL_FLAG_ALLOW_INVERTED) != 0;
              double pd = 19.5 + (r90 > 0 ? 1.0 : 0.0) + (am ? 1.0 : 0.0) + (ai ? 1.0 : 0.0);
              double vtc = -100.0;
              for (double beta : {0.5, 1.0, 1.8}) {
                double sb = -pd - 1.6;
                for (int i = 0; i < n_cells; ++i) {
                  int B = b_r ? (n_cells - 1 - i) : i;
                  int b = symbol(true, b_id, 0, B);
                  int sneg = (carrier_sign(true, 3, B) < 0) ^ b_r;
                  int pv = 2 * ((symbol(true, b_id, 1, B) < 0) ^ b_r) + ((symbol(true, b_id, 2, B) < 0) ^ b_r);
                  sb += logEvidence(beta * 0.35 * b * (sc->cells[i].body_b - sc->cells[i].ez_mf[slot(4 * sneg + pv)]));
                }
                vtc = max(vtc, sb);
              }
              if (pip_diff >= 0.20 * n_cells && s_gap >= 0.15 * n_cells &&
                  b_sum >= 0.22 * n_cells && marg >= 0.68 && bol2 >= 5.00 && vtc >= 0.0) {
                H Hf = H0;
                if (b_r == 1) Hf = Hf.shift(hc, hc).turn().turn().shift(-hc, -hc);
                if (l.flags & CARACAL_FLAG_REFINE) {
                  if (blur_len < 4.0) refineSharpCornerSaddles(im, side, *sc, Hf);
                  else superResolvePoseWithDecodedId(im, l, b_id, false, *sc, Hf);
                }
                Hit hit{}; hit.h = Hf.shift(hc, hc); hit.id = b_id; hit.bits = vtc; hit.margin = marg;
                int mc = 0;
                for (int vy = 1; vy < side; ++vy)
                  for (int vx = 1; vx < side; ++vx)
                    hit.mesh[mc++] = hit.h(double(vx) - hc, double(vy) - hc);
                hit.count = mc;
                return hit;
              }
            }
          }
        }
      }

      // Path 2 (CA-ALG-R4-01): Exact Finite-Exposure 65-Character Walsh ML (heavy 20-96 px blur & borderless/low-contrast sheets!)
      H H0_sheet{}, H0_raw{};
      bool apron_white = false;
      const double sh_len = (pc.n_sheet_lens > 0) ? pc.sheet_lens[0] : blur_len;
      if (!localizeSheetCandidateQuad(im, l, sat4, sx_stride, nx, ny, tex_q, gw,
                                      gh, cands[ci], pc.sheet_theta, sh_len,
                                      *sc, H0_sheet, H0_raw, apron_white))
        continue;
      Hit sheet_hit{};
      if (decodeArray16SheetExposure(im, l, cands[ci], H0_sheet, H0_raw, apron_white,
                                     pc.sheet_theta, pc.sheet_lens,
                                     pc.n_sheet_lens, *sc, sheet_hit))
        return sheet_hit;
      continue;
    }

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
            int sneg = (carrier_sign(true, 3, B) < 0) ^ r_turn;
            int c0 = column(true, 0, B);
            int c1 = column(true, 1, B);
            int c2 = column(true, 2, B);
            int s0 = carrier_sign(true, 0, B);
            int s1 = carrier_sign(true, 1, B) * (r_turn ? -1 : 1);
            int s2 = carrier_sign(true, 2, B) * (r_turn ? -1 : 1);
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
              int sneg = (carrier_sign(false, 3, B) < 0) ^ r_turn;
              int c0 = column(false, 0, B);
              int c1 = column(false, 1, B);
              int c2 = column(false, 2, B);
              int s0 = cosetOffset(q, 0, B);
              int s1 = cosetOffset(q, 1, B) * (r_turn ? -1 : 1);
              int s2 = cosetOffset(q, 2, B) * (r_turn ? -1 : 1);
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
        int sneg = (carrier_sign(is_sheet, 3, B) < 0) ^ best_r;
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
          int sneg = (carrier_sign(is_sheet, 3, B) < 0) ^ best_r;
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

  // Step 1: Pre-center H_cell against zero-offset-centered `K_dir * T_boundary`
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
