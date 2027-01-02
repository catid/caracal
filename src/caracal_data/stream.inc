// Private optical frontend. A stream shares scratch across independent tracks.
#include "../caracal/image.hpp"
#include "../caracal/geometry.hpp"
#include "../caracal_xr/codec.hpp"
#include <new>
namespace caracal {
void video_add_avx2(int16_t *, uint16_t *, const int16_t *, const uint16_t *, int, bool) noexcept;
void video_add_avx512(int16_t *, uint16_t *, const int16_t *, const uint16_t *, int, bool) noexcept;
} // namespace caracal
namespace caracal::data::video {
namespace {
using namespace math;
constexpr int D = 320, G = 80;
struct Fusion {
  int16_t sum[1296];
  uint16_t mass[1296];
  int16_t lattice[G * G];
  uint16_t coverage[G * G];
};
struct History {
  Lock lock;
  int left, top, radius, anchor_x, anchor_y, scale;
  CaracalVideoCombiner block;
  Fusion fusion;
  bool rejected, sr, detail_valid, failed_soft, glare, uniform;
  int8_t last[1024];
  int16_t detail[1024];
  int cut;
  uint8_t rows[1024], mask;
};
struct Receiver {
  caracal_data_print_t print;
  double focal;
  History *history;
  caracal_camera_t camera;
  caracal_backend_t backend;
  bobcat_effort_t effort;
  unsigned verify_limit;
  Decoder decoder;
  DataFixedWorkspace ws;
  Observation obs;
  float sm[D * D], lo[D * D / 16];
  uint8_t crop[D * D], reduced[D * D], filtered[144 * 144];
  int16_t grid[G * G], frame[1296];
  uint16_t mass[1296];
  int8_t combined[1024], alt[1024], current[1024];
  int16_t detail[1024];
};
struct Image {
  const uint8_t *p;
  int w, h, stride;
  const caracal_image_t *source;
  int step = 1, x0 = 0, y0 = 0;
  int gray(int x, int y) const { return p[y * stride + x]; }
  int chroma(int x, int y) const {
    x = x0 + step * x;
    y = y0 + step * y;
    const auto &v = *source;
    if (v.format < CARACAL_PIXFMT_NV12) {
      const auto *q = v.data + y * v.stride_bytes + x * caracal::video::channels(v.format);
      return __builtin_abs(q[0] - q[2]);
    }
    const auto *u = v.uv_data + (y / 2) * v.uv_stride_bytes;
    int cb, cr;
    if (v.v_data) {
      cb = u[x / 2];
      cr = v.v_data[(y / 2) * v.v_stride_bytes + x / 2];
    } else {
      int i = (x & ~1) + (v.format == CARACAL_PIXFMT_NV21);
      cb = u[i];
      cr = u[i ^ 1];
    }
    return __builtin_abs(359 * (cr - 128) - 454 * (cb - 128)) >> 8;
  }
};

// Look for opposite dark borders with white exterior on a sparse
// scanline. Confirm both orthogonal sides at the inferred scale.
// A clipped response keeps a single saturated edge from dominating.
int borders(const Image &im, int &cx, int &cy) {
  int best = 0, radius = 0;
  for (int y = 30; y < im.h - 30; y += 9) {
    int left[64], merit[64], used = 0;
    for (int x = 3; x < im.w - 3; x++) {
      int g = im.gray(x - 2, y) - im.gray(x + 1, y);
      if (__builtin_abs(g) < 42)
        continue;
      int side = g > 0 ? 1 : -1;
      int strength = 0;
      for (int j = -9; j <= 9; j += 3) {
        int a = im.gray(x - (side > 0 ? 2 : -1), y + j);
        int b = im.gray(x + (side > 0 ? 1 : -2), y + j);
        strength += clampi(a - b, -96, 120);
      }
      if (strength < 290)
        continue;
      if (g > 0) {
        if (used && left[(used - 1) % 64] >= x - 3) {
          if (strength > merit[(used - 1) % 64]) {
            left[(used - 1) % 64] = x;
            merit[(used - 1) % 64] = strength;
          }
        } else {
          left[used % 64] = x;
          merit[used % 64] = strength;
          ++used;
        }
        continue;
      }
      for (int j = 1; j <= used && j <= 64; j++) {
        int pos = (used - j) % 64;
        int d = (x - left[pos] + 1) / 2;
        if (d > 120)
          break;
        if (d < 23 || y - d < 10 || y + d + 10 >= im.h)
          continue;
        int center = (x + left[pos]) / 2;
        int score = strength + merit[pos], delta = 0;
        for (int s = -1; s <= 1; s += 2) {
          int peak = 0, off = 0;
          for (int k = -7; k <= 7; k++) {
            int a = y + s * d + k, match = 0;
            if (im.gray(center, a + (s > 0 ? 1 : -2)) - im.gray(center, a - (s > 0 ? 2 : -1)) < 22)
              continue;
            int step = clampi(d / 10, 2, 5);
            for (int i = -3; i <= 3; i++) {
              int z = center + i * step;
              match += clampi(im.gray(z, a + (s > 0 ? 1 : -2)) - im.gray(z, a - (s > 0 ? 2 : -1)),
                              -96, 120);
            }
            if (match > peak) {
              peak = match;
              off = k;
            }
          }
          if (peak < 270) {
            score = 0;
            break;
          }
          score += peak;
          delta += off;
        }
        if (!score)
          continue;
        int mid = y + delta / 2;
        // Retain only candidates with two-dimensional interior detail.
        int textured = 0;
        for (int b = -1; b <= 1; b++)
          for (int a = -1; a <= 1; a++) {
            int u = center + a * d / 2, v = mid + b * d / 2;
            int hop = clampi(d / 15, 2, 8);
            int dx = 0, dy = 0;
            for (int l = -2; l < 2; l++)
              for (int i = -2; i < 2; i++) {
                int x0 = u + i * hop, y0 = v + l * hop;
                int p = im.gray(x0, y0);
                dx += clampi(__builtin_abs(p - im.gray(x0 + hop, y0)), 0, 80);
                dy += clampi(__builtin_abs(p - im.gray(x0, y0 + hop)), 0, 80);
              }
            if (dx > 210 && dy > 210)
              textured++;
          }
        if (textured < 7)
          continue;
        // Reject repetitive text and line patterns before fitting sides.
        int pattern = 255;
        for (int lag = 5; lag <= 18 && pattern >= 14; lag++) {
          int dx = 0, dy = 0;
          for (int u = -12; u <= 12; u += 3)
            for (int v = -12; v <= 12; v += 3) {
              int a = center + u - lag / 2, b = mid + v - lag / 2, p = im.gray(a, b);
              dx += __builtin_abs(p - im.gray(a + lag, b));
              dy += __builtin_abs(p - im.gray(a, b + lag));
            }
          pattern = clampi(pattern, 0, (dx < dy ? dx : dy) / 81);
        }
        if (pattern < 14)
          continue;
        if (center - d < 10 || center + d + 10 >= im.w || mid - d < 10 || mid + d + 10 >= im.h)
          continue;
        int inner = clampi((d + 12) / 36, 1, 4), outer = clampi((d + 8) / 18, 2, 6);
        int weakest = 99999;
        for (int edge = 0; edge < 4; edge++) {
          int sign = edge % 2 ? 1 : -1;
          int meet = 0;
          for (int shift = -1; shift <= 1; shift++)
            for (int tilt = -2; tilt <= 2; tilt++) {
              int gain = 0;
              for (int l = -6; l <= 6; l++) {
                int pos = l * d / 8;
                int drift = clampi(shift + pos * tilt / 20, -3, 3);
                auto point = [&](int r) {
                  return edge < 2 ? im.gray(center + sign * (r + drift), mid + pos)
                                  : im.gray(center + pos, mid + sign * (r + drift));
                };
                int a = point(d + outer), b = point(d - inner);
                int interior = point(d - d / 6);
                gain += clampi(a - b, -96, 120) + clampi(interior - b, -96, 120) / 2;
              }
              if (gain > meet)
                meet = gain;
            }
          if (weakest > meet)
            weakest = meet;
          score += meet;
        }
        score += 2 * weakest + clampi(pattern, 0, 48) * 80;
        if (score <= best)
          continue;
        best = score;
        cx = center;
        cy = mid;
        radius = d;
      }
    }
  }
  return radius;
}

// Reject flat, one-dimensional and periodic patches. A tag has a
// contiguous region of nonperiodic texture in both directions.
int proposal(const Image &im, int &cx, int &cy, uint8_t *cells) {
  int best = 0;
  int nx = im.w / 16, ny = im.h / 16;
  if (nx < 3 || ny < 3 || nx * ny > D * D)
    return 0;
  for (int y = 0; y < ny; y++)
    for (int x = 0; x < nx; x++) {
      int energy = 0, sum = 0;
      for (int j = 0; j < 16; j += 3)
        for (int i = 0; i < 16; i += 3) {
          int v = im.gray(16 * x + i, 16 * y + j);
          energy += v * v;
          sum += v;
        }
      int var = (36 * energy - sum * sum) / 1296;
      int best = 255;
      if (var > 210 && var < 5000) {
        // A periodic background will match itself at one or more lags.
        for (int lag = 6; lag <= 12; lag++) {
          int dx = 0, dy = 0;
          for (int j = 0; j <= 12; j += 3)
            for (int i = 0; i < 4; i++) {
              dx += __builtin_abs(im.gray(x * 16 + i, y * 16 + j) -
                                  im.gray(x * 16 + i + lag, y * 16 + j));
              dy += __builtin_abs(im.gray(x * 16 + j, y * 16 + i) -
                                  im.gray(x * 16 + j, y * 16 + i + lag));
            }
          best = clampi(best, 0, (dx < dy ? dx : dy) / 20);
        }
      } else
        best = 0;
      cells[y * nx + x] = uint8_t(best > 16 ? clampi(best - 10, 0, 30) : 0);
    }
  int bx = 0, by = 0;
  for (int y = 1; y < ny - 1; y++)
    for (int x = 1; x < nx - 1; x++) {
      int b = 0;
      for (int j = -1; j <= 1; j++)
        for (int i = -1; i <= 1; i++)
          b += cells[(y + j) * nx + x + i];
      if (b > best) {
        best = b;
        bx = x;
        by = y;
      }
    }
  if (best < 24)
    return 0;
  int mass = 0, a = 0, b = 0, count = 0;
  // Iteratively recenter the local component.
  for (int pass = 0; pass < 4; pass++) {
    int reach = pass && count < 28 ? 4 : 9;
    mass = a = b = count = 0;
    for (int j = clampi(by - reach, 0, ny - 1); j <= by + reach && j < ny; j++)
      for (int i = clampi(bx - reach, 0, nx - 1); i <= bx + reach && i < nx; i++) {
        int v = cells[j * nx + i];
        if (v < 6)
          continue;
        int support = 0;
        if (i > 0 && i < nx - 1 && j > 0 && j < ny - 1)
          for (int u = -1; u <= 1; u++)
            for (int z = -1; z <= 1; z++)
              support += cells[(j + u) * nx + i + z];
        if (support < 54)
          continue;
        int wt = v < 14 ? v : 14;
        a += i * wt;
        b += j * wt;
        mass += wt;
        count++;
      }
    if (!mass)
      return 0;
    bx = (a + mass / 2) / mass;
    by = (b + mass / 2) / mass;
  }
  cx = 8 + a * 16 / mass;
  cy = 8 + b * 16 / mass;
  return int(8 * sqrtd(count));
}

// Measure the contrast transfer of the ring in each axis and the
// interior pilot SNR in each quadrant. A small regularizer prevents unstable
// weights for flat frames and very short pilot runs.
struct Quality {
  int weight[4], glare;
  double pitch;
};
Quality quality(const DataSizeSpec &sp, Receiver &t, const VisionReport &v, int w, int h) {
  int s = sp.active_side, e = s + 2;
  auto &ws = t.ws;
  const double *H = v.H_frame;
  Quality q{};
  q.pitch = sqrtd(H[0] * H[0] + H[3] * H[3]) / e;
  int n[4][2] = {}, a[4][2] = {}, b[4][2] = {}, edges[4][2] = {}, support[4][2] = {};
  for (int k = 0; k < sp.num_pilots; ++k) {
    int c = sp.pilot_cells[k], x = c % s, y = c / s, i = (y + 1) * e + x + 1;
    int j = (x >= s / 2) + 2 * (y >= s / 2), ink = sp.pilot_ink[k], l = int(ws.ext_luma[i]);
    ++n[j][ink];
    a[j][ink] += l;
    b[j][ink] += l * l;
  }
  for (int k = 1; k < e - 1; k += 2)
    for (int side = 0; side < 4; ++side) {
      int x = side < 2 ? k : (side == 2 ? 0 : e - 1), y = side < 2 ? (side ? e - 1 : 0) : k;
      int j = (x >= e / 2) + 2 * (y >= e / 2);
      double u = (x + .5 + (side >= 2 ? (side == 2 ? -1 : 1) : 0)) / e;
      double z = (y + .5 + (side < 2 ? (side ? 1 : -1) : 0)) / e;
      double den = H[6] * u + H[7] * z + H[8], l;
      if (den > 1e-6 &&
          sample_bilinear_u8_strided(t.crop, w, h, w, (H[0] * u + H[1] * z + H[2]) / den,
                                     (H[3] * u + H[4] * z + H[5]) / den, l)) {
        edges[j][side / 2] += clampi(int(l - ws.ext_luma[y * e + x]), 0, 192);
        ++support[j][side / 2];
      }
    }
  for (int j = 0; j < 4; j++) {
    int var = 128, delta = 0;
    for (int m = 0; m < 2; m++)
      if (n[j][m]) {
        int z = a[j][m] / n[j][m];
        delta += m ? -z : z;
        var += (b[j][m] - 2 * z * a[j][m] + n[j][m] * z * z) / n[j][m];
      }
    int r0 = edges[j][0] / (support[j][0] + 1), r1 = edges[j][1] / (support[j][1] + 1);
    int transfer = (2 * clampi(delta, 0, 192) + r0 + r1) / 4;
    q.weight[j] = clampi((transfer * transfer + var / 2) / var, 1, 16);
  }
  int bright = 0, dark = 0;
  for (int i = 0; i < e * e; ++i) {
    bright += ws.ext_luma[i] > 244;
    dark += ws.ext_luma[i] < 18;
  }
  q.glare = bright > e * e / 25 && dark < e * e / 10;
  return q;
}

void add_grid(int16_t *sum, uint16_t *mass, const int16_t *in, const uint16_t *weight, int n,
              bool extend, [[maybe_unused]] caracal_backend_t be) {
#if defined(__x86_64__) || defined(__i386__)
#if defined(__x86_64__)
  if (be == CARACAL_AVX512BW)
    return video_add_avx512(sum, mass, in, weight, n, extend);
#endif
  if (be == CARACAL_AVX2)
    return video_add_avx2(sum, mass, in, weight, n, extend);
#endif
  int i = 0;
#if defined(__ARM_NEON) || defined(__wasm_simd128__)
  using V = uint16_t __attribute__((vector_size(16)));
  for (; be != CARACAL_SCALAR && i + 8 <= n; i += 8) {
    V a, b, x = {}, y = {};
    memcpy(&a, in + i, 16);
    memcpy(&b, weight + i, 16);
    if (extend) {
      memcpy(&x, sum + i, 16);
      memcpy(&y, mass + i, 16);
    }
    x += a * b;
    y += b;
    memcpy(sum + i, &x, 16);
    memcpy(mass + i, &y, 16);
  }
#endif
  for (; i < n; i++) {
    sum[i] = int16_t((extend ? sum[i] : 0) + weight[i] * in[i]);
    mass[i] = uint16_t((extend ? mass[i] : 0) + weight[i]);
  }
}

// Separate projection from sampling. Each lane uses the exact projective
// denominator at its own site. Unused lanes write into row padding.
#if defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
// Keep the caller's live vectors out of the projection loop on AArch64.
static __attribute__((noinline))
#else
static inline
#endif
void scanline(const uint8_t *src, int w, int h, const double *H, int n, float start,
              float step, float z, float *values) {
#if defined(__GNUC__) || defined(__clang__)
  using F = float __attribute__((vector_size(16)));
  F u0 = {0, 1, 2, 3};
  for (int i = 0; i < n; i += 4) {
    F u = (u0 + float(i)) * step + start;
    F d = u * float(H[6]) + float(H[7] * z + H[8]);
    F recip = 1.f / d;
    F x = (u * float(H[0]) + float(H[1] * z + H[2])) * recip;
    F y = (u * float(H[3]) + float(H[4] * z + H[5])) * recip;
    F a{}, b{}, c{}, e{}, fx{}, fy{};
    for (int k = 0; k < 4 && i + k < n; k++) {
      if (!(d[k] > 1e-6f && x[k] >= 0 && y[k] >= 0 && x[k] <= w - 1 && y[k] <= h - 1)) {
        a[k] = b[k] = c[k] = e[k] = -1;
        continue;
      }
      int ix = int(x[k]), iy = int(y[k]);
      ix -= ix == w - 1;
      iy -= iy == h - 1;
      auto p = src + iy * w + ix;
      a[k] = p[0];
      b[k] = p[1];
      c[k] = p[w];
      e[k] = p[w + 1];
      fx[k] = x[k] - ix;
      fy[k] = y[k] - iy;
    }
    F top = a + (b - a) * fx, bottom = c + (e - c) * fx;
    F result = top + (bottom - top) * fy;
    memcpy(values + i, &result, sizeof(result));
  }
#else
  for (int i = 0; i < n; i++) {
    double u = start + i * step, d = H[6] * u + H[7] * z + H[8], l;
    values[i] =
        d > 1e-6 && sample_bilinear_u8_strided(src, w, h, w, (H[0] * u + H[1] * z + H[2]) / d,
                                               (H[3] * u + H[4] * z + H[5]) / d, l)
            ? float(l)
            : -1.f;
  }
#endif
}

// ceil(2^24/m) has error below 2^-24. At |sum| <= 32640 and m <= 128
// this is less than the distance from any nonintegral quotient to the next integer.
static constexpr auto reciprocals = [] {
  struct Table {
    uint32_t value[129];
  } t{};
  for (unsigned m = 1; m <= 128; m++)
    t.value[m] = ((1u << 24) + m - 1) / m;
  return t;
}();
static inline int16_t average(int16_t sum, uint16_t mass) {
  int x = sum;
  auto q = int((uint64_t(x < 0 ? -x : x) * reciprocals.value[mass]) >> 24);
  return int16_t(x < 0 ? -q : q);
}

// Integrate signed pre-demodulation samples. For color, reject outlying
// chroma at the projected center. A clipped region has little local
// contrast. Estimate its slowly varying bias from the adjacent cells.
void accumulate(Receiver &t, const DataSizeSpec &sp, const Image &im, const VisionReport &v,
                Quality q, bool same) {
  auto &f = (*t.history).fusion;
  auto &ws = t.ws;
  int s = sp.active_side, e = s + 2;
  const auto &H = v.H_frame;
  int sum = 0;
  for (int y = 1; y <= s; y++)
    for (int x = 1; x <= s; x++)
      sum += int(ws.ext_luma[y * e + x]);
  int mid = sum / (s * s);
  for (int y = 0; y < e; y++)
    for (int x = 0; x < e; x++) {
      int i = y * e + x;
      int value = int(ws.ext_luma[i] * 2 + .5f) - mid * 2;
      int wt = q.weight[(x >= e / 2) + 2 * (y >= e / 2)];
      if (q.glare && y && x && x <= s && y <= s) {
        int neigh = 0;
        for (int j = -1; j <= 1; j++)
          for (int k = -1; k <= 1; k++)
            neigh += int(ws.ext_luma[i + j * e + k]);
        int local = neigh / 9;
        value = int(ws.ext_luma[i] * 2 + .5f) - 2 * local;
        wt = clampi((248 - local) / 6, 0, 16);
        if (im.source->format != CARACAL_PIXFMT_GRAY8 && wt) {
          double u = x + .5, z = y + .5, d = H[6] * u + H[7] * z + H[8] * e;
          if (d > 1e-6) {
            double px = (H[0] * u + H[1] * z + H[2] * e) / d + (*t.history).left + .5;
            double py = (H[3] * u + H[4] * z + H[5] * e) / d + (*t.history).top + .5;
            if (px >= 0 && px < im.w && py >= 0 && py < im.h) {
              if (im.chroma(int(px), int(py)) > 96)
                wt /= 2;
            }
          }
        }
      }
      t.frame[i] = int16_t(clampi(value, -240, 240));
      t.mass[i] = ws.ext_ok[i] ? wt : 0;
    }
  // Eight looks times 16 times 240 fits a signed halfword.
  int n = e * e;
  add_grid(f.sum, f.mass, t.frame, t.mass, n, same, t.backend);
  for (int i = 0; i < n; i++)
    t.frame[i] = average(f.sum[i], f.mass[i]);
  for (int j = 0; j < sp.n_bits; j++) {
    int c = sp.place_torus[j], i = (c / s + 1) * e + c % s + 1;
    int a = t.frame[i];
    int eq = q.glare
                 ? a
                 : 2 * a - (t.frame[i - e] + t.frame[i + e] + t.frame[i - 1] + t.frame[i + 1]) / 3;
    t.alt[j] = int8_t(clampi(eq, -127, 127));
  }
}

// Register pixels on a half-module lattice. Triangle pixel footprints,
// evaluated by inverse mapping, avoid holes without a larger camera image.
// Learn a regularized linear inverse from known pilots at each update.
uint8_t drizzle(Receiver &t, const DataSizeSpec &sp, const VisionReport &v, int w, int h, Quality q,
                bool same) {
  // At small pitch the asymmetric quiet-zone edge displaces the fit
  // outward. Correct by a fraction of a pixel at each side.
  double H[9];
  memcpy(H, v.H_frame, sizeof H);
  double adj = clampd((2.30 - q.pitch) * .022, 0, .019);
  for (int k = 0; k < 9; k += 3) {
    H[k + 2] += (H[k] + H[k + 1]) * adj * .5;
    H[k] *= 1 - adj;
    H[k + 1] *= 1 - adj;
  }
  int s = sp.active_side, e = s + 2, r = 2 * s + 10;
  auto &f = (*t.history).fusion;
  for (int y = 0; y < r; y++) {
    float line[G];
    scanline(t.crop, w, h, H, r, -1.f / e, .5f / e, (y - 2) * (.5f / e), line);
    for (int x = 0; x < r; x++) {
      float l = line[x];
      int wt = l >= 0 && l < 250 ? q.weight[(x >= s + 4) + 2 * (y >= s + 4)] : 0;
      t.frame[x] = int16_t(l * 2 - 255);
      t.mass[x] = uint16_t(wt);
    }
    add_grid(f.lattice + y * G, f.coverage + y * G, t.frame, t.mass, r, same, t.backend);
    for (int i = y * G; i < y * G + r; i++) {
      t.grid[i] = average(f.lattice[i], f.coverage[i]);
    }
  }
  constexpr int N = 12;
  double a[N][N + 1] = {}, coef[N] = {};
  auto features = [&](int c, double *x) {
    auto p = t.grid + (2 * (c / s) + 5) * G + 2 * (c % s) + 5;
    auto quad = [&](int u, int v) {
      return (p[u + v * G] + p[-u + v * G] + p[u - v * G] + p[-u - v * G]) * .25;
    };
    x[0] = 128;
    x[1] = p[0];
    x[2] = quad(1, 0);
    x[3] = quad(0, 1);
    x[4] = quad(1, 1);
    x[5] = quad(2, 0);
    x[6] = quad(0, 2);
    x[7] = quad(2, 2);
    x[8] = quad(3, 0);
    x[9] = quad(0, 3);
    x[10] = (quad(3, 2) + quad(2, 3)) * .5;
    x[11] = quad(4, 4);
  };
  for (int j = 0; j < sp.num_pilots; j++) {
    double x[N + 1];
    features(sp.pilot_cells[j], x);
    x[N] = sp.pilot_ink[j] ? -64 : 64;
    for (int b = 0; b < N; b++)
      for (int k = 0; k <= N; k++)
        a[b][k] += x[b] * x[k];
  }
  for (int j = 0; j < N; j++)
    a[j][j] += 400;
  if (!solve_linear<N>(a, coef)) {
    memcpy(t.alt, t.obs.q, sp.n_bits);
    return t.obs.mask;
  }
  auto estimate = [&](int c) {
    double x[N], l = 0;
    features(c, x);
    for (int j = 0; j < N; j++)
      l += x[j] * coef[j];
    return round_i32(clampd(l, -127, 127));
  };
  for (int j = 0; j < sp.n_bits; j++)
    t.alt[j] = int8_t(estimate(sp.place_torus[j]));
  int16_t fmt[16];
  for (int j = 0; j < 16; j++)
    fmt[j] = int16_t(estimate(sp.format_cells[j]));
  uint8_t mask = 0;
  decode_format_rm14_for_size(sp.size_id, fmt, mask);
  return mask;
}

// Verify four opposing bright-to-dark steps. Constrain the near-upright
// line search by the extent of the nonperiodic component. Canonical
// orientation and fine geometry come from the original pilot fit.
bool ring(Receiver &t, const DataSizeSpec &sp, int w, int h, int radius, VisionReport &v) {
  if (radius < 16 || radius > 138 || w < D || h < D)
    return false;
  int cx = (*t.history).anchor_x, cy = (*t.history).anchor_y;
  double corners[4][2] = {};
  int overall = 0;
  int dmin = clampi(radius * 7 / 10 - 6, 12, 123), dmax = clampi(radius * 13 / 10 + 6, 28, 124);
  // Near-frontal assumption for acquisition only. The refinement below is
  // fully projective. Distractors rarely support all four sides at once.
  int count = clampi(radius / 3, 10, 22);
  for (int k = -6; k <= 6; k++) {
    int score_by_side[4][128] = {};
    for (int side = 0; side < 4; side++) {
      int sg = (side & 1) ? 1 : -1, step = side < 2 ? 1 : w;
      for (int d = dmin; d <= dmax; d++) {
        int in = clampi((radius + 13) / 36, 1, 4), outside = clampi((radius + 8) / 20, 2, 6);
        int score = 0;
        for (int j = -count; j <= count; j++) {
          int z = j * radius * 4 / (count * 5);
          int shift = ((side < 2 ? -k : k) * z + 2560 + 20) / 40 - 64;
          int u = sg * d + shift;
          if (u < -134 || u > 134) {
            score -= 100;
            continue;
          }
          int px = cx + (side < 2 ? u : z), py = cy + (side < 2 ? z : u);
          if (px < 7 || py < 7 || px >= w - 7 || py >= h - 7) {
            score -= 100;
            continue;
          }
          auto p = t.crop + py * w + px;
          int a = p[-sg * step * in], b = p[sg * step * outside];
          score += clampi(b - a, -100, 120) - __builtin_abs(b - p[sg * step * (outside + 1)]) / 2;
        }
        score_by_side[side][d] = score - count * __builtin_abs(radius - d) * 45 / radius;
      }
    }
    for (int extent = 2 * dmin; extent <= 2 * dmax; extent++) {
      int score = 0, offset[4] = {};
      for (int axis = 0; axis <= 2; axis += 2) {
        int top = -999999;
        for (int a = dmin; a <= dmax; a++) {
          int b = extent - a;
          if (b < dmin || b > dmax)
            continue;
          int merit = score_by_side[axis][a] + score_by_side[axis + 1][b];
          if (merit > top) {
            top = merit;
            offset[axis] = -a;
            offset[axis + 1] = b;
          }
        }
        score += top;
      }
      score -= count * __builtin_abs(extent - 2 * radius) * 45 / radius;
      if (score <= overall)
        continue;
      overall = score;
      double slope = k / 40.;
      for (int j = 0; j < 4; j++) {
        double a = offset[j == 1 || j == 2], b = offset[2 + (j >= 2)];
        double u = (a - slope * b) / (1 + slope * slope);
        corners[j][0] = u + cx;
        corners[j][1] = b + slope * u + cy;
      }
    }
  }
  if (overall < 240 * count)
    return false;
  for (int i = 0; i < w * h; i++)
    t.sm[i] = float(t.crop[i]);
  auto fit = score_quad_sizes_and_orient(t.sm, w, h, corners);
  if (fit.size_id != sp.size_id || fit.score < .27)
    return false;
  double *H = fit.H_frame;
  polish_homography_subpixel(t.crop, t.sm, w, h, w, sp, H);
  int blank = 0;
  if (!sample_and_equalize_grid(t.crop, w, h, w, sp, H, fit.mask_id, blank, t.ws) ||
      !condition_active_grid_bobcat(sp, fit.mask_id, t.ws, blank))
    return false;
  v = {};
  v.size_id = fit.size_id;
  v.mask_id = fit.mask_id;
  v.detected = true;
  memcpy(v.H_frame, H, sizeof v.H_frame);
  return true;
}

// Short lock path. Validate predicted motion with sparse known pilots.
// Any weak fit falls through to the cold detector on the same capture.
bool follow(Receiver &t, const DataSizeSpec &sp, int w, int h, VisionReport &v) {
  auto &p = (*t.history).lock;
  if (!p.size || p.age || sqrtd(p.H[0] * p.H[0] + p.H[3] * p.H[3]) < 3.5 * sp.frame_side)
    return false;
  double H[9];
  memcpy(H, p.H, sizeof H);
  for (int i = 0; i < 3; i++) {
    H[i] += p.vx * H[6 + i];
    H[3 + i] += p.vy * H[6 + i];
  }
  int nd = 0, nl = 0;
  double dark = 0, light = 0;
  for (int k = 0; k < sp.num_pilots; k += 2) {
    int c = sp.pilot_cells[k];
    double u = (c % sp.active_side + 1.5) / sp.frame_side,
           z = (c / sp.active_side + 1.5) / sp.frame_side;
    double d = H[6] * u + H[7] * z + H[8], l;
    if (!(d > 1e-6) ||
        !sample_bilinear_u8_strided(t.crop, w, h, w, (H[0] * u + H[1] * z + H[2]) / d,
                                    (H[3] * u + H[4] * z + H[5]) / d, l))
      return false;
    if (sp.pilot_ink[k]) {
      dark += l;
      nd++;
    } else {
      light += l;
      nl++;
    }
  }
  if (!nd || !nl || light / nl - dark / nd < 128)
    return false;
  // At high contrast the centers alone are sufficient. Refuse this
  // shortcut on elevated pilot residuals, highlights or invalid samples.
  double mid = .5 * (light / nl + dark / nd), inv = 128. / (light / nl - dark / nd);
  auto &ws = t.ws;
  int s = sp.active_side, e = sp.frame_side;
  int errors = 0;
  for (int y = 0; y < e; y++) {
    float line[G];
    scanline(t.crop, w, h, H, e, .5f / e, 1.f / e, (y + .5f) / e, line);
    for (int x = 0; x < e; x++) {
      float l = line[x];
      if (l < 0)
        return false;
      int i = y * e + x;
      ws.ext_luma[i] = ws.ext_max[i] = float(l);
      ws.ext_ok[i] = 1;
      ws.ext_sat[i] = 0;
      if (!x || x > s || !y || y > s)
        continue;
      int c = (y - 1) * s + x - 1;
      int a = round_i32((l - mid) * inv);
      if (__builtin_abs(a) < 36 || __builtin_abs(a) > 98)
        errors++;
      ws.active_sat[c] = 0;
      ws.active_raw_q3[c] = int16_t(a);
    }
  }
  if (errors > sp.n_bits / 16)
    return false;
  int16_t fmt[16];
  for (int j = 0; j < 16; j++)
    fmt[j] = ws.active_raw_q3[sp.format_cells[j]];
  v = {};
  decode_format_rm14_for_size(sp.size_id, fmt, v.mask_id);
  if (!condition_active_grid_bobcat(sp, v.mask_id, t.ws, 0))
    return false;
  v.size_id = sp.size_id;
  v.detected = true;
  memcpy(v.H_frame, H, sizeof H);
  if (!observe(sp, t.ws, v, t.obs) || t.obs.rho < .91f)
    return false;
  return track(p, t.crop, w, h, w, sp, t.ws, v);
}

bool acquire(Receiver &t, const Image &im, const DataSizeSpec &sp, VisionReport &v, int w, int h,
             int x, int y, int radius) {
  auto &p = (*t.history);
  bool search =
      !radius && (im.w > w || im.h > h) && !p.lock.size && im.w / 16 * (im.h / 16) <= D * D;
  auto choose = [&](int radius) {
    p.radius = radius;
    p.left = clampi(x - w / 2, 0, im.w - w);
    p.top = clampi(y - h / 2, 0, im.h - h);
    p.anchor_x = x - p.left;
    p.anchor_y = y - p.top;
  };
  auto crop = [&]() {
    for (int j = 0; j < h; j++) {
      memcpy(t.crop + j * w, im.p + (j + p.top) * im.stride + p.left, w);
    }
  };
  int left = p.left, top = p.top;
  choose(search ? proposal(im, x, y, t.crop) : radius);
  if (p.lock.size) {
    for (int k = 0; k < 3; ++k) {
      p.lock.H[k] += (left - p.left) * p.lock.H[k + 6];
      p.lock.H[k + 3] += (top - p.top) * p.lock.H[k + 6];
    }
  }
  crop();
  if (follow(t, sp, w, h, v))
    return true;
  caracal_backend_t be = t.backend;
  double focal = t.focal ? t.focal : .85 * (im.w > D ? im.w : 1600);
  double fy = t.focal ? t.camera.fy : focal;
  double cx = t.focal ? t.camera.cx : .5 * (im.w - 1);
  double cy = t.focal ? t.camera.cy : .5 * (im.h - 1);
  auto cold = [&](int ax, int ay, int ww, int hh) {
    if (!detect_rectify_and_condition(t.crop + ay * w + ax, ww, hh, w, focal, fy, cx - p.left - ax,
                                      cy - p.top - ay, sp.size_id, t.ws, t.sm, t.lo, v, be))
      return false;
    for (int i = 0; i < 3; i++) {
      v.H_frame[i] += ax * v.H_frame[i + 6];
      v.H_frame[i + 3] += ay * v.H_frame[i + 6];
    }
    return true;
  };
  bool ok = ring(t, sp, w, h, p.radius, v) || cold(0, 0, w, h);
  if (ok && !observe(sp, t.ws, v, t.obs))
    ok = false;
  if (search) {
    int valid = 0;
    if (ok)
      for (int i = 0; i < sp.num_pilots; i++) {
        int raw = t.ws.active_raw_q3[sp.pilot_cells[i]];
        valid += sp.pilot_ink[i] ? raw < 0 : raw > 0;
      }
    if (valid * 10 < 6 * sp.num_pilots) {
      int radius = borders(im, x, y);
      if (radius) {
        choose(radius);
        crop();
        ok = (ring(t, sp, w, h, p.radius, v) || cold(0, 0, w, h)) && observe(sp, t.ws, v, t.obs);
      }
    }
  }
  // For a calibrated small tag, a noisy pilot fit can still have
  // better sampling offset than the last frame projected forward.
  double initial_pitch =
      sqrtd(p.lock.H[0] * p.lock.H[0] + p.lock.H[3] * p.lock.H[3]) / sp.frame_side;
  float floor = t.focal && initial_pitch < 3.5 ? .45f : .50f;
  if (p.lock.size && (!ok || (t.obs.rho < floor &&
                              absd(v.H_frame[0]) + absd(v.H_frame[3]) > 2.45 * sp.frame_side))) {
    VisionReport predicted{};
    if (track(p.lock, t.crop, w, h, w, sp, t.ws, predicted)) {
      v = predicted;
      return observe(sp, t.ws, v, t.obs);
    }
    if (ok)
      ok = cold(0, 0, w, h);
  }
  if (!ok && w >= 146 && h >= 146) {
    // Restrict the finder to a second native-resolution support and
    // suppress isolated high-frequency sensor noise for the fit only.
    int ox = (w - 144) / 2, oy = (h - 144) / 2;
    for (int j = 0; j < 144; j++)
      for (int i = 0; i < 144; i++) {
        auto u = t.crop + (j + oy) * w + ox + i;
        t.filtered[j * 144 + i] = (4 * int(u[0]) + 2 * (u[-1] + u[1] + u[-w] + u[w]) + u[-w - 1] +
                                   u[-w + 1] + u[w - 1] + u[w + 1] + 8) /
                                  16;
      }
    if (detect_rectify_and_condition(t.filtered, 144, 144, 144, focal, fy, cx - p.left - ox,
                                     cy - p.top - oy, sp.size_id, t.ws, t.sm, t.lo, v, be)) {
      auto H = v.H_frame;
      for (int k = 0; k < 3; k++) {
        H[k] += ox * H[k + 6];
        H[k + 3] += oy * H[k + 6];
      }
      int blank = 0;
      ok = sample_and_equalize_grid(t.crop, w, h, w, sp, H, v.mask_id, blank, t.ws) &&
           condition_active_grid_bobcat(sp, v.mask_id, t.ws, blank);
    }
  }
  if (!ok)
    return false;
  return track(p.lock, t.crop, w, h, w, sp, t.ws, v) && observe(sp, t.ws, v, t.obs);
}

// A linear detail channel complements the native redescending filter.
// Save it in printed order so either mask can be applied after a tear.
void detail(Receiver &t, const DataSizeSpec &sp) {
  int s = sp.active_side, e = s + 2, sum = 0;
  for (int j = 0; j < sp.n_bits; j++) {
    int c = sp.place_torus[j];
    sum += int(t.ws.ext_luma[(c / s + 1) * e + c % s + 1]);
  }
  float mid = .46f * sum / sp.n_bits;
  for (int j = 0; j < sp.n_bits; j++) {
    int c = sp.place_torus[j];
    auto p = t.ws.ext_luma + (c / s + 1) * e + c % s + 1;
    int v = int(2 * (p[0] - .135f * (p[1] + p[-1] + p[e] + p[-e]) - mid));
    t.detail[j] = int16_t(clampi(v, -127, 127) + 2 * t.obs.q[j]);
  }
}

void submit(Receiver &t, const DataSizeSpec &sp, const Image &im, const VisionReport &v, int w,
            int h, caracal_data_video_detection_t &out) {
  auto &o = t.obs;
  auto &p = (*t.history);
  auto q = quality(sp, t, v, w, h);
  int n = sp.n_bits;
  bool glare = q.glare;
  bool partial = p.block.partial;
  // At the eight-look boundary retain exactly one real observation
  // after rejection. A continued display can be identified immediately
  // without charging it a blind, single-image soft search.
  bool roll = p.block.count == 8 && p.rejected && p.detail_valid && !glare && !p.glare;
  // A hard-only failure must get a full single-frame search if the
  // display stops changing at the end of an unsuccessful window.
  if (roll && !p.failed_soft && p.mask == o.mask && !memcmp(p.last, o.q, n))
    roll = false;
  if (roll) {
    cv_reset(&p.block);
    cv_push(&p.block, n, p.last, nullptr, nullptr, p.mask, o.rho, 1, t.combined);
    p.uniform = true;
  }
  auto r = cv_push(&p.block, n, o.q, glare ? nullptr : o.row, glare ? o.weight : nullptr, o.mask,
                   o.rho, 1, t.combined);
  out.split_bin = r.split;
  out.looks = r.count;
  bool same = r.event == CV_SAME;
  bool repeat = same && r.mask == o.mask && !partial;
  const bool stitch = p.rejected && !glare && (r.event == CV_NEW || r.event == CV_UNCERTAIN)
                      && o.rho > .48f;
  // Leave one check for each cut/mask pair. Even the smallest budget
  // gives the current observation first priority.
  unsigned reserve = stitch ? (t.verify_limit > 12 ? 12 : t.verify_limit - 1) : 0;
  unsigned remaining = t.verify_limit;
  auto decode = [&](const int8_t *block, int mask, int src, bool hard = false) {
    if (src == CARACAL_VIDEO_STITCH && reserve)
      --reserve;
    if (out.payload_bytes || remaining <= reserve)
      return;
    for (int j = 0; j < n; j++)
      t.current[j] = int8_t(block[j] * sign(sp, j, mask));
    auto effort = t.effort;
    unsigned available = remaining - reserve;
    auto status = t.decoder.decode(t.print, t.current, out.payload, effort, available, hard);
    remaining = available + reserve;
    if (status == BOBCAT_OK) {
      out.payload_bytes = sp.payload_bytes;
      out.source = src;
    }
  };
  bool duplicate = p.failed_soft && p.mask == o.mask && !memcmp(p.last, o.q, n);
  decode(o.q, o.mask, CARACAL_VIDEO_CURRENT, repeat || duplicate);
  bool current = out.payload_bytes != 0;
  p.failed_soft = !glare && !current && (!repeat || duplicate);

  bool use_sr = (q.pitch < 2.45 || (q.pitch > 3.9 && o.rho < .82f)) && !glare;
  if (r.event == CV_INVALID || r.event == CV_EMPTY) {
    p.rejected = p.detail_valid = p.failed_soft = false;
    if (p.block.partial)
      cv_reset(&p.block);
    return;
  }
  bool extending = !roll && same && !partial && use_sr == p.sr && glare == p.glare;
  p.uniform = !same || (p.uniform && duplicate);
  p.glare = glare;
  uint8_t mask = o.mask;
  if (use_sr)
    mask = drizzle(t, sp, v, w, h, q, extending);
  else
    accumulate(t, sp, im, v, q, extending);
  p.sr = use_sr;
  if (!glare)
    detail(t, sp);
  if (!duplicate || !p.uniform || !repeat || use_sr || glare || o.rho < .90f) {
    if (repeat) {
      // Subpixel and blurred observations benefit
      // from an inverse filter. Bright highlights favor local weights.
      bool linear = use_sr || glare || (!glare && q.pitch > 3.9 && o.rho < .85f);
      decode(linear ? t.alt : t.combined, mask,
             linear && !extending ? CARACAL_VIDEO_CURRENT : CARACAL_VIDEO_FUSED);
      // For two differently damaged views of the same print, treat
      // disagreements as erasures if the weighted combination failed.
      if (!out.payload_bytes && remaining && p.detail_valid && !glare && p.mask == o.mask &&
          !duplicate) {
        for (int j = 0; j < n; ++j) {
          int a = p.last[j], b = o.q[j];
          t.alt[j] = a * b > 0 ? (a > 0 ? 64 : -64) : 0;
        }
        decode(t.alt, o.mask, CARACAL_VIDEO_FUSED);
      }
    } else {
      if ((!glare || same) && (o.rho < .90f || use_sr))
        decode(t.alt, mask, extending ? CARACAL_VIDEO_FUSED : CARACAL_VIDEO_CURRENT);
      if (same || r.event == CV_SPLIT)
        decode(t.combined, r.mask, same ? CARACAL_VIDEO_FUSED : CARACAL_VIDEO_PREFIX);
      if (same && r.mask != o.mask)
        decode(t.combined, o.mask, CARACAL_VIDEO_FUSED);
    }
    if (!glare && p.detail_valid && (r.event == CV_SPLIT || (partial && same))) {
      for (int j = 0; j < n; j++) {
        int d = r.event == CV_SPLIT ? r.split - o.row[j] : p.rows[j] - p.cut + 1;
        int weight = d < 1 ? 0 : (d == 1 ? 1 : 2);
        int full = r.event == CV_SPLIT ? p.detail[j] : t.detail[j];
        int torn = r.event == CV_SPLIT ? t.detail[j] : p.detail[j];
        t.alt[j] = int8_t(clampi((2 * full + weight * torn) / 4, -127, 127));
      }
      decode(t.alt, r.mask, r.event == CV_SPLIT ? CARACAL_VIDEO_PREFIX : CARACAL_VIDEO_FUSED);
    }
    // Only consecutive rejected singles are eligible. Each printed
    // sign is selected in its own sensor orientation before unmasking.
    if (!out.payload_bytes && stitch) {
      const int cuts[3] = {16, 12, 20};
      for (int cut : cuts) {
        if (out.payload_bytes)
          break;
        for (int j = 0; j < n; j++)
          t.alt[j] = o.row[j] < cut ? o.q[j] : (p.rows[j] >= cut ? p.last[j] : 0);
        decode(t.alt, p.mask, CARACAL_VIDEO_STITCH);
        if (p.mask != o.mask)
          decode(t.alt, o.mask, CARACAL_VIDEO_STITCH);
        for (int m = 0; m < 4; m++)
          if (m != o.mask && m != p.mask)
            decode(t.alt, m, CARACAL_VIDEO_STITCH);
      }
    }
  }
  p.rejected = !glare && (!out.payload_bytes || out.source == CARACAL_VIDEO_STITCH);
  p.detail_valid = !glare;
  if (!glare) {
    memcpy(p.detail, t.detail, n * sizeof(int16_t));
    p.cut = r.split;
    memcpy(p.last, o.q, n);
    memcpy(p.rows, o.row, n);
    p.mask = o.mask;
  }
}
} // namespace
} // namespace caracal::data::video
#include "tracking.inc"
