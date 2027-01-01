#pragma once
#include <string.h>
#if defined(__SSE2__) && defined(__x86_64__)
#include <emmintrin.h>
#endif
#include <caracal/caracal.h>
#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif
/* Low level Q4 API */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif

typedef struct {
  int16_t sum[1024]; /* signed Q4 times a 0..16 integer reliability */
  uint16_t n;
  uint8_t count, mask, partial;
  uint16_t cached_n, offset[33], order[1024];
  uint8_t bins[1024];
  int16_t x[1024], y[1024];
} CaracalVideoCombiner;

enum { CV_INVALID = -1, CV_SEED, CV_SAME, CV_NEW, CV_SPLIT, CV_UNCERTAIN, CV_EMPTY };
typedef struct {
  int event;
  int split; /* first new bin in [0,32), or -1 */
  float correlation;
  int mask; /* mask for the returned candidate */
  int count;
} CaracalVideoResult;

static inline void cv_reset(CaracalVideoCombiner *s) {
  s->cached_n = 0;
  s->n = 0;
  s->count = 0;
  s->mask = 0;
  s->partial = 0;
}

/* Magnitudes <=96 keep their resolution. Only use this for M>=2. */
static inline int cv_piecewise(int value, int m) {
  int a = value < 0 ? -value : value;
  int span = 127 * m - 97;
  int b = a <= 96 ? a : 97 + ((a - 97) * 29 + span / 2) / span;
  return value < 0 ? -b : b;
}

static inline void cv_read(const CaracalVideoCombiner *s, int8_t *out, int piecewise) {
  int i, peak = 127 * 16;
  if (piecewise) {
    int span = 127 * s->count - 97;
    if (s->count < 2) {
      for (i = 0; i < s->n; i++) {
        int a = s->sum[i], x = a < 0 ? -a : a;
        int q = (x + 8) >> 4;
        out[i] = (int8_t)(a < 0 ? -q : q);
      }
      return;
    }
    /* The Q20 rounded multiplier reproduces nearest-integer division
     * for every integer input over each of the seven possible spans. */
    int multiplier = ((29 << 20) + span / 2) / span;
    i = 0;
#if defined(__ARM_NEON) || defined(__wasm_simd128__)
    // Q15 rounded high multiply. For counts 2..8 the four equality
    // corrections below cover all rounding disagreements over 0..span
    // (exhaustively checked against the division in cv_piecewise).
    typedef int16_t V8 __attribute__((vector_size(16)));
    typedef int8_t B8 __attribute__((vector_size(8)));
    int16_t k = (int16_t)(((29 << 15) + span / 2) / span);
    V8 gain = {k, k, k, k, k, k, k, k};
    const int16_t first = s->count == 3 ? 142 : (s->count == 5 ? 269 : -1);
    const int16_t second = s->count == 5 ? 436 : -1;
    const int16_t third = s->count == 7 ? 751 : -1;
    for (; i + 8 <= s->n; i += 8) {
      V8 a;
      __builtin_memcpy(&a, s->sum + i, 16);
      V8 sign = a >> 15;
      V8 q = (((a ^ sign) - sign) + 8) >> 4;
      V8 excess = (q - 97) & (q > 96);
#if defined(__ARM_NEON)
      V8 scaled = vqrdmulhq_s16(excess, gain);
#else
      V8 scaled = __builtin_wasm_q15mulr_sat_s_i16x8(excess, gain);
#endif
      scaled -= (excess == first) | (excess == second);
      scaled += (excess == third);
      V8 value = ((q - excess + scaled) ^ sign) - sign;
      B8 result = __builtin_convertvector(value, B8);
      __builtin_memcpy(out + i, &result, 8);
    }
#endif
    for (; i < s->n; i++) {
      int a = s->sum[i], x = a < 0 ? -a : a;
      int q = (x + 8) >> 4;
      int z = q > 96 ? 97 + (((q - 97) * multiplier + (1 << 19)) >> 20) : q;
      out[i] = (int8_t)(a < 0 ? -z : z);
    }
    return;
  }

  for (i = 0; i < s->n; i++) {
    int a = s->sum[i];
    if (a < 0)
      a = -a;
    if (a > peak)
      peak = a;
  }
  for (i = 0; i < s->n; i++) {
    int a = s->sum[i], x = a < 0 ? -a : a;
    int q = (127 * x + peak / 2) / peak;
    out[i] = (int8_t)(a < 0 ? -q : q);
  }
}

typedef struct {
  int64_t xy, xx, yy;
  int n;
} CvEnergy;
// The largest product is below 2^28. Reduce pairs to 64 bits immediately
// so the energy of 1024 observations cannot overflow a 32-bit lane.
static inline CvEnergy cv_dot(const int16_t *x, const int16_t *y, int n) {
  CvEnergy e{};
  int i = 0;
#if defined(__ARM_NEON)
  auto xx = vdupq_n_s64(0), yy = xx, xy = xx;
  auto votes = vdupq_n_s16(0);
  for (; i + 8 <= n; i += 8) {
    auto a = vld1q_s16(x + i), b = vld1q_s16(y + i);
    auto keep = vmvnq_u16(vorrq_u16(vceqzq_s16(a), vceqzq_s16(b)));
    votes = vsubq_s16(votes, vreinterpretq_s16_u16(keep));
    a = vandq_s16(a, vreinterpretq_s16_u16(keep));
    b = vandq_s16(b, vreinterpretq_s16_u16(keep));
    auto add = [](int64x2_t acc, int16x8_t u, int16x8_t v) {
      auto s = vmull_s16(vget_low_s16(u), vget_low_s16(v));
      return vpadalq_s32(acc, vmlal_high_s16(s, u, v));
    };
    xx = add(xx, a, a);
    yy = add(yy, b, b);
    xy = add(xy, a, b);
  }
  e = {vaddvq_s64(xy), vaddvq_s64(xx), vaddvq_s64(yy), vaddvq_s16(votes)};
#elif defined(__SSE2__) && defined(__x86_64__)
  auto zero = _mm_setzero_si128(), xx = zero, yy = zero, xy = zero, votes = zero;
  for (; i + 8 <= n; i += 8) {
    auto a = _mm_loadu_si128(reinterpret_cast<const __m128i *>(x + i));
    auto b = _mm_loadu_si128(reinterpret_cast<const __m128i *>(y + i));
    auto skip = _mm_or_si128(_mm_cmpeq_epi16(a, zero), _mm_cmpeq_epi16(b, zero));
    votes = _mm_sub_epi16(votes, skip);
    a = _mm_andnot_si128(skip, a);
    b = _mm_andnot_si128(skip, b);
    auto add = [](__m128i acc, __m128i u, __m128i v) {
      auto s = _mm_madd_epi16(u, v), sign = _mm_srai_epi32(s, 31);
      return _mm_add_epi64(acc,
                           _mm_add_epi64(_mm_unpacklo_epi32(s, sign), _mm_unpackhi_epi32(s, sign)));
    };
    xx = add(xx, a, a);
    yy = add(yy, b, b);
    xy = add(xy, a, b);
  }
  auto sum = [](__m128i v) { return _mm_cvtsi128_si64(_mm_add_epi64(v, _mm_srli_si128(v, 8))); };
  votes = _mm_madd_epi16(votes, _mm_set1_epi16(1));
  votes = _mm_add_epi32(votes, _mm_srli_si128(votes, 8));
  e = {sum(xy), sum(xx), sum(yy),
       i - _mm_cvtsi128_si32(_mm_add_epi32(votes, _mm_srli_si128(votes, 4)))};
#endif
  for (; i < n; i++) {
    int a = x[i], b = y[i];
    if (!a || !b)
      continue;
    e.xy += a * b;
    e.xx += a * a;
    e.yy += b * b;
    ++e.n;
  }
  return e;
}

static inline void cv_energy(CaracalVideoCombiner *s, int n, const uint8_t *row,
                             const int16_t *weighted, CvEnergy *bins) {
  if (!row) {
    bins[0] = cv_dot(s->sum, weighted, n);
    return;
  }
  // Cache the permutation only when every projected bin still matches.
  if (s->cached_n != n || memcmp(row, s->bins, n)) {
    s->cached_n = uint16_t(n);
    memcpy(s->bins, row, n);
    uint16_t cursor[32]{};
    for (int i = 0; i < n; i++)
      ++cursor[row[i]];
    s->offset[0] = 0;
    for (int j = 0; j < 32; j++) {
      s->offset[j + 1] = s->offset[j] + cursor[j];
      cursor[j] = s->offset[j];
    }
    for (int i = 0; i < n; i++)
      s->order[cursor[row[i]]++] = uint16_t(i);
  }
  for (int i = 0; i < n; i++) {
    int j = s->order[i];
    s->x[i] = s->sum[j];
    s->y[i] = weighted[j];
  }
  for (int j = 0; j < 32; j++) {
    int first = s->offset[j];
    bins[j] = cv_dot(s->x + first, s->y + first, s->offset[j + 1] - first);
  }
}

static inline float cv_corr(CvEnergy e) {
  return !e.xx || !e.yy ? 0.f : (float)e.xy / __builtin_sqrtf((float)e.xx * (float)e.yy);
}

/* Fitted gate factors from the Round 1 video calibration. rho is the estimated common
 * signal power fraction after blur. Use 0.4 if unknown. */
typedef struct {
  float same, fresh;
  int support;
} CvGate;
static inline CvGate cv_gate(int n, float rho) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  float se = 1.f / __builtin_sqrtf((float)n);
  CvGate g;
  // Guard extrapolation beyond the training bank, enforce hysteresis.
  float r = rho < .05f ? .05f : (rho > .55f ? .55f : rho);
  g.same = 1.032f * se + .434f * r;
  if (g.same < 2.35f * se)
    g.same = 2.35f * se;
  g.fresh = .273f * se + .503f * r;
  if (g.fresh > .8f * g.same)
    g.fresh = .8f * g.same;
  if (r < .24f)
    r = .24f;
  g.support = (int)(3.30f + 4.88f / ((r - .10f) * (r - .10f)));
  if (g.support > n / 3)
    g.support = n / 3;
  if (g.support < n / 8)
    g.support = n / 8;
  return g;
}

/* Widen before multiplication. A full window fits even with weight 16.
 * This tight loop is also used for the non-uniform row-bin pass. */
static inline int cv_prepare(const CaracalVideoCombiner *s, int n, const int8_t *q,
                             const uint8_t *row, const uint8_t *weight, int has_history,
                             int16_t *weighted, int *proportional) {
  int i, invalid = 0, different = 0, valid = 0;
  int count = has_history ? s->count : 0;
  i = 0;
#if (defined(__clang__) || defined(__GNUC__)) &&                                                   \
    (defined(__SSE2__) || defined(__ARM_NEON) || defined(__wasm_simd128__))
  typedef int8_t Signed8 __attribute__((vector_size(8)));
  typedef uint8_t Bytes8 __attribute__((vector_size(8)));
  typedef int16_t Wide8 __attribute__((vector_size(16)));
  Wide8 diff = {0}, bad = {0}, nz = {0};
  for (; i + 8 <= n; i += 8) {
    Signed8 values;
    Wide8 y, w = {16, 16, 16, 16, 16, 16, 16, 16};
    __builtin_memcpy(&values, q + i, 8);
    if (weight) {
      Bytes8 ws;
      __builtin_memcpy(&ws, weight + i, 8);
      w = __builtin_convertvector(ws, Wide8);
      bad |= w > 16;
    }
    if (row) {
      Bytes8 bins;
      __builtin_memcpy(&bins, row + i, 8);
      bad |= __builtin_convertvector(bins, Wide8) > 31;
    }
    y = __builtin_convertvector(values, Wide8);
    bad |= y == -128;
    y *= w;
    __builtin_memcpy(weighted + i, &y, 16);
    nz -= y != 0;
    if (has_history) {
      Wide8 previous;
      __builtin_memcpy(&previous, s->sum + i, 16);
      // Invalid weights are rejected below. Avoid a signed multiply
      // overflow even for malformed input.
      diff |= previous != (y & (w <= 16)) * (int16_t)count;
    }
  }
  for (int lane = 0; lane < 8; lane++) {
    valid += nz[lane];
    invalid |= bad[lane];
    different |= diff[lane];
  }
#endif
  for (; i < n; i++) {
    int b = row ? row[i] : 0, w = weight ? weight[i] : 16;
    invalid |= (b > 31) | (w > 16) | (q[i] == -128);
    weighted[i] = (int16_t)(q[i] * w);
    valid += weighted[i] != 0;
    if (has_history)
      different |= s->sum[i] != count * weighted[i];
  }
  *proportional = has_history && !different;
  return invalid ? -1 : valid;
}

/* Use stable printed-cell order, including the spatial mask. row[i] is
 * projected sensor readout position quantized to 32 bins, or NULL to
 * disable splitting. weight may be NULL (16). The 9th look reseeds.
 * On SPLIT, out completes A. The state holds only the B suffix, still
 * masked until a matching full observation supplies B's mask.
 * INVALID/EMPTY preserve state and leave out untouched. */
static inline CaracalVideoResult cv_push(CaracalVideoCombiner *s, int n, const int8_t *q,
                                         const uint8_t *row, const uint8_t *weight, int mask,
                                         float rho, int piecewise, int8_t *out) {
  CaracalVideoResult r = {CV_INVALID, -1, 0.f, mask, 0};
  CvEnergy bin[32] = {{0, 0, 0, 0}}, total = {0, 0, 0, 0};
  int i, valid = 0;
  if (!s || !q || !out || n < 1 || n > 1024 || mask < 0 || mask > 3 || !(rho >= 0.f && rho <= 1.f))
    return r;
  int has_history = s->count > 0 && s->count < 8 && n == s->n;
  int16_t weighted[1024];
  int proportional;
  valid = cv_prepare(s, n, q, row, weight, has_history, weighted, &proportional);
  if (valid < 0)
    return r;
  if (!valid) {
    r.event = CV_EMPTY;
    return r;
  }
  if (proportional && valid >= 32) {
    r.event = CV_SAME;
    r.mask = s->mask;
    if (s->partial)
      r.mask = s->mask = (uint8_t)mask;
    s->partial = 0;
    r.count = ++s->count;
    r.correlation = 1.f;
    for (i = 0; i < n; i++)
      s->sum[i] += weighted[i];
    cv_read(s, out, piecewise);
    return r;
  }
  if (has_history)
    cv_energy(s, n, row, weighted, bin);
  for (i = 0; i < 32; i++) {
    total.xy += bin[i].xy;
    total.xx += bin[i].xx;
    total.yy += bin[i].yy;
    total.n += bin[i].n;
  }
  r.event = has_history ? CV_NEW : CV_SEED;
  if (has_history && total.n >= 32) {
    CvGate gate = cv_gate(total.n, rho);
    r.correlation = cv_corr(total);
    if (r.correlation >= gate.same)
      r.event = CV_SAME;
    else if (r.correlation > gate.fresh)
      r.event = CV_UNCERTAIN;
    if (row && !s->partial) {
      CvEnergy a = {0, 0, 0, 0}, b = total;
      float best = 3.6f;
      for (i = 0; i < 31; i++) {
        a.xy += bin[i].xy;
        a.xx += bin[i].xx;
        a.yy += bin[i].yy;
        a.n += bin[i].n;
        b.xy = total.xy - a.xy;
        b.xx = total.xx - a.xx;
        b.yy = total.yy - a.yy;
        b.n = total.n - a.n;
        if (a.n < gate.support || b.n < gate.support)
          continue;
        float top = cv_corr(a), bottom = cv_corr(b);
        float score = (top - bottom) * __builtin_sqrtf((float)(a.n * b.n) / total.n);
        if (score > best && top >= gate.same && bottom < cv_gate(b.n, rho).fresh) {
          r.event = CV_SPLIT;
          best = score;
          r.split = i + 1;
        }
      }
    }
  }
  if (r.event == CV_SPLIT) {
    for (i = 0; i < n; i++)
      if (row[i] < r.split)
        s->sum[i] += weighted[i];
    r.count = ++s->count;
    r.mask = s->mask;
    cv_read(s, out, piecewise);
  }
  int same = r.event == CV_SAME;
  for (i = 0; i < n; i++) {
    int y = weighted[i];
    if (r.event == CV_SPLIT && row[i] < r.split)
      y = 0;
    s->sum[i] = (int16_t)((same ? s->sum[i] : 0) + y);
  }
  s->n = (uint16_t)n;
  s->count = (uint8_t)(same ? s->count + 1 : 1);
  if (!same || s->partial)
    s->mask = (uint8_t)mask;
  s->partial = (uint8_t)(r.event == CV_SPLIT);
  if (!s->partial) {
    r.count = s->count;
    r.mask = s->mask;
    cv_read(s, out, piecewise);
  }
  return r;
}
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
