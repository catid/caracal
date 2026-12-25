// Freestanding wasm32 support for the detector's bounded math inputs.
// Elementary functions use range reduction and short convergent series.
#include <stddef.h>
#include <stdint.h>
void *memcpy(void *dst, const void *src, size_t n) {
  unsigned char *d = dst;
  const unsigned char *s = src;
  while (n--)
    *d++ = *s++;
  return dst;
}
void *memset(void *dst, int value, size_t n) {
  unsigned char *d = dst;
  while (n--)
    *d++ = value;
  return dst;
}
void *memmove(void *dst, const void *src, size_t n) {
  unsigned char *d = dst;
  const unsigned char *s = src;
  if (d < s || d >= s + n) {
    while (n--)
      *d++ = *s++;
  } else {
    d += n;
    s += n;
    while (n--)
      *--d = *--s;
  }
  return dst;
}
int memcmp(const void *a, const void *b, size_t n) {
  const unsigned char *pa = a, *pb = b;
  while (n--) {
    if (*pa != *pb)
      return (int)*pa - (int)*pb;
    ++pa;
    ++pb;
  }
  return 0;
}
int abs(int x) { return x < 0 ? -x : x; }
double sqrt(double x) { return __builtin_sqrt(x); }
double floor(double x) { return __builtin_floor(x); }
double ceil(double x) { return __builtin_ceil(x); }
double round(double x) {
  if (!(__builtin_fabs(x) < 4503599627370496.0))
    return x;
  double t = __builtin_trunc(x);
  double r = x - t;
  if (r >= 0.5)
    return t + 1.0;
  if (r <= -0.5)
    return t - 1.0;
  return t;
}
long lround(double x) { return (long)round(x); }
double fmax(double x, double y) { return x != x ? y : (y != y ? x : (x > y ? x : y)); }
double fmin(double x, double y) { return x != x ? y : (y != y ? x : (x < y ? x : y)); }
float fmaxf(float x, float y) { return x != x ? y : (y != y ? x : (x > y ? x : y)); }
float fminf(float x, float y) { return x != x ? y : (y != y ? x : (x < y ? x : y)); }
double hypot(double a, double b) { return sqrt(a * a + b * b); }
static const double pi = 3.14159265358979323846, ln2 = .69314718055994530942;
double atan(double x) {
  double a = __builtin_fabs(x);
  int flip = a > 1;
  if (flip)
    a = 1 / a;
  int shift = a > .41421356237;
  if (shift)
    a = (a - 1) / (a + 1);
  double z = 0;
  for (int n = 41; n >= 1; n -= 2)
    z = 1. / n - a * a * z;
  z = a * z + (shift ? pi * .25 : 0);
  if (flip)
    z = pi * .5 - z;
  return __builtin_copysign(z, x);
}
double atan2(double y, double x) {
  if (!x)
    return y ? __builtin_copysign(pi * .5, y) : 0;
  return atan(y / x) + (x < 0 ? __builtin_copysign(pi, y) : 0);
}
float atan2f(float y, float x) { return (float)atan2(y, x); }
double sin(double x) {
  x -= round(x / (2 * pi)) * (2 * pi);
  if (x > pi * .5)
    x = pi - x;
  if (x < -pi * .5)
    x = -pi - x;
  double z = 1;
  for (int n = 23; n >= 3; n -= 2)
    z = 1 - z * x * x / (n * (n - 1));
  return x * z;
}
double cos(double x) { return sin(x + pi * .5); }
double exp(double x) {
  if (x < -708)
    return 0;
  if (x > 709)
    return __builtin_inf();
  if (x != x)
    return x;
  int n = (int)round(x / ln2);
  x -= n * ln2;
  double z = 1;
  for (int k = 14; k > 0; k--)
    z = 1 + z * x / k;
  union {
    uint64_t u;
    double d;
  } scale = {(uint64_t)(n + 1023) << 52};
  return scale.d * z;
}
double log(double x) {
  if (x <= 0)
    return x == 0 ? -__builtin_inf() : __builtin_nan("");
  if (!__builtin_isfinite(x))
    return x;
  if (x < 0x1p-1022)
    return log(x * 0x1p54) - 54 * ln2;
  union {
    double d;
    uint64_t u;
  } v = {x};
  int n = (int)(v.u >> 52) - 1023;
  v.u = (v.u & ((1ULL << 52) - 1)) | (1023ULL << 52);
  double a = (v.d - 1) / (v.d + 1), z = 0;
  for (int k = 33; k >= 1; k -= 2)
    z = 1. / k + z * a * a;
  return n * ln2 + 2 * a * z;
}
float logf(float x) { return (float)log(x); }
double log2(double x) { return log(x) / ln2; }
double log1p(double x) {
  return __builtin_fabs(x) < 1e-8 ? x * (1 - x * .5) : log(1 + x);
}
double pow(double x, double y) { return y == 0 ? 1 : exp(y * log(x)); }
double log10(double x) { return log(x) * 0.43429448190325182765; }
double asin(double x) {
  if (x >= 1.0)
    return x > 1.0 ? __builtin_nan("") : pi * 0.5;
  if (x <= -1.0)
    return x < -1.0 ? __builtin_nan("") : -pi * 0.5;
  return atan2(x, sqrt(fmax(0.0, (1.0 - x) * (1.0 + x))));
}
double acos(double x) {
  if (x >= 1.0)
    return x > 1.0 ? __builtin_nan("") : 0.0;
  if (x <= -1.0)
    return x < -1.0 ? __builtin_nan("") : pi;
  return atan2(sqrt(fmax(0.0, (1.0 - x) * (1.0 + x))), x);
}
double erfc(double x) {
  if (x != x)
    return x;
  double z = __builtin_fabs(x);
  double t = 1.0 / (1.0 + 0.5 * z);
  double ans =
      t * exp(-z * z - 1.26551223 +
              t * (1.00002368 +
                   t * (0.37409196 +
                        t * (0.09678418 +
                             t * (-0.18628806 +
                                  t * (0.27886807 +
                                       t * (-1.13520398 +
                                            t * (1.48851587 +
                                                 t * (-0.82215223 +
                                                      t * 0.17087277)))))))));
  return x >= 0.0 ? ans : 2.0 - ans;
}
double erf(double x) { return 1.0 - erfc(x); }
float roundf(float x) { return (float)round((double)x); }
long lroundf(float x) { return (long)round((double)x); }
double fabs(double x) { return __builtin_fabs(x); }
float fabsf(float x) { return __builtin_fabsf(x); }
float sqrtf(float x) { return __builtin_sqrtf(x); }
float floorf(float x) { return __builtin_floorf(x); }
float ceilf(float x) { return __builtin_ceilf(x); }
