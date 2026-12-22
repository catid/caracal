#include "fwht.hpp"
#include "internal.hpp"
namespace caracal {
constexpr array<array<uint16_t, 64>, 3> columns = {
    frequencies(0), frequencies(1), frequencies(2)};
U word(int id, int plane) {
  U v = plane ? 0 : 0xe7c61ad554a79c18ULL;
  for (; id; id &= id - 1)
    v ^= generator[plane][countr_zero(unsigned(id))];
  return v;
}
int micro(int id, int x, int y, bool sheet) {
  int i = x / 4 + (sheet ? 16 : 8) * (y / 4);
  x %= 4;
  y %= 4;
  if ((x == 0 || x == 3) && (y == 0 || y == 3))
    return x == y;
  constexpr int slots[] = {-1, 0,  1,  -1, 7,  -1, -1, 2,
                           6,  -1, -1, 3,  -1, 5,  4,  -1};
  int p = (symbol(sheet, id, 3, i) < 0) * 4 +
          (symbol(sheet, id, 1, i) < 0) * 2 + (symbol(sheet, id, 2, i) < 0);
  return (symbol(sheet, id, 0, i) > 0) ^ (slots[x + 4 * y] == slot(p));
}
using Kernel = caracal_score_t (*)(int16_t *, const int8_t *);
static Kernel dispatch(caracal_backend_t b) {
#ifdef CARACAL_X86
  if ((b == CARACAL_AUTO || b == CARACAL_AVX512BW) &&
      __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl"))
    return fwht_avx512;
  if ((b == CARACAL_AUTO || b == CARACAL_AVX2) &&
      __builtin_cpu_supports("avx2"))
    return fwht_avx2;
#elif defined(CARACAL_ARM)
  if (b == CARACAL_AUTO || b == CARACAL_NEON)
    return fwht_neon;
#endif
  return b == CARACAL_AUTO || b == CARACAL_SCALAR ? fwht_scalar : nullptr;
}
caracal_score_t transform(int16_t *t, caracal_backend_t b) {
  auto fn = dispatch(b);
  return fn ? fn(t, nullptr) : caracal_score_t{-1, 0, 0};
}
} // namespace caracal
extern "C" int caracal_available(caracal_backend_t b) {
  return caracal::dispatch(b) != nullptr;
}
extern "C" int caracal_score(const int8_t *y, caracal_backend_t b,
                             caracal_score_t *out) {
  auto fn = caracal::dispatch(b);
  if (!fn || !out || !y)
    return -1;
  alignas(64) int16_t t[4096];
  *out = fn(t, y);
  return 0;
}
extern "C" double caracal_print_width(caracal_profile_t p) {
  return p == CARACAL_GRID      ? 11
         : p == CARACAL_ARRAY16 ? 16
         : p == CARACAL_FAR     ? 12
                                : 0;
}
extern "C" int caracal_ink(caracal_profile_t p, int id, double w, double u,
                           double v) {
  using namespace caracal;
  auto l = layout(p, w);
  if (!caracal_print_width(p) || unsigned(id) >= 4096 ||
      !(l.valid() && abs(u) <= .5 && abs(v) <= .5))
    return -1;
  u *= l.width;
  v *= l.width;
  double r = max(abs(u), abs(v));
  int half = l.cells() / 2;
  if (r > half)
    return r > l.edge;
  if (!l.grid)
    return sign(word(id), min(7, int(4 + u)) + 8 * min(7, int(4 + v))) > 0;
  int last = 8 * half - 1;
  return micro(id, min(last, int(4 * (half + u))),
               min(last, int(4 * (half + v))), l.sheet);
}
