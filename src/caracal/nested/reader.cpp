#include "reader.hpp"
namespace ms {
// At most 128 complete, 108 projective, 6 clipped, and 78
// small-template reads. Charge a fixed 512 trials even on early success.
bool admit(const int8_t *y, cms_score a) {
  if (a.state < 0 || a.best <= a.next)
    return false;
  U w = action(kMsRep[a.state / 16], a.state & 15);
  int m = 0, errors = 0, mass = 0, conflict = 0;
  int row[8]{}, valid[8]{};
  for (int j = 0; j < 64; j++) {
    mass += abs(y[j]);
    if (abs(y[j]) < 16)
      continue;
    m++;
    errors += bool(w >> j & 1) != (y[j] < 0);
    valid[j / 8] |= 1 << (j % 8);
    if (y[j] < 0)
      row[j / 8] |= 1 << (j % 8);
  }
  if (a.best < .80 * mass || m < 37 || errors > 7)
    return false;
  // Stripes and checkerboards are special cases of rank-one signs.
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < i; j++) {
      unsigned common = valid[i] & valid[j];
      int diff = popcount(unsigned(row[i] ^ row[j]) & common);
      conflict += min(diff, popcount(common) - diff);
    }
  if (conflict < 12)
    return false;
  double tail = 1, term = 1;
  for (int k = 1; k <= errors; k++) {
    term *= (m - k + 1.) / k;
    tail += term;
  }
  return m - log2(tail) - log2(58624.) - 9 >= 12;
}
bool pose(const cms_config &c, Hit hit, cms_detection &out) {
  cms_detection cand{};
  cand.id = hit.id;
  cand.band = hit.band;
  cand.mirrored = (hit.g >> 2) & 1;
  cand.inverted = hit.g >> 3;
  cand.confidence = hit.quality;
  auto a = hit.h.a, o = hit.h.o, b = hit.h.b();
  for (int j = 0; j < (hit.g & 3); j++) {
    auto tmp = a;
    a = b;
    b = tmp * (-1);
  }
  if (cand.mirrored)
    a = a * (-1);
  P an{a.x / c.fx, a.y / c.fy}, bn{b.x / c.fx, b.y / c.fy};
  double la = hypot(an.x, an.y), lb = hypot(bn.x, bn.y);
  if (!(isfinite(la) && isfinite(lb) && la > 0 && lb > 0))
    return false;
  double z = c.side_m / max(la, lb);
  double tx = ((o.x - c.cx) / c.fx) * z;
  double ty = ((o.y - c.cy) / c.fy) * z;
  if (!(isfinite(tx) && isfinite(ty) && isfinite(z) && z > 0))
    return false;
  cand.translation[0] = tx;
  cand.translation[1] = ty;
  cand.translation[2] = z;
  double ux = an.x / la, uy = an.y / la;
  if (!(isfinite(ux) && isfinite(uy)))
    return false;
  cand.rotation[0] = ux;
  cand.rotation[3] = uy;
  cand.rotation[1] = -uy * (cand.mirrored ? -1 : 1);
  cand.rotation[4] = ux * (cand.mirrored ? -1 : 1);
  cand.rotation[8] = cand.mirrored ? -1 : 1;
  for (int j = 0; j < 4; j++) {
    auto p = o + a * ((j == 1 || j == 2) ? .5 : -.5) + b * (j >= 2 ? .5 : -.5);
    if (!isfinite(p.x) || !isfinite(p.y))
      return false;
    cand.corners[2 * j] = p.x;
    cand.corners[2 * j + 1] = p.y;
  }
  out = cand;
  return true;
}
static void reduce(Image src, uint8_t *dst) {
#if defined(CARACAL_WASM_SIMD128_ENABLED)
  wasm_ms_reduce(src, dst);
  return;
#endif
  for (int y = 0; y < src.h / 2; y++) {
    auto a = src.data + ptrdiff_t(y) * 2 * src.stride, b = a + src.stride;
    for (int x = 0; x < src.w / 2; x++) {
      int u = a[2 * x], v = a[2 * x + 1], w = b[2 * x], z = b[2 * x + 1];
      int n = (u < 246) + (v < 246) + (w < 246) + (z < 246);
      int s = (u < 246 ? u : 0) + (v < 246 ? v : 0) + (w < 246 ? w : 0) +
              (z < 246 ? z : 0);
      dst[x] = n == 4   ? (s + 2) >> 2
               : n == 3 ? (s + 1) / 3
               : n == 2 ? (s + 1) >> 1
               : n == 1 ? s
                        : 255;
    }
    dst += src.w / 2;
  }
}
static Image linear(Image src, double gamma, uint8_t *out) {
  uint8_t lut[256];
  for (int i = 0; i < 256; i++) {
    lut[i] = i >= 246 ? 255 : min(245L, lround(255 * pow(i / 255., gamma)));
  }
  for (int y = 0; y < src.h; y++)
    for (int x = 0; x < src.w; x++)
      out[y * src.w + x] = lut[src.at(x, y)];
  return {out, src.w, src.h, src.w};
}
} // namespace ms
size_t cms_workspace_size(int w, int h) {
  if (w < 32 || h < 32 || w > 16384 || h > 16384)
    return 0;
  return size_t(w) * h * 2 + 1024 * 1024 + 64;
}
int cms_detect(const cms_config *c, void *mem, size_t bytes,
               const uint8_t *gray, int w, int h, int stride,
               cms_detection *out) {
  using namespace ms;
  size_t need = cms_workspace_size(w, h);
  if (!c || !mem || !gray || !out || !need || bytes < need || stride < w ||
      uint64_t(stride) * uint64_t(h) > uint64_t(PTRDIFF_MAX) ||
      !valid(c->print) ||
      !(isfinite(c->fx) && isfinite(c->fy) && isfinite(c->cx) &&
        isfinite(c->cy) && isfinite(c->gamma) && isfinite(c->side_m) &&
        c->fx > 0 && c->fy > 0 && c->side_m > 0 && c->gamma >= 0 &&
        c->gamma <= 5))
    return -1;
  uint8_t *buf = static_cast<uint8_t *>(mem);
  Pyramid p;
  p.im[0] = {gray, w, h, stride};
  if (c->gamma > 0 && c->gamma != 1) {
    p.im[0] = linear(p.im[0], c->gamma, buf);
    buf += w * h;
  }
  for (int j = 1; j < 4; j++) {
    reduce(p.im[j - 1], buf);
    w /= 2;
    h /= 2;
    p.im[j] = {buf, w, h, w};
    buf += w * h;
  }
  void *scratch =
      reinterpret_cast<void *>((uintptr_t(buf) + 63) & ~uintptr_t(63));
  for (auto &im : p.im)
    im.scratch =
        static_cast<unsigned char *>(scratch) + 1024 * 1024 - 300 * 1024;
  // Full-field texture warrants trying the local lattice before flooding
  // components. Both routes stay available after a failed proposal.
  int extreme = 0;
  for (int y = 1; y < 32; y++)
    for (int x = 1; x < 32; x++) {
      int z = p.im[0].at(p.im[0].w * x / 32, p.im[0].h * y / 32);
      extreme += z < 30 || (z > 218 && z < 246);
    }
  // A local read needs texture across a tile. Suppress repeated FFTs
  // on sparse fields, without suppressing the small guard proposal.
  int turns = 0;
  auto img = p.im[0];
  for (int y = 4; y < img.h - 4; y += max(2, img.h / 48))
    for (int x = 4; x < img.w - 4; x += max(2, img.w / 64)) {
      int a = img.at(x - 3, y), b = img.at(x, y), d = img.at(x + 3, y);
      if (max({a, b, d}) < 246 && (b - a) * (b - d) > 900)
        turns++;
    }
  bool textured = turns > 12 || extreme > 135;
  bool local = extreme > 440 && textured;
  ProjPatch proj{};
  auto hit =
      local ? mesh(p, *c, scratch, &proj) : coarse(p, c->print, scratch, false);
  if (hit.id < 0)
    hit = local      ? coarse(p, c->print, scratch, false)
          : textured ? mesh(p, *c, scratch, &proj)
                     : Hit{};
  if (hit.id < 0 && projective(p, *c, scratch, *out))
    return 1;
  if (hit.id < 0 && !c->fast)
    hit = coarse(p, c->print, scratch, true);
  if (hit.id < 0)
    return 0;
  // A coarse read constrains a similarity only. Refit a projective guard
  // before reporting tilt, keeping the decoded candidate and identity.
  if (hit.band == 1 && c->refine && !c->fast && hit.h.a.len() > 55) {
    cms_detection fit{};
    if (projective(p, *c, scratch, fit) && fit.id == hit.id) {
      double dx = 0, dy = 0;
      for (int j = 0; j < 4; j++) {
        dx += fit.corners[2 * j] * .25;
        dy += fit.corners[2 * j + 1] * .25;
      }
      if ((P{dx, dy} - hit.h.o).len() < .25 * hit.h.a.len()) {
        *out = fit;
        return 1;
      }
    }
  }
  if (!pose(*c, hit, *out))
    return 0;
  quadfit::meshPose(p, *c, hit, *out, &proj);
  return 1;
}
