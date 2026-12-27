#include "acquire.hpp"

namespace caracal::xr::cold {
namespace {
// Binomial smoothing preserves the midpoint of a step. Keep four
// fractional bits so a dark gamma curve need not be linearized first.
void smooth(Cold &s, Image im, uint16_t *data) {
  int w = im.w, h = im.h;
  for (auto &b : s.blocks) b = {4080,0,-1};
  for (int y = 1; y < h-1; ++y) {
    const auto *p = im.data+ptrdiff_t(y)*im.stride;
    auto *row = data+w*y;
    auto sum = [](const uint8_t *a){return a[-1]+2*a[0]+a[1];};
    for (int x = 1; x < w-1; ++x)
      row[x] = uint16_t(sum(p+x-im.stride)+2*sum(p+x)+sum(p+x+im.stride));
    for (int x = 0; x < w-1; x += 16) {
      auto &b = s.blocks[(y/16)*tiles+x/16];
      for (int i = max(1,x); i < min(x+16,w-1); ++i) {
        b.lo = min(b.lo,int(row[i]));
        b.hi = max(b.hi,int(row[i]));
      }
    }
  }
}

// Keep a deterministic, spatially unbiased sample even if the texture
// is dense enough to fill the bounded array before reaching the marker.
int collect(Cold &s, Image im, uint16_t *data) {
  smooth(s,im,data);
  int count = 0, w = im.w;
  uint32_t rng = 0xfc6b45u;
  for (int ty = 0; ty*16 < im.h; ++ty) {
    for (int tx = 0; tx*16 < w; ++tx) {
      int lo = 4080, hi = 0;
      for (int y = max(0,ty-1); y <= min(tiles-1,ty+1); ++y)
        for (int x = max(0,tx-1); x <= min(tiles-1,tx+1); ++x) {
          const Tile &b = s.blocks[y*tiles+x];
          lo = min(lo,b.lo);
          hi = max(hi,b.hi);
        }
      double span = hi-lo, mid = .5*(hi+lo);
      if (span < 24*16) continue;
      for (int y = max(3,16*ty); y < min(im.h-3,16*ty+16); ++y) {
        for (int x = max(3,16*tx); x < min(w-3,16*tx+16); ++x) {
          auto *p = data+w*y+x;
          double diff = mid-*p;
          if (abs(diff) > .26*span) continue;
          P g{.5*(p[1]-p[-1]),.5*(p[w]-p[-w])};
          double mag = g.sq();
          if (mag < .145*.145*span*span) continue;
          P r = P{double(x),double(y)} + g*(diff/mag);
          P n = g*(1/sqrt(mag));
          double a = im(r-n*1.5), b = im(r+n*1.5);
          if (a < 0 || b-a < .43*span/16 || (b >= 249 && a*16 > mid))
            continue;
          int i = count++;
          if (i >= maxRaw) {
            rng = rng*1664525u+1013904223u;
            i = int((uint64_t(rng)*count)>>32);
            if (i >= maxRaw) continue;
          }
          s.raw[i] = {float(r.x),float(r.y),float(n.x),float(n.y),-1};
        }
      }
    }
  }
  count = min(count,maxRaw);
  for (int i = 0; i < count; ++i) {
    Raw &r = s.raw[i];
    int &head = s.blocks[(int(r.y)/16)*tiles+int(r.x)/16].head;
    r.next = head;
    head = i;
  }
  return count;
}

// Fit a local straight segment at three decreasing transverse scales.
// The small eigenvalue measures transverse noise, the large one span.
double fit(const Cold &s,const Raw &r, P &p, P &n) {
  p = {r.x,r.y};
  n = {r.nx,r.ny};
  int x = int(p.x)/16, y = int(p.y)/16;
  double shift = 0, score = 0;
  for (double scale : {.70,.35,.20}) {
    P mean{};
    double xx = 0, xy = 0, yy = 0, mass = 0;
    for (int v = max(0,y-1); v <= min(y+1,tiles-1); ++v)
      for (int u = max(0,x-1); u <= min(x+1,tiles-1); ++u)
        for (int j = s.blocks[v*tiles+u].head; j >= 0; j = s.raw[j].next) {
          const auto &b = s.raw[j];
          if (abs(b.nx*n.x+b.ny*n.y) < .977) continue;
          P d{b.x-p.x,b.y-p.y};
          double z = n.dot(d)-shift;
          if (abs(z) > 2*scale || d.sq() > 225) continue;
          double w = scale*scale/(scale*scale+z*z);
          mass += w;
          mean = mean+d*w;
          xx += w*d.x*d.x;
          xy += w*d.x*d.y;
          yy += w*d.y*d.y;
        }
    if (mass < 5) return 0;
    mean = mean*(1/mass);
    xx = xx/mass-mean.x*mean.x;
    xy = xy/mass-mean.x*mean.y;
    yy = yy/mass-mean.y*mean.y;
    double disc = sqrt((xx-yy)*(xx-yy)+4*xy*xy);
    double spread = .5*(xx+yy+disc);
    double noise = max(0.,.5*(xx+yy-disc));
    if (spread < 2 || disc < 1e-4) return 0;
    n = (xx > yy ? P{-xy,spread-yy} : P{spread-xx,-xy}).unit();
    shift = n.dot(mean);
    score = spread/(1+noise*100);
  }
  p = p+n*shift;
  return abs(shift) < .28 ? score : 0;
}
} // namespace

int extract(Cold &s,Image im,Camera cam,uint16_t *data) {
  int count = collect(s,im,data);
  if (count < 100) return 0;
  int n = 0;
  for (int pass = 0; pass < 2; ++pass) {
    n = 0;
    int samples = min(count,pass ? 3900 : 2600);
    uint32_t rng = 993205u;
    for (int k = 0; k < samples; ++k) {
      P p, normal;
      if (fit(s,s.raw[k*count/samples],p,normal) < (pass ? 3.5 : 10.))
        continue;
      int i = n++;
      if (i >= maxPoints) {
        rng = rng*1664525u+1013904223u;
        i = int((uint64_t(rng)*n)>>32);
        if (i >= maxPoints) continue;
      }
      P ray = cam.ray(p);
      P dir = P{normal.x*cam.fx,normal.y*cam.fy}.unit();
      s.points[i] = {ray,{dir.x,dir.y,-ray.dot(dir)},{},-1};
    }
    if (n >= 140) break;
  }
  return n >= 64 ? min(n,maxPoints) : 0;
}
} // namespace caracal::xr::cold
