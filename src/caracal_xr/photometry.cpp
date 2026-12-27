#include "vision.hpp"

namespace caracal::xr {
namespace {
Sample sample(const Frame &f, Vec q, Vec a, Vec b) {
  P center = f.project(q);
  double value = f.image(center);
  if (value < 0)
    return {-1,0,0};
  P x = f.project(q+a) - center, y = f.project(q+b) - center;
  double weight = 2, sum = 2*value, lo = value, hi = value;
  for (P step : {x, y, x*(-1), y*(-1)}) {
    double v = f.image(center + step);
    if (v >= 0) {
      sum += v;
      ++weight;
      lo = min(lo,v);
      hi = max(hi,v);
    }
  }
  return {sum/weight,lo,hi};
}

int quantile(const int *bins, int rank) {
  int j = 0;
  while (j < 255 && rank >= bins[j])
    rank -= bins[j++];
  return j;
}

struct Surface {
  double a,b,c;
  double operator()(double x,double y) const {return a+b*x+c*y;}
};

// A cover with exactly the same reflectance as ink or paper has no
// third mode. Infer the largest uniform half-plane, disk, or corner
// region. A single contrary observation stops growth along its normal.
void solidCover(const Sample *s, const Profile &p, const Surface *levels, int8_t *q) {
  int n = p.n;
  int excess = 0;
  for (int i = 0; i < n*n; ++i)
    excess += (q[i]>0)-(q[i]<0);
  if (abs(excess) < n*n/13)
    return;
  int sign = excess > 0 ? 1 : -1;
  bool solid[256];
  int partial = 0;
  for (int i = 0; i < n*n; ++i) {
    double x = (i%n+.5)/n-.5, y = (i/n+.5)/n-.5;
    double a = levels[0](x,y), b = levels[1](x,y);
    partial += s[i].hi-s[i].lo > .2*(b-a);
    solid[i] = q[i]*sign > 0 && (sign > 0 ? s[i].hi < .57*a+.43*b
                                         : s[i].lo > .57*b+.43*a);
  }
  int best = 0;
  Bits mask{};
  int depth[256];
  auto consider = [&](bool angled = false){
    int limit = INT32_MAX;
    for (int i = 0; i < n*n; ++i)
      if (!solid[i]) limit = min(limit,depth[i]);
    int count = 0;
    for (int i = 0; i < n*n; ++i) count += depth[i] < limit;
    if (count <= best + (angled ? n/4 : 0) || count > .61*n*n) return;
    best = count;
    mask = {};
    for (int i = 0; i < n*n; ++i)
      if (depth[i] < limit) mask.set(i);
  };
  for (int i = 0; i < n*n; ++i) {
    int x = 2*(i%n)+1-n, y = 2*(i/n)+1-n;
    depth[i] = x*x+y*y;
  }
  consider();
  for (int i = 0; i < n*n; ++i)
    depth[i] = max(min(i%n,n-1-i%n),min(i/n,n-1-i/n));
  consider();
  int edge = -1, extent[16]{}, mass = 0;
  for (int g = 0; g < 4; ++g) {
    int runs[16]{}, total = 0;
    for (int i = 0; i < n*n; ++i) {
      int j = d4(i,n,g);
      int x = i%n, y = i/n;
      depth[j] = max(x,y);
      if (runs[y] == x && solid[j]) {
        ++runs[y];
        ++total;
      }
    }
    consider();
    if (total > mass && *min_element(runs,runs+n) > 0) {
      mass = total;
      edge = g;
      copy_n(runs,n,extent);
    }
    // Eight directed slopes in each quadrant, with integer ties.
    constexpr int slopes[]{0,20,41,67,100,150,241,503};
    for (int k : slopes) {
      for (int i = 0; i < n*n; ++i)
        depth[d4(i,n,g)] = 100*(i%n)+k*(i/n);
      consider(k != 0);
    }
  }

  // A ragged edge (for example fingers) can leave long uniform runs
  // beyond the best straight cut. Preserve isolated long runs of print.
  if (edge >= 0 && (partial >= n/5 || mass > best+2.5*n) && mass > best+1.3*n && mass > .22*n*n && mass < .72*n*n) {
    int cap = *min_element(extent,extent+n)+n/3;
    // Keep uncertain end-of-run measurements at low reliability if
    // dropping entire runs would leave too few independent observations.
    int limit = (p.coded-p.k()-3)*n*n/p.coded;
    while (cap > 1) {
      int cells = 0;
      for (int y = 0; y < n; ++y) cells += min(extent[y],cap);
      if (cells <= limit) break;
      --cap;
    }
    mask = {};
    for (int y = 0; y < n; ++y) {
      int w = min(cap,extent[y]);
      if (y && y+1 < n) w = min(w,2+max(extent[y-1],extent[y+1]));
      for (int x = 0; x < w; ++x)
        mask.set(d4(y*n+x,n,edge));
      for (int x = w; x < extent[y]; ++x)
        q[d4(y*n+x,n,edge)] = int8_t(6*sign);
    }
    best = mask.count();
  }
  if (best < max(24,n*n/9)) return;
  // A flat cover cannot explain an intact saddle. Its four central
  // measurements already establish contrast in both directions.
  if (!p.framed())
    for (int y = 1; y < n; y += 4)
      for (int x = 1; x < n; x += 4) {
        int i = n*y+x;
        if (q[i]*q[i+1] < 0 && q[i]*q[i+16] < 0 && q[i]*q[i+17] > 0)
          for (int j : {i,i+1,i+16,i+17})
            if (mask.bit(j)) mask.toggle(j);
      }
  for (int i = 0; i < n*n; ++i) {
    if (mask.bit(i)) q[i] = 0;
    else if (q[i]*sign > 0 && !solid[i]) q[i] = int8_t(-9*sign);
  }
}

// Fit black and paper independently in the observed transfer function.
// A third, nearly uniform level is allowed to occupy a majority of the
// square. Keep it out of both fits, even on a gamma-crushed black level.
bool measure(const Sample *s, const Profile &p, int8_t *q) {
  int n = p.n;
  int bins[256]{}, count = 0;
  for (int i = 0; i < n*n; ++i)
    if (s[i].light >= 0) {
      ++bins[int(s[i].light+.5)];
      ++count;
    }
  if (count < n*n/3)
    return false;
  double lo = quantile(bins,count/12), hi = quantile(bins,count-1-count/12);
  double span = hi-lo;
  if (span < 22)
    return false;

  // An interior mode gets its own erasure band. A single level of
  // out-of-focus edges does not have sufficient mass to form a mode.
  int peak = 0, total = 0;
  for (int i = int(lo+.10*span); i <= int(hi-.10*span); ++i) {
    int sum = bins[i-2]+bins[i-1]+bins[i]+bins[i+1]+bins[i+2];
    if (sum > total) {
      peak = i;
      total = sum;
    }
  }
  int flat = 0;
  if (total >= max(10,count/11))
    for (int i = 0; i < n*n; ++i)
      flat += abs(s[i].light-peak) < 3 && s[i].hi-s[i].lo < max(7.,.07*span);
  bool overlay = flat >= max(8,count/15);
  if (overlay) {
    // The printed pair produces the most neighboring transitions.
    // The cover may also be lighter than paper or darker than ink.
    int edges[3]{};
    auto label = [&](double v) {
      return 2*v < lo+peak ? 0 : 2*v > hi+peak ? 2 : 1;
    };
    for (int i = 0; i < n*n; ++i) {
      if (s[i].light < 0) continue;
      for (int j : {i%n ? i-1 : i,i >= n ? i-n : i}) {
        if (s[j].light < 0) continue;
        int a = label(s[i].light), b = label(s[j].light);
        if (a != b) ++edges[3-a-b];
      }
    }
    if (edges[0] > edges[1] && edges[0] > edges[2]) {
      double v = lo;
      lo = peak;
      peak = int(v);
    } else if (edges[2] > edges[1]) {
      double v = hi;
      hi = peak;
      peak = int(v);
    }
    span = hi-lo;
    if (span < 22) return false;
  }
  Surface levels[2]{{lo,0,0},{hi,0,0}};
  for (int pass = 0; pass < 2; ++pass) {
    Block<3> fit[2];
    for (int i = 0; i < n*n; ++i) {
      double v = s[i].light;
      if (v < 0)
        continue;
      double x = (i%n+.5)/n-.5, y = (i/n+.5)/n-.5;
      double a = levels[0](x,y), b = levels[1](x,y);
      int k = 2*v > a+b;
      double dist = abs(v - (k?b:a));
      if (dist > .2*(b-a) || (overlay && abs(v-peak) < dist))
        continue;
      double j[]{1,x,y};
      fit[k].add(j,v,1/(1+dist*dist*100/(span*span)));
    }
    for (int k = 0; k < 2; ++k) {
      if (fit[k].a[0][0] < 5)
        return false;
      fit[k].a[1][1] += .3;
      fit[k].a[2][2] += .3;
      double sol[3];
      if (!fit[k].solve(sol))
        return false;
      levels[k] = {sol[0],sol[1],sol[2]};
    }
  }

  bool glare[256];
  int saturated = 0;
  for (int i = 0; i < n*n; ++i) {
    double x = (i%n+.5)/n-.5, y = (i/n+.5)/n-.5;
    double a = levels[0](x,y), b = levels[1](x,y), v = s[i].light;
    double delta = b-a;
    glare[i] = (v >= 248 && b < 243) || (s[i].hi >= 248 && b < 235);
    saturated += glare[i];
    q[i] = 0;
    if (v < 0 || glare[i] || delta < 18 || v > b+.24*delta || v < a-.24*delta)
      continue;
    if (overlay) {
      // A finger can clip a cell without obscuring its entire interior.
      // Keep the exposed lobe at reduced weight if it resolves a polarity.
      double band = max(4.,span*.04);
      if (abs(v-peak) < band || abs(v-peak) < min(abs(v-a),abs(v-b))) {
        if (s[i].lo < min(a+.12*delta, peak-2*band))
          q[i] = 9;
        else if (s[i].hi > max(b-.12*delta,peak+2*band))
          q[i] = -9;
        continue;
      }
    }
    double score = (abs(v-b)-abs(v-a))*max(.8,36./delta);
    q[i] = int8_t(clamp(score+(score>0?.5:-.5),-63.,63.));
  }
  if (!overlay) solidCover(s,p,levels,q);
  // Saturated highlights can bloom past the clipped pixels. Only damp
  // adjacent bright evidence. True black and off-image cells stay intact.
  if (saturated >= 4)
    for (int i = 0; i < n*n; ++i)
      if (glare[i])
        for (int y = max(0,i/n-1); y <= min(n-1,i/n+1); ++y)
          for (int x = max(0,i%n-1); x <= min(n-1,i%n+1); ++x) {
            auto &v = q[y*n+x];
            v = max(v,int8_t(-4));
          }
  return true;
}

bool basis(unsigned centers) {
  auto area = [](int a, int b, int c) {
    return (b%4-a%4)*(c/4-a/4) != (b/4-a/4)*(c%4-a%4);
  };
  for (unsigned a = centers; a; a &= a-1)
    for (unsigned b = a&(a-1); b; b &= b-1)
      for (unsigned c = b&(b-1); c; c &= c-1) {
        int x = countr_zero(a), y = countr_zero(b), z = countr_zero(c);
        if (!area(x,y,z)) continue;
        for (unsigned d = c&(c-1); d; d &= d-1) {
          int w = countr_zero(d);
          if (area(x,y,w) && area(x,z,w) && area(y,z,w))
            return true;
        }
      }
  return false;
}

bool support(const Frame &f, T pose, const int8_t *q) {
  const auto &p = f.p;
  int n = p.n;
  if (p.framed()) {
    // A run of data along an edge cannot by itself establish a frame.
    // Also sample the ink band and the quiet zone. The band includes
    // both corner cells, even when a diagonal cover cuts into its side.
    int sides = 0;
    for (int g = 0; g < 4; ++g) {
      int run = 0;
      Vec a = pose.r.a*f.pitch, b = pose.r.b*f.pitch;
      for (int i = -1; i <= n; ++i) {
        Vec x = pose.t + a*(i+.5-.5*n) - b*(1+.5*n);
        double ink = f.image(f.project(x+b*.5));
        double paper = f.image(f.project(x-b*.5));
        bool inside = i < 0 || i == n || q[d4(i,n,g)];
        run = inside && ink >= 0 && paper-ink >= 18 ? run+1 : 0;
        if (run == n/4) {
          ++sides;
          break;
        }
      }
      turn(pose,1);
    }
    return sides >= 3;
  }
  unsigned centers = 0;
  for (int i = 0; i < 16; ++i) {
    int j = 17 + 4*(i%4) + 64*(i/4);
    if (q[j]*p.paint[j] > 0 && q[j+1]*p.paint[j+1] > 0 &&
        q[j+16]*p.paint[j+16] > 0 && q[j+17]*p.paint[j+17] > 0)
      centers |= 1u<<i;
  }
  if (!basis(centers))
    return false;
  // A translation by whole checker spacings is a rival only if all
  // observed centers stay within the hypothesized print.
  for (int g = 0; g < 8; ++g) {
    int l = -3, r = 3, t = -3, b = 3;
    for (unsigned m = centers; m; m &= m-1) {
      int i = d4(countr_zero(m),4,g);
      l = max(l,-(i%4));
      r = min(r,3-i%4);
      t = max(t,-(i/4));
      b = min(b,3-i/4);
    }
    for (int dy = t; dy <= b; ++dy)
      for (int dx = l; dx <= r; ++dx) {
        if (!dx && !dy) continue; // D4 checked in orient()
        int diff = 0;
        for (int i = 0; i < 256 && diff < 3; ++i) {
          if (!q[i] || !p.paint[i]) continue;
          int j = d4(i,16,g);
          int x = j%16 + 4*dx, y = j/16 + 4*dy;
          if (unsigned(x)<16 && unsigned(y)<16 && p.paint[x+16*y] == -p.paint[i])
            ++diff;
        }
        if (diff < 3) return false;
      }
  }
  return true;
}

int orient(const Profile &p, const int8_t *q) {
  int score[8]{}, pilots = 0;
  for (int i = 0; i < p.n*p.n; ++i) {
    if (!p.paint[i] || !q[i]) continue;
    ++pilots;
    int value = clamp(int(q[i]),-16,16);
    for (int g = 0; g < 8; ++g)
      score[g] += value*p.paint[d4(i,p.n,g)];
  }
  int g = int(max_element(score,score+8)-score);
  if (g >= 4 || score[g] < 10*pilots)
    return -1;
  for (int h = 0; h < 8; ++h) {
    if (h == g)
      continue;
    if (score[g]-score[h] < 64)
      return -1;
    int different = 0;
    for (int i = 0; i < p.n*p.n && different < 3; ++i) {
      if (!p.paint[i] || !q[i]) continue;
      different += p.paint[d4(i,p.n,g)] == -p.paint[d4(i,p.n,h)];
    }
    if (different < 3)
      return -1;
  }
  return (4-g)&3;
}
} // namespace

bool Frame::read(T &pose, Result &result) {
  auto *samples = ws.samples;
  int n = p.n;
  Vec a = pose.r.a*pitch, b = pose.r.b*pitch;
  for (int i = 0; i < n*n; ++i) {
    Vec q = pose.t + a*(i%n+.5-.5*n) + b*(i/n+.5-.5*n);
    samples[i] = sample(*this,q,a*.24,b*.24);
  }
  int8_t q[256];
  if (!measure(samples,p,q))
    return false;
  int g = orient(p,q);
  if (g < 0)
    return false;
  for (int i = 0; i < n*n; ++i)
    ws.evidence[i] = q[d4(i,n,g)];
  turn(pose,g);
  if (!support(*this,pose,ws.evidence))
    return false;
  for (int i = 0; i < p.coded; ++i)
    ws.coded[i] = ws.evidence[p.place[i]];
  return decode(p,check,ops,ws.coded,ws.decoder,budget,result);
}
} // namespace caracal::xr
