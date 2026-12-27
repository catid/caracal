#include "acquire.hpp"

namespace caracal::xr {
namespace cold {
namespace {
int reduction(int w,int h) {
  return (max(w,h)+bound-1)/bound;
}

Image reduce(const Frame &f,int factor,Camera camera,uint8_t *dst) {
  Image src = f.image;
  if (!f.cam.model && factor == 1) return src;
  int w = src.w/factor, h = src.h/factor;
  int count = factor*factor;
  for (int y = 0; y < h; ++y)
    for (int x = 0; x < w; ++x) {
      if (f.cam.model) {
        P ray = camera.ray({double(x),double(y)});
        P pixel = geo::pixel(f.cam,{ray.x,ray.y,1});
        dst[y*w+x] = uint8_t(max(0.,src(pixel)+.5));
      } else {
        int total = 0;
        for (int j = 0; j < factor; ++j) {
          const auto *row = src.data+ptrdiff_t(y*factor+j)*src.stride+x*factor;
          for (int i = 0; i < factor; ++i) total += row[i];
        }
        dst[y*w+x] = uint8_t((total+count/2)/count);
      }
    }
  return {dst,w,h,w};
}

struct Axis {
  int base;
  int hits[19];
  int best;
};

// Integer origin candidates span one measured side around the centroid
// of the observed transitions. This includes the missing end of a marker.
bool window(Cold &s,int n,int m,Axis (&a)[2]) {
  P sum{};
  int count = 0;
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    if (p.axis < 0) continue;
    sum = sum+p.uv;
    ++count;
  }
  if (count < 30) return false;
  a[0].base = int(round(sum.x/count))-m;
  a[1].base = int(round(sum.y/count))-m;
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    if (p.axis < 0) continue;
    for (int j = 0; j < 2; ++j) {
      double v = (j ? p.uv.y : p.uv.x)-a[j].base;
      for (int k = 0; k <= m; ++k)
        a[j].hits[k] += (v >= k-.45 && v <= k+m+.45);
    }
  }
  for (Axis &x : a) {
    x.best = *max_element(x.hits,x.hits+m+1);
    if (x.best < count*.63) return false;
  }
  return true;
}

struct Origin {
  double x,y;
  int turn;
  double score;
};

int locate(Cold &s,int n,const Profile &p,Image im,Camera cam,
           const geo::Rot &inverse,Origin (&choices)[4]) {
  int m = p.measured(), side = 2*m+2;
  Axis a[2]{};
  if (!window(s,n,m,a)) return 0;
  int bins[256]{}, count = 0;
  for (int y = 0; y < side; ++y)
    for (int x = 0; x < side; ++x) {
      Vec v = inverse*Vec{a[0].base+x-.5,a[1].base+y-.5,1};
      double value = v.z > 1e-9 ? im(cam.pixel({v.x/v.z,v.y/v.z})) : -1;
      s.light[y][x] = value;
      if (value >= 0) {
        ++bins[int(value+.5)];
        ++count;
      }
    }
  if (count < m*m/3) return 0;
  int lo = 0, hi = 255;
  int rank = min(count/12,m*m/12);
  for (int k = rank; lo < 255 && k >= bins[lo]; ++lo) k -= bins[lo];
  for (int k = rank; hi > 0 && k >= bins[hi]; --hi) k -= bins[hi];
  if (hi-lo < 20) return 0;
  for (int y = 0; y < side; ++y)
    for (int x = 0; x < side; ++x) {
      double &v = s.light[y][x];
      double score = (lo+hi-2*v)/(hi-lo);
      v = v < 0 ? 0 : clamp(score,-1.,1.)*clamp((abs(score)-.27)*3,0.,1.);
    }
  int used = 0;
  for (int y = 0; y <= m; ++y) {
    if (a[1].hits[y] < .82*a[1].best) continue;
    for (int x = 0; x <= m; ++x) {
      if (a[0].hits[x] < .82*a[0].best) continue;
      auto ring = [&](int d) {
        double score = 0;
        int e = m+1-d;
        for (int k = d; k < e; ++k)
          score += s.light[y+d][x+k]+s.light[y+k][x+e]+
                   s.light[y+e][x+k+1]+s.light[y+k+1][x+d];
        return score;
      };
      int q = 1+p.framed();
      double fixed = p.framed() ? ring(1)-ring(0) : -.55*ring(0);
      // A fixed site's orbit is entirely fixed for all three prints.
      // Reflections are tested later on the full-resolution samples.
      double best = -geo::bad;
      int g = 0;
      for (int h = 0; h < 4; ++h) {
        double score = fixed;
        for (int i = 0; i < p.n*p.n; ++i) {
          if (!p.paint[i]) continue;
          int j = d4(i,p.n,h);
          score += p.paint[i]*s.light[y+q+j/p.n][x+q+j%p.n];
        }
        if (score > best) {best=score; g=h;}
      }
      if (best < 12 || (used == 4 && best <= choices[3].score)) continue;
      int j = min(used,3);
      if (used < 4) ++used;
      while (j > 0 && best > choices[j-1].score) {
        choices[j] = choices[j-1];
        --j;
      }
      choices[j] = {a[0].base+x+.5*m,a[1].base+y+.5*m,g,best};
    }
  }
  return used;
}

void residual(Block<6> &eq,Vec arm,Vec grad,double error,double weight) {
  Vec r = arm.cross(grad);
  double row[]{r.x,r.y,r.z,grad.x,grad.y,grad.z};
  eq.add(row,error,weight);
}
bool update(const Block<6> &eq,T &pose) {
  double d[6];
  if (!eq.solve(d,.00001) || geo::vec(d).sq() > .25)
    return false;
  pose = increment(pose,d);
  return pose.valid() && pose.t.z > 0;
}

// Project the inverse lattice onto a calibrated pose in cell units.
// Symmetric orthogonalization treats the two axes equally at steep tilt.
bool metric(const geo::Rot &inverse,Origin origin,Camera cam,int m,T &pose) {
  Vec x = inverse.a, y = inverse.b, t = inverse*Vec{origin.x,origin.y,1};
  double scale = .5*(x.len()+y.len());
  if (!(scale > 1e-9 && t.z > 0)) return false;
  Vec a = (x.unit()+y.unit()).unit(), b = (x.unit()-y.unit()).unit();
  pose = {geo::axes(a+b,a-b),t*(1/scale)};
  if (!pose.valid()) return false;
  for (int it = 0; it < 5; ++it) {
    Block<6> eq;
    for (int i = -2; i <= 2; ++i)
      for (int j = -2; j <= 2; ++j) {
        double u = .225*m*i, v = .225*m*j;
        Vec ray = x*u+y*v+t;
        Vec arm = pose.r.a*u+pose.r.b*v, q = arm+pose.t;
        if (!(q.z > 1e-8 && ray.z > 1e-8)) return false;
        double px = q.x/q.z, py = q.y/q.z;
        residual(eq,arm,Vec{1,0,-px}*(cam.fx/q.z),cam.fx*(ray.x/ray.z-px),1);
        residual(eq,arm,Vec{0,1,-py}*(cam.fy/q.z),cam.fy*(ray.y/ray.z-py),1);
      }
    if (!update(eq,pose)) return false;
  }
  return true;
}

bool transitions(Cold &s,int n,Camera cam,int m,T &pose) {
  for (double tau : {.25,.15,.10,.10}) {
    Block<6> eq;
    int count = 0;
    double dist = pose.t.dot(pose.r.c);
    for (int i = 0; i < n; ++i) {
      auto &p = s.points[i];
      if (p.axis < 0) continue;
      Vec ray{p.ray.x,p.ray.y,1};
      double z = pose.r.c.dot(ray);
      if (z < .04) continue;
      Vec arm = ray*(dist/z)-pose.t;
      double x = arm.dot(pose.r.a), y = arm.dot(pose.r.b);
      if (max(abs(x),abs(y)) > .5*m+.45) continue;
      double &v = p.axis ? y : x;
      if (abs(round(v)-v) > .33) continue;
      v = round(v);
      arm = pose.r.a*x+pose.r.b*y;
      Vec q = pose.t+arm;
      if (q.z < 1e-6) continue;
      P projected{q.x/q.z,q.y/q.z};
      Vec dir = p.axis ? pose.r.a : pose.r.b;
      P normal = P{cam.fx*(dir.x-dir.z*projected.x),
                   cam.fy*(dir.y-dir.z*projected.y)}.perp().unit();
      double err = normal.dot(cam.pixel(p.ray)-cam.pixel(projected));
      P g{normal.x*cam.fx,normal.y*cam.fy};
      Vec grad{g.x,g.y,-g.dot(projected)};
      residual(eq,arm,grad*(1/q.z),err,tau*tau/(tau*tau+err*err));
      ++count;
    }
    if (count < 20 || !update(eq,pose)) return false;
  }
  return true;
}
} // namespace
} // namespace cold

size_t acquisitionBytes(int w,int h) {
  int d = cold::reduction(w,h);
  // Reduced dimensions are each <= 640, even for a 16K input.
  size_t pixels = size_t(w/d)*(h/d);
  return sizeof(cold::Cold)+pixels*(sizeof(uint16_t)+sizeof(uint8_t));
}

bool Frame::acquire(unsigned char *scratch) {
  using namespace cold;
  auto &s = *new (scratch) Cold;
  auto *storage = scratch+sizeof(Cold);
  int d = reduction(image.w,image.h);
  size_t pixels = size_t(image.w/d)*(image.h/d);
  auto *smooth = new (storage) uint16_t[pixels];
  auto *buffer = new (storage+pixels*sizeof(uint16_t)) uint8_t[pixels];
  for (int level = 0; level < 2 && min(image.w,image.h)/d >= 32; ++level,d *= 2) {
    Camera camera{cam.fx/d,cam.fy/d,(cam.cx+.5)/d-.5,(cam.cy+.5)/d-.5};
    Image plane = reduce(*this,d,camera,buffer);
    int count = extract(s,plane,camera,smooth);
    if (!count) continue;
    Candidate candidates[6];
    int n = propose(s.points,count,candidates);
    for (int i = 0; i < n; ++i) {
      Grid g;
      if (!lock(s,count,p.measured(),candidates[i].r,g)) continue;
      geo::Rot inverse{g.v.cross(g.w),g.w.cross(g.u),g.u.cross(g.v)};
      if (!(inverse.a.dot(g.u) > 1e-10)) continue;
      Origin choices[4];
      int used = locate(s,count,p,plane,camera,inverse,choices);
      for (int j = 0; j < used; ++j) {
        T pose;
        if (!metric(inverse,choices[j],camera,p.measured(),pose) ||
            !transitions(s,count,camera,p.measured(),pose))
          continue;
        pose.t = pose.t*pitch;
        turn(pose,choices[j].turn);
        if (track(pose)) return true;
        if (budget.exhausted()) return false;
      }
    }
  }
  return false;
}
} // namespace caracal::xr
