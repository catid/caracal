#include "acquire.hpp"

namespace caracal::xr::cold {
namespace {
using geo::Rot;
P tangent(Vec a,P ray) { return {a.x-a.z*ray.x,a.y-a.z*ray.y}; }

// Determine the closest of two perpendicular vanishing directions and
// refine the frame directly on SO(3). Residuals are sines of image angles.
bool align(Point *points,int n,Rot &r) {
  int inliers = 0;
  for (double scale : {.07,.04,.02,.015,.01,.01}) {
    Block<3> eq;
    inliers = 0;
    for (int i = 0; i < n; ++i) {
      auto &p = points[i];
      P x = tangent(r.a,p.ray), y = tangent(r.b,p.ray);
      double a = 1/max(.09,x.len()), b = 1/max(.09,y.len());
      double u = a*p.line.dot(r.a), v = b*p.line.dot(r.b);
      bool horizontal = abs(u) <= abs(v);
      double err = horizontal ? u : v;
      p.axis = -1;
      if (abs(err) < .12) {
        p.axis = horizontal ? 1 : 0;
        ++inliers;
      }
      double inv = horizontal ? a : b;
      P t = (horizontal ? x : y)*inv;
      Vec dh{t.x,t.y,-t.dot(p.ray)};
      Vec j = (horizontal ? r.a : r.b).cross(p.line-dh*err)*inv;
      double row[]{j.x,j.y,j.z};
      double w = scale*scale/(scale*scale+err*err);
      eq.add(row,-err,w*w);
    }
    double d[3];
    for (int i = 0; i < 3; ++i)
      eq.a[i][i] += .01;
    if (!eq.solve(d) || geo::vec(d).sq() > 1)
      return false;
    r = increment(geo::vec(d))*r;
  }
  return inliers*100 >= 46*n;
}

void sortValues(double *z,int n) {
  for (int gap = n/2; gap; gap /= 2) {
    for (int i = gap; i < n; ++i) {
      int j = i;
      double a = z[i];
      for (; j >= gap && z[j-gap] > a; j -= gap)
        z[j] = z[j-gap];
      z[j] = a;
    }
  }
}

double rectify(Cold &s,int n,Rot r,int m,int (&counts)[2],P &center) {
  double *z = s.sorted;
  int k = 0;
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    if (p.axis >= 0) z[k++] = r.c.dot({p.ray.x,p.ray.y,1});
  }
  if (k < 40) return 0;
  sortValues(z,k);
  double median = z[k/2];
  if (median < .04) return 0;
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    Vec v = r.tr()*Vec{p.ray.x,p.ray.y,1};
    if (v.z < .55*median || v.z > 1.65*median)
      p.axis = -1;
    if (p.axis >= 0) {
      ++counts[p.axis];
      p.uv = {v.x/v.z,v.y/v.z};
    }
  }
  if (min(counts[0],counts[1]) < 12) return 0;
  double span = 0, width = 0;
  for (int a = 0; a < 2; ++a) {
    k = 0;
    for (int i = 0; i < n; ++i) {
      const auto &p = s.points[i];
      if (p.axis >= 0) z[k++] = a ? p.uv.y : p.uv.x;
    }
    sortValues(z,k);
    (a ? center.y : center.x) = z[k/2];
    span = max(span,z[k-1-k/200]-z[k/200]);
    width = max(width,z[k-1-k/5]-z[k/5]);
  }
  if (!(span > .0002 && width > .0001)) return 0;
  return max(m/span,.7*m/width);
}

// Accumulate two one-dimensional Fourier spectra. A common frequency
// must explain both directions. The alignment fixes the fractional cell offset.
bool spectrum(Cold &s,int n,Rot r,int m,Grid &grid) {
  int counts[2]{}, used[2]{}, seen[2]{};
  P center{};
  double rate = rectify(s,n,r,m,counts,center);
  if (!rate) return false;
  double first = rate*.38, step = rate*1.10/(frequencies-1);
  memset(s.spectrum,0,sizeof(s.spectrum));
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    int a = p.axis;
    if (a < 0 || seen[a]++ % (1+counts[a]/450)) continue;
    ++used[a];
    double x = 2*pi*(a ? p.uv.y-center.y : p.uv.x-center.x);
    P z{cos(x*first),sin(x*first)}, d{cos(x*step),sin(x*step)};
    for (P &sum : s.spectrum[a]) {
      sum = sum+z;
      z = {z.x*d.x-z.y*d.y,z.x*d.y+z.y*d.x};
    }
  }
  int peak = 0;
  for (int i = 0; i < frequencies; ++i) {
    double mag = sqrt(s.spectrum[0][i].sq()*s.spectrum[1][i].sq());
    s.power[i] = mag/(used[0]*used[1]);
    if (s.power[i] > s.power[peak]) peak = i;
  }
  if (s.power[peak] < .12) return false;
  // A large covered region can make the first harmonic appear to be
  // the fundamental. Check the subharmonic before fitting the grid.
  int sub = -1;
  for (int i = 0; i < peak; ++i)
    if (abs(2*(first+i*step)/(first+peak*step)-1) < .025 &&
        s.power[i] >= max(.12,.5*s.power[peak]) && (sub < 0 || s.power[i] > s.power[sub]))
      sub = i;
  if (sub >= 0) peak = sub;
  // In a narrow visible strip a projective fit can trade tilt for a
  // different pitch at the hidden end. First constrain the spacing to
  // be equal on both axes, keeping the measured vanishing directions.
  double f = first+peak*step, lattice_offset[2];
  for (int a = 0; a < 2; ++a) {
    P z = s.spectrum[a][peak];
    // The spectrum seeds the fit. Use the same lattice_offset bin across libm
    // implementations, including at the signed half-turn boundary.
    // All subsequent updates use the original subpixel observations.
    lattice_offset[a] = round(-atan2(z.y,z.x)*(4096/(2*pi)))/4096;
    if (lattice_offset[a] == .5) lattice_offset[a] = -.5;
  }
  for (double scale : {.23,.15,.09,.055,.03}) {
    Block<3> eq;
    for (int i = 0; i < n; ++i) {
      const auto &p = s.points[i];
      int a = p.axis;
      if (a < 0) continue;
      double z = a ? p.uv.y-center.y : p.uv.x-center.x;
      double v = f*z+lattice_offset[a], err = round(v)-v;
      double j[]{z, double(a==0), double(a==1)};
      double w = scale*scale/(scale*scale+err*err);
      eq.add(j,err,w*w);
    }
    double d[3];
    if (!eq.solve(d,.000001)) return false;
    f += d[0];
    lattice_offset[0] += d[1];
    lattice_offset[1] += d[2];
  }
  grid = {r.a*f+r.c*(lattice_offset[0]-f*center.x),
          r.b*f+r.c*(lattice_offset[1]-f*center.y),r.c};
  return true;
}

bool snap(Cold &s,int n,Grid &g) {
  // Left-composed projective updates avoid a poorly conditioned direct
  // fit to the much smaller normalized sensor coordinates.
  for (double scale : {.055,.033,.022,.018}) {
    Block<8> eq;
    for (int i = 0; i < n; ++i) {
      auto &p = s.points[i];
      if (p.axis < 0) continue;
      P a = g(p.ray);
      if (!(a.sq() < 1e5)) continue;
      double obs = p.axis ? a.y : a.x;
      double d = round(obs)-obs;
      double j[]{0.,0.,0.,0.,0.,0.,-obs*a.x,-obs*a.y};
      j[3*p.axis] = a.x;
      j[3*p.axis+1] = a.y;
      j[3*p.axis+2] = 1;
      double w = scale*scale/(scale*scale+d*d);
      eq.add(j,d,w*w);
    }
    double d[8];
    if (!eq.solve(d,.000001)) return false;
    g = {g.u*(1+d[0])+g.v*d[1]+g.w*d[2],
         g.u*d[3]+g.v*(1+d[4])+g.w*d[5],
         g.u*d[6]+g.v*d[7]+g.w};
  }
  double score = 0;
  int used = 0;
  for (int i = 0; i < n; ++i) {
    auto &p = s.points[i];
    p.uv = g(p.ray);
    if (p.axis < 0 || !(p.uv.sq() < 4096)) {
      p.axis = -1;
      continue;
    }
    double z = p.axis ? p.uv.y : p.uv.x;
    double e = (round(z)-z)/.09;
    score += 1/(1+e*e);
    ++used;
    if (abs(e) > 1.8) p.axis = -1;
  }
  return used >= 30 && score >= .36*max(.80*n,double(used));
}
} // namespace

int propose(const Point *points,int n,Candidate (&best)[6]) {
  P mean{};
  for (int i = 0; i < n; ++i) mean = mean+points[i].ray;
  mean = mean*(1./n);
  uint32_t rng = 0xf8539b87u;
  auto pick = [&](){
    rng ^= rng << 13;
    rng ^= rng >> 17;
    rng ^= rng << 5;
    return points[rng%unsigned(n)].line;
  };
  int used = 0;
  int samples = min(n,160);
  for (int trial = 0; trial < 2200; ++trial) {
    Vec l = pick(), m = pick(), h = pick();
    Vec u = l.cross(m);
    if (u.sq() < 1e-8) continue;
    u = u.unit();
    Vec v = u.cross(h);
    if (v.sq() < 1e-8) continue;
    v = v.unit();
    Vec z = u.cross(v);
    if (abs(z.z) < .14) continue;
    if (z.z < 0) {v = v*(-1); z = z*(-1);}
    double a = 50/max(.06,tangent(u,mean).len());
    double b = 50/max(.06,tangent(v,mean).len());
    double score = 0;
    for (int i = 0; i < samples; ++i) {
      Vec ln = points[i*n/samples].line;
      double err = min(abs(ln.dot(u))*a,abs(ln.dot(v))*b);
      score += 1/(1+err*err);
    }
    if (used == 6 && score <= best[5].score) continue;
    int j = 0;
    for (; j < used; ++j) {
      auto &r = best[j].r;
      if (r.c.dot(z) > .99 && max(abs(r.a.dot(u)),abs(r.b.dot(u))) > .995)
        break;
    }
    if (j < used && score <= best[j].score) continue;
    if (j == 6) --j;
    else if (j == used) ++used;
    while (j && score > best[j-1].score) {
      best[j] = best[j-1];
      --j;
    }
    best[j] = {{u,v,z},score};
  }
  return used;
}

bool lock(Cold &s,int n,int m,geo::Rot r,Grid &g) {
  return align(s.points,n,r) && spectrum(s,n,r,m,g) && snap(s,n,g);
}
} // namespace caracal::xr::cold
