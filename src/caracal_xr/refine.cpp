#include "vision.hpp"

namespace caracal::xr {
P Frame::project(Vec q) const {
  if (!(q.z > 1e-9)) return {geo::bad,geo::bad};
  if (!cam.model && !opt.readout_time_s) {
    double z = 1/q.z;
    return {q.x*z*cam.fx+cam.cx,q.y*z*cam.fy+cam.cy};
  }
  P p = geo::pixel(cam,q);
  if (opt.readout_time_s) {
    // Solve for the observed sensor row, with pose at mid exposure.
    for (int i = 0; i < 4; ++i) {
      double dt = opt.readout_time_s*(p.y/opt.image_height-.5);
      if (!(abs(dt) < 2)) return {geo::bad,geo::bad};
      auto r = increment(geo::vec(opt.ang_vel_rad_s)*(-dt));
      p = geo::pixel(cam,r*(q-geo::vec(opt.lin_vel_m_s)*dt));
    }
  }
  return p;
}

namespace {
bool facing(T pose, double half) {
  return pose.valid() && pose.r.c.dot(pose.t) > .02*pose.t.len() &&
         pose.t.z > half*(abs(pose.r.a.z)+abs(pose.r.b.z))+1e-9;
}

int controls(const Frame &f, bool full) {
  int k = 0, n = f.p.n;
  auto edge = [&](int x,int y,int dx,int dy) {
    f.ws.edges[k++] = {int8_t(x-n),int8_t(y-n),int8_t(dx),int8_t(dy)};
  };
  if (full) {
    const auto *ink = f.ws.active;
    for (int i = 0; i < n*n; ++i) {
      int x = 2*(i%n)+1, y = 2*(i/n)+1;
      int s = 2*ink[i]-1;
      if (!f.ws.evidence[i]) continue;
      if (x < 2*n-1 && f.ws.evidence[i+1] && ink[i] != ink[i+1]) edge(x+1,y,s,0);
      if (y < 2*n-1 && f.ws.evidence[i+n] && ink[i] != ink[i+n]) edge(x,y+1,0,s);
    }
  } else if (f.p.framed()) {
    for (int i = 1; i < 2*n; i += 2) {
      edge(-2,i,-1,0);
      edge(2*n+2,i,1,0);
      edge(i,-2,0,-1);
      edge(i,2*n+2,0,1);
    }
  } else {
    for (int y = 2; y < n; y += 4)
      for (int x = 2; x < n; x += 4) {
        int s = f.p.paint[(y-1)*n+x-1];
        edge(2*x,2*y-1,s,0);
        edge(2*x,2*y+1,-s,0);
        edge(2*x-1,2*y,0,s);
        edge(2*x+1,2*y,0,-s);
      }
  }
  return k;
}

struct Projection {
  P pixel;
  Vec x, y;
  P operator()(Vec v) const { return {x.dot(v),y.dot(v)}; }
};
Projection project(const Frame &f, Vec q) {
  if (!f.cam.model && !f.opt.readout_time_s) {
    double z = 1/q.z, x = q.x*z, y = q.y*z;
    double u = f.cam.fx*z, v = f.cam.fy*z;
    return {{x*f.cam.fx+f.cam.cx,y*f.cam.fy+f.cam.cy},
            {u,0,-x*u},{0,v,-y*v}};
  }
  Projection p{f.project(q),{},{}};
  double h = q.z*1e-6;
  for (int i = 0; i < 3; ++i) {
    Vec a = q;
    a[i] += h;
    P d = (f.project(a)-p.pixel)*(1/h);
    p.x[i] = d.x;
    p.y[i] = d.y;
  }
  return p;
}

// Translation increments are in camera axes and rotations about the
// center of the print, as in the calibration solver.
bool refine(Frame &f, T &pose, bool full) {
  int count = controls(f,full);
  int steps = full ? 2 : 5;
  for (int iter = 0; iter < steps; ++iter) {
    bool coarse = !full && iter < 2, record = full && iter+1 == steps;
    if (record)
      memset(f.ws.lines,0,sizeof(f.ws.lines));
    Block<6> eq;
    double cross[6]{}, mass = 0, bias = 0;
    int support[2]{};
    for (int i = 0; i < count; ++i) {
      Edge e = f.ws.edges[i];
      Vec arm = (pose.r.a*e.x+pose.r.b*e.y)*(.5*f.pitch);
      Projection p = project(f,pose.t+arm);
      P tangent = p(pose.r.b*e.dx-pose.r.a*e.dy);
      P n = P{tangent.y,-tangent.x}.unit();
      Vec g = p.x*n.x+p.y*n.y;
      double pitch = f.pitch*g.dot(pose.r.a*e.dx+pose.r.b*e.dy);
      if (!(pitch >= 2 && pitch < 1e6)) continue;
      double h = clamp(.38*pitch,.8,full ? 2.8 : coarse ? 2.2 : 1.35);
      double mid = f.image(p.pixel), dark = f.image(p.pixel-n*h), light = f.image(p.pixel+n*h);
      double rise = light-dark, threshold = coarse ? 13 : 19;
      if (mid < 0 || dark < 0 || rise < threshold) continue;
      // Midpoint and step height are local to this transition. Residual
      // is in pixels along the projected dark-to-light normal.
      double gain = 1.6*h/rise;
      if (full) {
        double slope = f.image(p.pixel+n*.5)-f.image(p.pixel-n*.5);
        gain = 1/max(slope,.55*rise/h);
      }
      double err = clamp(((dark+light)*.5-mid)*gain,-h,h);
      double w = min(1.,(rise-threshold)/52)/(1+err*err*(coarse?.5:3));
      if (record && abs(err) < .95 && w > .15) {
        int x = (e.x+f.p.n)/2, y = (e.y+f.p.n)/2;
        f.ws.lines[e.dy!=0][y][x] = {n,n.dot(p.pixel)+err};
      }
      ++support[e.dy!=0];
      Vec r = arm.cross(g);
      double j[]{r.x,r.y,r.z,g.x,g.y,g.z};
      eq.add(j,err,w);
      if (full) {
        mass += w;
        bias += w*err;
        for (int k = 0; k < 6; ++k) cross[k] += w*j[k];
      }
    }
    // Gamma moves the optical midpoint along the dark-to-light normal
    // in either orientation. Eliminate this common scalar offset from
    // the normal equations so it cannot masquerade as a depth change.
    if (full && mass > 0) {
      for (int i = 0; i < 6; ++i) {
        eq.b[i] -= cross[i]*bias/mass;
        for (int j = 0; j < 6; ++j)
          eq.a[i][j] -= cross[i]*cross[j]/mass;
      }
    }
    double d[6];
    if (min(support[0],support[1]) < (full?6:3) || !eq.solve(d,.00005))
      return false;
    double angle = geo::vec(d).len(), shift = geo::vec(d+3).len();
    if (angle > .03)
      for (int i = 0; i < 3; ++i) d[i] *= .03/angle;
    if (shift > .6*f.pitch)
      for (int i = 3; i < 6; ++i) d[i] *= .6*f.pitch/shift;
    pose = increment(pose,d);
    if (!facing(pose,.5*f.p.measured()*f.pitch)) return false;
    if (record) {
      for (int i = 0; i < 6; ++i) bias -= cross[i]*d[i];
      for (auto &rows : f.ws.lines)
        for (auto &row : rows)
          for (Line &line : row)
            if (line.n.sq() > 0) line.c -= bias/mass;
      auto &out = f.ws.hit.pose;
      double sigma = geo::sigma(f.opt);
      out.covariance_valid = geo::covariance(eq,sigma*sigma,out.pose_cov);
      if (!out.covariance_valid) return false;
    }
  }
  return true;
}

Line combine(Line a, Line b) {
  if (a.n.sq() == 0) return b;
  if (b.n.sq() == 0) return a;
  double s = a.n.dot(b.n) < 0 ? -1 : 1;
  return {(a.n+b.n*s)*.5, (a.c+b.c*s)*.5};
}

// Intersect the measured supporting lines of orthogonal grid transitions
// at a junction. No synthesized, missing or projected point goes in points[].
bool observations(Frame &f, T pose) {
  auto &out = f.ws.hit;
  int n = f.p.n, m = (n-1)*(n-1);
  double sum = 0;
  // 37 is coprime to both grid sizes. Spread the 64-point cap across
  // the print, even on dense prints with many checker saddles.
  for (int k = 0; k < m && out.point_count < 64; ++k) {
    int j = k*37%m, x = j%(n-1)+1, y = j/(n-1)+1;
    auto &lines = f.ws.lines;
    Line a = combine(lines[0][y-1][x],lines[0][y][x]);
    Line b = combine(lines[1][y][x-1],lines[1][y][x]);
    double det = a.n.cross(b.n);
    if (abs(det) < .16) continue;
    P actual = (a.n*b.c-b.n*a.c).perp()*(1/det);
    Vec obj{(x-.5*n)*f.pitch,(y-.5*n)*f.pitch,0};
    double e = (f.project(pose*obj)-actual).sq();
    if (e > 2.25 || !(actual.x >= 0 && actual.x < f.image.w &&
                      actual.y >= 0 && actual.y < f.image.h))
      continue;
    sum += e;
    out.points[out.point_count++] = {obj.x,obj.y,actual.x,actual.y};
  }
  if (out.point_count < 6) return false;
  out.pose.inliers = int(out.point_count);
  out.pose.reproj_err_px = sqrt(sum/out.point_count);
  // The second infinitesimal planar pose negates both tangent depths
  // along the center ray. Refit its translation on the same observations.
  Vec ray = pose.t.unit();
  auto reflect = [ray](Vec a){return a-ray*(2*ray.dot(a));};
  T alt{geo::axes(reflect(pose.r.a),reflect(pose.r.b)),{}};
  Block<3> eq;
  for (unsigned i = 0; i < out.point_count; ++i) {
    auto p = out.points[i];
    P q = geo::unproject(f.cam,geo::img(p));
    Vec r = alt.r*geo::obj(p);
    double x[]{1,0,-q.x}, y[]{0,1,-q.y};
    eq.add(x,q.x*r.z-r.x);
    eq.add(y,q.y*r.z-r.y);
  }
  double d[3];
  if (!eq.solve(d)) return false;
  alt.t = geo::vec(d);
  double other = 0;
  for (unsigned i = 0; i < out.point_count; ++i) {
    auto p = out.points[i];
    other += (f.project(alt*geo::obj(p))-geo::img(p)).sq();
  }
  out.pose.pose_ambiguity = max(1.,sqrt(other/max(sum,1e-18)));
  return out.pose.reproj_err_px <= .95;
}
} // namespace

bool Frame::track(T pose) {
  double r = .5*pitch*p.measured();
  if (!facing(pose,r)) return false;
  T initial = pose;
  if (!refine(*this,pose,false))
    pose = initial;
  Result result;
  if (!read(pose,result))
    return false;
  activeGrid(p,result.code,ws.active);
  auto &out = ws.hit;
  caracal_xr_detection_init(&out);
  if (!refine(*this,pose,true) || !observations(*this,pose))
    return false;
  out.pose.pose = pose.save();
  out.pose.iterations = 2;
  out.pose.matched_markers = 1;
  out.payload_bits = p.payload;
  for (int i = 0; i < p.payload; ++i)
    out.payload[i/8] |= uint8_t(result.message.bit(i)<<(i%8));
  out.tests = budget.used;
  auto &visible = ws.decoder.channel.visible;
  out.visible_cells = visible.count();
  out.hard_errors = result.errors;
  for (int i = 0; i < p.coded/8; ++i)
    out.visible[i] = uint8_t(visible.w[i/8]>>(8*(i%8)));
  for (int i = 0; i < 4; ++i) {
    P corner = project(pose*Vec{(i==0||i==3)?-r:r,i<2?-r:r,0});
    if (!(corner.sq() < 1e18)) return false;
    out.corners[2*i] = corner.x;
    out.corners[2*i+1] = corner.y;
    out.extrapolated_mask |= 1u<<i;
  }
  return true;
}
} // namespace caracal::xr
