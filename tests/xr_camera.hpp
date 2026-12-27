#pragma once
#include "caracal/caracal.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

// Independent inverse-ray rasterizer. The test never consults the
// library's warps, pose code, visibility estimates or image samplers.
namespace camera {
constexpr int size = 640;
constexpr double pi = 3.14159265358979323846;
struct Vec {
  double x,y,z;
  Vec operator+(Vec v) const {return {x+v.x,y+v.y,z+v.z};}
  Vec operator-(Vec v) const {return {x-v.x,y-v.y,z-v.z};}
  Vec operator*(double s) const {return {x*s,y*s,z*s};}
  double dot(Vec v) const {return x*v.x+y*v.y+z*v.z;}
  double length() const {return std::sqrt(dot(*this));}
};

enum Shape { Clear, Plane, Corner, Disk, Fingers, Four };
struct Exposure {
  double tilt;
  Shape shape = Clear;
  double fraction = 0, gamma = 1, sigma = .8;
  int motion = 0;
  double shade = 92, angle = 0;
  bool glare = false;
};
struct Scene {
  Vec a,b,normal,t;
  double u,v,limit;
  Exposure e;
  uint32_t state;

  double random() {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state * 0x1p-32;
  }
  Scene(Exposure exposure,uint32_t seed): e(exposure),state(seed) {
    double roll = (2*random()-1)*pi, yaw = (2*random()-1)*pi;
    double r = e.tilt*pi/180;
    Vec x{std::cos(roll)*std::cos(r),std::sin(roll)*std::cos(r),-std::sin(r)};
    Vec y{-std::sin(roll),std::cos(roll),0};
    a = x*std::cos(yaw)+y*std::sin(yaw);
    b = y*std::cos(yaw)-x*std::sin(yaw);
    normal = {std::cos(roll)*std::sin(r),std::sin(roll)*std::sin(r),std::cos(r)};
    t = {(random()-.5)*.032,(random()-.5)*.032,.48+random()*.04};
    // Quantile of the projection of a uniform unit square. This makes
    // the covered area independent of the half-plane orientation.
    u = std::cos(e.angle);
    v = std::sin(e.angle);
    double m = std::max(std::abs(u),std::abs(v));
    double n = std::min(std::abs(u),std::abs(v));
    double f = std::min(e.fraction,1-e.fraction);
    double d = 2*f*m < n ? std::sqrt(2*m*n*f) : m*f+.5*n;
    limit = (e.fraction>.5 ? 1 : -1)*(.5*(m+n)-d);
  }

  bool hidden(double x,double y) const {
    double f = e.fraction;
    switch (e.shape) {
    case Plane: return (x-.5)*u + (y-.5)*v <= limit;
    case Corner: return x <= std::sqrt(f) && y <= std::sqrt(f);
    case Disk: return (x-.5)*(x-.5)+(y-.5)*(y-.5) <= f/pi;
    case Four: return std::min(x,1-x) < .5*std::sqrt(f) && std::min(y,1-y) < .5*std::sqrt(f);
    case Fingers: {
      constexpr double lengths[]{.07,.19,.23,.18,.10};
      constexpr double radius = .072;
      double end = f - 2*radius*.77 - 2.5*pi*radius*radius;
      if (y >= 0 && y < 1) {
        int i = int(y*5);
        double off = y-(i+.5)*.2;
        if (std::abs(off) < radius)
          end += lengths[i]+std::sqrt(radius*radius-off*off);
      }
      return x <= end;
    }
    default: return false;
    }
  }

  void prior(caracal_pose_options_t &o) const {
    o.has_prior_pose = 1;
    double rows[]{a.x,b.x,normal.x,a.y,b.y,normal.y,a.z,b.z,normal.z};
    std::copy_n(rows,9,o.prior_rotation);
    o.prior_translation[0] = t.x+.00023;
    o.prior_translation[1] = t.y-.00016;
    o.prior_translation[2] = t.z+.00035;
  }

  double angle(const caracal_transform_t &pose) const {
    auto *r = pose.rotation;
    double trace = a.dot({r[0],r[3],r[6]})+b.dot({r[1],r[4],r[7]})+
                   normal.dot({r[2],r[5],r[8]});
    return 180/pi*std::acos(std::clamp(.5*(trace-1),-1.,1.));
  }
  double mm(const caracal_transform_t &pose) const {
    auto *x = pose.translation;
    return 1000*(t-Vec{x[0],x[1],x[2]}).length();
  }

  // Test cameras use a single radial coefficient, and a constant yaw
  // rate and lateral velocity during exposure.
  Vec ray(const caracal_camera_t &c,double px,double py) const {
    double x = (px-c.cx)/c.fx, y = (py-c.cy)/c.fy;
    if (!c.model) return {x,y,1};
    double s = std::sqrt(x*x+y*y);
    if (s == 0) return {0,0,1};
    double z = s;
    for (int k = 0; k < 6; ++k) z = s/(1+c.k1*z*z);
    double factor = (c.model == CARACAL_KANNALA_BRANDT ? std::tan(z) : z)/s;
    return {x*factor,y*factor,1};
  }

  void render(const caracal_xr_config_t &cfg,const uint8_t *grid,int side,
              uint8_t *out,int stride) {
    constexpr int samples = 3;
    int gap = cfg.marker.print == CARACAL_XR_ANCHOR ? 1 : 2;
    int n = side-2*gap;
    double active = cfg.marker.side_m*n/(side-2);
    std::vector<double> first(size*size),second(size*size);
    for (int y = 0; y < size; ++y) {
      const auto &opt = cfg.pose_options;
      double dt = opt.readout_time_s*(double(y)/size-.5);
      double yaw = dt*opt.ang_vel_rad_s[1], sn = std::sin(yaw), cs = std::cos(yaw);
      Vec center = t-Vec{dt*opt.lin_vel_m_s[0],0,0};
      double distance = center.dot(normal);
      for (int x = 0; x < size; ++x) {
        double total = 0;
        for (int j = -1; j <= 1; ++j)
          for (int i = -1; i <= 1; ++i) {
            Vec p = ray(cfg.camera,x+i/double(samples),y+j/double(samples));
            Vec q{cs*p.x+sn*p.z,p.y,cs*p.z-sn*p.x};
            Vec w = q*(distance/q.dot(normal))-center;
            double u = .5+w.dot(a)/active, v = .5+w.dot(b)/active;
            double col = n*u+gap, row = n*v+gap, value = 190;
            if (hidden(u,v)) value = e.shade;
            else if (col >= 0 && col < side && row >= 0 && row < side &&
                     grid[int(row)*side+int(col)]) value = 30;
            if (e.glare && std::abs(u+.36*v-.62) < .058) value += 245;
            total += value;
          }
        first[y*size+x] = total/(samples*samples);
      }
    }
    int radius = int(std::ceil(3*e.sigma));
    for (int pass = 0; pass < 2+int(e.motion!=0); ++pass) {
      int r = pass == 2 ? e.motion/2 : radius;
      std::vector<double> kernel(2*r+1);
      double norm = 0;
      for (int k = -r; k <= r; ++k) {
        kernel[k+r] = pass == 2 ? 1. : std::exp(-.5*k*k/(e.sigma*e.sigma));
        norm += kernel[k+r];
      }
      for (int y = 0; y < size; ++y)
        for (int x = 0; x < size; ++x) {
          double sum = 0;
          for (int k = -r; k <= r; ++k) {
            int i = std::clamp(x+(pass == 1 ? 0 : k),0,size-1);
            int j = std::clamp(y+(pass == 0 ? 0 : pass == 1 ? k : k/2),0,size-1);
            sum += first[j*size+i]*kernel[k+r];
          }
          second[y*size+x] = sum/norm;
        }
      first.swap(second);
    }
    for (int y = 0; y < size; ++y)
      for (int x = 0; x < size; ++x) {
        double z = first[y*size+x];
        if (e.gamma != 1) z = 255*std::pow(z/255,e.gamma);
        double noise = (random()+random()+random()-1.5)*4.4;
        out[y*stride+x] = uint8_t(std::clamp(z+noise+.5,0.,255.));
      }
  }
};
} // namespace camera
