#pragma once
#include "../caracal/geometry.hpp"
#include "codec.hpp"

namespace caracal::xr {
using geo::Block;
using geo::T;
using geo::Vec;

// Map canonical cells to the sampled square. Reflection is a rival only.
static inline int d4(int cell, int n, int g) {
  int x = cell % n, y = cell / n;
  if (g & 4)
    x = n - 1 - x;
  switch (g & 3) {
  case 1: return n - 1 - y + n * x;
  case 2: return n - 1 - x + n * (n - 1 - y);
  case 3: return y + n * (n - 1 - x);
  default: return x + n * y;
  }
}

static inline void turn(T &pose, int g) {
  for (int i = 0; i < g; ++i)
    pose.r = {pose.r.b, pose.r.a * -1, pose.r.c};
}

// All registration increments have norm at most one radian. Evaluate
// sinc(t) and (1-cos(t))/t^2 without cancellation or platform libm
// differences. On [0,1], the first omitted terms are <= 1/21! and 1/22!.
static inline geo::Rot increment(Vec w) {
  double z = w.sq(), a = 1, b = 1;
  if (z > 1)
    return geo::expR(w); // large angular velocities during readout
  for (int k = 18; k >= 2; k -= 2) {
    a = 1 - z * a / (k * (k + 1));
    b = 1 - z * b / ((k + 1) * (k + 2));
  }
  return geo::rodrigues(w, a, .5 * b);
}
static inline T increment(T pose, const double *d) {
  return {increment(geo::vec(d)) * pose.r, pose.t + geo::vec(d + 3)};
}

struct Edge {
  // Twice the center-relative cell coordinates. Direction gives the
  // signed normal from the dark side to the light side.
  int8_t x, y, dx, dy;
};
struct Line {
  P n;
  double c;
};
struct Sample {
  double light, lo, hi;
};
struct alignas(64) Workspace {
  Sample samples[256];
  Decoder decoder;
  caracal_xr_detection_t hit;
  Edge edges[2 * 16 * 15];
  Line lines[2][16][16];
  uint8_t active[256];
  int8_t evidence[256], coded[kCodedBits];
};

struct Frame {
  const Profile &p;
  const Check &check;
  const Kernels &ops;
  const geo::Cam &cam;
  const geo::Opt &opt;
  Image image;
  double pitch;
  Workspace &ws;
  int sensor_y=0;
  Budget budget{};
  P project(Vec q) const;
  bool read(T &pose, Result &result);
  bool track(T pose);
  bool acquire(unsigned char *scratch);
};
size_t acquisitionBytes(int w, int h);
} // namespace caracal::xr
