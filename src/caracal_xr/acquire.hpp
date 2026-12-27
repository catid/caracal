#pragma once
#include "vision.hpp"

namespace caracal::xr::cold {
constexpr int bound = 640, tiles = bound / 16;
constexpr int maxRaw = 24000, maxPoints = 1600;
constexpr int frequencies = 201;
struct Raw {
  float x, y, nx, ny;
  int next;
};
struct Tile {
  int lo,hi,head;
};
struct Point {
  P ray;
  Vec line;
  P uv;
  int axis; // constant coordinate along the line, -1 if rejected
};
struct Grid {
  // Homogeneous map from a calibrated camera ray to lattice coordinates.
  Vec u,v,w;
  P operator()(P p) const {
    Vec r{p.x,p.y,1};
    double z = w.dot(r);
    if (!(z > 1e-8)) return {geo::bad,geo::bad};
    return {u.dot(r)/z,v.dot(r)/z};
  }
};
struct Candidate {
  geo::Rot r;
  double score;
};
struct Camera {
  double fx,fy,cx,cy;
  P pixel(P r) const {return {fx*r.x+cx,fy*r.y+cy};}
  P ray(P p) const {return {(p.x-cx)/fx,(p.y-cy)/fy};}
};
struct Cold {
  Tile blocks[tiles*tiles];
  Raw raw[maxRaw];
  Point points[maxPoints];
  double sorted[maxPoints];
  P spectrum[2][frequencies];
  double power[frequencies];
  double light[38][38];
};

int extract(Cold &,Image,Camera,uint16_t *);
int propose(const Point *,int,Candidate (&)[6]);
bool lock(Cold &,int,int,geo::Rot,Grid &);
} // namespace caracal::xr::cold
