// This translation unit is linked only into the native benchmark and a
// separate WASM test module. Both call the same production object files.
#include "caracal_xr/codec.hpp"
#include <cstring>
#include <new>

namespace {
using namespace caracal::xr;
constexpr int width = 640, pitch = 24;
struct alignas(64) Fixture {
  Decoder decoder;
  caracal_xr_config_t cfg;
  caracal_xr_detection_t hit;
  int8_t q[32][240];
  uint8_t id[32][16];
  uint8_t image[width*width];
};
} // namespace

extern "C" size_t xr_bench_bytes() {
  return sizeof(Fixture)+caracal_xr_workspace_size(width,width);
}

extern "C" int xr_bench_prepare(void *data, int print, int backend, int covered) {
  auto &s = *new (data) Fixture;
  auto &c = s.cfg;
  caracal_xr_config_init(&c);
  caracal_xr_detection_init(&s.hit);
  c.marker.print = print;
  c.marker.side_m = .14;
  c.marker.tenant = 1033;
  c.backend = backend;
  c.camera.fx = c.camera.fy = 1400;
  c.camera.cx = c.camera.cy = (width-1)*.5;
  const auto &p = profile(print);
  auto &o = c.pose_options;
  o.has_prior_pose = 1;
  o.prior_rotation[0] = o.prior_rotation[4] = o.prior_rotation[8] = 1;
  o.prior_translation[2] = .14*1400/(pitch*p.measured());
  int columns = !covered ? 0 : print == 1 ? 9 : 4;
  for (int j = 0; j < 32; ++j) {
    auto *id = s.id[j];
    std::memset(id,0,16);
    for (int i = 0; i < (p.payload+7)/8; ++i)
      id[i] = uint8_t(41*i+17*j+42);
    if (p.payload == 15) id[1] &= 127;
    uint8_t grid[400];
    int n;
    if (caracal_xr_encode_grid(&c.marker,id,grid,sizeof(grid),&n)) return 0;
    for (int i = 0; i < p.coded; ++i) {
      int x = p.place[i]%p.n, y = p.place[i]/p.n;
      int pad = 1+p.framed();
      s.q[j][i] = x < columns ? 0 : grid[(y+pad)*n+x+pad] ? 63 : -63;
    }
  }
  int side = pitch*p.padded(), margin = (width-side)/2;
  std::memset(s.image,255,sizeof(s.image));
  int offset = margin*(width+1);
  if (caracal_xr_render_gray(&c.marker,s.id[0],side,s.image+offset,width,sizeof(s.image)-offset))
    return 0;
  if (covered)
    for (int y = 0; y < width; ++y)
      std::memset(s.image+width*y,111,margin+pitch*(1+p.framed()+columns));
  return 1;
}

// A batch uses one prepared tenant and cycles through 32 distinct
// messages. Timings include channel preparation, FEC and final checks.
extern "C" int xr_bench_decode(void *data,int calls) {
  auto &s = *static_cast<Fixture *>(data);
  auto &p = profile(s.cfg.marker.print);
  Check check(s.cfg.marker);
  const auto &ops = kernels(caracal_active_backend(s.cfg.backend));
  int tests = 0;
  for (int i = 0; i < calls; ++i) {
    Budget budget;
    Result out;
    if (!decode(p,check,ops,s.q[i&31],s.decoder,budget,out) ||
        uint8_t(out.message.w[0]) != s.id[i&31][0] || out.errors)
      return 0;
    tests += budget.used;
  }
  return tests;
}

extern "C" int xr_bench_track(void *data,int calls) {
  auto &s = *static_cast<Fixture *>(data);
  caracal_workspace_t ws{static_cast<uint8_t *>(data)+sizeof(Fixture),
                         caracal_xr_workspace_size(width,width)};
  int tests = 0;
  for (int i = 0; i < calls; ++i) {
    int count;
    if (caracal_xr_detect(&s.cfg,ws,s.image,width,width,width,&s.hit,&count) ||
        count!=1 || std::memcmp(s.hit.payload,s.id[0],16) || s.hit.hard_errors)
      return 0;
    tests += int(s.hit.tests);
  }
  return tests;
}

#ifndef __wasm__
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>
int main() {
  using Clock = std::chrono::steady_clock;
  std::vector<uint8_t> bytes(xr_bench_bytes()+63);
  void *data = reinterpret_cast<void *>((uintptr_t(bytes.data())+63)&~uintptr_t(63));
  std::puts("backend,print,mask,operation,calls_per_batch,checks_per_call,p10_us,median_us,p95_us");
  for (int backend = 1; backend <= 5; ++backend) {
    if (!caracal_available(backend)) continue;
    for (int print = 1; print <= 3; ++print)
      for (int covered = 0; covered <= 1; ++covered) {
        if (!xr_bench_prepare(data,print,backend,covered)) std::abort();
        for (auto fn : {xr_bench_decode,xr_bench_track}) {
          bool track = fn==xr_bench_track;
          int n = track ? 32 : print==3 ? 64 : 1024;
          double batch[31];
          int tests = fn(data,n);
          if (tests<=0) std::abort();
          for (double &t : batch) {
            auto begin = Clock::now();
            if (fn(data,n)!=tests) std::abort();
            t = std::chrono::duration<double,std::micro>(Clock::now()-begin).count()/n;
          }
          std::sort(batch,batch+31);
          std::printf("%s,%d,%d,%s,%d,%.3f,%.4f,%.4f,%.4f\n",
                      caracal_backend_name(backend),print,covered,track?"track":"decode",
                      n,double(tests)/n,batch[3],batch[15],batch[29]);
        }
      }
  }
}
#endif
