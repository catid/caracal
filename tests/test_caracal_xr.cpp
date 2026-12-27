#include "caracal_xr/codec.hpp"
#include "xr_camera.hpp"
#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>

static bool watching;
static int allocations;
#ifdef CARACAL_WRAP
extern "C" {
void *__real_malloc(size_t);
void *__real_calloc(size_t,size_t);
void *__real_realloc(void *,size_t);
void *__real_aligned_alloc(size_t,size_t);
void *__wrap_malloc(size_t n) {
  allocations += watching;
  return __real_malloc(n);
}
void *__wrap_calloc(size_t m,size_t n) {
  allocations += watching;
  return __real_calloc(m,n);
}
void *__wrap_realloc(void *p,size_t n) {
  allocations += watching;
  return __real_realloc(p,n);
}
void *__wrap_aligned_alloc(size_t a,size_t n) {
  allocations += watching;
  return __real_aligned_alloc(a,n);
}
}
#endif

namespace {
#define REQUIRE(x) do { if (!(x)) { std::fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#x); std::exit(1); } } while (0)

using Detection = caracal_xr_detection_t;
using Config = caracal_xr_config_t;
using Bytes = std::array<uint8_t,16>;
constexpr int width = camera::size;
constexpr int stride = width+7;
constexpr int bits[]{0,15,32,128}, coded[]{0,160,128,240};
constexpr int padded[]{0,18,16,20};

struct Reader {
  Config cfg;
  Bytes id{};
  uint8_t grid[400]{};
  int side, w, h, step;
  std::vector<uint8_t> image, scratch;
  caracal_workspace_t ws;
  Detection hit;
  int count = 0;

  Reader(int print,int cols = width,int rows = width,int pitch = stride):
    w(cols),h(rows),step(pitch),image(pitch*rows,241),
    scratch(caracal_xr_workspace_size(cols,rows)+2,93),
    ws{scratch.data()+1,scratch.size()-2} {
    caracal_xr_config_init(&cfg);
    caracal_xr_detection_init(&hit);
    auto &m = cfg.marker;
    m.print = print;
    m.tenant = 0x12345678;
    m.side_m = .14;
    for (int i = 0; i < (bits[print]+7)/8; ++i)
      id[i] = uint8_t(0x42+53*i);
    if (print == 1) id[1] &= 127;
    cfg.camera.fx = 1400;
    cfg.camera.fy = 1375;
    cfg.camera.cx = (w-1)*.5;
    cfg.camera.cy = (h-1)*.5;
    encode();
  }
  void encode() {
    watching = true;
    auto status = caracal_xr_encode_grid(&cfg.marker,id.data(),grid,sizeof(grid),&side);
    watching = false;
    REQUIRE(status == CARACAL_OK && side == padded[cfg.marker.print]);
  }
  void digital() {
    cfg.camera.fy = cfg.camera.fx;
    REQUIRE(caracal_xr_render_gray(&cfg.marker,id.data(),w,image.data(),step,image.size())==CARACAL_OK);
  }
  void prior() {
    auto &o = cfg.pose_options;
    o.has_prior_pose = 1;
    o.prior_rotation[0] = o.prior_rotation[4] = o.prior_rotation[8] = 1;
    o.prior_translation[2] = cfg.marker.side_m*cfg.camera.fx/((w/side)*(side-2));
  }
  caracal_status_t run() {
    count = -1;
    watching = true;
    auto status = caracal_xr_detect(&cfg,ws,image.data(),w,h,step,&hit,&count);
    watching = false;
    REQUIRE(scratch.front()==93 && scratch.back()==93 && allocations == 0);
    return status;
  }
  void reject(caracal_status_t status) {
    auto copy = hit;
    REQUIRE(run()==status);
    REQUIRE(count == 0 && !std::memcmp(&hit,&copy,sizeof(copy)));
  }
  void check() const {
    int p = cfg.marker.print;
    REQUIRE(hit.abi_version == 1 && hit.struct_size == sizeof(hit));
    REQUIRE(hit.print == unsigned(p) && hit.tenant == cfg.marker.tenant);
    REQUIRE(hit.payload_bits == unsigned(bits[p]));
    REQUIRE(!std::memcmp(id.data(),hit.payload,16));
    REQUIRE(hit.point_count >= 6 && hit.point_count <= 64);
    REQUIRE(hit.tests >= 1 && hit.tests <= 64 && hit.hard_errors <= 4);
    REQUIRE(!hit.reserved[0] && !hit.reserved[1]);
    unsigned count = 0;
    for (int i = 0; i < 240; ++i) {
      count += (hit.visible[i/8]>>(i%8))&1;
      if (i >= coded[p]) REQUIRE(!hit.visible[i/8]);
    }
    REQUIRE(count == hit.visible_cells);
    auto &pose = hit.pose;
    REQUIRE(pose.covariance_valid && pose.matched_markers == 1 && pose.iterations == 2);
    REQUIRE(pose.inliers == int(hit.point_count));
    REQUIRE(pose.pose_ambiguity >= 1 && std::isfinite(pose.pose_ambiguity));
    REQUIRE(pose.reproj_err_px <= .95 && pose.pose.translation[2] > 0);
    for (int i = 0; i < 6; ++i) {
      REQUIRE(pose.pose_cov[7*i]>0);
      for (int j = 0; j < 6; ++j)
        REQUIRE(std::abs(pose.pose_cov[6*i+j]-pose.pose_cov[6*j+i])<1e-12);
    }
    auto *r = pose.pose.rotation;
    double det = r[0]*(r[4]*r[8]-r[5]*r[7])-r[1]*(r[3]*r[8]-r[5]*r[6])+r[2]*(r[3]*r[7]-r[4]*r[6]);
    REQUIRE(std::abs(det-1)<1e-10);
    for (unsigned i = 0; i < hit.point_count; ++i) {
      auto q = hit.points[i];
      REQUIRE(std::abs(q.obj_x) < cfg.marker.side_m/2 && std::abs(q.obj_y)<cfg.marker.side_m/2);
      REQUIRE(q.img_x >= 0 && q.img_x < w && q.img_y >= 0 && q.img_y < h);
    }
  }
  void accept(bool parity = false) {
    cfg.backend = parity ? CARACAL_SCALAR : CARACAL_AUTO;
    REQUIRE(run() == CARACAL_OK && count == 1);
    check();
    if (!parity) return;
    auto reference = hit;
    for (int k = CARACAL_AVX2; k <= CARACAL_WASM_SIMD128; ++k)
      if (caracal_available(k)) {
        cfg.backend = k;
        REQUIRE(run() == CARACAL_OK && count == 1);
        REQUIRE(!std::memcmp(&reference,&hit,sizeof(hit)));
      }
    cfg.backend = CARACAL_AUTO;
  }
};

void contract() {
  caracal_xr_print_init(nullptr);
  caracal_xr_config_init(nullptr);
  caracal_xr_detection_init(nullptr);
  for (int d : {INT_MIN,-1,0,1,31,16385,INT_MAX}) {
    REQUIRE(!caracal_xr_workspace_size(d,width));
    REQUIRE(!caracal_xr_workspace_size(width,d));
  }
  REQUIRE(caracal_xr_workspace_size(32,32)>0);
  REQUIRE(caracal_xr_workspace_size(16384,16384)>0);
  Reader t(1);
  auto &m = t.cfg.marker;
  REQUIRE(t.cfg.abi_version == 1 && m.abi_version == 1 && m.struct_size == sizeof(m));
  REQUIRE(t.cfg.struct_size == sizeof(Config) && !t.cfg.reserved && !t.cfg.backend);
  REQUIRE(m.key_mode == CARACAL_XR_PUBLIC && !m.reserved);
  auto invalid = CARACAL_INVALID_ARGUMENT;
  auto abi = CARACAL_ABI_MISMATCH;
  t.hit.payload[9] = 86;
  for (auto *v : {&t.cfg.abi_version,&t.cfg.struct_size,&m.abi_version,&m.struct_size,
                  &t.cfg.camera.abi_version,&t.cfg.camera.struct_size,&t.hit.abi_version,&t.hit.struct_size}) {
    ++*v; t.reject(abi); --*v;
  }
  for (auto *v : {&m.reserved,&t.cfg.reserved,&t.cfg.camera.reserved}) {
    *v = 1; t.reject(invalid); *v = 0;
  }
  for (auto &v : t.hit.reserved) {v = 1; t.reject(invalid); v = 0;}
  for (auto v : {0u,4u,UINT32_MAX}) {
    m.print = v; t.reject(invalid);
    m.print = 1;
    m.key_mode = v; t.reject(invalid);
    m.key_mode = CARACAL_XR_PUBLIC;
  }
  for (double x : {-1.,0.,1e8,std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::quiet_NaN()}) {
    m.side_m = x;
    t.reject(invalid);
  }
  m.side_m = .14;
  t.cfg.camera.fx = 0; t.reject(invalid); t.cfg.camera.fx = 1400;
  t.cfg.pose_options.has_prior_pose = 1; t.reject(invalid);
  t.cfg.pose_options = {};
  t.cfg.pose_options.image_height = -1; t.reject(invalid);
  t.cfg.pose_options = {};
  t.cfg.pose_options.readout_time_s = -.1; t.reject(invalid);
  t.cfg.pose_options = {};
  t.cfg.backend = 6; t.reject(invalid);
  for (int i = 1; i <= 5; ++i)
    if (!caracal_available(i)) {t.cfg.backend=i; t.reject(CARACAL_UNSUPPORTED_BACKEND);}
  t.cfg.backend = 0;
  t.step = INT_MAX; t.reject(invalid); t.step = width-1; t.reject(invalid); t.step = stride;
  --t.ws.bytes;
  t.reject(CARACAL_BUFFER_TOO_SMALL);
  ++t.ws.bytes;
  for (int k = 0; k <= 6; ++k) {
    int count = 5;
    REQUIRE(caracal_xr_detect(k==0 ? nullptr : &t.cfg,
        k==1 ? caracal_workspace_t{} : k==5 ? caracal_workspace_t{t.image.data(),t.ws.bytes} :
        k==6 ? caracal_workspace_t{t.ws.data,SIZE_MAX} : t.ws,
        k==2 ? nullptr : t.image.data(),width,width,stride,
        k==3 ? nullptr : &t.hit,k==4 ? nullptr : &count) == invalid);
  }
  t.reject(CARACAL_OK);
  int n = -1;
  auto grid = [&](const caracal_xr_print_t *p) {
    return caracal_xr_encode_grid(p,t.id.data(),nullptr,0,&n);
  };
  REQUIRE(grid(nullptr)==invalid);
  ++m.struct_size; REQUIRE(grid(&m)==abi); --m.struct_size;
  ++m.reserved; REQUIRE(grid(&m)==invalid); --m.reserved;
  ++m.key[3]; REQUIRE(grid(&m)==invalid); t.reject(invalid); --m.key[3];
  m.key_mode = CARACAL_XR_SECRET;
  REQUIRE(grid(&m)==invalid); t.reject(invalid);
  std::memcpy(m.key,"CARACAL_XR_PUB1!",16);
  REQUIRE(grid(&m)==invalid); t.reject(invalid);
  m.key[4] ^= 13;
  REQUIRE(grid(&m)==CARACAL_OK && n==18);
  t.id[1] |= 128;
  REQUIRE(grid(&m)==invalid);
  t.id[1] &= 127;
  t.id[15] = 1;
  REQUIRE(grid(&m)==invalid);
  REQUIRE(caracal_xr_encode_grid(&m,nullptr,nullptr,0,&n)==invalid);
  REQUIRE(caracal_xr_encode_grid(&m,t.id.data(),nullptr,0,nullptr)==invalid);
  REQUIRE(caracal_xr_render_gray(nullptr,nullptr,0,nullptr,0,0)==invalid);
  REQUIRE(caracal_xr_render_svg(nullptr,nullptr,nullptr,0,nullptr)==invalid);
}

void knownGrids() {
  // Packed row-major grids, low bit first. Independent register-order
  // encoder and SipHash vectors, tenant 0, public zero and secret 42.
  constexpr const char *expected[][2]{
    {"4c586a62965560a6b03b1a19ee888547b6e9645a62990649a51aa0d8b41a95085a852aa80000",
     "c2d06e2a144562d63052c6516a8b8561a570f854265517488600d09416165d1b49a7a0a80000"},
    {"7ffe58d255ea70127232435e5aae4b5e7b6a4922463e6f3e73727ffe0000",
     "7ffe515259a272de723e651e6bfe593e4b626aa2573e7aa67f227ffe0000"},
    {"7fffe587527449e754825ac1a5a982692726888a4e39245d467d23e7d35a7b396759fe5b7c67a33a6fd367fffe00000",
     "7fffe787b26548e7540e56c1a7b96a6bcf26a49a4eb12454467c29e64b5a7b7967d0fe5b6e6663aa6ed567fffe00000"}};
  for (int p = 1; p <= 3; ++p)
    for (int secret = 0; secret <= 1; ++secret) {
      Reader t(p);
      t.cfg.marker.tenant = 0;
      t.id = {};
      if (secret) {
        t.id[0] = 42;
        t.cfg.marker.key_mode = CARACAL_XR_SECRET;
        for (int i = 0; i < 16; ++i) t.cfg.marker.key[i] = uint8_t(i);
      }
      t.encode();
      auto *s = expected[p-1][secret];
      int len = int(std::strlen(s));
      for (int i = 0; i < t.side*t.side; ++i) {
        int j = len-1-i/4;
        int v = j<0 ? 0 : s[j]<='9' ? s[j]-'0' : s[j]-'a'+10;
        REQUIRE(t.grid[i] == ((v>>(i%4))&1));
      }
    }
}

// Independently rasterize the unit-grid path at cell centers.
void svg(const Reader &t) {
  auto m = t.cfg.marker;
  auto *id = t.id.data();
  size_t size = 0;
  REQUIRE(caracal_xr_render_svg(&m,id,nullptr,1,&size)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_svg(&m,id,nullptr,0,nullptr)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_svg(&m,id,nullptr,0,&size)==CARACAL_OK && size>100);
  std::vector<char> buf(size+1,'?');
  size_t n = 0;
  REQUIRE(caracal_xr_render_svg(&m,id,buf.data(),size-1,&n)==CARACAL_BUFFER_TOO_SMALL && n==size);
  REQUIRE(std::all_of(buf.begin(),buf.end(),[](char c){return c=='?';}));
  watching = true;
  auto status = caracal_xr_render_svg(&m,id,buf.data(),size,&n);
  watching = false;
  REQUIRE(status==CARACAL_OK && size==n && buf[size]=='?' && buf[size-1]==0);
  char *mm = std::strstr(buf.data(),"width='");
  REQUIRE(mm && std::abs(std::strtod(mm+7,nullptr)-m.side_m*1000*t.side/(t.side-2))<=.00000051);
  char *q = std::strstr(buf.data()," d='");
  REQUIRE(q);
  q += 4;
  uint8_t ink[400]{};
  auto number = [&](){
    REQUIRE(*q>='0' && *q<='9');
    int k = 0;
    do {k = 10*k+*q++-'0';} while (*q>='0' && *q<='9');
    return k;
  };
  while (*q=='M') {
    ++q;
    int x = number();
    REQUIRE(*q++==' ');
    int y = number();
    REQUIRE(*q++=='H');
    int end = number();
    REQUIRE(*q++=='V' && number()==y+1 && *q++=='H' && number()==x && *q++=='Z');
    REQUIRE(x>=1 && x<end && end<t.side && y>=1 && y<t.side-1);
    for (; x<end; ++x) ink[t.side*y+x] = 1;
  }
  REQUIRE(std::strstr(q,"</svg>"));
  REQUIRE(!std::memcmp(t.grid,ink,t.side*t.side));
}

void printAndRead(int p,int pitch,bool secret) {
  int w = padded[p]*pitch;
  Reader t(p,w,w,w+13);
  auto &m = t.cfg.marker;
  if (secret) {
    m.key_mode = CARACAL_XR_SECRET;
    for (int i = 0; i < 16; ++i) m.key[i] = uint8_t(i+1);
  }
  t.encode();
  auto *id = t.id.data(), *im = t.image.data();
  int n = 0;
  REQUIRE(caracal_xr_encode_grid(&m,id,nullptr,0,&n)==CARACAL_OK && n==t.side);
  REQUIRE(caracal_xr_encode_grid(&m,id,nullptr,1,&n)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_encode_grid(&m,id,im,n*n-1,&n)==CARACAL_BUFFER_TOO_SMALL);
  size_t need = (w-1)*t.step+w;
  REQUIRE(caracal_xr_render_gray(&m,id,w,im,t.step,need-1)==CARACAL_BUFFER_TOO_SMALL);
  REQUIRE(caracal_xr_render_gray(&m,id,w-1,im,t.step,need)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_gray(&m,id,11*n,im,t.step,need)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_gray(&m,id,w,im,w-1,need)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_gray(&m,id,w,im,INT_MAX,SIZE_MAX)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(caracal_xr_render_gray(&m,id,w,nullptr,t.step,need)==CARACAL_INVALID_ARGUMENT);
  REQUIRE(std::all_of(t.image.begin(),t.image.end(),[](uint8_t x){return x==241;}));
  svg(t);
  t.cfg.camera.fy = t.cfg.camera.fx;
  watching = true;
  auto status = caracal_xr_render_gray(&m,id,w,im,t.step,need);
  watching = false;
  REQUIRE(status==CARACAL_OK);
  for (int y = 0; y < w; ++y)
    for (int x = 0; x < t.step; ++x) {
      int v = x>=w ? 241 : t.grid[y/pitch*n+x/pitch] ? 0 : 255;
      REQUIRE(im[y*t.step+x]==v);
    }
  t.accept(true);
  REQUIRE(t.hit.visible_cells==unsigned(coded[p]) && t.hit.hard_errors==0);
  t.prior();
  REQUIRE(std::abs(t.hit.pose.pose.translation[2]-t.cfg.pose_options.prior_translation[2])<.001);
  t.accept(true);
  for (int i = 0; i < 4; ++i) {
    double a = pitch-.5, b = w-pitch-.5;
    REQUIRE(std::abs(t.hit.corners[2*i]-((i==0||i==3)?a:b))<.001);
    REQUIRE(std::abs(t.hit.corners[2*i+1]-(i<2?a:b))<.001);
  }
  ++m.tenant; t.reject(CARACAL_OK); --m.tenant;
  if (secret) {m.key[3]^=1; t.reject(CARACAL_OK); m.key[3]^=1;}
  // A camera prior cannot authorize a blank image or a reflection.
  for (int y = 0; y < w; ++y)
    std::reverse(im+y*t.step,im+y*t.step+w);
  t.reject(CARACAL_OK);
  std::fill(t.image.begin(),t.image.end(),0);
  t.reject(CARACAL_OK);
}

void damaged(int type) {
  using namespace caracal::xr;
  constexpr int pitch = 16;
  int w = padded[type]*pitch;
  Reader t(type,w,w,w);
  t.digital();
  t.prior();
  const auto &p = profile(type);
  for (int i = 0; i < 5; ++i) {
    int j = p.place[type==3 ? 239-i : i];
    int x = (j%p.n+1+p.framed())*pitch;
    int y = (j/p.n+1+p.framed())*pitch;
    for (int a = 0; a < pitch; ++a)
      for (int b = 0; b < pitch; ++b)
        t.image[(y+a)*w+x+b] ^= 255;
    if (i==4) t.reject(CARACAL_OK);
    else {
      t.accept(true);
      REQUIRE(t.hit.hard_errors==unsigned(i+1));
    }
  }
  if (p.framed()) {
    t.digital();
    for (int y = 0; y < w; ++y)
      for (int x = 0; x < w; ++x)
        if (std::min({x,y,w-1-x,w-1-y}) < 2*pitch)
          t.image[y*w+x] = 255;
    t.reject(CARACAL_OK);
  }
}

// Exchange public test vectors, including the full C99 output, with V8.
// These structs have no native pointers. Run on little-endian hosts.
void parityFile(const char *path) {
  FILE *file = std::fopen(path,"wb");
  REQUIRE(file);
  auto record = [&](Reader &t) {
    t.accept(true);
    REQUIRE(std::fwrite(&t.w,sizeof(t.w),1,file)==1);
    REQUIRE(std::fwrite(&t.cfg,sizeof(Config),1,file)==1);
    REQUIRE(std::fwrite(t.image.data(),t.w*t.w,1,file)==1);
    REQUIRE(std::fwrite(&t.hit,sizeof(Detection),1,file)==1);
  };
  for (int type = 1; type <= 3; ++type) {
    int w = padded[type]*24;
    Reader t(type,w,w,w);
    t.digital();
    for (bool cover : {false,true}) {
      if (cover) {
        int end = type==1 ? 24*10 : 24*6;
        for (int y = 0; y < w; ++y)
          std::fill_n(t.image.data()+y*w,end,uint8_t(98));
      }
      t.cfg.pose_options = {};
      record(t);
      t.prior();
      record(t);
    }
    Reader noisy(type,width,width,width);
    camera::Scene scene({55,camera::Plane,.25,2.4},4721+type);
    scene.render(noisy.cfg,noisy.grid,noisy.side,noisy.image.data(),width);
    record(noisy);
    // Use the same estimate at both ends of the wire. The trig library
    // used to create the synthetic truth can differ across host systems.
    auto &prior = noisy.cfg.pose_options;
    prior.has_prior_pose = 1;
    std::copy_n(noisy.hit.pose.pose.rotation,9,prior.prior_rotation);
    std::copy_n(noisy.hit.pose.pose.translation,3,prior.prior_translation);
    prior.prior_translation[0] += .0002;
    prior.prior_translation[2] += .0003;
    record(noisy);
  }
  REQUIRE(!std::fclose(file));
}

void wrongChecks(int type) {
  using namespace caracal::xr;
  constexpr int pitch = 12;
  int w = padded[type]*pitch;
  Reader t(type,w,w,w);
  t.digital();
  t.prior();
  const auto &p = profile(type);
  auto m = Check(t.cfg.marker).pack(t.id.data());
  // CTB2 complements the other 39 input bits on a logical typo.
  // Also test errors introduced after labeling. UUID uses CTB1.
  int changes = type==3 ? 40 : 80;
  for (int j = 0; j < changes; ++j) {
    auto wrong = m;
    if (j < 40 && type!=3)
      for (int b = p.payload; b < p.k(); ++b) wrong.toggle(b);
    wrong.toggle(p.payload+j%40);
    uint8_t active[256];
    activeGrid(p,encode(p,wrong),active);
    int pad = pitch*(1+p.framed());
    for (int y = 0; y < p.n*pitch; ++y)
      for (int x = 0; x < p.n*pitch; ++x)
        t.image[(y+pad)*w+x+pad] = active[y/pitch*p.n+x/pitch] ? 0 : 255;
    t.reject(CARACAL_OK);
  }
}

struct Sweep {
  unsigned cases = 0, successes[2]{};
  double maxMm = 0, maxAngle = 0;
  void run(Reader &t,camera::Exposure e,unsigned seed,bool parity = false) {
    camera::Scene scene(e,seed);
    auto &cfg = t.cfg;
    auto &m = cfg.marker;
    cfg.pose_options.has_prior_pose = 0;
    for (int i = 0; i < (bits[m.print]+7)/8; ++i)
      t.id[i] = uint8_t(scene.random()*256);
    if (m.print==1) t.id[1] &= 127;
    t.encode();
    scene.render(cfg,t.grid,t.side,t.image.data(),t.step);
    for (int i = 0; i < 2; ++i) {
      if (i) scene.prior(cfg.pose_options);
      REQUIRE(t.run()==CARACAL_OK);
      double mm = scene.mm(t.hit.pose.pose), angle = scene.angle(t.hit.pose.pose);
      if (t.count!=1 || mm >= (e.shape==camera::Four ? 1. : 2.) || angle >= 1) {
        std::fprintf(stderr,"XR print=%u seed=%u tilt=%g shape=%d area=%g gamma=%g blur=%g motion=%d prior=%d count=%d mm=%.4f deg=%.4f\n",
             m.print,seed,e.tilt,e.shape,e.fraction,e.gamma,e.sigma,e.motion,i,t.count,mm,angle);
        continue;
      }
      ++successes[i];
      maxMm = std::max(maxMm,mm);
      maxAngle = std::max(maxAngle,angle);
      t.check();
      if (parity) t.accept(true);
      if (e.shape == camera::Four) REQUIRE(t.hit.extrapolated_mask==15);
      if (!cfg.camera.model && !cfg.pose_options.readout_time_s) {
        double r = .5*m.side_m;
        for (int j = 0; j < 4; ++j) {
          auto p = scene.t+scene.a*((j==0||j==3)?-r:r)+scene.b*(j<2?-r:r);
          double u = cfg.camera.fx*p.x/p.z+cfg.camera.cx;
          double v = cfg.camera.fy*p.y/p.z+cfg.camera.cy;
          REQUIRE(std::hypot(u-t.hit.corners[2*j],v-t.hit.corners[2*j+1]) < 2.);
        }
      }
    }
    ++cases;
  }
  void report(int p) {
    std::printf("XR %d camera cold %u/%u tracked %u/%u worst %.4f mm %.4f deg\n",
                p,successes[0],cases,successes[1],cases,maxMm,maxAngle);
    REQUIRE(successes[0] == cases && successes[1] == cases);
  }
};

void cameras(int p) {
  using namespace camera;
  Reader t(p);
  Sweep sweep;
  uint32_t seed = 92157+933947*p;
  auto test = [&](Exposure e,bool parity = false) {
    seed = seed*1664525u+1013904223u;
    sweep.run(t,e,seed,parity);
  };
  for (double tilt : {0.,15.,30.,45.,60.,70.,75.}) test({tilt},tilt==75);
  for (double tilt : {50.,75.}) {
    test({tilt,Clear,0,1,2});
    test({tilt,Clear,0,1,.8,5});
  }
  for (double g : {1.,2.,2.2,2.4}) {
    test({50,Plane,.25,g});
    if (g != 1) test({50,Plane,.25,1/g});
  }
  for (double area : {.50,.55,.33,.25}) {
    if (!(p==1 ? area>=.5 : p==2 ? area==.33 : area==.25)) continue;
    for (Shape shape : {Plane,Corner,Disk,Fingers}) {
      test({45,shape,area},true);
      test({50,shape,area,1,.8,0,128});
    }
    for (double angle : {.26,1.57,2.41,3.04,4.29,5.34})
      test({45,Plane,area,1,.8,0,92,angle});
    for (double shade : {30.,190.})
      test({48,Plane,area,1,.8,0,shade});
  }
  if (p==1) {
    for (double tilt : {0.,45.,60.,70.})
      for (double gamma : {1.,2.4,1/2.4}) test({tilt,Four,.38,gamma},gamma==1);
    test({45,Clear,0,1,.8,0,92,0,true});
  }
  for (auto model : {CARACAL_BROWN_CONRADY,CARACAL_KANNALA_BRANDT}) {
    t.cfg.camera.model = model;
    t.cfg.camera.k1 = -.22;
    test({48,Plane,.20});
  }
  t.cfg.camera.model = CARACAL_PINHOLE;
  auto &o = t.cfg.pose_options;
  o.readout_time_s = .007;
  o.image_height = width;
  o.ang_vel_rad_s[1] = .25;
  o.lin_vel_m_s[0] = .08;
  test({41});
  sweep.report(p);
}

void negatives(int p) {
  Reader t(p);
  uint32_t rnd = 788655;
  for (int k = 0; k < 14; ++k) {
    for (int y = 0; y < width; ++y)
      for (int x = 0; x < width; ++x) {
        rnd = rnd*1664525u+1013904223u;
        int value = int(rnd >> 24);
        if (k<2) value = k*255;
        else if (k==2) value = x*255/width;
        else if (k<10) value = ((x/(k*3)+y/(k*3))&1)*255;
        else if (k==10) value = ((x+y)%24 < 12)*255;
        t.image[y*t.step+x] = uint8_t(value);
      }
    t.reject(CARACAL_OK);
  }
}

void corpus(const char *file) {
  FILE *input = std::fopen(file,"rb");
  REQUIRE(input);
  Reader t(1,width,width,width);
  int frames = 0;
  for (;;) {
    size_t n = std::fread(t.image.data(),1,t.image.size(),input);
    if (!n) break;
    REQUIRE(n == t.image.size());
    for (int p = 1; p <= 3; ++p) {
      t.cfg.marker.print = p;
      t.reject(CARACAL_OK);
    }
    ++frames;
  }
  REQUIRE(std::feof(input) && !std::ferror(input) && frames);
  std::fclose(input);
  std::printf("XR natural clutter 0/%d across three profiles\n",frames*3);
}
} // namespace

int main(int argc,char **argv) {
  if (argc==3 && !std::strcmp(argv[1],"--corpus")) {
    corpus(argv[2]);
    return 0;
  }
  if (argc==3 && !std::strcmp(argv[1],"--parity")) {
    parityFile(argv[2]);
    return 0;
  }
  contract();
  knownGrids();
  for (int p = 1; p <= 3; ++p) {
    printAndRead(p,12,false);
    printAndRead(p,23,true);
    printAndRead(p,48,false);
    damaged(p);
    wrongChecks(p);
    negatives(p);
    cameras(p);
  }
  REQUIRE(allocations == 0);
  std::puts("XR contracts, prints, 200 check-field negatives, camera sweeps and backend parity passed");
}
