// The detector scratch is serially reused. Only a successful association
// promotes a candidate into a persistent slot.
namespace caracal::video {
namespace {
using data::math::absd;
using data::math::clampi;
struct Box {
  double x, y, r;
};
static Box bounds(const double *c) {
  double l = c[0], r = l, t = c[1], b = t;
  for (int i = 2; i < 8; i += 2) {
    if (c[i] < l)
      l = c[i];
    if (c[i] > r)
      r = c[i];
    if (c[i + 1] < t)
      t = c[i + 1];
    if (c[i + 1] > b)
      b = c[i + 1];
  }
  return {0.5 * (l + r), 0.5 * (t + b), 0.25 * (r - l + b - t)};
}
static double cost(Box a, Box b) {
  if (a.r < b.r * .45 || b.r < a.r * .45)
    return 10;
  double dx = absd(a.x - b.x), dy = absd(a.y - b.y), s = a.r + b.r;
  double d = (dx * dx + dy * dy) / (s * s);
  if (d > .35)
    return 10;
  double side = 2 * (a.r < b.r ? a.r : b.r);
  double common = (s - dx < side ? s - dx : side) * (s - dy < side ? s - dy : side);
  return d + 1 - common / (4 * (a.r * a.r + b.r * b.r) - common);
}
struct Slot {
  uint32_t id, age, misses;
  bool seen, delivered, pose_valid;
  Box box;
  double vx, vy;
  caracal_transform_t pose;
  int marker;
  uint8_t payload[64];
  uint32_t bytes;
  Box predicted() const { return {box.x + vx * (misses + 1), box.y + vy * (misses + 1), box.r}; }
};
struct Empty {};
struct DataState : Slot {
  data::video::History history;
};
struct Shared {
  uint8_t *pixels, *map;
  int *queue;
  Box boxes[128];
  int n;
  caracal_workspace_t work;
  size_t bytes;
  int width, height;
  uint32_t limit, serial;

  // Connected dark cells generate independent search windows. The finder
  // still tests borders, pilots and full marker geometry in each window.
  void propose(const caracal_image_t &im, bool lattice = false) {
    n = 0;
    const int cols = width / 4, rows = height / 4, cells = cols * rows;
    for (int y = 0; y < rows; y++) {
      const uint8_t *p = im.data + 4 * y * im.stride_bytes;
      for (int x = 0; x < cols; x++, p += 4)
        map[y * cols + x] = (p[0] < 128 || p[2] < 128 || p[2 * im.stride_bytes] < 128 ||
                             p[2 * im.stride_bytes + 2] < 128);
    }
    if (lattice) {
      // An anchor has no solid outer ring. Join nearby cells across
      // single-cell holes before taking connected components.
      for (int pass = 0; pass < 2; pass++) {
        for (int y = 0; y < rows; y++)
          for (int x = 0; x < cols; x++) {
            int i = y * cols + x;
            queue[i] = map[i] || (x && map[i - 1]) || (x + 1 < cols && map[i + 1]);
          }
        for (int i = 0; i < cells; i++)
          map[i] =
              queue[i] || (i >= cols && queue[i - cols]) || (i + cols < cells && queue[i + cols]);
      }
    }
    for (int i = 0; i < cells; i++) {
      if (!map[i])
        continue;
      int l = cols, r = 0, t = rows, b = 0, end = 1;
      queue[0] = i;
      map[i] = 0;
      for (int j = 0; j < end; j++) {
        int z = queue[j], x = z % cols, y = z / cols;
        if (x < l)
          l = x;
        if (x > r)
          r = x;
        if (y < t)
          t = y;
        if (y > b)
          b = y;
        auto add = [&](int k) {
          if (map[k]) {
            map[k] = 0;
            queue[end++] = k;
          }
        };
        if (x)
          add(z - 1);
        if (x + 1 < cols)
          add(z + 1);
        if (y)
          add(z - cols);
        if (y + 1 < rows)
          add(z + cols);
      }
      int w = r - l + 1, h = b - t + 1;
      if (w < 7 || h < 7 || w > 3 * h || h > 3 * w || end < 2 * (w + h) - 5)
        continue;
      if (l == 0 && t == 0 && r == cols - 1 && b == rows - 1)
        continue;
      Box box{2. * (l + r + 1), 2. * (t + b + 1), double(w + h)};
      int pos = n;
      while (pos && boxes[pos - 1].r < box.r) {
        if (pos < 128)
          boxes[pos] = boxes[pos - 1];
        --pos;
      }
      if (pos < 128)
        boxes[pos] = box;
      if (n < 128)
        ++n;
    }
  }
};

template <class Config, class Result, class Track, class Scratch> struct Pool : Shared {
  Config cfg;
  Track *slots;
  Result *results;
  Scratch scratch;
  bool covered(Box b) const {
    for (unsigned i = 0; i < limit; i++)
      if (slots[i].seen && cost(b, slots[i].box) < 1.1)
        return true;
    return false;
  }
  int match(Box b, int marker = -1, const uint8_t *payload = nullptr) const {
    double best = 2;
    int at = -1;
    for (unsigned i = 0; i < limit; i++) {
      const auto &t = slots[i];
      if (!t.id || t.seen || (marker >= 0 && marker != t.marker) ||
          (payload && memcmp(payload, t.payload, 16)))
        continue;
      double score = cost(t.predicted(), b);
      if (score < best) {
        best = score;
        at = int(i);
      }
    }
    return at;
  }
  int spare() const {
    int at = -1;
    for (unsigned i = 0; i < limit; i++) {
      if (!slots[i].id)
        return int(i);
      if (!slots[i].seen && (at < 0 || slots[i].misses > slots[at].misses))
        at = int(i);
    }
    return at;
  }
  void assign(int i, Box b, bool fresh) {
    auto &s = slots[i];
    if (fresh) {
      new (&s) Track{};
      for (;;) {
        if (!++serial)
          ++serial;
        unsigned j = 0;
        while (j < limit && slots[j].id != serial)
          ++j;
        if (j == limit)
          break;
      }
      s.id = serial;
      s.age = 1;
    } else {
      s.vx = (b.x - s.box.x) / (s.misses + 1);
      s.vy = (b.y - s.box.y) / (s.misses + 1);
    }
    s.box = b;
    s.seen = true;
    s.misses = 0;
  }
  void deliver(int i) {
    auto &t = slots[i];
    results[i].track_id = t.id;
    results[i].age_frames = t.age;
    t.delivered = true;
  }
  void clear() {
    for (unsigned i = 0; i < limit; i++)
      new (slots + i) Track{};
    width = height = 0;
  }
  static size_t size(const Config *c, size_t scratch_bytes) {
    if (!c || !scratch_bytes || c->max_width < 64 || c->max_height < 64 || c->max_width > 16384 ||
        c->max_height > 16384 || !c->max_tracks || c->max_tracks > 64 ||
        c->max_missed_frames > 65535)
      return 0;
    uint64_t pixels = uint64_t(c->max_width) * c->max_height;
    uint64_t bytes = sizeof(Pool) + 256ull + c->max_tracks * (sizeof(Track) + sizeof(Result)) +
                     pixels + 5 * (pixels / 16) + scratch_bytes;
    return bytes > PTRDIFF_MAX ? 0 : size_t(bytes);
  }
  void layout(const Config &c, size_t capacity) {
    bytes = capacity;
    cfg = c;
    limit = c.max_tracks;
    serial = 0;
    auto base = reinterpret_cast<uint8_t *>(this);
    size_t used = sizeof(Pool);
    auto take = [&](size_t n) {
      used = (used + 63) & ~size_t(63);
      used += n;
      return base + used - n;
    };
    slots = new (take(limit * sizeof(Track))) Track[limit];
    results = new (take(limit * sizeof(Result))) Result[limit];
    size_t frame = size_t(c.max_width) * c.max_height;
    queue = reinterpret_cast<int *>(take((frame / 16) * sizeof(int)));
    pixels = take(frame + frame / 16);
    map = pixels + frame;
    work = {base + used, bytes - used};
    clear();
  }
  template <class Run>
  caracal_status_t push(const caracal_image_t *im, const caracal_frame_meta_t *meta, Result *out,
                        int cap, int *count, Run run) {
    if (!im || !count || cap < 0 || cap > 65536 || (cap && !out) || im->width < 64 ||
        im->height < 64 || im->width > cfg.max_width || im->height > cfg.max_height ||
        !valid_view(*im, {this, bytes}, {out, size_t(cap) * sizeof(Result)},
                    {count, sizeof(*count)}, {meta, meta ? sizeof(*meta) : 0}))
      return CARACAL_INVALID_ARGUMENT;
    auto detector = cfg.detector;
    if (meta) {
      if (meta->reserved || meta->flags > 1 || meta->has_camera > 1 || meta->has_pose_options > 1)
        return CARACAL_INVALID_ARGUMENT;
      if (meta->has_camera)
        detector.camera = meta->camera;
      if (meta->has_pose_options)
        detector.pose_options = meta->pose_options;
    }
    auto &opt = detector.pose_options;
    opt.image_height = im->height;
    if (!geo::camera(detector.camera) || !geo::options(opt))
      return CARACAL_INVALID_ARGUMENT;
    *count = 0;
    if (width != im->width || height != im->height || (meta && meta->flags))
      clear();
    width = im->width;
    height = im->height;
    for (unsigned i = 0; i < limit; i++) {
      auto &s = slots[i];
      s.seen = s.delivered = false;
      if (s.id && s.age < UINT32_MAX)
        ++s.age;
    }
    auto status = run(*this, detector, *im);
    if (status != CARACAL_OK)
      return status;
    for (unsigned i = 0; i < limit; i++) {
      auto &s = slots[i];
      if (s.id && !s.seen) {
        if constexpr (requires { s.history; })
          new (&s.history) data::video::History{};
        if (++s.misses > cfg.max_missed_frames)
          s.id = 0;
      }
      if (s.delivered && *count < cap)
        out[(*count)++] = results[i];
    }
    return CARACAL_OK;
  }
};
using Position = Pool<caracal_video_config_t, caracal_detection_t, Slot, Empty>;
using Anchors = Pool<caracal_xr_video_config_t, caracal_xr_video_detection_t, Slot, Empty>;
using Tags = Pool<caracal_data_video_config_t, caracal_data_video_detection_t, DataState,
                  data::video::Receiver>;

static void seed(caracal_pose_options_t &opt, const Slot &s) {
  if (!s.pose_valid)
    return;
  opt.has_seed_pose = 1;
  memcpy(opt.seed_rotation, s.pose.rotation, sizeof(opt.seed_rotation));
  memcpy(opt.seed_translation, s.pose.translation, sizeof(opt.seed_translation));
}
static caracal_status_t position(Position &p, caracal_config_t &cfg, const caracal_image_t &image) {
  // The candidate list is stored in the front of detector scratch.
  auto *hits = reinterpret_cast<caracal_detection_t *>(geo::aligned(p.work));
  int budget = int(p.limit) * 2;
  auto *tail = reinterpret_cast<uint8_t *>(hits + budget);
  caracal_workspace_t work{tail, p.work.bytes - size_t(tail - static_cast<uint8_t *>(p.work.data))};
  for (int i = 0; i < budget; i++)
    caracal_detection_init(new (hits + i) caracal_detection_t);
  int n = 0;
  // Stage the entire assignment before committing a single region. A miss
  // or an unused slot requires discovery across the whole field of view.
  auto regions = [&]() {
    if (cfg.pose_options.readout_time_s || cfg.offset_x_px || cfg.offset_y_px)
      return false;
    for (unsigned i = 0; i < p.limit; ++i)
      if (!p.slots[i].id || p.slots[i].misses)
        return false;
    auto gray = luma(image, p.pixels, cfg.backend);
    for (unsigned i = 0; i < p.limit; ++i) {
      const auto &s = p.slots[i];
      Box b = s.predicted();
      if (!(b.r > 0 && b.r < p.width && b.r < p.height && absd(b.x) < 32768 && absd(b.y) < 32768))
        return false;
      int side = clampi(int(2.6 * b.r + 24), 96, 32768);
      if (side >= p.width && side >= p.height)
        return false;
      int w = side < p.width ? side : p.width, h = side < p.height ? side : p.height;
      int x = clampi(int(b.x) - w / 2, 0, p.width - w),
          y = clampi(int(b.y) - h / 2, 0, p.height - h);
      auto local = cfg;
      local.camera.cx -= x;
      local.camera.cy -= y;
      local.pose_options.image_height = h;
      seed(local.pose_options, s);
      caracal_image_t crop{
          0,       w, h,       0, gray.data + y * gray.stride_bytes + x, gray.stride_bytes,
          nullptr, 0, nullptr, 0};
      int got = 0;
      auto &d = hits[i];
      if (caracal_detect(&local, work, &crop, &d, 1, &got) != CARACAL_OK || got != 1)
        return false;
      // The subview already starts at (x,y). Translate the measurements
      // once, after fitting in the matching local camera coordinates.
      auto translate = [&](double *uv, int count) {
        for (int k = 0; k < count; k++) {
          uv[2 * k] += x;
          uv[2 * k + 1] += y;
        }
      };
      translate(d.corners, 4);
      translate(d.mesh_xy, d.mesh_count);
      {
        auto &H = d.board_h;
        for (int k = 0; k < 3; k++) {
          double den = k == 2 ? 1 : H[k + 6];
          H[k] += x * den;
          H[k + 3] += y * den;
        }
      }
      if (p.match(bounds(d.corners), d.id) != int(i))
        return false;
    }
    return true;
  };
  if (regions())
    n = int(p.limit);
  else {
    auto rc = caracal_detect(&cfg, work, &image, hits, budget, &n);
    if (rc != CARACAL_OK)
      return rc;
  }
  for (int pass = 0; pass < 2; pass++) {
    for (int k = 0; k < n; k++) {
      auto &d = hits[k];
      if (d.track_id)
        continue;
      Box b = bounds(d.corners);
      int j = p.match(b, d.id);
      if (j < 0 && !pass)
        continue;
      bool fresh = j < 0;
      if (fresh)
        j = p.spare();
      if (j < 0)
        break;
      auto &s = p.slots[j];
      if (!fresh && s.pose_valid && d.pose_valid && !d.mirrored) {
        auto opt = cfg.pose_options;
        seed(opt, s);
        caracal_point_t pts[4];
        double r = .5 * cfg.side_m;
        for (int a = 0; a < 4; a++)
          pts[a] = {(a == 1 || a == 2) ? r : -r, a >= 2 ? r : -r, d.corners[2 * a],
                    d.corners[2 * a + 1]};
        caracal_pose_t pose{};
        auto camera = cfg.camera;
        if (!(cfg.detect_flags & CARACAL_FLAG_UNDISTORT))
          camera.model = CARACAL_PINHOLE;
        if (caracal_estimate_pose(&camera, work, {pts, 4}, &opt, &pose) == CARACAL_OK) {
          // Resolve a branch only when the fit is comparably good.
          if (pose.reproj_err_px <= d.reproj_err_px + .1 && d.pose_ambiguity > .5) {
            memcpy(d.rotation, pose.pose.rotation, sizeof(d.rotation));
            memcpy(d.translation, pose.pose.translation, sizeof(d.translation));
            d.reproj_err_px = pose.reproj_err_px;
            d.pose_ambiguity = pose.pose_ambiguity;
            memcpy(d.pose_cov, pose.pose_cov, sizeof(d.pose_cov));
            d.covariance_valid = pose.covariance_valid;
          }
        }
      }
      p.assign(j, b, fresh);
      s.marker = d.id;
      s.pose_valid = d.pose_valid;
      memcpy(s.pose.rotation, d.rotation, sizeof(d.rotation));
      memcpy(s.pose.translation, d.translation, sizeof(d.translation));
      p.results[j] = d;
      p.deliver(j);
      d.track_id = s.id;
    }
  }
  return CARACAL_OK;
}

// Interpolate the display pose on SO(3). Keep the independent sensor
// observations, fit residuals and covariance intact in the raw anchor.
static void stabilize(caracal_xr_video_detection_t &result, const caracal_xr_detection_t &d,
                      bool continuous) {
  auto &q = result.stabilized_pose;
  auto &c = result.stabilized_corners;
  double sq = 0;
  if (continuous) {
    for (int i = 0; i < 8; i++) {
      double delta = d.corners[i] - c[i];
      sq += delta * delta;
    }
  }
  constexpr double gate = 1.85;
  if (!continuous || sq >= 4 * gate * gate) {
    memcpy(c, d.corners, sizeof(c));
    q = d.pose.pose;
    return;
  }
  const double gain = .2 + .8 * sq / (4 * gate * gate);
  for (int i = 0; i < 8; i++)
    c[i] += gain * (d.corners[i] - c[i]);
  auto prev = geo::load(q), now = geo::load(d.pose.pose);
  prev.r = geo::expR(geo::logR(now.r * prev.r.tr()) * gain) * prev.r;
  prev.t = prev.t + (now.t - prev.t) * gain;
  q = prev.save();
}

static caracal_status_t anchors(Anchors &p, caracal_xr_config_t &cfg,
                                const caracal_image_t &image) {
  auto gray = luma(image, p.pixels, cfg.backend);
  bool discovering = false;
  auto erase = [&](Box b) {
    int left = clampi(int(b.x - 1.18 * b.r), 0, p.width);
    int right = clampi(int(b.x + 1.18 * b.r + 1), left, p.width);
    for (int y = clampi(int(b.y - 1.18 * b.r), 0, p.height); y <= b.y + 1.18 * b.r && y < p.height;
         y++)
      memset(p.pixels + y * p.width + left, 255, right - left);
  };
  auto accept = [&](int j, Box b, const caracal_xr_detection_t &d, bool fresh) {
    stabilize(p.results[j], d, !fresh && !p.slots[j].misses);
    p.assign(j, b, fresh);
    auto &s = p.slots[j];
    memcpy(s.payload, d.payload, 16);
    s.pose = d.pose.pose;
    s.pose_valid = true;
    p.results[j].anchor = d;
    p.deliver(j);
    if (discovering)
      erase(b);
  };
  caracal_xr_detection_t d;
  int n = 0;
  for (unsigned i = 0; i < p.limit; i++) {
    const auto &s = p.slots[i];
    if (!s.id)
      continue;
    auto predicted = cfg;
    seed(predicted.pose_options, s);
    caracal_xr_detection_init(&d);
    auto rc = xr_search(true, &predicted, p.work, &gray, &d, &n);
    if (rc != CARACAL_OK)
      return rc;
    if (n && !memcmp(s.payload, d.payload, 16) && !p.covered(bounds(d.corners)) &&
        cost(s.predicted(), bounds(d.corners)) < 2)
      accept(int(i), bounds(d.corners), d, false);
  }
  if (p.spare() < 0)
    return CARACAL_OK;
  // Only discovery needs a writable frame for masking accepted anchors.
  discovering = true;
  if (gray.data != p.pixels)
    gray = luma(gray, p.pixels, cfg.backend, true);
  for (unsigned i = 0; i < p.limit; i++)
    if (p.slots[i].seen)
      erase(p.slots[i].box);
  // Parallel lattices can produce a single inconsistent global fit. Search
  // each connected region in its own camera coordinates first.
  p.propose(gray, true);
  for (int k = 0; k < p.n && p.spare() >= 0; ++k) {
    Box roi = p.boxes[k];
    int side = int(2.6 * roi.r + 12);
    if (side < 64 || p.covered(roi))
      continue;
    int w = side < p.width ? side : p.width, h = side < p.height ? side : p.height;
    int x = clampi(int(roi.x) - w / 2, 0, p.width - w);
    int y = clampi(int(roi.y) - h / 2, 0, p.height - h);
    auto local = cfg;
    local.camera.cx -= x;
    local.camera.cy -= y;
    caracal_image_t crop{0,       w, h,       0, gray.data + y * p.width + x, size_t(p.width),
                         nullptr, 0, nullptr, 0};
    caracal_xr_detection_init(&d);
    auto rc = xr_search(false, &local, p.work, &crop, &d, &n, y, p.height);
    if (rc != CARACAL_OK)
      return rc;
    if (!n)
      continue;
    for (int i = 0; i < 8; i += 2) {
      d.corners[i] += x;
      d.corners[i + 1] += y;
    }
    for (unsigned i = 0; i < d.point_count; i++) {
      d.points[i].img_x += x;
      d.points[i].img_y += y;
    }
    Box b = bounds(d.corners);
    if (p.covered(b))
      continue;
    int j = p.match(b, -1, d.payload);
    bool fresh = j < 0;
    if (fresh)
      j = p.spare();
    if (j >= 0)
      accept(j, b, d, fresh);
  }
  if (p.spare() < 0)
    return CARACAL_OK;
  for (unsigned attempt = 0; attempt < p.limit; attempt++) {
    // Skip acquisition when masking has left a uniform background.
    bool contrast = false;
    for (int i = 0; i < p.width * p.height; i += 7)
      if (__builtin_abs(int(p.pixels[i]) - int(p.pixels[0])) > 24) {
        contrast = true;
        break;
      }
    if (!contrast)
      break;
    caracal_xr_detection_init(&d);
    auto rc = xr_search(false, &cfg, p.work, &gray, &d, &n);
    if (rc != CARACAL_OK)
      return rc;
    if (!n)
      break;
    Box b = bounds(d.corners);
    if (p.covered(b))
      break;
    int j = p.match(b, -1, d.payload);
    bool fresh = j < 0;
    if (fresh)
      j = p.spare();
    if (j < 0)
      break;
    accept(j, b, d, fresh);
    if (p.spare() < 0)
      break;
  }
  return CARACAL_OK;
}

static bool corners(const data::VisionReport &v, int x, int y, double *out) {
  auto &h = v.H_frame;
  for (int k = 0; k < 4; k++) {
    double u = k == 1 || k == 2, z = k >= 2;
    double den = h[6] * u + h[7] * z + h[8];
    if (!(den > 1e-8))
      return false;
    out[2 * k] = x + (h[0] * u + h[1] * z + h[2]) / den;
    out[2 * k + 1] = y + (h[3] * u + h[4] * z + h[5]) / den;
    if (!(absd(out[2 * k]) < 32768 && absd(out[2 * k + 1]) < 32768))
      return false;
  }
  return true;
}
static bool inside_print(const double *quad, const double *candidate) {
  // A convex print contains all four corners strictly on the same side
  // of each edge, in either winding order.
  int sign = 0;
  for (int i = 0; i < 8; i += 2) {
    int k = (i + 2) % 8;
    double dx = quad[k] - quad[i], dy = quad[k + 1] - quad[i + 1];
    for (int j = 0; j < 8; j += 2) {
      double cross = dx * (candidate[j + 1] - quad[i + 1]) - dy * (candidate[j] - quad[i]);
      if (!sign)
        sign = cross > 0 ? 1 : -1;
      if (!(cross * sign > 0))
        return false;
    }
  }
  return true;
}

static caracal_status_t tags(Tags &p, caracal_data_config_t &cfg, const caracal_image_t &image) {
  namespace dv = data::video;
  const auto gray = luma(image, p.pixels, cfg.backend);
  dv::Image frame{gray.data, p.width, p.height, int(gray.stride_bytes), &image};
  auto &t = p.scratch;
  t.print = cfg.marker;
  t.backend = caracal_active_backend(cfg.backend);
  t.effort = bobcat_effort_t(cfg.effort);
  t.verify_limit = cfg.max_verify_calls;
  const auto &spec = data::get_data_spec(cfg.marker.size);
  p.propose(gray);
  auto visit = [&](Box box, int existing, bool global) {
    if (p.covered(box))
      return;
    // For a nearby print, sample a bounded crop on an integer sensor
    // grid. Keep all associations and reported coordinates in sensor pixels.
    int scale = 1;
    while (box.r > 132 * scale)
      ++scale;
    auto local = frame;
    int cx = int(box.x), cy = int(box.y);
    int w = global ? dv::D : clampi(int(box.r * 2.72 / scale + 16), 64, dv::D);
    int h = w;
    if (w > p.width)
      w = p.width;
    if (h > p.height)
      h = p.height;
    t.camera = cfg.camera;
    if (scale > 1) {
      w = clampi(w, 1, p.width / scale);
      h = clampi(h, 1, p.height / scale);
      if (w < 64 || h < 64)
        return;
      int x0 = clampi(cx - scale * w / 2, 0, p.width - scale * w) + scale / 2;
      int y0 = clampi(cy - scale * h / 2, 0, p.height - scale * h) + scale / 2;
      for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x)
          t.reduced[y * w + x] = uint8_t(frame.gray(x0 + x * scale, y0 + y * scale));
      local = {t.reduced, w, h, w, &image, scale, x0, y0};
      cx = (cx - x0) / scale;
      cy = (cy - y0) / scale;
      t.camera.cx = (t.camera.cx - x0) / scale;
      t.camera.cy = (t.camera.cy - y0) / scale;
      t.camera.fx /= scale;
      t.camera.fy /= scale;
    }
    t.focal = cfg.camera.fx > 1 ? t.camera.fx : 0;
    // Discovery can fail. Never mutate an occupied slot until the
    // geometry passes the association gate.
    auto *candidate = new (geo::aligned(p.work)) dv::History{};
    if (existing >= 0 && scale == 1 && p.slots[existing].history.scale == 1)
      candidate->lock = p.slots[existing].history.lock;
    if (existing >= 0) {
      candidate->left = p.slots[existing].history.left;
      candidate->top = p.slots[existing].history.top;
    }
    t.history = candidate;
    data::VisionReport v{};
    if (!dv::acquire(t, local, spec, v, w, h, cx, cy, global ? 0 : int(box.r / scale)))
      return;
    double xy[8];
    if (!corners(v, candidate->left, candidate->top, xy))
      return;
    for (int i = 0; i < 8; i += 2) {
      xy[i] = xy[i] * scale + local.x0;
      xy[i + 1] = xy[i + 1] * scale + local.y0;
    }
    Box b = bounds(xy);
    if (b.r < 6 || b.r > dv::D * scale || p.covered(b))
      return;
    int j = p.match(b);
    bool fresh = j < 0;
    if (fresh) {
      // A pattern wholly inside a verified print must not evict a missing track.
      for (unsigned i = 0; i < p.limit; ++i)
        if (p.slots[i].delivered && inside_print(p.results[i].corners, xy))
          return;
      j = p.spare();
    }
    if (j < 0 || (existing >= 0 && existing != j))
      return;
    p.assign(j, b, fresh);
    auto &s = p.slots[j];
    auto &history = s.history;
    history.scale = scale;
    history.lock = candidate->lock;
    history.left = candidate->left;
    history.top = candidate->top;
    history.radius = candidate->radius;
    history.anchor_x = candidate->anchor_x;
    history.anchor_y = candidate->anchor_y;
    t.history = &history;
    auto &d = p.results[j];
    d = {};
    d.split_bin = -1;
    dv::submit(t, spec, local, v, w, h, d);
    if (!d.payload_bytes)
      return;
    d.verified = 1;
    d.payload_changed =
        s.bytes != d.payload_bytes || memcmp(s.payload, d.payload, d.payload_bytes) != 0;
    memcpy(s.payload, d.payload, d.payload_bytes);
    s.bytes = d.payload_bytes;
    memcpy(d.corners, xy, sizeof(xy));
    auto opt = cfg.pose_options;
    seed(opt, s);
    double r = .5 * cfg.marker.side_m;
    caracal_point_t pts[4];
    for (int a = 0; a < 4; a++)
      pts[a] = {(a == 1 || a == 2) ? r : -r, a >= 2 ? r : -r, xy[2 * a], xy[2 * a + 1]};
    d.pose_valid =
        caracal_estimate_pose(&cfg.camera, p.work, {pts, 4}, &opt, &d.pose) == CARACAL_OK;
    s.pose_valid = d.pose_valid;
    if (s.pose_valid)
      s.pose = d.pose.pose;
    p.deliver(j);
  };
  for (unsigned i = 0; i < p.limit; i++)
    if (p.slots[i].id)
      visit(p.slots[i].predicted(), int(i), false);
  for (int i = 0; i < p.n && p.spare() >= 0; i++)
    visit(p.boxes[i], -1, false);
  bool any = false;
  for (unsigned i = 0; i < p.limit; i++)
    any |= p.slots[i].seen;
  if (!any)
    visit({p.width * .5, p.height * .5, 0}, -1, true);
  return CARACAL_OK;
}

template <class C> static bool settings(const C *c) {
  if (!c)
    return false;
  const auto &d = c->detector;
  auto opt = d.pose_options;
  opt.image_height = c->max_height;
  if (d.abi_version != CARACAL_ABI_VERSION || d.struct_size != sizeof(d) || d.reserved ||
      !geo::camera(d.camera) || !geo::options(opt) || d.backend > CARACAL_WASM_SIMD128 ||
      !caracal_active_backend(d.backend))
    return false;
  if constexpr (requires { d.effort; })
    return data::validate_print(d.marker) == CARACAL_OK && d.effort <= CARACAL_DATA_DEEP &&
           d.max_verify_calls > 0 && d.max_verify_calls <= 64;
  else if constexpr (requires { d.marker; })
    return xr::validate(d.marker) == CARACAL_OK;
  else
    return d.profile <= CARACAL_SC2 && !(d.detect_flags & ~127u) && d.side_m > 0 &&
           d.side_m <= 1e6 && absd(d.offset_x_px) < 1e7 && absd(d.offset_y_px) < 1e7 &&
           __builtin_popcountll(d.erasure_mask) <= 16 &&
           (d.profile < CARACAL_ARRAY16 || !d.erasure_mask);
}

template <class P, class C, class H>
static caracal_status_t create(const C *c, void *arena, size_t bytes, H **out, size_t need) {
  if (!need || !arena || !out || (uintptr_t(arena) & 63) ||
      !separate({{arena, bytes}, {out, sizeof(*out)}, {c, sizeof(*c)}}))
    return CARACAL_INVALID_ARGUMENT;
  if (bytes < need)
    return CARACAL_BUFFER_TOO_SMALL;
  auto *p = new (arena) P;
  p->layout(*c, bytes);
  *out = reinterpret_cast<H *>(p);
  return CARACAL_OK;
}
} // namespace
} // namespace caracal::video

void caracal_video_config_init(caracal_video_config_t *c) {
  if (!c)
    return;
  caracal_config_init(&c->detector);
  c->max_width = 1920;
  c->max_height = 1080;
  c->max_tracks = 8;
  c->max_missed_frames = 2;
}
size_t caracal_video_workspace_size(const caracal_video_config_t *c) {
  if (!caracal::video::settings(c))
    return 0;
  size_t scratch = caracal_workspace_size(c->max_width, c->max_height);
  if (scratch)
    scratch += 64 + 2 * c->max_tracks * sizeof(caracal_detection_t);
  return caracal::video::Position::size(c, scratch);
}
caracal_status_t caracal_video_init(const caracal_video_config_t *c, void *arena, size_t bytes,
                                    caracal_video_t **out) {
  return caracal::video::create<caracal::video::Position>(c, arena, bytes, out,
                                                          caracal_video_workspace_size(c));
}
void caracal_video_reset(caracal_video_t *v) {
  if (v)
    reinterpret_cast<caracal::video::Position *>(v)->clear();
}
caracal_status_t caracal_video_push_with_meta(caracal_video_t *v, const caracal_image_t *image,
                                              const caracal_frame_meta_t *meta,
                                              caracal_detection_t *out, int capacity, int *count) {
  if (!v)
    return CARACAL_INVALID_ARGUMENT;
  return reinterpret_cast<caracal::video::Position *>(v)->push(image, meta, out, capacity, count,
                                                               caracal::video::position);
}
caracal_status_t caracal_video_push(caracal_video_t *v, const caracal_image_t *image,
                                    caracal_detection_t *out, int capacity, int *count) {
  return caracal_video_push_with_meta(v, image, nullptr, out, capacity, count);
}

void caracal_xr_video_config_init(caracal_xr_video_config_t *c) {
  if (!c)
    return;
  caracal_xr_config_init(&c->detector);
  c->max_width = 1920;
  c->max_height = 1080;
  c->max_tracks = 8;
  c->max_missed_frames = 2;
}
size_t caracal_xr_video_workspace_size(const caracal_xr_video_config_t *c) {
  if (!caracal::video::settings(c))
    return 0;
  size_t scratch = caracal_xr_workspace_size(c->max_width, c->max_height);
  // Acquisition downsamples in discrete steps. A smaller ROI may need
  // more pixels than the maximum resolution at its reduced scale.
  if (scratch)
    scratch += 3u * 640u * 640u;
  return caracal::video::Anchors::size(c, scratch);
}
caracal_status_t caracal_xr_video_init(const caracal_xr_video_config_t *c, void *arena,
                                       size_t bytes, caracal_xr_video_t **out) {
  return caracal::video::create<caracal::video::Anchors>(c, arena, bytes, out,
                                                         caracal_xr_video_workspace_size(c));
}
void caracal_xr_video_reset(caracal_xr_video_t *v) {
  if (v)
    reinterpret_cast<caracal::video::Anchors *>(v)->clear();
}
caracal_status_t caracal_xr_video_push_with_meta(caracal_xr_video_t *v,
                                                 const caracal_image_t *image,
                                                 const caracal_frame_meta_t *meta,
                                                 caracal_xr_video_detection_t *out, int capacity,
                                                 int *count) {
  if (!v)
    return CARACAL_INVALID_ARGUMENT;
  return reinterpret_cast<caracal::video::Anchors *>(v)->push(image, meta, out, capacity, count,
                                                              caracal::video::anchors);
}
caracal_status_t caracal_xr_video_push(caracal_xr_video_t *v, const caracal_image_t *image,
                                       caracal_xr_video_detection_t *out, int capacity,
                                       int *count) {
  return caracal_xr_video_push_with_meta(v, image, nullptr, out, capacity, count);
}

void caracal_data_video_config_init(caracal_data_video_config_t *c) {
  if (!c)
    return;
  caracal_data_config_init(&c->detector);
  c->max_width = 1920;
  c->max_height = 1080;
  c->max_tracks = 8;
  c->max_missed_frames = 2;
}
size_t caracal_data_video_workspace_size(const caracal_data_video_config_t *c) {
  if (!caracal::video::settings(c))
    return 0;
  size_t scratch = caracal_calibration_workspace_size(1);
  return caracal::video::Tags::size(c, scratch);
}
caracal_status_t caracal_data_video_init(const caracal_data_video_config_t *c, void *arena,
                                         size_t bytes, caracal_data_video_t **out) {
  return caracal::video::create<caracal::video::Tags>(c, arena, bytes, out,
                                                      caracal_data_video_workspace_size(c));
}
void caracal_data_video_reset(caracal_data_video_t *v) {
  if (v)
    reinterpret_cast<caracal::video::Tags *>(v)->clear();
}
caracal_status_t caracal_data_video_push_with_meta(caracal_data_video_t *v,
                                                   const caracal_image_t *image,
                                                   const caracal_frame_meta_t *meta,
                                                   caracal_data_video_detection_t *out,
                                                   int capacity, int *count) {
  if (!v)
    return CARACAL_INVALID_ARGUMENT;
  return reinterpret_cast<caracal::video::Tags *>(v)->push(image, meta, out, capacity, count,
                                                           caracal::video::tags);
}
caracal_status_t caracal_data_video_push(caracal_data_video_t *v, const caracal_image_t *image,
                                         caracal_data_video_detection_t *out, int capacity,
                                         int *count) {
  return caracal_data_video_push_with_meta(v, image, nullptr, out, capacity, count);
}
