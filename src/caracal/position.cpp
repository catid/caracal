#include "../caracal/image.hpp"
#include "../caracal_sc2.hpp"
#include "geometry.hpp"
#include <bit>
namespace caracal::geo {
Rot expR(Vec w) {
  double t = w.len(), a = t < 1e-7 ? 1 : sin(t) / t,
         b = t < 1e-7 ? .5 : (1 - cos(t)) / (t * t);
  return rodrigues(w, a, b);
}
// Hartley centering and isotropic RMS scaling on both planes, followed
// by a robust re-fit in the same coordinate system.
bool homography(View v, const Cam *c, H &h) {
  P a{}, b{};
  double xx = 0, yy = 0;
  auto ray = [&](Point p) { return c ? unproject(*c, img(p)) : img(p); };
  for (int i = 0; i < v.count; i++) {
    auto p = v.points[i];
    P x{p.obj_x, p.obj_y}, y = ray(p);
    if (!(y.sq() < 1e18))
      return false;
    a = a + x;
    b = b + y;
    xx += x.sq();
    yy += y.sq();
  }
  double r = 1. / v.count;
  a = a * r;
  b = b * r;
  xx = xx * r - a.sq();
  yy = yy * r - b.sq();
  // A small patch far from the origin can lose its entire variance
  // in E[x²] - E[x]². Recenter only when cancellation costs about
  // half the significand, keeping the usual camera path single-pass.
  if (xx <= 1e-8 * a.sq()) {
    xx = 0;
    for (int i = 0; i < v.count; ++i) {
      const auto &p = v.points[i];
      xx += (P{p.obj_x, p.obj_y} - a).sq();
    }
    xx *= r;
  }
  if (yy <= 1e-8 * b.sq()) {
    yy = 0;
    for (int i = 0; i < v.count; ++i)
      yy += (ray(v.points[i]) - b).sq();
    yy *= r;
  }
  if (!(xx > 1e-20 && yy > 1e-20))
    return false;
  double s = sqrt(2 / xx), q = sqrt(2 / yy);
  H f{};
  for (int it = 0; it < 4; it++) {
    Block<8> m;
    for (int i = 0; i < v.count; i++) {
      Point p = v.points[i];
      P x = (P{p.obj_x, p.obj_y} - a) * s, y = (ray(p) - b) * q;
      double w = 1;
      if (it) {
        double e = (f(x.x, x.y) - y).sq();
        w = 1 / (1 + e * (it == 1 ? 100 : 2500));
      }
      double u[] = {x.x, x.y, 1, 0, 0, 0, -y.x * x.x, -y.x * x.y},
             t[] = {0., 0., 0., x.x, x.y, 1., -y.y * x.x, -y.y * x.y};
      m.add(u, y.x, w);
      m.add(t, y.y, w);
    }
    double d[8];
    if (!m.solve(d))
      return false;
    f = {d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7]};
    if (v.count == 4)
      break;
  }
  f = f.scale(s).shift(-a.x, -a.y);
  h = {f.a / q + b.x * f.g,
       f.b / q + b.x * f.h,
       f.c / q + b.x,
       f.d / q + b.y * f.g,
       f.e / q + b.y * f.h,
       f.f / q + b.y,
       f.g,
       f.h};
  return h().sq() < 1e18;
}
// IPPE. Rotate the principal ray of the infinitesimal patch onto +z.
// The two tangent columns have unit largest singular value after scaling.
// Their missing z components are determined up to a simultaneous sign.
static bool split(H h, T &u, T &v) {
  Vec ray{h.c, h.f, 1}, n = ray.unit();
  Vec a{h.a, h.d, h.g}, b{h.b, h.e, h.h};
  a = a - n * n.dot(a);
  b = b - n * n.dot(b);
  double gap = a.sq() - b.sq(), cross = a.dot(b);
  double l = .5 * (a.sq() + b.sq() + sqrt(gap * gap + 4 * cross * cross));
  if (!(l > 1e-20 && l < 1e30))
    return false;
  double s = 1 / sqrt(l);
  a = a * s;
  b = b * s;
  double x = sqrt(max(0., 1 - a.sq())), y = sqrt(max(0., 1 - b.sq()));
  if (cross > 0)
    y = -y;
  if (x * x + y * y < 1e-12)
    x = y = 0;
  u = {axes(a + n * x, b + n * y), ray * s};
  v = {axes(a - n * x, b - n * y), ray * s};
  return u.valid() && v.valid();
}
bool seeds(View v, const Cam &c, T &a, T &b) {
  H h;
  if (!homography(v, &c, h) || !split(h, a, b))
    return false;
  for (T *t : {&a, &b}) {
    Block<3> m;
    for (int i = 0; i < v.count; i++) {
      Point p = v.points[i];
      P q = unproject(c, img(p));
      Vec z = t->r * obj(p);
      double row[] = {1., 0., -q.x}, col[] = {0., 1., -q.y};
      double w = 1 / (1 + 1000 * (h(p.obj_x, p.obj_y) - q).sq());
      m.add(row, q.x * z.z - z.x, w);
      m.add(col, q.y * z.z - z.y, w);
    }
    double d[3];
    if (!m.solve(d))
      return false;
    t->t = vec(d);
  }
  if ((a.r.a.z - a.t.z * h.g) * (a.r.a.z - a.t.z * h.g) +
          (a.r.b.z - a.t.z * h.h) * (a.r.b.z - a.t.z * h.h) >
      (b.r.a.z - b.t.z * h.g) * (b.r.a.z - b.t.z * h.g) +
          (b.r.b.z - b.t.z * h.h) * (b.r.b.z - b.t.z * h.h))
    swap(a, b);
  return a.valid() && b.valid();
}
using Marker = caracal_rig_marker_t;
namespace {
struct Scene {
  const Marker *m;
  int count;
  const Cam &cam;
  const Opt &o;
  double evaluate(T t, Block<6> *eq, double &sse, int &inliers,
                  const T *support = nullptr) const {
    double cost = 0;
    sse = 0;
    inliers = 0;
    if (eq)
      *eq = {};
    for (int k = 0; k < count; k++) {
      auto f = load(m[k].marker_to_rig);
      auto v = m[k].view;
      for (int i = 0; i < v.count; i++) {
        Point p = v.points[i];
        Vec a = t.r * (f * obj(p)), q = a + t.t;
        Rot row;
        if (o.readout_time_s) {
          double dt = o.readout_time_s * (p.img_y / o.image_height - .5);
          row = expR(vec(o.ang_vel_rad_s) * (-dt));
          q = row * (q - vec(o.lin_vel_m_s) * dt);
        }
        P y = pixel(cam, q), e = img(p) - y;
        double z = e.sq();
        if (!(z < bad))
          return bad;
        double w = 1 / (1 + z * .25);
        cost += z < 1e-8 ? z : 4 * log1p(.25 * z);
        bool keep = z <= 9;
        if (support && !eq) {
          Vec ref = (*support) * (f * obj(p));
          if (o.readout_time_s)
            ref = row * (ref - vec(o.lin_vel_m_s) *
                                   (o.readout_time_s *
                                    (p.img_y / o.image_height - .5)));
          keep = (pixel(cam, ref) - img(p)).sq() <= 9;
        }
        if (keep) {
          sse += z;
          inliers++;
        }
        if (!eq || (support && !keep))
          continue;
        Vec gx{cam.fx / q.z, 0, -cam.fx * q.x / (q.z * q.z)},
            gy{0, cam.fy / q.z, -cam.fy * q.y / (q.z * q.z)};
        if (cam.model)
          for (int j = 0; j < 3; j++) {
            Vec b = q;
            double d = q.z * 1e-7;
            b[j] += d;
            P g = (pixel(cam, b) - y) * (1 / d);
            gx[j] = g.x;
            gy[j] = g.y;
          }
        if (o.readout_time_s) {
          gx = row.tr() * gx;
          gy = row.tr() * gy;
        }
        // Final inlier covariance uses the unweighted pixel Jacobian.
        if (support)
          w = 1;
        auto add = [&](Vec g, double target) {
          Vec r = a.cross(g);
          double j[] = {r.x, r.y, r.z, g.x, g.y, g.z};
          eq->add(j, target, w);
        };
        add(gx, e.x);
        add(gy, e.y);
      }
    }
    return cost;
  }
  double cost(T t) const {
    double e;
    int n;
    return evaluate(t, nullptr, e, n);
  }
  double optimize(T &t, int &iters, bool translation = false) const {
    double sse, lambda = 1e-5;
    int n;
    for (int it = 0; it < 24; it++) {
      Block<6> b;
      double before = evaluate(t, &b, sse, n);
      if (before >= bad || before < 1e-20)
        return before;
      if (translation)
        for (int j = 0; j < 3; j++) {
          b.b[j] = 0;
          for (int k = 0; k < 6; k++)
            b.a[j][k] = b.a[k][j] = (j == k);
        }
      double d[6];
      if (!b.solve(d, lambda))
        break;
      T next = t.plus(d);
      double after = cost(next);
      iters++;
      if (after < before) {
        t = next;
        lambda = max(1e-10, lambda * .2);
        if (before - after < 1e-12 * (1 + before))
          return after;
      } else if ((lambda *= 10) > 1e8)
        break;
    }
    return cost(t);
  }
#if defined(__GNUC__) || defined(__clang__)
#define CARACAL_POS_NOINLINE __attribute__((noinline))
#else
#define CARACAL_POS_NOINLINE
#endif
  CARACAL_POS_NOINLINE bool fit_zero_imu_rs(T seed, Pose &out) const {
    if (o.readout_time_s != 0.0 || o.image_height <= 0 || !seed.valid())
      return false;
    int total_pts = 0;
    double rigid_sse = 0.0;
    for (int k = 0; k < count; ++k) {
      auto f = load(m[k].marker_to_rig);
      for (int i = 0; i < m[k].view.count; ++i) {
        Point p = m[k].view.points[i];
        Vec q = seed.r * (f * obj(p)) + seed.t;
        if (!(q.z > 1e-4))
          return false;
        P e = img(p) - pixel(cam, q);
        rigid_sse += e.sq();
        ++total_pts;
      }
    }
    if (total_pts < 4)
      return false;
    const double rigid_rms = sqrt(rigid_sse / total_pts);
    const double min_trig_rms = (total_pts >= 10) ? 0.34 : 1.85;
    if (rigid_rms <= min_trig_rms)
      return false;

    T cur = seed;
    double vx = 0.0, vy = 0.0;
    const double inv_H = 1.0 / double(o.image_height);

    for (int it = 0; it < 14; ++it) {
      Block<8> eq{};
      for (int k = 0; k < count; ++k) {
        auto f = load(m[k].marker_to_rig);
        for (int i = 0; i < m[k].view.count; ++i) {
          Point p = m[k].view.points[i];
          const double dt = p.img_y * inv_H - 0.5;
          const Vec Xr = f * obj(p);
          auto eval_pt = [&](const T &tr, double svx, double svy) -> P {
            Vec q = tr.r * Xr + tr.t - Vec{svx * dt, svy * dt, 0.0};
            return pixel(cam, q);
          };
          const P y0 = eval_pt(cur, vx, vy);
          const P res = img(p) - y0;
          const double z = res.sq();
          const double w = (it < 3) ? 1.0 : (1.0 / (1.0 + z * 0.1));
          const double sw = sqrt(w);
          constexpr double eps = 1e-6;
          double Jx[8]{}, Jy[8]{};
          for (int j = 0; j < 6; ++j) {
            double d6[6]{};
            d6[j] = eps;
            P yp = eval_pt(cur.plus(d6), vx, vy);
            Jx[j] = ((yp.x - y0.x) / eps) * sw;
            Jy[j] = ((yp.y - y0.y) / eps) * sw;
          }
          {
            P yvx = eval_pt(cur, vx + eps, vy);
            Jx[6] = ((yvx.x - y0.x) / eps) * sw;
            Jy[6] = ((yvx.y - y0.y) / eps) * sw;
            P yvy = eval_pt(cur, vx, vy + eps);
            Jx[7] = ((yvy.x - y0.x) / eps) * sw;
            Jy[7] = ((yvy.y - y0.y) / eps) * sw;
          }
          eq.add(Jx, res.x * sw);
          eq.add(Jy, res.y * sw);
        }
      }
      eq.a[6][6] += 1e-4;
      eq.a[7][7] += 1e-4;
      double d[8]{};
      if (!eq.solve(d, 1e-6))
        break;
      cur = cur.plus(d);
      vx += d[6];
      vy += d[7];
      if (abs(d[0]) + abs(d[1]) + abs(d[2]) + abs(d[3]) + abs(d[4]) +
                  abs(d[5]) <
              1e-6 &&
          abs(d[6]) + abs(d[7]) < 1e-6)
        break;
    }
    if (!cur.valid())
      return false;
    double rs_sse = 0.0;
    int inl = 0;
    for (int k = 0; k < count; ++k) {
      auto f = load(m[k].marker_to_rig);
      for (int i = 0; i < m[k].view.count; ++i) {
        Point p = m[k].view.points[i];
        const double dt = p.img_y * inv_H - 0.5;
        Vec q = cur.r * (f * obj(p)) + cur.t - Vec{vx * dt, vy * dt, 0.0};
        if (!(q.z > 1e-4))
          return false;
        double z = (img(p) - pixel(cam, q)).sq();
        rs_sse += z;
        if (z <= 9.0)
          ++inl;
      }
    }
    const double rs_rms = sqrt(rs_sse / total_pts);
    const double est_shear_px =
        hypot(vx * cam.fx, vy * cam.fy) / max(0.05, cur.t.z);
    const double req_ratio =
        (total_pts >= 10 && rigid_rms <= 1.85) ? 5.5 : 4.0;
    if (!(inl >= 4 && rs_rms <= 1.85 && rs_sse * req_ratio <= rigid_sse &&
          est_shear_px >= 6.5 && hypot(vx, vy) <= 2.5 * max(0.05, cur.t.z)))
      return false;

    out = {};
    out.pose = cur.save();
    out.reproj_err_px = rs_rms;
    out.inliers = inl;
    out.matched_markers = count;
    out.pose_ambiguity = 2.0;
    out.covariance_valid = 0;
    return true;
  }
  bool fit(T a, T b, bool planar, Pose &out) const {
    out = {};
    T aa = a, bb = b;
    int it = 0;
    double ea = optimize(a, it), eb = planar ? optimize(b, it) : bad;
    if (planar && (a.r.a - b.r.a).sq() + (a.r.b - b.r.b).sq() < 1e-10) {
      // If both descents enter one basin, retain the other IPPE rotation
      // and optimize translation only. This keeps an independent flip test.
      if (logR(aa.r * a.r.tr()).sq() > logR(bb.r * a.r.tr()).sq())
        bb = aa;
      b = bb;
      eb = optimize(b, it, true);
    }
    if (eb < ea) {
      swap(a, b);
      swap(ea, eb);
    }
    if (!(ea < bad && a.valid()))
      return false;
    int n;
    double sum;
    evaluate(a, nullptr, sum, n);
    if (n < 4)
      return false;
    // Compare both hypotheses on identical poseSeed-free inliers.
    T reference = a;
    auto rms = [&](T t) {
      double z;
      int k;
      if (evaluate(t, nullptr, z, k, &reference) >= bad || k != n)
        return bad;
      return sqrt(z / n);
    };
    double first = sqrt(sum / n), second = planar ? rms(b) : bad;
    if (second < first) {
      swap(a, b);
      swap(first, second);
    }
    out.pose_ambiguity = !planar ? numeric_limits<double>::infinity()
                                 : max(1., second / max(first, 1e-10));
    if (o.has_seed_pose) {
      T poseSeed = load(o.seed_rotation, o.seed_translation), warm = poseSeed;
      auto distance = [&](T t) {
        return logR(t.r * poseSeed.r.tr()).sq() +
               (t.t - poseSeed.t).sq() / max(1e-9, poseSeed.t.sq());
      };
      if (planar && second <= first + sigma(o) * .5 &&
          distance(b) < distance(a))
        a = b;
      double w = optimize(warm, it);
      if (w < bad && rms(warm) <= first + sigma(o) * .5 &&
          distance(warm) < distance(a))
        a = warm;
    }
    Block<6> eq;
    if (evaluate(a, &eq, sum, n, &a) >= bad || n < 4 || !a.valid())
      return false;
    out.pose = a.save();
    out.iterations = it;
    out.reproj_err_px = sqrt(sum / n);
    out.inliers = n;
    out.covariance_valid = covariance(eq, sigma(o) * sigma(o), out.pose_cov);
    if (count == 1)
      out.matched_markers = 1;
    else
      for (int k = 0; k < count; k++) {
        Scene one{m + k, 1, cam, o};
        int num;
        one.evaluate(a, nullptr, sum, num);
        out.matched_markers += num > 0;
      }
    return out.covariance_valid;
  }
};
} // namespace
static bool estimate(View v, const Cam &c, const Opt &o, Pose &result) {
  T a, b;
  if (!seeds(v, c, a, b))
    return false;
  Marker single{0, 0, 1, T{}.save(), v};
  Scene sc{&single, 1, c, o};
  if (sc.fit(a, b, true, result)) {
    if (o.readout_time_s == 0.0 && o.image_height > 0 && v.count >= 6) {
      Pose rs_p{};
      if (sc.fit_zero_imu_rs(
              load(result.pose.rotation, result.pose.translation), rs_p))
        result = rs_p;
    }
    return true;
  }
  return sc.fit_zero_imu_rs(a, result) || sc.fit_zero_imu_rs(b, result);
}
} // namespace caracal::geo
using namespace caracal::geo;
caracal_status_t caracal_estimate_pose(const Cam *c, Ws ws, View v,
                                       const Opt *op, Pose *out) {
  Opt o = op ? *op : Opt{};
  if (!c || !out || !ws.data || !good(v) || !options(o))
    return CARACAL_INVALID_ARGUMENT;
  if (c->abi_version != 1 || c->struct_size != sizeof(*c))
    return CARACAL_ABI_MISMATCH;
  if (!camera(*c))
    return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < caracal_calibration_workspace_size(1))
    return CARACAL_BUFFER_TOO_SMALL;
  return estimate(v, *c, o, *out) ? CARACAL_OK : CARACAL_DEGENERATE;
}
caracal_status_t caracal_localize_rig(const Cam *c, Ws ws, const Marker *m,
                                      int count, const Opt *op, Pose *out) {
  Opt o = op ? *op : Opt{};
  auto bytes = caracal_calibration_workspace_size(count);
  if (!c || !m || !out || !ws.data || !bytes || !options(o))
    return CARACAL_INVALID_ARGUMENT;
  if (c->abi_version != 1 || c->struct_size != sizeof(*c))
    return CARACAL_ABI_MISMATCH;
  if (!camera(*c))
    return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < bytes)
    return CARACAL_BUFFER_TOO_SMALL;
  Vec origin{}, normal{}, edge{};
  bool planar = true;
  int total = 0;
  for (int i = 0; i < count; i++) {
    T f = load(m[i].marker_to_rig);
    if (!f.valid() || unsigned(m[i].profile) > CARACAL_SC2 ||
        unsigned(m[i].id) >= (m[i].profile >= CARACAL_ARRAY16 ? 4096u : 3664u) ||
        !(m[i].side_m > 0 && m[i].side_m < 1e6) || !good(m[i].view, 1))
      return CARACAL_INVALID_ARGUMENT;
    for (int j = 0; j < m[i].view.count; j++) {
      auto p = m[i].view.points[j];
      if (std::max(std::abs(p.obj_x), std::abs(p.obj_y)) > m[i].side_m * .50001)
        return CARACAL_INVALID_ARGUMENT;
      Vec x = f * obj(p);
      if (!total++)
        origin = x;
      Vec d = x - origin;
      if (edge.sq() < 1e-16)
        edge = d;
      if (normal.sq() < .5 && edge.cross(d).sq() > 1e-22)
        normal = edge.cross(d).unit();
      if (std::abs(normal.dot(d)) > 1e-7)
        planar = false;
    }
  }
  if (total < 4 || normal.sq() < .5)
    return CARACAL_DEGENERATE;
  Scene scene{m, count, *c, o};
  T a, b;
  double best = bad;
  auto consider = [&](T x, T y) {
    double s = scene.cost(x), t = scene.cost(y);
    if (t < s) {
      std::swap(x, y);
      s = t;
    }
    if (s < best) {
      a = x;
      b = y;
      best = s;
    }
  };
  if (planar) {
    // Recenter even when the only visible markers occupy a tilted face.
    T plane{axes(edge, normal.cross(edge)), origin};
    // Bound the initialization cost, sampling across all markers. The
    // nonlinear solve below still consumes every original measurement.
    int limit = std::min(total, 4096);
    auto buf = new (aligned(ws)) Point[limit];
    int n = 0, offset = 0;
    Vec centroid{};
    for (int k = 0; k < count; k++) {
      T f = plane.inv() * load(m[k].marker_to_rig);
      for (int j = 0; j < m[k].view.count; j++) {
        offset += limit;
        if (offset < total)
          continue;
        offset -= total;
        Point p = m[k].view.points[j];
        Vec v = f * obj(p);
        centroid = centroid + Vec{v.x, v.y, 0};
        buf[n++] = {v.x, v.y, p.img_x, p.img_y};
      }
    }
    centroid = centroid * (1. / n);
    plane.t = plane * centroid;
    for (int j = 0; j < n; j++) {
      buf[j].obj_x -= centroid.x;
      buf[j].obj_y -= centroid.y;
    }
    T x, y;
    if (seeds({buf, n}, *c, x, y))
      consider(x * plane.inv(), y * plane.inv());
  }
  for (int k = 0; k < count; k++) {
    T x, y;
    if (m[k].view.count >= 4 && seeds(m[k].view, *c, x, y)) {
      T f = load(m[k].marker_to_rig).inv();
      consider(x * f, y * f);
    }
  }
  if (!planar && best >= bad && total >= 6) {
    // No individually complete face. Use all rays to solve for the
    // projection matrix [R | t] up to scale, then project R onto SO(3).
    Block<11> normalEq;
    for (int k = 0; k < count; k++) {
      T f = load(m[k].marker_to_rig);
      for (int j = 0; j < m[k].view.count; j++) {
        auto p = m[k].view.points[j];
        Vec x = f * obj(p) - origin;
        auto u = unproject(*c, img(p));
        double row[] = {x.x, x.y, x.z,        1.,         0.,        0.,
                        0.,  0.,  -u.x * x.x, -u.x * x.y, -u.x * x.z};
        double col[] = {0.,  0., 0.,         0.,         x.x,       x.y,
                        x.z, 1., -u.y * x.x, -u.y * x.y, -u.y * x.z};
        normalEq.add(row, u.x);
        normalEq.add(col, u.y);
      }
    }
    double d[11];
    if (normalEq.solve(d)) {
      Vec x = vec(d), y = vec(d + 4), z = vec(d + 8);
      T seed{axes(x, y).tr(),
             Vec{d[3], d[7], 1} * (3 / (x.len() + y.len() + z.len()))};
      seed.t = seed.t - seed.r * origin;
      if (seed.valid())
        consider(seed, seed);
    }
  }
  // A near-planar set can leave DLT singular even with independent
  // metric constraints. Seed on the dominant plane, fit every observation.
  if (!planar && best >= bad) {
    auto buf = new (aligned(ws)) Point[4096];
    for (int face = 0; face < count && best >= bad; face++) {
      T base = load(m[face].marker_to_rig);
      int n = 0;
      for (int k = 0; k < count && n < 4096; k++) {
        T f = base.inv() * load(m[k].marker_to_rig);
        for (int j = 0; j < m[k].view.count && n < 4096; j++) {
          Point p = m[k].view.points[j];
          Vec x = f * obj(p);
          if (std::abs(x.z) < 1e-7)
            buf[n++] = {x.x, x.y, p.img_x, p.img_y};
        }
      }
      T x, y;
      if (n >= 4 && seeds({buf, n}, *c, x, y))
        consider(x * base.inv(), y * base.inv());
    }
  }
  const bool fit_ok = (best < bad) && scene.fit(a, b, planar, *out);
  if (!fit_ok) {
    if (best < bad && (scene.fit_zero_imu_rs(a, *out) ||
                       (planar && scene.fit_zero_imu_rs(b, *out))))
      return CARACAL_OK;
    return CARACAL_DEGENERATE;
  }
  if (o.readout_time_s == 0.0 && o.image_height > 0 && total >= 6) {
    Pose rs_pose{};
    T cur_fit = load(out->pose.rotation, out->pose.translation);
    if (scene.fit_zero_imu_rs(cur_fit, rs_pose))
      *out = rs_pose;
  }
  return CARACAL_OK;
}

namespace caracal::geo {
// The decoded homography supplies lattice indices and search centers.
// Subpixel measurements come from independent signed edge derivatives
// sampled on the original sensor. Flat or occluded arms contribute nothing.
static int measure(const caracal_config_t &cfg, Image im,
                   const caracal_detection_t &d, Point *out) {
  Cam c = cfg.camera;
  if (!(cfg.detect_flags & CARACAL_FLAG_UNDISTORT))
    c.model = 0;
  H h;
  static_assert(sizeof(h) == sizeof d.board_h);
  memcpy(&h, d.board_h, sizeof h);
  const Opt &opt_rs = cfg.pose_options;
  const double rs_w2 =
      opt_rs.ang_vel_rad_s[0] * opt_rs.ang_vel_rad_s[0] +
      opt_rs.ang_vel_rad_s[1] * opt_rs.ang_vel_rad_s[1] +
      opt_rs.ang_vel_rad_s[2] * opt_rs.ang_vel_rad_s[2];
  const bool rs_active =
      (opt_rs.readout_time_s > 0.0 && rs_w2 > 1e-8 && im.h > 0);
  if (rs_active) {
    Quad qv;
    for (int k = 0; k < 4; ++k) {
      P ps{d.corners[2 * k], d.corners[2 * k + 1]};
      P ray = c.model ? unproject(c, ps)
                      : P{(ps.x - c.cx) / c.fx, (ps.y - c.cy) / c.fy};
      const double dt = opt_rs.readout_time_s *
                        (clamp(ps.y, 0.0, double(im.h - 1)) / im.h - 0.5);
      Vec r0 = expR({opt_rs.ang_vel_rad_s[0] * dt,
                     opt_rs.ang_vel_rad_s[1] * dt,
                     opt_rs.ang_vel_rad_s[2] * dt}) *
               Vec{ray.x, ray.y, 1.0};
      const double iz = 1.0 / max(1e-4, r0.z);
      qv[k] = {c.fx * (r0.x * iz) + c.cx, c.fy * (r0.y * iz) + c.cy};
    }
    h = fromQuad(qv, 0.5);
  }
  auto map = [&](double x, double y) {
    P p = h(x, y);
    if (rs_active) {
      const double rx = (p.x - c.cx) / c.fx, ry = (p.y - c.cy) / c.fy;
      double yt = clamp(p.y, 0.0, double(im.h - 1));
      P pt = p;
      for (int it = 0; it < 4; ++it) {
        const double dt = opt_rs.readout_time_s * (yt / im.h - 0.5);
        Vec qs = expR({-opt_rs.ang_vel_rad_s[0] * dt,
                       -opt_rs.ang_vel_rad_s[1] * dt,
                       -opt_rs.ang_vel_rad_s[2] * dt}) *
                 Vec{rx, ry, 1.0};
        if (qs.z <= 1e-4)
          break;
        P nr{qs.x / qs.z, qs.y / qs.z};
        pt = c.model ? project(c, nr)
                     : P{c.fx * nr.x + c.cx, c.fy * nr.y + c.cy};
        yt = clamp(pt.y, 0.0, double(im.h - 1));
      }
      return pt;
    }
    if (!c.model)
      return p;
    return project(c, {(p.x - c.cx) / c.fx, (p.y - c.cy) / c.fy});
  };
  int n = 0;
  double guard_sign = d.inverted ? -1. : 1.;
  auto locate = [&](double x, double y, double pitch, bool corner) {
    P p = map(x, y), a = map(x + pitch, y) - p, b = map(x, y + pitch) - p;
    if (!(p.x >= 1 && p.y >= 1 && p.x < im.w - 1 && p.y < im.h - 1 &&
          a.sq() > 16 && b.sq() > 16 && a.sq() < 1e7 && b.sq() < 1e7))
      return;
    const double sign = corner ? guard_sign : (d.inverted ? -1. : 1.);
    double sx = x > 0 ? -1 : 1, sy = y > 0 ? -1 : 1;
    auto scan = [&](P u, P v, double dir, double orth, double &offset) {
      double prev = 0, sum = 0, moment = 0;
      for (int j = -6; j <= 6; j++) {
        P at = p + u * (j * .025);
        double right = im(at + v * .13), left = im(at - v * .13);
        if (corner) {
          right = 0;
          for (int k = 0; k < 32; k++) {
            double val = im(at + v * (orth * (.09 + .023 * k)));
            if (val < 0)
              return false;
            right += val / 32;
          }
        }
        if (right < 0 || (!corner && left < 0))
          return false;
        double z = sign * (corner ? -dir * right : right - left);
        if (j > -6) {
          double w = max(0., z - prev);
          sum += w;
          moment += w * (j - .5) * .025;
        }
        prev = z;
      }
      if (sum < (corner ? 65 : 125))
        return false;
      offset = moment / sum;
      return true;
    };
    for (int it = 0; it < 3; it++) {
      double dx, dy;
      if (!scan(a, b, sx, sy, dx) || !scan(b, a, sy, sx, dy))
        return;
      p = p + a * dx + b * dy;
      if (it == 2 && max(abs(dx), abs(dy)) > (corner ? .08 : .04))
        return;
    }
    // A single slanted edge cannot have both bright diagonal samples
    // separated from both dark samples. Reject clipped or unsupported arms.
    auto sample = [&](double u, double v) { return im(p + a * u + b * v); };
    double tl = sample(-.13, -.13), tr = sample(.13, -.13),
           bl = sample(-.13, .13), br = sample(.13, .13);
    if (min({tl, tr, bl, br}) < 0)
      return;
    if (!corner) {
      if (min(sign * tl, sign * br) - max(sign * tr, sign * bl) < 30)
        return;
    } else {
      // Tangential and normal differences give two gradient vectors.
      // Reject a rank-one response even if a blurred diagonal crosses both.
      double dx = 0, dy = 0, tx = 0, ty = 0;
      for (int k = 0; k < 32; k++) {
        double f = .22 + .016 * k;
        double u = sample(-sx * .12, sy * f), v = sample(sx * .12, sy * f);
        double a = sample(sx * f, -sy * .12), b = sample(sx * f, sy * .12);
        double i = sample(0, sy * (f - .12)), j = sample(0, sy * (f + .12));
        double l = sample(sx * (f - .12), 0), r = sample(sx * (f + .12), 0);
        if (min({u, v, a, b, i, j, l, r}) < 0)
          return;
        dx += u - v;
        dy += a - b;
        tx += i - j;
        ty += l - r;
      }
      if (min(sign * dx, sign * dy) < 32 * 30 || abs(tx) > .45 * abs(dx) ||
          abs(ty) > .45 * abs(dy))
        return;
    }
    if (p.x >= 0 && p.y >= 0 && p.x < im.w && p.y < im.h)
      out[n++] = {x * cfg.side_m * (d.mirrored ? -1 : 1), y * cfg.side_m, p.x,
                  p.y};
  };
  if (cfg.profile == CARACAL_ARRAY16 || cfg.profile == CARACAL_GRID) {
    int radius = cfg.profile == CARACAL_GRID ? 3 : 7;
    double step = 1. / (radius == 3 ? 11 : 16);
    for (int y = -radius; y <= radius; y++)
      for (int x = -radius; x <= radius; x++)
        locate(x * step, y * step, step, false);
  } else {
    // Outer edge of the black guard, excluding the built-in quiet rim.
    double step = 1. / (cfg.profile == CARACAL_FAR ? 12 : 11);
    for (int i = 0; i < 4; i++)
      locate((i == 1 || i == 2 ? 5 : -5) * step, (i >= 2 ? 5 : -5) * step, step,
             true);
    // Payload-only inverted FAR markers report d.inverted == 1 while retaining a normal dark-on-white guard:
    if (n == 0 && d.inverted && cfg.profile == CARACAL_FAR) {
      guard_sign = 1.;
      for (int i = 0; i < 4; i++)
        locate((i == 1 || i == 2 ? 5 : -5) * step, (i >= 2 ? 5 : -5) * step,
               step, true);
    }
  }
  return n;
}
void finishPose(const caracal_config_t &cfg, Ws ws, Image image,
                caracal_detection_t &d) {
  Point corners[4];
  for (int i = 0; i < 4; i++) {
    double x = (i == 1 || i == 2 ? .5 : -.5) * cfg.side_m,
           y = (i < 2 ? -.5 : .5) * cfg.side_m;
    corners[i] = {d.mirrored ? -x : x, y, d.corners[2 * i],
                  d.corners[2 * i + 1]};
  }
  View v{corners, 4};
  Opt o = cfg.pose_options;
  o.image_height = image.h;
  if (o.readout_time_s) {
    auto pts = new (aligned(ws)) Point[CARACAL_MAX_POINTS];
    int n = measure(cfg, image, d, pts);
    if (n >= 4)
      v = {pts, n};
  }
  Pose p{};
  auto cam = cfg.camera;
  if (!(cfg.detect_flags & CARACAL_FLAG_UNDISTORT))
    cam.model = 0;
  bool est_ok = estimate(v, cam, o, p);
  if (!o.readout_time_s && (!est_ok || p.reproj_err_px > 0.55)) {
    auto pts = new (aligned(ws)) Point[CARACAL_MAX_POINTS];
    int n = measure(cfg, image, d, pts);
    if (n >= (est_ok ? 6 : 4)) {
      Pose p2{};
      if (estimate(View{pts, n}, cam, o, p2) &&
          (!est_ok || p2.pose_ambiguity == 2.0)) {
        p = p2;
        est_ok = true;
      }
    }
  }
  if (!est_ok) {
    d.pose_valid = 0;
    return;
  }
  d.pose_valid = 1;
  d.covariance_valid = p.covariance_valid;
  d.pose_ambiguity = p.pose_ambiguity;
  d.reproj_err_px = p.reproj_err_px;
  copy_n(p.pose.rotation, 9, d.rotation);
  copy_n(p.pose.translation, 3, d.translation);
  copy_n(p.pose_cov, 36, d.pose_cov);
}
} // namespace caracal::geo
namespace {
struct PosSpan {
  const void *data;
  size_t bytes;
};
template <size_t N> bool pos_disjoint(const PosSpan (&ranges)[N]) noexcept {
  for (size_t i = 0; i < N; ++i) {
    const auto a = reinterpret_cast<uintptr_t>(ranges[i].data);
    if (ranges[i].bytes > UINTPTR_MAX - a)
      return false;
    for (size_t j = 0; j < i; ++j) {
      const auto b = reinterpret_cast<uintptr_t>(ranges[j].data);
      if (a < b + ranges[j].bytes && b < a + ranges[i].bytes)
        return false;
    }
  }
  return true;
}
} // namespace
caracal_status_t caracal_extract_points(const caracal_config_t *cfg, Ws ws,
                                        const caracal_image_t *image,
                                        const caracal_detection_t *d,
                                        Point *out, int cap, int *count) {
  caracal_image_t mono{};
  const auto prepared = caracal::video::prepare(image, ws, cfg,
      {out, cap > 0 && size_t(cap) <= SIZE_MAX / sizeof(*out) ? size_t(cap)*sizeof(*out) : 0},
      count, {d,d ? sizeof(*d) : 0}, image ? (caracal::video::channels(image->format)==1 ? caracal_calibration_workspace_size(1) :
        caracal_workspace_size(image->width,image->height)) : 0, mono);
  if (prepared != CARACAL_OK) return prepared;
  auto *gray = mono.data;
  int w=mono.width, h=mono.height, stride=int(mono.stride_bytes);

  if (!count)
    return CARACAL_INVALID_ARGUMENT;
  if (!cfg || !gray || !d || !ws.data || !out || cap < 1 ||
      size_t(cap) > SIZE_MAX / sizeof(*out) ||
      !caracal_workspace_size(w, h) || stride < w ||
      int64_t(stride) * h > INT32_MAX) {
    if ((!cfg || pos_disjoint({{cfg, sizeof(*cfg)}, {count, sizeof(*count)}})) &&
        (!d || pos_disjoint({{d, sizeof(*d)}, {count, sizeof(*count)}})))
      *count = 0;
    return CARACAL_INVALID_ARGUMENT;
  }
  if (!pos_disjoint({{cfg, sizeof(*cfg)},
                     {d, sizeof(*d)},
                     {out, size_t(cap) * sizeof(*out)},
                     {count, sizeof(*count)},
                     {gray, size_t(h - 1) * size_t(stride) + size_t(w)},
                     {ws.data, ws.bytes}}))
    return CARACAL_INVALID_ARGUMENT;
  *count = 0;
  if (cfg->abi_version != 1 || cfg->struct_size != sizeof(*cfg) ||
      cfg->camera.abi_version != 1 ||
      cfg->camera.struct_size != sizeof(cfg->camera) ||
      d->abi_version != 1 || d->struct_size != sizeof(*d))
    return CARACAL_ABI_MISMATCH;
  Opt opt = cfg->pose_options;
  opt.image_height = h;
  const uint32_t max_id = cfg->profile >= CARACAL_ARRAY16 ? 4096u : 3664u;
  if (cfg->reserved || cfg->profile > CARACAL_SC2 || cfg->backend > 5 ||
      (cfg->detect_flags & ~127u) ||
      std::popcount(cfg->erasure_mask) > 16 ||
      (cfg->profile >= CARACAL_ARRAY16 && cfg->erasure_mask) ||
      !std::isfinite(cfg->offset_x_px) || !std::isfinite(cfg->offset_y_px) ||
      !(std::abs(cfg->offset_x_px) < 1e7 && std::abs(cfg->offset_y_px) < 1e7) ||
      !options(opt) || unsigned(d->profile) != cfg->profile ||
      unsigned(d->id) >= max_id || unsigned(d->mirrored) > 1u ||
      unsigned(d->inverted) > 1u || d->mesh_count < 0 ||
      d->mesh_count > 225 ||
      !(d->pose_valid == 0 ||
        (d->pose_valid == 1 && load(d->rotation, d->translation).valid())) ||
      !(cfg->side_m > 0 && cfg->side_m <= 1e6) || !camera(cfg->camera))
    return CARACAL_INVALID_ARGUMENT;
  for (double v : d->corners)
    if (!std::isfinite(v))
      return CARACAL_INVALID_ARGUMENT;
  for (double v : d->board_h)
    if (!std::isfinite(v))
      return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < caracal_calibration_workspace_size(1))
    return CARACAL_BUFFER_TOO_SMALL;
  auto pts = new (aligned(ws)) Point[CARACAL_MAX_POINTS];
  if (cfg->profile == CARACAL_SC2) {
    unsigned char *base = aligned(ws);
    size_t pts_bytes = ((CARACAL_MAX_POINTS * sizeof(Point)) + 63u) & ~size_t(63u);
    size_t avail = ws.bytes - size_t(base - static_cast<unsigned char *>(ws.data));
    caracal_workspace_t sub_ws{pts_bytes < avail ? (base + pts_bytes) : nullptr,
                               pts_bytes < avail ? (avail - pts_bytes) : 0};
    *count = caracal::sc2_extract_points(*cfg, sub_ws, gray, w, h, stride, *d, pts,
                                CARACAL_MAX_POINTS);
  } else {
    *count = measure(*cfg, {gray, w, h, stride}, *d, pts);
  }
  if (cap < *count)
    return CARACAL_BUFFER_TOO_SMALL;
  std::copy_n(pts, *count, out);
  return CARACAL_OK;
}
