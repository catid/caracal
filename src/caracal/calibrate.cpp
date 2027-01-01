#include "geometry.hpp"
using namespace caracal::geo;
size_t caracal_calibration_workspace_size(int count) {
  return count > 0 && count <= 1024 ? 262208 + size_t(count) * 2048 : 0;
}
namespace caracal::geo {
namespace {
struct Frame {
  T pose, next;
  Block<6> local;
  double cross[6][9], inv[6][6];
};
static_assert(sizeof(Frame) <= 2048);
struct Model {
  Cam cam;
  T link;
};
double &parameter(Cam &c, int k) {
  switch (k) {
  case 0:
    return c.fx;
  case 1:
    return c.fy;
  case 2:
    return c.cx;
  case 3:
    return c.cy;
  case 4:
    return c.k1;
  case 5:
    return c.k2;
  case 6:
    return c.model == 1 ? c.p1 : c.k3;
  case 7:
    return c.model == 1 ? c.p2 : c.k4;
  default:
    return c.k3;
  }
}
// Zero-skew Zhang constraints h1' B h2=0 and h1' B h1=h2' B h2.
// Pixel coordinates centered and scaled by image width. Fix B33=1.
bool zhang(const View *v, int n, int w, int, Cam &c) {
  Block<4> m;
  for (int i = 0; i < n; i++) {
    H f;
    if (!homography(v[i], nullptr, f))
      return false;
    Vec a{(f.a - c.cx * f.g) / w, (f.d - c.cy * f.g) / w, f.g},
        b{(f.b - c.cx * f.h) / w, (f.e - c.cy * f.h) / w, f.h};
    auto constraint = [&](Vec x, Vec y) {
      double row[] = {x.x * y.x, x.y * y.y, x.x * y.z + x.z * y.x,
                      x.y * y.z + x.z * y.y};
      m.add(row, -x.z * y.z, 1 / max(1e-25, x.sq() * y.sq()));
    };
    constraint(a, b);
    constraint(a + b, a - b);
  }
  double d[4];
  if (!m.solve(d) || d[0] <= 0 || d[1] <= 0)
    return false;
  double x = -d[2] / d[0], y = -d[3] / d[1], s = 1 + d[2] * x + d[3] * y;
  if (!(s > 0 && abs(x) < .6 && abs(y) < .6))
    return false;
  c.fx = w * sqrt(s / d[0]);
  c.fy = w * sqrt(s / d[1]);
  c.cx += w * x;
  c.cy += w * y;
  return c.fx > .12 * w && c.fy > .12 * w && c.fx < 10 * w && c.fy < 10 * w;
}
// Orthogonal factor of the rotation sum. Used also for Park-Martin's
// log-vector cross moment after completing a rank-two basis.
bool orthogonal_factor(Rot m, Rot &out) {
  for (int i = 0; i < 45; i++) {
    Vec x = m.b.cross(m.c), y = m.c.cross(m.a), z = m.a.cross(m.b);
    double det = x.dot(m.a);
    if (!(det > 1e-22))
      return false;
    Rot q{(m.a + x * (1 / det)) * .5, (m.b + y * (1 / det)) * .5,
          (m.c + z * (1 / det)) * .5};
    m = q;
    if (m.valid()) {
      out = axes(m.a, m.b);
      return true;
    }
  }
  return false;
}
struct Stats {
  double sum[2]{};
  int n[2]{};
};
struct Survey {
  const View *left, *right;
  int count, dim;
  Frame *frames;
  Cam second{};
  bool stereo() const { return right != nullptr; }
  // Each board pose owns one 6x6 diagonal block. Only the lens or
  // inter-camera transform couples the views.
  double evaluate(const Model &model, bool trial, Block<9> *g,
                  Stats *stats = nullptr,
                  caracal_view_result_t *results = nullptr) {
    double cost = 0;
    if (g)
      *g = {};
    for (int i = 0; i < count; i++) {
      auto &f = frames[i];
      T pose = trial ? f.next : f.pose;
      if (g) {
        f.local = {};
        memset(f.cross, 0, sizeof f.cross);
      }
      int kept = 0;
      double sum = 0;
      for (int eye = 0; eye < 1 + int(stereo()); eye++) {
        View v = eye ? right[i] : left[i];
        const Cam &c = eye ? second : model.cam;
        for (int j = 0; j < v.count; j++) {
          Point p = v.points[j];
          Vec a = pose.r * obj(p), z = a + pose.t, y = eye ? model.link * z : z;
          P u = pixel(c, y), e = img(p) - u;
          double r = e.sq();
          if (!(r < bad))
            return bad;
          // Cauchy IRLS. The 2-pixel scale leaves derivative continuity
          // through the independent 3-pixel diagnostic inlier threshold.
          cost += 4 * log1p(.25 * r);
          if (r <= 9) {
            kept++;
            sum += r;
            if (stats) {
              stats->n[eye]++;
              stats->sum[eye] += r;
            }
          }
          if (!g || (stats && r > 9))
            continue;
          double w = stats ? 1. : 1 / (1 + .25 * r);
          Vec gx{}, gy{};
          for (int k = 0; k < 3; k++) {
            Vec q = y;
            double step = 1e-7 * y.z;
            q[k] += step;
            P d = (pixel(c, q) - u) * (1 / step);
            gx[k] = d.x;
            gy[k] = d.y;
          }
          double dx[9]{}, dy[9]{};
          if (!stereo()) {
            for (int k = 0; k < dim; k++) {
              Cam moved = c;
              double step = k < 4 ? 1e-4 : 1e-7;
              parameter(moved, k) += step;
              P d = (pixel(moved, y) - u) * (1 / step);
              dx[k] = d.x;
              dy[k] = d.y;
            }
          } else if (eye) {
            Vec b = model.link.r * z, ax = b.cross(gx), ay = b.cross(gy);
            for (int k = 0; k < 3; k++) {
              dx[k] = ax[k];
              dy[k] = ay[k];
              dx[k + 3] = gx[k];
              dy[k + 3] = gy[k];
            }
            gx = model.link.r.tr() * gx;
            gy = model.link.r.tr() * gy;
          }
          auto add = [&](Vec grad, double *global, double residual) {
            Vec rot = a.cross(grad);
            double local[] = {rot.x, rot.y, rot.z, grad.x, grad.y, grad.z};
            f.local.add(local, residual, w);
            g->add(global, residual, w);
            for (int k = 0; k < 6; k++)
              for (int l = 0; l < dim; l++)
                f.cross[k][l] += w * local[k] * global[l];
          };
          add(gx, dx, e.x);
          add(gy, dy, e.y);
        }
      }
      if (results)
        results[i] = {pose.save(), sqrt(sum / max(1, kept)), kept};
      if (stats && kept < 4)
        return bad;
    }
    return cost;
  }
  bool reduce(Block<9> &g, double lambda) {
    for (int k = 0; k < dim; k++)
      g.a[k][k] *= 1 + lambda;
    for (int i = 0; i < count; i++) {
      auto &f = frames[i];
      if (!f.local.inverse(f.inv, lambda))
        return false;
      for (int j = 0; j < dim; j++)
        for (int a = 0; a < 6; a++) {
          double w = 0;
          for (int b = 0; b < 6; b++)
            w += f.cross[b][j] * f.inv[b][a];
          g.b[j] -= w * f.local.b[a];
          for (int k = 0; k < dim; k++)
            g.a[j][k] -= w * f.cross[a][k];
        }
    }
    return true;
  }
  bool initialize(Model &m, int width, int height) {
    if (stereo()) {
      auto viewCost = [](View v, const Cam &c, T pose) {
        double sum = 0;
        for (int j = 0; j < v.count; ++j) {
          Point p = v.points[j];
          P u = pixel(c, pose * obj(p)), e = img(p) - u;
          double r = e.sq();
          if (!(r < bad))
            return bad;
          sum += 4 * log1p(.25 * r);
        }
        return sum;
      };
      // Retain both planar IPPE branches per eye so near-frontal narrow crops
      // (where monocular FMA rounding can tie the two branches) are jointly
      // disambiguated across all synchronized stereo pairs.
      struct PairSeeds {
        T a[2], b[2];
      };
      auto ps = reinterpret_cast<PairSeeds *>(frames + count);
      // Note: Frame is 1088 B <= 2048 B, leaving >= 960 B * count + 262 KiB free,
      // and PairSeeds is 4 * sizeof(T) = 384 B * count.
      for (int i = 0; i < count; i++) {
        if (!seeds(left[i], m.cam, ps[i].a[0], ps[i].a[1]) ||
            !seeds(right[i], second, ps[i].b[0], ps[i].b[1]))
          return false;
      }
      double best_cost = bad;
      T best_link{};
      auto tryLink = [&](T cand_link) {
        if (!cand_link.valid())
          return;
        double total = 0;
        for (int k = 0; k < count; ++k) {
          double c0 = viewCost(left[k], m.cam, ps[k].a[0]) +
                      viewCost(right[k], second, cand_link * ps[k].a[0]);
          double c1 = viewCost(left[k], m.cam, ps[k].a[1]) +
                      viewCost(right[k], second, cand_link * ps[k].a[1]);
          frames[k].next = (c1 < c0) ? ps[k].a[1] : ps[k].a[0];
          total += min(c0, c1);
          if (!(total < bad))
            return;
        }
        if (total < best_cost) {
          best_cost = total;
          best_link = cand_link;
          for (int k = 0; k < count; ++k)
            frames[k].pose = frames[k].next;
        }
      };
      Rot mean0{{}, {}, {}};
      Vec t0{};
      for (int i = 0; i < count; ++i) {
        T l0 = ps[i].b[0] * ps[i].a[0].inv();
        mean0.a = mean0.a + l0.r.a;
        mean0.b = mean0.b + l0.r.b;
        mean0.c = mean0.c + l0.r.c;
        t0 = t0 + l0.t;
        for (int ca = 0; ca < 2; ++ca)
          for (int cb = 0; cb < 2; ++cb)
            tryLink(ps[i].b[cb] * ps[i].a[ca].inv());
      }
      T avg_link{{}, t0 * (1. / count)};
      if (orthogonal_factor(mean0, avg_link.r))
        tryLink(avg_link);
      if (!(best_cost < bad))
        return false;
      // Rotation-average the branch-consistent per-view links around best_link.
      Rot mean_in{{}, {}, {}};
      Vec t_in{};
      int nin = 0;
      for (int i = 0; i < count; ++i) {
        T a_sel = frames[i].pose;
        double e0 = viewCost(right[i], second, ps[i].b[0]) +
                    (ps[i].b[0].t - (best_link * a_sel).t).sq() * 1e3;
        double e1 = viewCost(right[i], second, ps[i].b[1]) +
                    (ps[i].b[1].t - (best_link * a_sel).t).sq() * 1e3;
        T lk = ((e1 < e0) ? ps[i].b[1] : ps[i].b[0]) * a_sel.inv();
        if (logR(lk.r * best_link.r.tr()).len() < 0.35) {
          mean_in.a = mean_in.a + lk.r.a;
          mean_in.b = mean_in.b + lk.r.b;
          mean_in.c = mean_in.c + lk.r.c;
          t_in = t_in + lk.t;
          ++nin;
        }
      }
      if (nin > 0) {
        T refined{{}, t_in * (1. / nin)};
        if (orthogonal_factor(mean_in, refined.r))
          tryLink(refined);
      }
      m.link = best_link;
      return m.link.valid();
    }
    // Evaluate several equidistant scales before BA. Outermost rays
    // can lie beyond the horizon for too short a trial focal length.
    double best = bad;
    Cam initial = m.cam;
    for (double scale : {0., .33, .36, .4, .45, .55, .75, 1., 1.4, 2., 3.}) {
      Model trial{initial, {}};
      if (!scale) {
        if (!zhang(left, count, width, height, trial.cam))
          continue;
      } else
        trial.cam.fx = trial.cam.fy = scale * width;
      bool ok = true;
      for (int i = 0; i < count; i++) {
        T alt;
        if (!seeds(left[i], trial.cam, frames[i].next, alt)) {
          ok = false;
          break;
        }
      }
      if (ok) {
        double score = evaluate(trial, true, nullptr);
        if (score < best) {
          m = trial;
          best = score;
          for (int i = 0; i < count; i++)
            frames[i].pose = frames[i].next;
        }
      }
    }
    return best < bad;
  }
  caracal_status_t run(Model &m, int &iterations, double (&cov)[9][9],
                       Stats &stats, caracal_view_result_t *out) {
    double lambda = 1e-3;
    Block<9> g;
    for (int k = 0; k < 100; k++) {
      iterations = k + 1;
      double cost = evaluate(m, false, &g);
      if (cost >= bad)
        return CARACAL_DEGENERATE;
      if (cost < 1e-18)
        break;
      double d[9];
      if (!reduce(g, lambda) || !g.solve(d, 0, dim))
        return CARACAL_DEGENERATE;
      Model next = m;
      if (stereo())
        next.link = m.link.plus(d);
      else
        for (int j = 0; j < dim; j++)
          parameter(next.cam, j) += d[j];
      double step_sq = 0;
      for (int j = 0; j < dim; ++j)
        step_sq += d[j] * d[j];
      for (int i = 0; i < count; i++) {
        auto &f = frames[i];
        double local[6]{};
        for (int j = 0; j < 6; j++) {
          double b = f.local.b[j];
          for (int a = 0; a < dim; a++)
            b -= f.cross[j][a] * d[a];
          for (int a = 0; a < 6; a++)
            local[a] += f.inv[a][j] * b;
        }
        for (int j = 0; j < 6; ++j)
          step_sq += local[j] * local[j];
        f.next = f.pose.plus(local);
      }
      double score = camera(next.cam) && next.link.valid()
                         ? evaluate(next, true, nullptr)
                         : bad;
      if (score < cost) {
        m = next;
        for (int i = 0; i < count; i++)
          frames[i].pose = frames[i].next;
        lambda = max(1e-12, lambda * .3);
        if (cost - score < 1e-11 * (1 + cost) || step_sq < 1e-22)
          break;
      } else if (step_sq < 1e-20) {
        break;
      } else if ((lambda *= 8) > 1e10)
        return CARACAL_NO_CONVERGENCE;
      if (k == 99)
        return CARACAL_NO_CONVERGENCE;
    }
    if (evaluate(m, false, &g, &stats, out) >= bad)
      return CARACAL_DEGENERATE;
    double raw_diag[9]{};
    for (int i = 0; i < dim; ++i) {
      raw_diag[i] = g.a[i][i];
      if (!(raw_diag[i] > 0.0 && isfinite(raw_diag[i])))
        return CARACAL_DEGENERATE;
    }
    if (!reduce(g, 0) || !g.inverse(cov, 0, dim))
      return CARACAL_DEGENERATE;
    // Scale-invariant Variance Inflation Factor (VIF_i = (S^{-1})_{ii} * (H_cc)_{ii} = 1 / (1 - R_i^2)):
    // rejects focal-depth / parallel-tilt / gauge rank deficiency that Jacobi rescaling would mask!
    for (int i = 0; i < dim; ++i) {
      if (!(g.a[i][i] > 1e-7 * raw_diag[i] && cov[i][i] > 0.0 &&
            isfinite(cov[i][i]) && cov[i][i] * raw_diag[i] < 1e7))
        return CARACAL_DEGENERATE;
    }
    int total = stats.n[0] + stats.n[1], dof = 2 * total - 6 * count - dim;
    if (dof <= 0 || stats.n[0] < 4 || (stereo() && stats.n[1] < 4))
      return CARACAL_DEGENERATE;
    double variance = (stats.sum[0] + stats.sum[1]) / dof;
    for (int i = 0; i < dim; i++)
      for (int j = 0; j < dim; j++)
        cov[i][j] *= variance;
    return CARACAL_OK;
  }
};
caracal_status_t validate(const View *v, int n, Ws ws) {
  size_t bytes = caracal_calibration_workspace_size(n);
  if (!v || !ws.data || !bytes || n < 3)
    return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < bytes)
    return CARACAL_BUFFER_TOO_SMALL;
  int total = 0;
  for (int i = 0; i < n; i++)
    if (!good(v[i]) || (total += v[i].count) > 1000000)
      return CARACAL_INVALID_ARGUMENT;
  return CARACAL_OK;
}
} // namespace
} // namespace caracal::geo
caracal_status_t caracal_calibrate(int model, int w, int h, const View *v,
                                   int n, Ws ws, caracal_calibration_t *out,
                                   caracal_view_result_t *views) {
  using namespace std;
  if (!out || unsigned(model) > 2 || w < 32 || w > 65536 || h < 32 || h > 65536)
    return CARACAL_INVALID_ARGUMENT;
  auto status = validate(v, n, ws);
  if (status)
    return status;
  *out = {};
  Model m{};
  caracal_camera_init(&m.cam);
  m.cam.model = model;
  m.cam.cx = (w - 1) * .5;
  m.cam.cy = (h - 1) * .5;
  Survey s{v, nullptr, n,
           model == 0   ? 4
           : model == 1 ? 9
                        : 8,
           new (aligned(ws)) Frame[n]};
  if (!s.initialize(m, w, h))
    return CARACAL_DEGENERATE;
  double cov[9][9];
  Stats stats;
  status = s.run(m, out->iterations, cov, stats, views);
  if (status) {
    out->flags = CARACAL_SINGULAR;
    return status;
  }
  out->camera = m.cam;
  out->inliers = stats.n[0];
  out->rms_px = sqrt(stats.sum[0] / stats.n[0]);
  out->sigma_fx = sqrt(cov[0][0]);
  out->sigma_fy = sqrt(cov[1][1]);
  out->sigma_cx = sqrt(cov[2][2]);
  out->sigma_cy = sqrt(cov[3][3]);
  for (int i = 4; i < s.dim; i++)
    out->sigma_dist[i - 4] = sqrt(cov[i][i]);
  out->min_tilt_deg = 180;
  double sum = 0, sq = 0;
  for (int i = 0; i < n; i++) {
    T p = s.frames[i].pose;
    Vec normal = p.r.c;
    double angle =
        atan2(sqrt(normal.x * normal.x + normal.y * normal.y), abs(normal.z)) *
        180 / numbers::pi;
    sum += angle;
    sq += angle * angle;
    out->min_tilt_deg = min(out->min_tilt_deg, angle);
    out->max_tilt_deg = max(out->max_tilt_deg, angle);
    for (int j = 0; j < v[i].count; j++) {
      auto point = v[i].points[j];
      if ((pixel(m.cam, p * obj(point)) - img(point)).sq() > 9)
        continue;
      if (point.img_x < 0 || point.img_x >= w || point.img_y < 0 ||
          point.img_y >= h)
        continue;
      int cell = int(4 * point.img_x / w) + 4 * int(4 * point.img_y / h);
      out->cell_counts[cell]++;
      out->fov_coverage_mask |= uint16_t(1 << cell);
    }
  }
  out->filled_cells = popcount(out->fov_coverage_mask);
  out->tilt_span_deg = out->max_tilt_deg - out->min_tilt_deg;
  out->tilt_std_deg = sqrt(max(0., sq / n - sum * sum / (n * n)));
  // Angles are periodic. Center before taking the second moment so a
  // nearly upside-down board does not appear to span a full revolution.
  for (int axis = 0; axis < 3; ++axis) {
    auto angle = [axis](Rot r) {
      if (!axis)
        return atan2(r.a.y, r.a.x);
      if (axis == 1)
        return atan2(-r.a.z, sqrt(r.a.x * r.a.x + r.a.y * r.a.y));
      return atan2(r.b.z, r.c.z);
    };
    double x = 0, y = 0, sum2 = 0;
    for (int i = 0; i < n; ++i) {
      double a = angle(s.frames[i].pose.r);
      x += cos(a);
      y += sin(a);
    }
    // Uniform antipodal samples have no unique circular mean. Use
    // the zero-angle camera axis as the deterministic reference.
    double mean = x * x + y * y > 1e-24 * n * n ? atan2(y, x) : 0.;
    for (int i = 0; i < n; ++i) {
      double d = angle(s.frames[i].pose.r) - mean;
      double a = atan2(sin(d), cos(d));
      sum2 += a * a;
    }
    double spread = sqrt(sum2 / n) * 180 / numbers::pi;
    if (axis == 0)
      out->yaw_std_deg = spread;
    else if (axis == 1)
      out->pitch_std_deg = spread;
    else
      out->roll_std_deg = spread;
  }
  if (out->filled_cells < 12)
    out->flags |= CARACAL_WEAK_COVERAGE;
  if (out->tilt_span_deg < 15 || out->tilt_std_deg < 5)
    out->flags |= CARACAL_WEAK_TILT;
  return CARACAL_OK;
}
caracal_status_t caracal_calibrate_stereo(const Cam *a, const Cam *b,
                                          const View *x, const View *y, int n,
                                          Ws ws, caracal_stereo_t *out,
                                          caracal_view_result_t *views) {
  using namespace std;
  if (!a || !b || !out)
    return CARACAL_INVALID_ARGUMENT;
  if (a->abi_version != 1 || a->struct_size != sizeof(*a) ||
      b->abi_version != 1 || b->struct_size != sizeof(*b))
    return CARACAL_ABI_MISMATCH;
  if (!camera(*a) || !camera(*b))
    return CARACAL_INVALID_ARGUMENT;
  auto status = validate(x, n, ws);
  if (!status)
    status = validate(y, n, ws);
  if (status)
    return status;
  *out = {};
  Model m{*a, {}};
  Survey s{x, y, n, 6, new (aligned(ws)) Frame[n], *b};
  if (!s.initialize(m, 0, 0))
    return CARACAL_DEGENERATE;
  double cov[9][9];
  Stats stats;
  status = s.run(m, out->iterations, cov, stats, views);
  if (status)
    return status;
  out->camera1_to_camera2 = m.link.save();
  out->baseline_m = m.link.t.len();
  out->inliers = stats.n[0] + stats.n[1];
  out->rms_px = sqrt((stats.sum[0] + stats.sum[1]) / out->inliers);
  out->rms_left_px = sqrt(stats.sum[0] / stats.n[0]);
  out->rms_right_px = sqrt(stats.sum[1] / stats.n[1]);
  Vec u = m.link.t.unit();
  double var = 0;
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++) {
      out->pose_cov[6 * i + j] = cov[i][j];
      if (i >= 3 && j >= 3)
        var += u[i - 3] * u[j - 3] * cov[i][j];
    }
  out->covariance_valid = 1;
  out->sigma_baseline_m = sqrt(max(0., var));
  return CARACAL_OK;
}

// F_i X C_i is constant. F_i is gripper-to-base for a moving camera,
// base-to-gripper for a fixed camera. Hence A = inv(F_i) F_j,
// B = C_i inv(C_j). Park-Martin initializes R_X by aligning log B to log A.
caracal_status_t caracal_calibrate_hand_eye(int mode, const Tf *g, const Tf *c,
                                            int n, Ws ws,
                                            caracal_hand_eye_t *out) {
  using namespace std;
  if (!g || !c || !out || !ws.data || unsigned(mode) > 1 || n < 3 || n > 1024)
    return CARACAL_INVALID_ARGUMENT;
  if (ws.bytes < caracal_calibration_workspace_size(n))
    return CARACAL_BUFFER_TOO_SMALL;
  *out = {};
  struct Motion {
    T a, b;
  };
  auto pairs = new (aligned(ws)) Motion[2 * n];
  int used = 0;
  for (int i = 0; i < n; i++) {
    T r = load(g[i]), b = load(c[i]);
    if (!r.valid() || !b.valid())
      return CARACAL_INVALID_ARGUMENT;
    // Include reference pairs so that a half-turn increment cannot
    // remove the only independent axis from the initialization.
    for (int j : {i - 1, 0}) {
      if (j < 0 || i == 0)
        continue;
      T prev = load(g[j]);
      pairs[used++] = {mode ? prev * r.inv() : prev.inv() * r,
                       load(c[j]) * b.inv()};
      if (i == 1)
        break;
    }
  }
  Rot cross{{}, {}, {}};
  Vec first{}, second{};
  double excitation = 0;
  for (int i = 0; i < used; i++) {
    auto a = logR(pairs[i].a.r), b = logR(pairs[i].b.r);
    if (max(a.len(), b.len()) > numbers::pi - 1e-5)
      continue;
    cross.a = cross.a + a * b.x;
    cross.b = cross.b + a * b.y;
    cross.c = cross.c + a * b.z;
    if (first.sq() < 1e-6) {
      first = a;
      second = b;
    }
    excitation =
        max(excitation, min(first.cross(a).len(), second.cross(b).len()));
  }
  if (excitation < 1e-5)
    return CARACAL_DEGENERATE;
  // The cofactor matrix completes a rank-two cross moment without
  // disturbing its left or right singular vectors.
  double scale = max({cross.a.len(), cross.b.len(), cross.c.len()});
  if (scale < 1e-9)
    return CARACAL_DEGENERATE;
  Rot p{cross.a * (1 / scale), cross.b * (1 / scale), cross.c * (1 / scale)};
  T x;
  if (!orthogonal_factor({p.a + p.b.cross(p.c), p.b + p.c.cross(p.a), p.c + p.a.cross(p.b)},
             x.r))
    return CARACAL_DEGENERATE;
  Block<3> tr;
  for (int i = 0; i < used; i++) {
    auto [a, b] = pairs[i];
    Vec rhs = x.r * b.t - a.t;
    for (int j = 0; j < 3; j++) {
      double row[] = {a.r.a[j], a.r.b[j], a.r.c[j]};
      row[j] -= 1;
      tr.add(row, rhs[j]);
    }
  }
  double t[3];
  if (!tr.solve(t))
    return CARACAL_DEGENERATE;
  x.t = vec(t);
  auto eval = [&](T solution, Block<6> *eq, double &rot, double &trans) {
    rot = trans = 0;
    double cost = 0;
    if (eq)
      *eq = {};
    for (int i = 0; i < used; i++) {
      auto [a, b] = pairs[i];
      auto error = [&](T s) {
        T lhs = a * s, rhs = s * b;
        Vec r = logR(lhs.r * rhs.r.tr()), d = lhs.t - rhs.t;
        return array<double, 6>{r.x, r.y, r.z, d.x, d.y, d.z};
      };
      auto e = error(solution);
      double z = 0;
      for (int k = 0; k < 6; k++) {
        z += e[k] * e[k];
        (k < 3 ? rot : trans) += e[k] * e[k];
      }
      cost += log1p(z * 1e4) * 1e-4;
      if (!eq)
        continue;
      double j[6][6];
      for (int k = 0; k < 6; k++) {
        double delta[6]{};
        delta[k] = 1e-7;
        auto moved = error(solution.plus(delta));
        for (int u = 0; u < 6; u++)
          j[u][k] = (moved[u] - e[u]) * 1e7;
      }
      for (int k = 0; k < 6; k++)
        eq->add(j[k], -e[k], 1 / (1 + z * 1e4));
    }
    return cost;
  };
  Block<6> eq;
  double r, d, lambda = .001;
  for (int i = 0; i < 60; i++) {
    out->iterations = i + 1;
    double e = eval(x, &eq, r, d), step[6];
    if (!eq.solve(step, lambda))
      return CARACAL_DEGENERATE;
    T y = x.plus(step);
    double next = eval(y, nullptr, r, d);
    if (next <= e) {
      x = y;
      lambda *= .2;
      if (e - next < 1e-15)
        break;
    } else if (vec(step).sq() + vec(step + 3).sq() < 1e-22)
      break;
    else
      lambda *= 8;
    if (i == 59)
      return CARACAL_NO_CONVERGENCE;
  }
  eval(x, &eq, r, d);
  if (!x.valid() || !covariance(eq, (r + d) / (6 * (used - 1)), out->pose_cov))
    return CARACAL_DEGENERATE;
  out->covariance_valid = 1;
  out->transform = x.save();
  out->rot_err_rad = sqrt(r / used);
  out->trans_err_m = sqrt(d / used);
  return CARACAL_OK;
}
