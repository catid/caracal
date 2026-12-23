#include <caracal/caracal.h>
#ifndef CARACAL_ABI_VERSION
#include <caracal_ms/caracal_ms.h>
#endif
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>
int main() {
  constexpr int n = 480;
  for (int i = 0; i < 5; ++i) {
    auto p = (caracal_profile_t)i;
    std::vector<unsigned char> a(n * n, 128), s(caracal_workspace_size(n, n));
    double width = i == 2 ? 192 : 220;
#ifdef CARACAL_ABI_VERSION
    caracal_config_t c;
    caracal_config_init(&c);
    c.profile = p;
    c.camera.fx = c.camera.fy = 600;
    c.camera.cx = c.camera.cy = 239.5;
    c.side_m = .5;
    caracal_detection_t d;
    caracal_detection_init(&d);
#else
    cms_print pr{i == 3 ? CMS_M1 : CMS_M3, 0};
    cms_config mc{pr, 600, 600, 239.5, 239.5, 1};
    cms_detection md{};
    if (i >= 3)
      s.resize(cms_workspace_size(n, n));
    caracal_config_t c{p, 600, 600, 239.5, 239.5, .5, 0, 0};
    caracal_detection_t d{};
#endif
    for (int y = 0; y < n; y++)
      for (int x = 0; x < n; x++) {
        double u = (x - 239.5) / width, v = (y - 239.5) / width;
        if (u < -.5 || u > .5 || v < -.5 || v > .5)
          continue;
        int b =
#ifndef CARACAL_ABI_VERSION
            i >= 3 ? cms_ink(pr, 195, u, v) :
#endif
                   caracal_ink(p, 195, 0, u, v);
        a[y * n + x] = 12 + 223 * b;
      }
    auto run = [&]() {
#ifdef CARACAL_ABI_VERSION
      int count = 0;
      return caracal_detect(&c, {s.data(), s.size()}, a.data(), n, n, n, &d, 1,
                            &count) == 0 &&
             count == 1 && d.id == 195 && d.pose_valid;
#else
      if (i >= 3)
        return cms_detect(&mc, s.data(), s.size(), a.data(), n, n, n, &md) ==
                   1 &&
               md.id == 195;
      return caracal_detect(&c, {s.data(), s.size()}, a.data(), n, n, n, &d,
                            1) == 1 &&
             d.id == 195 && d.pose_valid;
#endif
    };
    if (!run()) {
      printf("%d miss\n", i);
      continue;
    }
    double us[9];
    for (double &t : us) {
      auto start = std::chrono::steady_clock::now();
      for (int k = 0; k < 12; k++)
        if (!run())
          return 2;
      t = std::chrono::duration<double, std::micro>(
              std::chrono::steady_clock::now() - start)
              .count() /
          12;
    }
    std::sort(us, us + 9);
    printf("%d median %.3f us %.2f fps range %.3f..%.3f\n", i, us[4],
           1e6 / us[4], us[0], us[8]);
    fflush(stdout);
  }
}
