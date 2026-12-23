#include <caracal/caracal.h>
#include <charconv>
#include <fstream>
#include <iostream>
#include <string_view>
#include <vector>
using namespace std;
template <class T> bool parse(string_view v, T &out) {
  auto r = from_chars(v.data(), v.data() + v.size(), out);
  return r.ec == errc{} && r.ptr == v.data() + v.size();
}
int main(int argc, char **argv) {
  caracal_render_options_t o;
  caracal_render_options_init(&o);
  auto help = []() {
    cerr << "Usage: caracal_gen [--profile FAR|GRID|ARRAY16|M1|M3] [--id N] "
            "[--side-mm N] [--pixels N] [--quiet fraction] [--circle diameter "
            "| --rect WxH] file.svg|file.pgm\n";
    return 2;
  };
  if (argc < 2 || argc % 2)
    return help();
  for (int i = 1; i < argc - 1; i += 2) {
    string_view k = argv[i], v = argv[i + 1];
    if (k == "--profile") {
      const char *names[] = {"FAR", "GRID", "ARRAY16", "M1", "M3"};
      o.profile = 0;
      while (o.profile < 5 && v != names[o.profile])
        o.profile++;
    } else if (k == "--circle") {
      o.logo = 2;
      if (!parse(v, o.logo_width))
        return help();
      o.logo_height = o.logo_width;
    } else if (k == "--rect") {
      o.logo = 1;
      auto pos = v.find('x');
      if (pos == v.npos || !parse(v.substr(0, pos), o.logo_width) ||
          !parse(v.substr(pos + 1), o.logo_height))
        return help();
    } else if (!((k == "--id" && parse(v, o.id)) ||
                 (k == "--pixels" && parse(v, o.pixels)) ||
                 (k == "--side-mm" && parse(v, o.side_mm)) ||
                 (k == "--quiet" && parse(v, o.quiet))))
      return help();
  }
  string_view dest = argv[argc - 1];
  uint64_t mask;
  if (caracal_logo_mask(&o, &mask) ||
      !(dest.ends_with(".pgm") || dest.ends_with(".svg")))
    return help();
  ofstream f(argv[argc - 1], ios::binary);
  if (!f)
    return 1;
  if (dest.ends_with(".pgm")) {
    vector<uint8_t> img(o.pixels * o.pixels);
    if (caracal_render_gray(&o, img.data(), o.pixels, img.size()))
      return 1;
    f << "P5\n" << o.pixels << " " << o.pixels << "\n255\n";
    f.write((char *)img.data(), img.size());
  } else {
    size_t count = 0;
    if (caracal_render_svg(&o, nullptr, 0, &count))
      return 1;
    vector<char> buf(count);
    if (caracal_render_svg(&o, buf.data(), count, &count))
      return 1;
    f.write(buf.data(), count - 1);
  }
  f.close();
  return f ? 0 : 1;
}
