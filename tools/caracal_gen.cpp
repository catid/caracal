#include <caracal/caracal.h>
#include <charconv>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>
using namespace std;
template <class T> bool parse(string_view v, T &out) {
  auto r = from_chars(v.data(), v.data() + v.size(), out);
  return r.ec == errc{} && r.ptr == v.data() + v.size();
}
constexpr const char *names[] = {"FAR", "GRID", "ARRAY16", "M1", "M3", "SC2"};
struct Sheet {
  string_view name;
  double w, h;
};
constexpr Sheet pages[] = {{"letter", 215.9, 279.4},
                           {"a4", 210, 297},
                           {"a3", 297, 420},
                           {"tabloid", 279.4, 431.8},
                           {"pad", 500, 500}};

static void page(ostream &f, const Sheet &s, const caracal_render_options_t &o,
                 string_view svg) {
  double x = (s.w - o.side_mm) / 2, y = (s.h - o.side_mm - 34) / 2;
  f << "<svg xmlns='http://www.w3.org/2000/svg' width='" << s.w
    << "mm' height='" << s.h << "mm' viewBox='0 0 " << s.w << " " << s.h
    << "'>\n";
  f << "<title>Caracal / " << names[o.profile] << " / " << o.id
    << "</title>\n"
       "<rect width='100%' height='100%' fill='white'/>\n"
       "<svg x='"
    << x << "' y='" << y << "' width='" << o.side_mm << "' height='"
    << o.side_mm << "' " << svg.substr(svg.find("viewBox="));
  double base = s.h - 27, left = (s.w - 100) / 2;
  f << "<g fill='#111111' font-family='Helvetica,Arial,sans-serif' "
       "text-anchor='middle'>\n";
  auto rect = [&](double x, double y, double w, double h) {
    f << "<rect x='" << x << "' y='" << y << "' width='" << w << "' height='"
      << h << "'/>\n";
  };
  rect(left, base, 100, .4);
  for (int i = 0; i <= 20; i++) {
    double len = i % 2 ? 2 : 4;
    rect(left + i * 5 - .12, base - len, .24, len);
  }
  for (int i : {0, 50, 100})
    f << "<text font-size='3.2' x='" << left + i << "' y='" << base + 4.6
      << "'>" << i << (i == 100 ? " mm" : "") << "</text>\n";
  f << "<text font-size='4' font-weight='bold' x='" << s.w / 2 << "' y='"
    << base + 11 << "'>CARACAL  /  " << names[o.profile] << "  /  ID " << o.id
    << "  /  side_mm " << o.side_mm << "  /  " << s.w << " x " << s.h
    << " mm</text>\n";
  f << "<text font-size='3.5' x='" << s.w / 2 << "' y='" << base + 17
    << "'>Print at 100% Actual Size  -  Disable Fit-to-Page and "
       "auto-scaling</text>\n</g>\n</svg>\n";
}
int main(int argc, char **argv) {
  caracal_render_options_t o;
  caracal_render_options_init(&o);
  const Sheet *sheet = nullptr;
  bool explicitQuiet = false;
  auto help = []() {
    cerr << "Usage: caracal_gen [--sheet letter|a4|a3|tabloid|pad] [--profile "
            "FAR|GRID|ARRAY16|M1|M3|SC2] [--id N] "
            "[--side-mm N] [--pixels N] [--quiet fraction] [--circle diameter "
            "| --rect WxH] file.svg|file.pgm\n";
    return 2;
  };
  if (argc < 2 || argc % 2)
    return help();
  for (int i = 1; i < argc - 1; i += 2) {
    string_view k = argv[i], v = argv[i + 1];
    explicitQuiet |= k == "--quiet";
    if (k == "--sheet") {
      sheet = nullptr;
      for (auto &s : pages)
        if (s.name == v)
          sheet = &s;
      if (!sheet)
        return help();
    } else if (k == "--profile") {
      o.profile = 0;
      while (o.profile < 6 && v != names[o.profile])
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
  if (sheet) {
    if (explicitQuiet || !dest.ends_with(".svg") || o.side_mm > sheet->w - 10 ||
        o.side_mm > sheet->h - 44)
      return help();
    o.quiet = 0;
  }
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
    if (sheet)
      page(f, *sheet, o, string_view(buf.data(), count - 1));
    else
      f.write(buf.data(), count - 1);
  }
  f.close();
  return f ? 0 : 1;
}
