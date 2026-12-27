#pragma once
#include <stddef.h>
#include <stdint.h>

namespace caracal::svg {
namespace {
// No locale, streams or heap-backed strings. Counting and writing use
// identical operations, including six-place physical dimensions.
struct Writer {
  char *data;
  size_t cap, n = 0;
  void put(char c) {
    if (data && n < cap)
      data[n] = c;
    n++;
  }
  void text(const char *s) {
    while (*s)
      put(*s++);
  }
  void number(unsigned v) {
    if (v >= 10)
      number(v / 10);
    put('0' + v % 10);
  }
  void decimal(double v) {
    if (v < 0) {
      put('-');
      v = -v;
    }
    uint64_t u = uint64_t(v * 1e6 + .5);
    number(unsigned(u / 1000000));
    put('.');
    for (int i = 100000; i; i /= 10)
      put('0' + int((u / i) % 10));
  }
  void color(unsigned v) {
    text("rgb(");
    number(v);
    put(',');
    number(v);
    put(',');
    number(v);
    put(')');
  }
};
} // namespace
} // namespace caracal::svg
