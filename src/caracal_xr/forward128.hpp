// Included inside the ISA-private namespace of each 128-bit backend.
// Each half produces two groups of eight destinations, sharing the
// even/odd predecessors. Only four metric vectors cross a clock boundary.
int forward(const Branch *steps, int k, Gaps &gaps) {
  V m0 = splat(0), m1 = m0, m2 = m0, m3 = m0;
  for (int t = 0; t < k + 5; ++t) {
    V a0 = even(m0, m1), a1 = even(m2, m3);
    V b0 = odd(m0, m1), b1 = odd(m2, m3);
    const auto &q = steps[t].q;
    V total = splat(int16_t(q[0] + q[1] + q[2]));
    auto update = [&](int base, V a, V b, V &lo, V &hi) {
      V r = splat(0);
      for (int j = 0; j < 3; ++j)
        r = add(r, masked(splat(q[j]), load(parity.mask[j] + base)));
      V other = sub(total, r);
      lo = sat(a, r);
      hi = sat(a, other);
      if (t >= 5) {
        V left = sat(b, other), right = sat(b, r);
        store(gaps.row[t - 5] + base, sub(left, lo));
        store(gaps.row[t - 5] + base + 16, sub(right, hi));
        lo = minimum(lo, left);
        hi = minimum(hi, right);
      }
    };
    update(0, a0, b0, m0, m2);
    update(8, a1, b1, m1, m3);
  }
  return first(m0);
}
