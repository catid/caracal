#include "caracal_xr/codec.hpp"
#include <algorithm>
#include <array>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>

namespace {
using namespace caracal::xr;

#define REQUIRE(x) do { if (!(x)) { std::fprintf(stderr,"%s:%d: %s\n",__FILE__,__LINE__,#x); std::abort(); } } while (0)
uint32_t rng = 921741;
uint32_t sample() {
  rng ^= rng << 13;
  rng ^= rng >> 17;
  rng ^= rng << 5;
  return rng;
}

// Independent register-order DP. Use a single reachable initial state
// and full 32-bit path metrics. Do not use decoder shuffles or templates.
int oracle(const Branch *input, int k, Gaps &gaps) {
  int prev[32]{};
  std::fill_n(prev + 1, 31, 100000);
  for (int t = 0; t < k + 5; ++t) {
    int next[32];
    for (unsigned s = 0; s < 32; ++s) {
      int cost[2];
      for (unsigned b = 0; b < 2; ++b) {
        unsigned reg = s + (b << 5);
        cost[b] = prev[reg >> 1];
        for (int j = 0; j < 3; ++j)
          if (std::popcount(reg & kTaps[j]) % 2)
            cost[b] += input[t].q[j];
      }
      next[s] = std::min(cost[0], cost[1]);
      if (t >= 5) {
        int rev = 0;
        for (int j = 0; j < 5; ++j)
          rev = rev * 2 + ((s >> j) & 1);
        gaps.row[t - 5][rev] = int16_t(cost[1] - cost[0]);
      }
    }
    std::copy_n(next, 32, prev);
  }
  return prev[0];
}

void compare(const Kernels &ops) {
  rng = 3213301;
  for (int tc = 0; tc < 200; ++tc) {
    int k = tc % 2 ? 55 : 72;
    Branch input[77]{};
    for (int t = 0; t < k + 5; ++t)
      for (int j = 0; j < 3; ++j)
        if (transmitted(k,t,j))
          input[t].q[j] = tc < 3 ? 63 * (tc - 1) : int(sample() % 127) - 63;
    Gaps ref{}, out{};
    int expected = oracle(input, k, ref);
    REQUIRE(ops.forward(input, k, out) == expected);
    REQUIRE(std::memcmp(out.row, ref.row, sizeof(out.row)) == 0);
    Weights w{};
    Bits bits{};
    uint32_t metric = 0;
    for (int j = 0; j < 256; ++j) {
      w.value[j] = sample() % 64;
      if (sample() % 2 || tc == 0) {
        bits.set(j);
        metric += 65536 + w.value[j];
      }
    }
    REQUIRE(ops.distance(bits, w) == metric);
  }
  auto r = std::make_unique<Row[]>(168);
  auto o = std::make_unique<Row[]>(168);
  for (int i = 0; i < 168; ++i) {
    for (auto &x : r[i].code.w)
      x = (uint64_t(sample()) << 32) | sample();
    r[i].message.set(i);
    o[i] = r[i];
  }
  for (int i = 0; i < 168; ++i) {
    int p = sample() % 240;
    scalar.eliminate(r.get(), i, p);
    ops.eliminate(o.get(), i, p);
    REQUIRE(std::memcmp(r.get(), o.get(), 168*sizeof(Row)) == 0);
  }
}

// Independently count paths no more expensive than a planted word, up
// to the 64-check limit. State is the encoder register in forward order.
// This DP has no traceback, metric gaps, re-merging or path buckets.
int pathCount(const Profile &p, const Channel &c, int cost) {
  using Counts = std::array<int,32>;
  std::vector<Counts> old(cost+1), next(cost+1);
  old[0][0] = 1;
  int col = 0;
  for (int t = 0; t < p.k()+5; ++t) {
    std::fill(next.begin(),next.end(),Counts{});
    int streams[3], n = 0;
    for (int j = 0; j < 3; ++j)
      if (transmitted(p.k(),t,j))
        streams[n++] = kTaps[j];
    for (int r = 0; r < 64; ++r) {
      if (t >= p.k() && (r&1)) continue;
      int extra = 0;
      for (int j = 0; j < n; ++j) {
        unsigned b = std::popcount(unsigned(r&streams[j])) % 2;
        if (b != c.observed.bit(col+j)) extra += c.weights.value[col+j];
      }
      for (int d = extra; d <= cost; ++d) {
        int &q = next[d][r&31];
        q = std::min(q+old[d-extra][r>>1],kMaxChecks+1);
      }
    }
    col += n;
    old.swap(next);
  }
  REQUIRE(col == p.coded);
  int total = 0;
  for (const auto &d : old)
    total += d[0];
  return total;
}

void listOracle(const Kernels &ops, int type) {
  rng = 764593;
  auto ws = std::make_unique<Decoder>();
  const Profile &p = profile(type);
  caracal_xr_print_t m;
  caracal_xr_print_init(&m);
  m.print = type;
  Check check(m);
  int boundary = 0, lost = 0, rescued = 0;
  for (int tc = 0; tc < 900; ++tc) {
    uint8_t id[16]{};
    for (int j = 0; j < p.payload; ++j)
      id[j/8] |= (sample()%2) << (j%8);
    Bits msg = check.pack(id);
    Bits word = encode(p,msg);
    Bits ink = word ^ p.coset;
    int order[160];
    for (int j = 0; j < p.coded; ++j) {
      order[j] = j;
      std::swap(order[j],order[sample()%(j+1)]);
    }
    int visible = tc < 300 ? p.k()-6 : p.k()-5+int(sample()%32);
    int flips = tc < 300 ? 0 : sample()%5;
    int8_t q[240]{};
    for (int j = 0; j < visible; ++j) {
      int i = order[j];
      int weight = j < flips ? -1-int(sample()%9) : 1+int(sample()%51);
      q[i] = int8_t(ink.bit(i) ? weight : -weight);
    }
    Result out{};
    Budget budget;
    bool ok = decode(p,check,ops,q,*ws,budget,out);
    auto &c = ws->channel;
    REQUIRE(c.visible.count()==visible);
    int cost = 0;
    for (int i = 0; i < p.coded; ++i)
      if (word.bit(i)!=c.observed.bit(i)) cost += c.weights.value[i];
    int rank = pathCount(p,c,cost);
    REQUIRE(rank > 0);
    bool margin = true;
    for (int j = p.payload; j < p.k(); ++j) {
      Bits changed = (word ^ p.rows[j] ^ c.observed) & c.visible;
      margin &= changed.count()>flips;
      margin &= (p.checkChange(j) & c.visible).count() >= 9;
    }
    REQUIRE(ok == (rank<=kMaxChecks && margin));
    REQUIRE(budget.used<=kMaxChecks);
    if (ok) {
      REQUIRE(rank==budget.used);
      REQUIRE(out.errors==flips && (out.message ^ msg).count()==0);
      rescued += flips && rank>1;
      boundary += rank==kMaxChecks;
    } else if (margin) {
      ++lost;
    }
  }
  std::printf("type %d exact-list limit=%d over=%d rescued=%d\n",type,boundary,lost,rescued);
  REQUIRE(boundary && lost && rescued);
}

void limits(const Kernels &ops, int type) {
  auto ws = std::make_unique<Decoder>();
  caracal_xr_print_t m;
  caracal_xr_print_init(&m);
  m.print = type;
  const auto &p = profile(type);
  Check check(m);
  uint8_t id[16]{42};
  Bits msg = check.pack(id);
  Bits word = encode(p,msg);
  Bits ink = word ^ p.coset;
  for (int errors = 0; errors <= 5; ++errors) {
    int8_t q[240]{};
    for (int j = 0; j < p.coded; ++j)
      q[j] = int8_t((ink.bit(j) ? 1 : -1) * (j < errors ? -1 : 63));
    Budget budget;
    Result out{};
    bool ok = decode(p,check,ops,q,*ws,budget,out);
    REQUIRE(ok==(errors<=4));
    if (ok) {
      REQUIRE(out.errors==errors);
      REQUIRE(!(msg ^ out.message).count());
    }
  }
  for (int j = p.payload; j < p.k(); ++j) {
    Bits logical = msg;
    if (type != 3)
      for (int b = p.payload; b < p.k(); ++b) logical.toggle(b);
    logical.toggle(j);
    REQUIRE(!check.matches(logical));
    Bits changes = encode(p,logical) ^ word;
    REQUIRE(!(changes ^ p.checkChange(j)).count() && changes.count()>=9);
    // Even an otherwise clean view is insufficient if only eight
    // differences of a single logical check change are observable.
    int8_t view[240]{};
    for (int i=0,n=0; i<p.coded; ++i)
      if (!changes.bit(i) || n++ < 8)
        view[i] = ink.bit(i)?63:-63;
    Budget b;
    Result result{};
    REQUIRE(!decode(p,check,ops,view,*ws,b,result) && !b.used);
    // A real check-field typo plus up to four more contradictory
    // measurements on the true support must never become a detection.
    for (int i = 0,n=0; i < p.coded; ++i) {
      int site = p.place[i];
      int columns = type==1 ? 9 : 4;
      bool wrong = changes.bit(i) && site%p.n>=columns && n++>=4;
      view[i] = site%p.n<columns ? 0 : (ink.bit(i)^wrong) ? 63:-63;
    }
    b = {};
    REQUIRE(!decode(p,check,ops,view,*ws,b,result));
    // Erase all differences, then expose exactly one contradictory
    // cell of an otherwise hidden one-bit change to the printed check.
    for (int keep = 0; keep <= 1; ++keep) {
      int8_t q[240]{};
      int n = 0;
      for (int i = 0; i < p.coded; ++i) {
        int weight = !p.rows[j].bit(i) ? 63 : n++ < keep ? -63 : 0;
        q[i] = int8_t(ink.bit(i) ? weight : -weight);
      }
      Budget budget;
      Result out{};
      REQUIRE(!decode(p,check,ops,q,*ws,budget,out));
    }
  }
}

void trials(const Kernels &ops) {
  rng = 3733381;
  auto ws = std::make_unique<Decoder>();
  for (int type = 1; type <= 3; ++type) {
    caracal_xr_print_t m;
    caracal_xr_print_init(&m);
    m.print = type;
    m.tenant = 0x7856bcde;
    m.key_mode = CARACAL_XR_SECRET;
    for (auto &v : m.key)
      v = uint8_t(sample());
    const Profile &p = profile(type);
    Check check(m);
    int rescued = 0, lost = 0;
    for (int i = 0; i < 1200; ++i) {
      uint8_t bytes[16]{};
      for (int j = 0; j < p.payload; ++j)
        bytes[j / 8] |= (sample() % 2) << (j % 8);
      Bits msg = check.pack(bytes);
      REQUIRE(check.matches(msg));
      int8_t q[256]{};
      auto channel = [&](Bits v) {
        Bits ink = encode(p,v) ^ p.coset;
        for (int j = 0; j < p.coded; ++j)
          q[j] = int8_t(ink.bit(j) ? 63 : -63);
      };
      if (i < 40) {
        Bits bad = msg;
        bad.toggle(p.payload + i);
        REQUIRE(!check.matches(bad));
        channel(bad);
      } else {
        channel(msg);
        if (i >= 120) {
          double angle = i * .1142;
          double a = std::cos(angle), b = std::sin(angle);
          double occ = type == 1 ? .55 : type == 2 ? .33 : .25;
          
          double proj[256];
          for (int j = 0; j < p.n * p.n; ++j)
            proj[j] = a * (j % p.n) + b * (j / p.n);
          std::sort(proj, proj + p.n * p.n);
          double threshold = proj[int(p.n * p.n * occ)];
          for (int j = 0; j < p.coded; ++j) {
            int pos = p.place[j];
            if (a*(pos % p.n) + b*(pos / p.n) < threshold)
              q[j] = 0;
            else if (sample()%7 == 0)
              q[j] /= 3;
          }
        }
      }
      Budget budget;
      Result result{};
      bool ok = decode(p, check, ops, q, *ws, budget, result);
      REQUIRE(budget.used <= kMaxChecks);
      if (i < 40)
        REQUIRE(!ok);
      else if (ok) {
        REQUIRE(!std::memcmp(&msg, &result.message, sizeof(Bits)));
        REQUIRE(result.errors == 0);
        rescued += budget.used > 1;
      } else {
        REQUIRE(i >= 120);
        ++lost;
      }
    }
    REQUIRE(lost == 0);
    if (type == 2) REQUIRE(rescued > 0);
    std::printf("type %d lost=%d rescued=%d\n",type,lost,rescued);
  }
}
}
int main() {
  for (int i = CARACAL_SCALAR; i <= CARACAL_WASM_SIMD128; ++i) {
    if (!caracal_available(i))
      continue;
    std::printf("Testing %s\n", caracal_backend_name(i));
    auto &ops = kernels(caracal_backend_t(i));
    compare(ops);
    for (int type = 1; type <= 3; ++type) {
      limits(ops,type);
      if (type != 3) listOracle(ops,type);
    }
    trials(ops);
  }
}
